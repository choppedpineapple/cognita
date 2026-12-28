from typing import Final

import numpy as np
from numpy.typing import NDArray

from cognita.discovery import SampleSource
from cognita.models import QualityProfile

_PHRED_OFFSET: Final[int] = 33
_MIN_PHRED_BYTE: Final[int] = 33
_MAX_PHRED_BYTE: Final[int] = 126
_EE_TOLERANCE: Final[float] = 1e-12


def _build_error_prob_lut() -> NDArray[np.float64]:
    # Byte 0 is reserved as right-padding for variable-length batches so padded
    # positions always exceed any finite max_ee threshold.
    lut: NDArray[np.float64] = np.full(256, np.inf, dtype=np.float64)
    valid_bytes: NDArray[np.int64] = np.arange(_MIN_PHRED_BYTE, _MAX_PHRED_BYTE + 1)
    phred_scores: NDArray[np.float64] = (valid_bytes - _PHRED_OFFSET).astype(np.float64)
    lut[valid_bytes] = np.power(10.0, -phred_scores / 10.0)
    return lut


_ERROR_PROB_LUT: Final[NDArray[np.float64]] = _build_error_prob_lut()


def _quals_to_matrix(quals: tuple[bytes, ...]) -> tuple[NDArray[np.uint8], int]:
    batch_size: int = len(quals)
    first_len: int = len(quals[0])
    uniform: bool = all(len(q) == first_len for q in quals)

    if uniform:
        mat: NDArray[np.uint8] = np.frombuffer(b"".join(quals), dtype=np.uint8).reshape(
            batch_size, first_len
        )
        if first_len > 0 and (int(mat.min()) < _MIN_PHRED_BYTE or int(mat.max()) > _MAX_PHRED_BYTE):
            raise ValueError("Invalid Phred+33 quality score encountered (expected ASCII 33..126)")
        return mat, first_len

    max_len: int = max(len(q) for q in quals)
    padded: NDArray[np.uint8] = np.zeros((batch_size, max_len), dtype=np.uint8)
    for row_idx, q_bytes in enumerate(quals):
        q_len: int = len(q_bytes)
        if q_len == 0:
            continue
        row_arr: NDArray[np.uint8] = np.frombuffer(q_bytes, dtype=np.uint8)
        if int(row_arr.min()) < _MIN_PHRED_BYTE or int(row_arr.max()) > _MAX_PHRED_BYTE:
            raise ValueError("Invalid Phred+33 quality score encountered (expected ASCII 33..126)")
        padded[row_idx, :q_len] = row_arr
    return padded, max_len


def _first_n_limits(seqs: tuple[str, ...], trim_left: int) -> NDArray[np.intp]:
    limits: list[int] = []
    for seq in seqs:
        seq_len: int = len(seq)
        if seq_len <= trim_left:
            limits.append(0)
            continue
        pos_upper: int = seq.find("N", trim_left)
        pos_lower: int = seq.find("n", trim_left)
        if pos_upper == -1 and pos_lower == -1:
            limits.append(seq_len)
        elif pos_upper == -1:
            limits.append(pos_lower)
        elif pos_lower == -1:
            limits.append(pos_upper)
        else:
            limits.append(min(pos_upper, pos_lower))
    return np.asarray(limits, dtype=np.intp)


def _compute_max_trunc_matrix(
    seqs: tuple[str, ...],
    quals: tuple[bytes, ...],
    trim_left: int,
    max_ee_values: tuple[int, ...],
    allow_n: bool,
    trunc_q: int,
) -> tuple[NDArray[np.intp], int]:
    mat, max_len = _quals_to_matrix(quals)
    batch_size: int = len(quals)
    num_ee: int = len(max_ee_values)

    if max_len <= trim_left:
        return np.zeros((num_ee, batch_size), dtype=np.intp), max_len

    trimmed_quals: NDArray[np.uint8] = mat[:, trim_left:]
    cum_ee: NDArray[np.float64] = np.cumsum(_ERROR_PROB_LUT[trimmed_quals], axis=1)
    n_limits: NDArray[np.intp] | None = None if allow_n else _first_n_limits(seqs, trim_left)

    # DADA2 truncQ truncates at the first base with Q <= trunc_q after trimLeft.
    q_limits: NDArray[np.intp] | None = None
    if trunc_q > 0:
        q_threshold: int = _PHRED_OFFSET + trunc_q
        low_q_mask: NDArray[np.bool_] = trimmed_quals <= q_threshold
        has_low_q: NDArray[np.bool_] = np.any(low_q_mask, axis=1)
        first_low_q: NDArray[np.intp] = np.argmax(low_q_mask, axis=1)
        q_limits = np.where(has_low_q, trim_left + first_low_q, max_len)

    result: NDArray[np.intp] = np.empty((num_ee, batch_size), dtype=np.intp)
    for idx, max_ee in enumerate(max_ee_values):
        passing_bases: NDArray[np.intp] = np.sum(
            cum_ee <= (float(max_ee) + _EE_TOLERANCE),
            axis=1,
            dtype=np.intp,
        )
        max_trunc: NDArray[np.intp] = np.where(passing_bases > 0, trim_left + passing_bases, 0)
        if n_limits is not None:
            max_trunc = np.minimum(max_trunc, n_limits)
        if q_limits is not None:
            max_trunc = np.minimum(max_trunc, q_limits)
        result[idx] = max_trunc

    return result, max_len


class QualityProfiler:
    def __init__(
        self,
        trim_left_f: int = 0,
        trim_left_r: int = 0,
        max_ee_values: tuple[int, ...] = (1, 2, 3, 4, 5),
        allow_n: bool = False,
        trunc_q: int = 2,
        batch_size: int = 4096,
        max_pairs: int | None = None,
    ) -> None:
        if trim_left_f < 0 or trim_left_r < 0:
            raise ValueError("trim_left values must be non-negative")
        if trunc_q < 0:
            raise ValueError("trunc_q must be non-negative")
        if not max_ee_values or any(v <= 0 for v in max_ee_values):
            raise ValueError("max_ee_values must contain positive integers")
        if batch_size <= 0:
            raise ValueError("batch_size must be positive")
        if max_pairs is not None and max_pairs <= 0:
            raise ValueError("max_pairs must be positive when specified")

        self._trim_left_f: int = trim_left_f
        self._trim_left_r: int = trim_left_r
        self._max_ee_values: tuple[int, ...] = tuple(sorted(set(max_ee_values)))
        self._allow_n: bool = allow_n
        self._trunc_q: int = trunc_q
        self._batch_size: int = batch_size
        self._max_pairs: int | None = max_pairs

    def profile(self, source: SampleSource) -> QualityProfile:
        per_sample_cap: int | None = None
        if self._max_pairs is not None:
            if self._max_pairs < source.sample_count:
                raise ValueError(
                    f"--max-reads ({self._max_pairs}) cannot be less than the number of samples "
                    f"({source.sample_count})"
                )
            per_sample_cap = self._max_pairs // source.sample_count

        num_ee: int = len(self._max_ee_values)
        cap_f: int = 1
        cap_r: int = 1
        histograms: NDArray[np.uint64] = np.zeros((num_ee, num_ee, cap_f, cap_r), dtype=np.uint64)
        total_pairs: int = 0
        observed_max_f: int = 0
        observed_max_r: int = 0
        batch_size: int = (
            min(self._batch_size, per_sample_cap)
            if per_sample_cap is not None
            else self._batch_size
        )

        for sample_stream in source.iter_sample_streams(
            batch_size=batch_size,
            max_pairs_per_sample=per_sample_cap,
        ):
            for batch in sample_stream:
                t_max_f, batch_max_f = _compute_max_trunc_matrix(
                    seqs=batch.r1_seqs,
                    quals=batch.r1_quals,
                    trim_left=self._trim_left_f,
                    max_ee_values=self._max_ee_values,
                    allow_n=self._allow_n,
                    trunc_q=self._trunc_q,
                )
                t_max_r, batch_max_r = _compute_max_trunc_matrix(
                    seqs=batch.r2_seqs,
                    quals=batch.r2_quals,
                    trim_left=self._trim_left_r,
                    max_ee_values=self._max_ee_values,
                    allow_n=self._allow_n,
                    trunc_q=self._trunc_q,
                )

                observed_max_f = max(observed_max_f, batch_max_f)
                observed_max_r = max(observed_max_r, batch_max_r)

                needed_f: int = observed_max_f + 1
                needed_r: int = observed_max_r + 1
                if needed_f > cap_f or needed_r > cap_r:
                    grown: NDArray[np.uint64] = np.zeros(
                        (num_ee, num_ee, max(cap_f, needed_f), max(cap_r, needed_r)),
                        dtype=np.uint64,
                    )
                    grown[:, :, :cap_f, :cap_r] = histograms
                    histograms = grown
                    cap_f = histograms.shape[2]
                    cap_r = histograms.shape[3]

                for i in range(num_ee):
                    row_offsets: NDArray[np.intp] = t_max_f[i] * cap_r
                    for j in range(num_ee):
                        flat_idx: NDArray[np.intp] = row_offsets + t_max_r[j]
                        counts: NDArray[np.intp] = np.bincount(flat_idx, minlength=cap_f * cap_r)
                        histograms[i, j] += counts.reshape(cap_f, cap_r).astype(np.uint64)

                total_pairs += batch.size

        if total_pairs == 0:
            raise ValueError("Input contains zero read pairs")

        return QualityProfile(
            total_pairs=total_pairs,
            samples_processed=source.sample_count,
            max_len_f=observed_max_f,
            max_len_r=observed_max_r,
            trim_left_f=self._trim_left_f,
            trim_left_r=self._trim_left_r,
            trunc_q=self._trunc_q,
            max_ee_values=self._max_ee_values,
            histograms=histograms,
        )

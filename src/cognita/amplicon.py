import math
from typing import Final

import numpy as np
from numpy.typing import NDArray

from cognita.discovery import SampleSource
from cognita.models import AmpliconEstimate

_COMPLEMENT_TABLE: Final[dict[int, int]] = str.maketrans("ACGTNacgtn", "TGCANtgcan")
_SEED_LENGTH: Final[int] = 12
_MIN_BIOLOGICAL_16S_LEN: Final[int] = 100
_OUTLIER_WINDOW_BP: Final[int] = 60


def reverse_complement(sequence: str) -> str:
    return sequence.translate(_COMPLEMENT_TABLE)[::-1]


def _seed_positions(seq_len: int, seed_len: int) -> range:
    if seq_len < seed_len:
        return range(0)
    return range(0, seq_len - seed_len + 1, seed_len)


def _count_mismatches_bounded(a: str, b: str, max_allowed: int) -> int | None:
    if a == b:
        return 0
    mismatches: int = 0
    for base_a, base_b in zip(a, b, strict=True):
        if base_a != base_b:
            mismatches += 1
            if mismatches > max_allowed:
                return None
    return mismatches


def find_overlap_amplicon_length(
    r1_seq: str,
    r2_seq: str,
    min_overlap: int = 15,
    max_mismatch_rate: float = 0.10,
) -> int | None:
    len1: int = len(r1_seq)
    len2: int = len(r2_seq)
    if len1 < min_overlap or len2 < min_overlap:
        return None

    rc_r2: str = reverse_complement(r2_seq)
    seed_len: int = min(_SEED_LENGTH, min_overlap)
    candidate_offsets: set[int] = set()

    for seed_pos in _seed_positions(len2, seed_len):
        seed: str = rc_r2[seed_pos : seed_pos + seed_len]
        if "N" in seed or "n" in seed:
            continue
        hit: int = r1_seq.find(seed)
        while hit != -1:
            candidate_offsets.add(hit - seed_pos)
            hit = r1_seq.find(seed, hit + 1)

    best_length: int | None = None
    best_rate: float = max_mismatch_rate + 1.0
    best_overlap: int = 0

    for offset in candidate_offsets:
        ov_start: int = max(0, offset)
        ov_end: int = min(len1, offset + len2)
        ov_len: int = ov_end - ov_start
        if ov_len < min_overlap:
            continue

        amplicon_len: int = offset + len2
        if amplicon_len < min_overlap:
            continue

        max_mismatches: int = int(ov_len * max_mismatch_rate)
        r1_slice: str = r1_seq[ov_start:ov_end]
        r2_slice: str = rc_r2[ov_start - offset : ov_end - offset]
        mismatches: int | None = _count_mismatches_bounded(r1_slice, r2_slice, max_mismatches)
        if mismatches is None:
            continue

        rate: float = mismatches / ov_len
        if rate < best_rate or (rate == best_rate and ov_len > best_overlap):
            best_rate = rate
            best_overlap = ov_len
            best_length = amplicon_len

    return best_length


def _filter_length_outliers(lengths: NDArray[np.int64]) -> NDArray[np.int64]:
    # Drop obvious primer-dimer artifacts when longer amplicons are present,
    # then trim extreme tails beyond +/- 60 bp of the median so spurious hits
    # cannot skew the upper percentile.
    non_dimer: NDArray[np.int64] = lengths[lengths >= _MIN_BIOLOGICAL_16S_LEN]
    working: NDArray[np.int64] = non_dimer if non_dimer.size >= 10 else lengths
    center: float = float(np.median(working))
    inliers: NDArray[np.int64] = working[np.abs(working - center) <= _OUTLIER_WINDOW_BP]
    return inliers if inliers.size >= 10 else working


class AmpliconEstimator:
    def __init__(
        self,
        max_pairs: int = 4000,
        min_detect_overlap: int = 15,
        max_mismatch_rate: float = 0.15,
        target_percentile: float = 95.0,
    ) -> None:
        if max_pairs <= 0:
            raise ValueError("max_pairs must be positive")
        if not 0.0 < target_percentile <= 100.0:
            raise ValueError("target_percentile must be in (0, 100]")
        self._max_pairs: int = max_pairs
        self._min_detect_overlap: int = min_detect_overlap
        self._max_mismatch_rate: float = max_mismatch_rate
        self._target_percentile: float = target_percentile

    def estimate(self, source: SampleSource) -> AmpliconEstimate:
        lengths: list[int] = []
        sampled: int = 0

        # Sample evenly across all samples so a blank or negative-control file
        # sorted first alphabetically cannot dominate the length estimate.
        per_sample_cap: int = max(1, math.ceil(self._max_pairs / max(1, source.sample_count)))
        batch_size: int = min(per_sample_cap, 2048)

        for sample_stream in source.iter_sample_streams(batch_size=batch_size):
            sample_taken: int = 0
            for batch in sample_stream:
                for r1_seq, r2_seq in zip(batch.r1_seqs, batch.r2_seqs, strict=True):
                    sampled += 1
                    sample_taken += 1
                    merged_len: int | None = find_overlap_amplicon_length(
                        r1_seq=r1_seq,
                        r2_seq=r2_seq,
                        min_overlap=self._min_detect_overlap,
                        max_mismatch_rate=self._max_mismatch_rate,
                    )
                    if merged_len is not None:
                        lengths.append(merged_len)
                    if sample_taken >= per_sample_cap or sampled >= self._max_pairs:
                        break
                if sample_taken >= per_sample_cap or sampled >= self._max_pairs:
                    break
            if sampled >= self._max_pairs:
                break

        if sampled == 0:
            raise ValueError("Input contains zero read pairs")

        min_required: int = 1 if sampled < 20 else max(10, int(0.05 * sampled))
        if len(lengths) < min_required:
            raise ValueError(
                f"Could not reliably estimate amplicon length: only {len(lengths)}/{sampled} "
                "sampled read pairs overlapped. Specify --amplicon-length explicitly."
            )

        raw_arr: NDArray[np.int64] = np.asarray(lengths, dtype=np.int64)
        filtered: NDArray[np.int64] = _filter_length_outliers(raw_arr)
        chosen: int = round(float(np.percentile(filtered, self._target_percentile)))
        median: int = round(float(np.percentile(filtered, 50.0)))
        p95: int = round(float(np.percentile(filtered, 95.0)))
        p99: int = round(float(np.percentile(filtered, 99.0)))

        return AmpliconEstimate(
            length=chosen,
            source="estimated",
            sampled_pairs=sampled,
            merged_pairs=len(lengths),
            median=median,
            p95=p95,
            p99=p99,
            min_length=int(filtered.min()),
            max_length=int(filtered.max()),
        )

import numpy as np
from numpy.typing import NDArray

from cognita.models import AmpliconEstimate, QualityProfile, TrimCandidate


def _survival_matrix_2d(hist: NDArray[np.uint64]) -> NDArray[np.uint64]:
    # Reverse 2D cumulative sum: entry [t_f, t_r] equals the exact count of
    # read pairs with t_max_f >= t_f and t_max_r >= t_r.
    rev_f: NDArray[np.uint64] = np.cumsum(hist[::-1, ::-1], axis=0, dtype=np.uint64)
    rev_fr: NDArray[np.uint64] = np.cumsum(rev_f, axis=1, dtype=np.uint64)
    return rev_fr[::-1, ::-1]


def _score_candidate(retention_pct: float, max_ee_f: int, max_ee_r: int) -> float:
    # Penalize higher maxEE quadratically so small retention gains do not
    # justify admitting noisy reads into DADA2 error-rate learning.
    penalty: float = float((max_ee_f - 1) ** 2 + (max_ee_r - 1) ** 2)
    return retention_pct - penalty


class TrimOptimizer:
    def __init__(
        self,
        min_overlap: int = 20,
        min_read_len: int = 20,
    ) -> None:
        if min_overlap < 1:
            raise ValueError("min_overlap must be at least 1")
        if min_read_len < 1:
            raise ValueError("min_read_len must be at least 1")
        self._min_overlap: int = min_overlap
        self._min_read_len: int = min_read_len

    def optimize(
        self,
        profile: QualityProfile,
        amplicon: AmpliconEstimate,
        top_n: int = 10,
    ) -> tuple[TrimCandidate, ...]:
        if top_n <= 0:
            raise ValueError("top_n must be positive")

        # Estimated amplicon length comes from overlapping raw reads, so it
        # already includes any primers present in the reads. User-supplied
        # amplicon length follows the biological target length convention
        # (excluding primers), so trim_left lengths are added back.
        effective_amplicon: int = (
            amplicon.length
            if amplicon.source == "estimated"
            else amplicon.length + profile.trim_left_f + profile.trim_left_r
        )
        required_sum: int = effective_amplicon + self._min_overlap

        min_f: int = profile.trim_left_f + self._min_read_len
        min_r: int = profile.trim_left_r + self._min_read_len
        max_f: int = profile.max_len_f
        max_r: int = profile.max_len_r

        if max_f < min_f or max_r < min_r:
            raise ValueError(
                f"Reads are too short for trim_left=({profile.trim_left_f}, {profile.trim_left_r}) "
                f"and min_read_len={self._min_read_len}: max lengths are ({max_f}, {max_r})"
            )

        if max_f + max_r < required_sum:
            raise ValueError(
                f"Reads cannot achieve {self._min_overlap} bp overlap for effective amplicon "
                f"length {effective_amplicon} bp (need {required_sum} bp combined, "
                f"max available is {max_f} + {max_r} = {max_f + max_r} bp)"
            )

        # Because retention is monotonically non-increasing in both trunc_len_f
        # and trunc_len_r, the optimal split for any (max_ee_f, max_ee_r) lies
        # on the boundary diagonal trunc_len_f + trunc_len_r == target_sum.
        target_sum: int = max(required_sum, min_f + min_r)
        t_f_start: int = max(min_f, target_sum - max_r)
        t_f_end: int = min(max_f, target_sum - min_r)
        overlap_bp: int = target_sum - effective_amplicon

        ee_values: tuple[int, ...] = profile.max_ee_values
        single_ee_mode: bool = len(ee_values) == 1
        candidates: list[TrimCandidate] = []

        for i, max_ee_f in enumerate(ee_values):
            for j, max_ee_r in enumerate(ee_values):
                surv: NDArray[np.uint64] = _survival_matrix_2d(profile.histograms[i, j])
                diagonal_splits: list[tuple[int, int, int]] = [
                    (t_f, target_sum - t_f, int(surv[t_f, target_sum - t_f]))
                    for t_f in range(t_f_start, t_f_end + 1)
                ]

                if single_ee_mode:
                    diagonal_splits.sort(key=lambda item: (-item[2], abs(item[0] - item[1])))
                    chosen_splits = diagonal_splits[:top_n]
                else:
                    best_retained: int = max(item[2] for item in diagonal_splits)
                    plateau: list[tuple[int, int, int]] = [
                        item for item in diagonal_splits if item[2] == best_retained
                    ]
                    # Pick the midpoint of the optimal retention plateau to stay
                    # away from quality drop-offs on both forward and reverse reads.
                    chosen_splits = [plateau[len(plateau) // 2]]

                for t_f, t_r, retained in chosen_splits:
                    retention_pct: float = (retained / profile.total_pairs) * 100.0
                    score: float = _score_candidate(retention_pct, max_ee_f, max_ee_r)
                    candidates.append(
                        TrimCandidate(
                            rank=0,
                            trunc_len_f=t_f,
                            trunc_len_r=t_r,
                            trim_left_f=profile.trim_left_f,
                            trim_left_r=profile.trim_left_r,
                            max_ee_f=max_ee_f,
                            max_ee_r=max_ee_r,
                            retained_pairs=retained,
                            retention_pct=retention_pct,
                            overlap_bp=overlap_bp,
                            score=score,
                        )
                    )

        candidates.sort(
            key=lambda c: (
                -round(c.score, 6),
                -c.retained_pairs,
                c.max_ee_f + c.max_ee_r,
                abs(c.trunc_len_f - c.trunc_len_r),
            )
        )

        ranked: list[TrimCandidate] = [
            TrimCandidate(
                rank=idx,
                trunc_len_f=c.trunc_len_f,
                trunc_len_r=c.trunc_len_r,
                trim_left_f=c.trim_left_f,
                trim_left_r=c.trim_left_r,
                max_ee_f=c.max_ee_f,
                max_ee_r=c.max_ee_r,
                retained_pairs=c.retained_pairs,
                retention_pct=c.retention_pct,
                overlap_bp=c.overlap_bp,
                score=c.score,
            )
            for idx, c in enumerate(candidates[:top_n], start=1)
        ]
        return tuple(ranked)

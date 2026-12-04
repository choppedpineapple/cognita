from dataclasses import dataclass
from typing import Literal

import numpy as np
from numpy.typing import NDArray

type JsonValue = str | int | float | bool | list[JsonValue] | dict[str, JsonValue] | None


@dataclass(slots=True, frozen=True)
class ReadPairBatch:
    r1_seqs: tuple[str, ...]
    r1_quals: tuple[bytes, ...]
    r2_seqs: tuple[str, ...]
    r2_quals: tuple[bytes, ...]

    @property
    def size(self) -> int:
        return len(self.r1_seqs)


@dataclass(slots=True, frozen=True)
class AmpliconEstimate:
    length: int
    source: Literal["user", "estimated"]
    sampled_pairs: int
    merged_pairs: int
    median: int | None
    p95: int | None
    p99: int | None
    min_length: int | None
    max_length: int | None

    def to_dict(self) -> dict[str, JsonValue]:
        return {
            "length": self.length,
            "source": self.source,
            "sampled_pairs": self.sampled_pairs,
            "merged_pairs": self.merged_pairs,
            "median": self.median,
            "p95": self.p95,
            "p99": self.p99,
            "min_length": self.min_length,
            "max_length": self.max_length,
        }


@dataclass(slots=True, frozen=True)
class QualityProfile:
    total_pairs: int
    samples_processed: int
    max_len_f: int
    max_len_r: int
    trim_left_f: int
    trim_left_r: int
    trunc_q: int
    max_ee_values: tuple[int, ...]
    histograms: NDArray[np.uint64]


@dataclass(slots=True, frozen=True)
class TrimCandidate:
    rank: int
    trunc_len_f: int
    trunc_len_r: int
    trim_left_f: int
    trim_left_r: int
    max_ee_f: int
    max_ee_r: int
    retained_pairs: int
    retention_pct: float
    overlap_bp: int
    score: float

    def to_dict(self) -> dict[str, JsonValue]:
        return {
            "rank": self.rank,
            "trunc_len_f": self.trunc_len_f,
            "trunc_len_r": self.trunc_len_r,
            "trim_left_f": self.trim_left_f,
            "trim_left_r": self.trim_left_r,
            "max_ee_f": self.max_ee_f,
            "max_ee_r": self.max_ee_r,
            "retained_pairs": self.retained_pairs,
            "retention_pct": round(self.retention_pct, 2),
            "overlap_bp": self.overlap_bp,
            "score": round(self.score, 2),
        }

    def qiime2_flags(self, trunc_q: int = 2) -> str:
        return (
            f"--p-trim-left-f {self.trim_left_f} "
            f"--p-trim-left-r {self.trim_left_r} "
            f"--p-trunc-len-f {self.trunc_len_f} "
            f"--p-trunc-len-r {self.trunc_len_r} "
            f"--p-trunc-q {trunc_q} "
            f"--p-max-ee-f {self.max_ee_f} "
            f"--p-max-ee-r {self.max_ee_r}"
        )


@dataclass(slots=True, frozen=True)
class AnalysisReport:
    tool: str
    version: str
    input_path: str
    samples_processed: int
    total_read_pairs: int
    max_read_len_f: int
    max_read_len_r: int
    amplicon: AmpliconEstimate
    min_overlap: int
    trim_left_f: int
    trim_left_r: int
    trunc_q: int
    best: TrimCandidate
    rankings: tuple[TrimCandidate, ...]
    warnings: tuple[str, ...] = ()

    def to_dict(self) -> dict[str, JsonValue]:
        return {
            "tool": self.tool,
            "version": self.version,
            "input": self.input_path,
            "samples_processed": self.samples_processed,
            "total_read_pairs": self.total_read_pairs,
            "max_read_len_f": self.max_read_len_f,
            "max_read_len_r": self.max_read_len_r,
            "amplicon": self.amplicon.to_dict(),
            "min_overlap": self.min_overlap,
            "trim_left_f": self.trim_left_f,
            "trim_left_r": self.trim_left_r,
            "trunc_q": self.trunc_q,
            "warnings": list(self.warnings),
            "best": self.best.to_dict(),
            "qiime2_dada2_flags": self.best.qiime2_flags(trunc_q=self.trunc_q),
            "rankings": [candidate.to_dict() for candidate in self.rankings],
        }

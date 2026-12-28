from pathlib import Path

import numpy as np
import pytest

from cognita.discovery import DirectorySampleSource, FastqPairSource
from cognita.profiler import QualityProfiler
from tests.conftest import write_fastq


def _suffix_sum_2d(hist: np.ndarray) -> np.ndarray:
    return np.cumsum(np.cumsum(hist[::-1, ::-1], axis=0), axis=1)[::-1, ::-1]


def test_profiler_exact_joint_retention_with_known_ee(tmp_path: Path) -> None:
    # Phred Q=10 ('+' = ASCII 43) has error prob = 0.1 per base.
    # Phred Q=40 ('I' = ASCII 73) has error prob = 0.0001 per base.
    # Read 1: 10 bases at Q=10 (EE=1.0) then 10 bases at Q=10 (EE=2.0).
    # Read 2: 20 bases at Q=40 (EE=0.002).
    q10 = chr(33 + 10)
    q40 = chr(33 + 40)
    r1_recs = [
        ("pair_0", "A" * 20, q10 * 20),
        ("pair_1", "A" * 20, q40 * 20),
    ]
    r2_recs = [
        ("pair_0", "T" * 20, q40 * 20),
        ("pair_1", "T" * 20, q10 * 20),
    ]
    r1_path = write_fastq(tmp_path / "p_R1.fastq.gz", r1_recs)
    r2_path = write_fastq(tmp_path / "p_R2.fastq.gz", r2_recs)

    profile = QualityProfiler(max_ee_values=(1, 2)).profile(FastqPairSource(r1_path, r2_path))
    assert profile.total_pairs == 2
    assert profile.max_len_f == 20
    assert profile.max_len_r == 20

    # For max_ee_f=1 (idx 0), max_ee_r=1 (idx 0):
    # pair_0 has t_max_f=10, t_max_r=20; pair_1 has t_max_f=20, t_max_r=10.
    surv_1_1 = _suffix_sum_2d(profile.histograms[0, 0])
    assert int(surv_1_1[10, 10]) == 2
    assert int(surv_1_1[11, 10]) == 1
    assert int(surv_1_1[10, 11]) == 1
    assert int(surv_1_1[11, 11]) == 0

    # For max_ee_f=2 (idx 1), max_ee_r=2 (idx 1): both pairs pass up to 20, 20.
    surv_2_2 = _suffix_sum_2d(profile.histograms[1, 1])
    assert int(surv_2_2[20, 20]) == 2


def test_profiler_respects_trim_left_and_n_bases(tmp_path: Path) -> None:
    q2 = chr(33 + 2)  # error prob ~0.631
    q40 = chr(33 + 40)
    # Bad 5' primer region (first 5 bases) trimmed away by trim_left_f=5;
    # 'N' at 0-based index 12 caps valid trunc_len_f at 12.
    r1_recs = [("r1", "AAAAA" + "CCCCCCC" + "N" + "GGGGGGG", q2 * 5 + q40 * 15)]
    r2_recs = [("r1", "T" * 20, q40 * 20)]
    r1_path = write_fastq(tmp_path / "n_R1.fastq.gz", r1_recs)
    r2_path = write_fastq(tmp_path / "n_R2.fastq.gz", r2_recs)

    profile = QualityProfiler(trim_left_f=5, max_ee_values=(1,)).profile(
        FastqPairSource(r1_path, r2_path)
    )
    surv = _suffix_sum_2d(profile.histograms[0, 0])
    assert int(surv[12, 20]) == 1
    assert int(surv[13, 20]) == 0


def test_profiler_handles_variable_read_lengths(tmp_path: Path) -> None:
    q40 = chr(33 + 40)
    r1_recs = [
        ("short", "A" * 15, q40 * 15),
        ("long", "A" * 25, q40 * 25),
    ]
    r2_recs = [
        ("short", "T" * 20, q40 * 20),
        ("long", "T" * 20, q40 * 20),
    ]
    r1_path = write_fastq(tmp_path / "var_R1.fastq.gz", r1_recs)
    r2_path = write_fastq(tmp_path / "var_R2.fastq.gz", r2_recs)

    profile = QualityProfiler(max_ee_values=(1,)).profile(FastqPairSource(r1_path, r2_path))
    surv = _suffix_sum_2d(profile.histograms[0, 0])
    assert int(surv[15, 20]) == 2
    assert int(surv[16, 20]) == 1
    assert int(surv[25, 20]) == 1


def test_profiler_enforces_trunc_q_after_trim_left(tmp_path: Path) -> None:
    q2 = chr(33 + 2)  # Phred Q=2 ('#') triggers DADA2 truncQ=2
    q40 = chr(33 + 40)
    # Q=2 inside trim_left (index 2) is trimmed away; Q=2 at index 14 caps trunc_len at 14.
    r1_recs = [("r1", "A" * 20, q40 * 2 + q2 + q40 * 11 + q2 + q40 * 5)]
    r2_recs = [("r1", "T" * 20, q40 * 20)]
    r1_path = write_fastq(tmp_path / "tq_R1.fastq.gz", r1_recs)
    r2_path = write_fastq(tmp_path / "tq_R2.fastq.gz", r2_recs)

    profile_q2 = QualityProfiler(trim_left_f=5, trunc_q=2, max_ee_values=(2,)).profile(
        FastqPairSource(r1_path, r2_path)
    )
    surv_q2 = _suffix_sum_2d(profile_q2.histograms[0, 0])
    assert int(surv_q2[14, 20]) == 1
    assert int(surv_q2[15, 20]) == 0

    profile_q0 = QualityProfiler(trim_left_f=5, trunc_q=0, max_ee_values=(2,)).profile(
        FastqPairSource(r1_path, r2_path)
    )
    surv_q0 = _suffix_sum_2d(profile_q0.histograms[0, 0])
    assert int(surv_q0[20, 20]) == 1


def test_profiler_rejects_invalid_phred_bytes(tmp_path: Path) -> None:
    # ASCII 127 is outside valid Phred+33 range (33..126)
    r1_path = write_fastq(tmp_path / "bad_R1.fastq", [("r1", "ACGT", "III\x7f")], compress=False)
    r2_path = write_fastq(tmp_path / "bad_R2.fastq", [("r1", "ACGT", "IIII")], compress=False)

    with pytest.raises(ValueError, match="Invalid Phred\\+33"):
        QualityProfiler(max_ee_values=(1,)).profile(FastqPairSource(r1_path, r2_path))


def test_profiler_splits_max_pairs_evenly_and_stops_at_quota(tmp_path: Path) -> None:
    q10 = chr(33 + 10)
    q40 = chr(33 + 40)

    # Sample A: 20 low-quality reads, then a malformed record.
    a_r1 = "".join(f"@a_{i}\n{'A' * 20}\n+\n{q10 * 20}\n" for i in range(5)) + "BAD_HEADER\n"
    a_r2 = "".join(f"@a_{i}\n{'T' * 20}\n+\n{q40 * 20}\n" for i in range(6))
    (tmp_path / "A_R1.fastq").write_text(a_r1, encoding="ascii")
    (tmp_path / "A_R2.fastq").write_text(a_r2, encoding="ascii")

    # Sample B: 5 high-quality reads, then a malformed record.
    b_r1 = "".join(f"@b_{i}\n{'A' * 20}\n+\n{q40 * 20}\n" for i in range(5)) + "BAD_HEADER\n"
    b_r2 = "".join(f"@b_{i}\n{'T' * 20}\n+\n{q40 * 20}\n" for i in range(6))
    (tmp_path / "B_R1.fastq").write_text(b_r1, encoding="ascii")
    (tmp_path / "B_R2.fastq").write_text(b_r2, encoding="ascii")

    # Odd max_pairs=11 across 2 samples -> quota = 11 // 2 = 5 per sample.
    profile = QualityProfiler(max_ee_values=(1,), max_pairs=11).profile(
        DirectorySampleSource(tmp_path)
    )
    assert profile.total_pairs == 10
    surv = _suffix_sum_2d(profile.histograms[0, 0])
    # All 10 survive at (10, 20), only Sample B's 5 survive at (20, 20).
    assert int(surv[10, 20]) == 10
    assert int(surv[20, 20]) == 5


def test_profiler_rejects_max_pairs_below_sample_count(tmp_path: Path) -> None:
    recs = [("r1", "A" * 20, "I" * 20)]
    for name in ("A", "B", "C"):
        write_fastq(tmp_path / f"{name}_R1.fastq.gz", recs)
        write_fastq(tmp_path / f"{name}_R2.fastq.gz", recs)

    with pytest.raises(ValueError, match="samples"):
        QualityProfiler(max_ee_values=(1,), max_pairs=2).profile(DirectorySampleSource(tmp_path))

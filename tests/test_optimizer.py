import random
from pathlib import Path

import pytest

from cognita.discovery import FastqPairSource
from cognita.models import AmpliconEstimate
from cognita.optimizer import TrimOptimizer
from cognita.profiler import QualityProfiler
from tests.conftest import revcomp, write_fastq


def _make_amplicon_reads(
    tmp_path: Path,
    n_pairs: int,
    amplicon_len: int,
    read_len: int,
    r1_drop_at: int,
    r2_drop_at: int,
) -> FastqPairSource:
    rng = random.Random(2026)
    q_good = chr(33 + 38)
    q_bad = chr(33 + 5)  # error prob ~0.316 per base

    r1_recs: list[tuple[str, str, str]] = []
    r2_recs: list[tuple[str, str, str]] = []

    for i in range(n_pairs):
        amp = "".join(rng.choices("ACGT", k=amplicon_len))
        r1_seq = amp[:read_len]
        r2_seq = revcomp(amp[-read_len:])
        r1_qual = q_good * r1_drop_at + q_bad * (read_len - r1_drop_at)
        r2_qual = q_good * r2_drop_at + q_bad * (read_len - r2_drop_at)
        r1_recs.append((f"r_{i}", r1_seq, r1_qual))
        r2_recs.append((f"r_{i}", r2_seq, r2_qual))

    r1_path = write_fastq(tmp_path / "opt_R1.fastq.gz", r1_recs)
    r2_path = write_fastq(tmp_path / "opt_R2.fastq.gz", r2_recs)
    return FastqPairSource(r1_path, r2_path)


def test_optimizer_favors_longer_forward_when_reverse_degrades_earlier(tmp_path: Path) -> None:
    # Amplicon 420 bp + 20 bp overlap = 440 bp combined needed.
    # R1 stays Q38 until 270 bp; R2 stays Q38 until 190 bp (270 + 190 = 460 >= 440).
    source = _make_amplicon_reads(
        tmp_path=tmp_path,
        n_pairs=50,
        amplicon_len=420,
        read_len=300,
        r1_drop_at=270,
        r2_drop_at=190,
    )
    profile = QualityProfiler(max_ee_values=(1, 2, 3)).profile(source)
    amplicon = AmpliconEstimate(
        length=420,
        source="user",
        sampled_pairs=0,
        merged_pairs=0,
        median=None,
        p95=None,
        p99=None,
        min_length=None,
        max_length=None,
    )

    rankings = TrimOptimizer(min_overlap=20).optimize(profile, amplicon, top_n=5)
    best = rankings[0]
    assert best.rank == 1
    assert best.retention_pct == pytest.approx(100.0)
    assert best.max_ee_f == 1
    assert best.max_ee_r == 1
    assert best.trunc_len_f + best.trunc_len_r == 440
    assert best.trunc_len_f > best.trunc_len_r
    assert best.trunc_len_f <= 270
    assert best.trunc_len_r <= 190


def test_optimizer_accounts_for_primers_in_user_vs_estimated_mode(tmp_path: Path) -> None:
    source = _make_amplicon_reads(
        tmp_path=tmp_path,
        n_pairs=20,
        amplicon_len=460,  # e.g. 422 bp bio + 17 bp F primer + 21 bp R primer
        read_len=300,
        r1_drop_at=280,
        r2_drop_at=240,
    )
    profile = QualityProfiler(trim_left_f=17, trim_left_r=21, max_ee_values=(2,)).profile(source)

    user_amp = AmpliconEstimate(
        length=422,
        source="user",
        sampled_pairs=0,
        merged_pairs=0,
        median=None,
        p95=None,
        p99=None,
        min_length=None,
        max_length=None,
    )
    est_amp = AmpliconEstimate(
        length=460,
        source="estimated",
        sampled_pairs=20,
        merged_pairs=20,
        median=460,
        p95=460,
        p99=460,
        min_length=460,
        max_length=460,
    )

    opt = TrimOptimizer(min_overlap=20)
    best_user = opt.optimize(profile, user_amp, top_n=1)[0]
    best_est = opt.optimize(profile, est_amp, top_n=1)[0]

    assert best_user.trunc_len_f + best_user.trunc_len_r == 480
    assert best_est.trunc_len_f + best_est.trunc_len_r == 480
    assert best_user.overlap_bp == 20
    assert best_est.overlap_bp == 20


def test_optimizer_rejects_impossible_overlap(tmp_path: Path) -> None:
    source = _make_amplicon_reads(
        tmp_path=tmp_path,
        n_pairs=10,
        amplicon_len=250,
        read_len=150,
        r1_drop_at=150,
        r2_drop_at=150,
    )
    profile = QualityProfiler(max_ee_values=(2,)).profile(source)
    too_long = AmpliconEstimate(
        length=350,
        source="user",
        sampled_pairs=0,
        merged_pairs=0,
        median=None,
        p95=None,
        p99=None,
        min_length=None,
        max_length=None,
    )

    with pytest.raises(ValueError, match="cannot achieve 20 bp overlap"):
        TrimOptimizer(min_overlap=20).optimize(profile, too_long)

import random
from pathlib import Path

import pytest

from cognita.amplicon import AmpliconEstimator, find_overlap_amplicon_length
from cognita.discovery import FastqPairSource
from tests.conftest import revcomp, write_fastq


def _random_dna(rng: random.Random, length: int) -> str:
    return "".join(rng.choices("ACGT", k=length))


def test_overlap_standard_v3v4_amplicon() -> None:
    rng = random.Random(42)
    amplicon = _random_dna(rng, 445)
    r1 = amplicon[:300]
    r2 = revcomp(amplicon[-300:])

    assert find_overlap_amplicon_length(r1, r2) == 445


def test_overlap_read_through_v4_amplicon() -> None:
    rng = random.Random(7)
    amplicon = _random_dna(rng, 253)
    adapter1 = _random_dna(rng, 47)
    adapter2 = _random_dna(rng, 47)
    r1 = amplicon + adapter1
    r2 = revcomp(amplicon) + adapter2

    assert find_overlap_amplicon_length(r1, r2) == 253


def test_overlap_tolerates_sequencing_errors() -> None:
    rng = random.Random(99)
    amplicon = _random_dna(rng, 420)
    r1_chars = list(amplicon[:250])
    # Introduce 3 substitutions inside the 80 bp overlap region
    for pos in (180, 200, 230):
        r1_chars[pos] = "A" if r1_chars[pos] != "A" else "C"
    r1 = "".join(r1_chars)
    r2 = revcomp(amplicon[-250:])

    assert find_overlap_amplicon_length(r1, r2) == 420


def test_estimator_captures_bimodal_v3v4_p95(tmp_path: Path) -> None:
    rng = random.Random(123)
    r1_recs: list[tuple[str, str, str]] = []
    r2_recs: list[tuple[str, str, str]] = []

    for i in range(100):
        amp_len = 464 if i < 20 else 442
        amplicon = _random_dna(rng, amp_len)
        r1_recs.append((f"read_{i}", amplicon[:300], "I" * 300))
        r2_recs.append((f"read_{i}", revcomp(amplicon[-300:]), "I" * 300))

    r1_path = write_fastq(tmp_path / "s_R1.fastq.gz", r1_recs)
    r2_path = write_fastq(tmp_path / "s_R2.fastq.gz", r2_recs)

    estimate = AmpliconEstimator(max_pairs=200).estimate(FastqPairSource(r1_path, r2_path))
    assert estimate.source == "estimated"
    assert estimate.merged_pairs == 100
    assert estimate.median == 442
    assert estimate.p95 == 464
    assert estimate.length == 464


def test_estimator_survives_blank_first_sample_and_dimer_outliers(tmp_path: Path) -> None:
    rng = random.Random(77)
    # Blank_01 sorts first and has 300 primer-dimer reads of 68 bp.
    blank_r1: list[tuple[str, str, str]] = []
    blank_r2: list[tuple[str, str, str]] = []
    for i in range(300):
        dimer = _random_dna(rng, 68)
        blank_r1.append((f"b_{i}", dimer + _random_dna(rng, 182), "I" * 250))
        blank_r2.append((f"b_{i}", revcomp(dimer) + _random_dna(rng, 182), "I" * 250))
    write_fastq(tmp_path / "Blank_01_R1.fastq.gz", blank_r1)
    write_fastq(tmp_path / "Blank_01_R2.fastq.gz", blank_r2)

    # Real sample has 460 bp V3-V4 amplicons.
    real_r1: list[tuple[str, str, str]] = []
    real_r2: list[tuple[str, str, str]] = []
    for i in range(200):
        amp = _random_dna(rng, 460)
        real_r1.append((f"s_{i}", amp[:300], "I" * 300))
        real_r2.append((f"s_{i}", revcomp(amp[-300:]), "I" * 300))
    write_fastq(tmp_path / "Sample_01_R1.fastq.gz", real_r1)
    write_fastq(tmp_path / "Sample_01_R2.fastq.gz", real_r2)

    from cognita.discovery import DirectorySampleSource

    estimate = AmpliconEstimator(max_pairs=200).estimate(DirectorySampleSource(tmp_path))
    assert estimate.median == 460
    assert estimate.length == 460


def test_estimator_fails_loudly_on_non_overlapping_reads(tmp_path: Path) -> None:
    rng = random.Random(5)
    r1_recs = [(f"r_{i}", _random_dna(rng, 150), "I" * 150) for i in range(50)]
    r2_recs = [(f"r_{i}", _random_dna(rng, 150), "I" * 150) for i in range(50)]
    r1_path = write_fastq(tmp_path / "no_R1.fastq.gz", r1_recs)
    r2_path = write_fastq(tmp_path / "no_R2.fastq.gz", r2_recs)

    with pytest.raises(ValueError, match="Could not reliably estimate amplicon length"):
        AmpliconEstimator(max_pairs=50).estimate(FastqPairSource(r1_path, r2_path))

from pathlib import Path

import pytest

from cognita.discovery import (
    DirectorySampleSource,
    FastqPairSource,
    Qiime2ArchiveSource,
    open_sample_source,
)
from tests.conftest import build_synthetic_qza, write_fastq


def test_fastq_pair_source_streams_batches(tmp_path: Path) -> None:
    r1_records = [(f"read_{i}", "ACGTACGT", "IIIIIIII") for i in range(5)]
    r2_records = [(f"read_{i}", "TGCATGCA", "HHHHHHHH") for i in range(5)]
    r1_path = write_fastq(tmp_path / "sample_R1.fastq.gz", r1_records, compress=True)
    r2_path = write_fastq(tmp_path / "sample_R2.fastq.gz", r2_records, compress=True)

    source = FastqPairSource(r1=r1_path, r2=r2_path)
    assert source.sample_count == 1
    batches = list(source.iter_batches(batch_size=2))
    assert [batch.size for batch in batches] == [2, 2, 1]
    assert batches[0].r1_seqs[0] == "ACGTACGT"
    assert batches[0].r2_quals[0] == b"HHHHHHHH"


def test_directory_source_pairs_multiple_conventions(tmp_path: Path) -> None:
    recs = [("r1", "ACGT", "IIII")]
    write_fastq(tmp_path / "S1_S1_L001_R1_001.fastq.gz", recs)
    write_fastq(tmp_path / "S1_S1_L001_R2_001.fastq.gz", recs)
    write_fastq(tmp_path / "S2_1.fq.gz", recs)
    write_fastq(tmp_path / "S2_2.fq.gz", recs)

    source = DirectorySampleSource(tmp_path)
    assert source.sample_count == 2
    assert source.sample_names == ("S1_S1_L001", "S2")
    total_reads = sum(batch.size for batch in source.iter_batches(batch_size=10))
    assert total_reads == 2


def test_directory_source_rejects_unpaired_file(tmp_path: Path) -> None:
    write_fastq(tmp_path / "orphan_R1.fastq.gz", [("r1", "ACGT", "IIII")])
    with pytest.raises(ValueError, match="Unpaired FASTQ"):
        DirectorySampleSource(tmp_path)


def test_qiime2_archive_source_reads_manifest(tmp_path: Path) -> None:
    qza_path = build_synthetic_qza(
        tmp_path / "demux.qza",
        {
            "sampleA": (
                [("a1", "ACGTAC", "IIIIII"), ("a2", "GGGGTT", "HHHHHH")],
                [("a1", "TGCAAT", "IIIIII"), ("a2", "CCAACC", "HHHHHH")],
            ),
            "sampleB": (
                [("b1", "ATATAT", "IIIIII")],
                [("b1", "GCGCGC", "IIIIII")],
            ),
        },
    )

    source = open_sample_source(input_path=qza_path)
    assert isinstance(source, Qiime2ArchiveSource)
    assert source.sample_count == 2
    assert source.sample_names == ("sampleA", "sampleB")
    total_reads = sum(batch.size for batch in source.iter_batches(batch_size=2))
    assert total_reads == 3


def test_open_sample_source_validates_arguments(tmp_path: Path) -> None:
    r1 = write_fastq(tmp_path / "a_R1.fastq", [("r1", "ACGT", "IIII")], compress=False)
    with pytest.raises(ValueError, match="Both --r1 and --r2"):
        open_sample_source(r1_path=r1)

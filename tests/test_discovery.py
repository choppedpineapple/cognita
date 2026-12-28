import logging
import zipfile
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


def test_directory_fails_and_lists_every_unpaired_fastq_even_with_valid_pairs(
    tmp_path: Path,
) -> None:
    recs = [("r1", "ACGT", "IIII")]
    write_fastq(tmp_path / "good_R1.fastq.gz", recs)
    write_fastq(tmp_path / "good_R2.fastq.gz", recs)
    bad_files = [
        "unrecognized_a.fastq.gz",
        "unrecognized_b.fq.gz",
        "unrecognized_c.fastq",
        "orphan1_R1.fastq.gz",
        "orphan2_R2.fastq.gz",
        "orphan3_R1.fq.gz",
        "mismatch_R1.trimmed.fastq.gz",
        "mismatch_R2.raw.fastq.gz",
    ]
    for name in bad_files:
        write_fastq(tmp_path / name, recs, compress=name.endswith(".gz"))

    with pytest.raises(ValueError) as exc_info:
        DirectorySampleSource(tmp_path)

    message = str(exc_info.value)
    for name in bad_files:
        assert name in message


def test_directory_skips_illumina_index_files_with_warning(
    tmp_path: Path,
    caplog: pytest.LogCaptureFixture,
) -> None:
    recs = [("r1", "ACGT", "IIII")]
    write_fastq(tmp_path / "S1_S1_L001_R1_001.fastq.gz", recs)
    write_fastq(tmp_path / "S1_S1_L001_R2_001.fastq.gz", recs)
    write_fastq(tmp_path / "S1_S1_L001_I1_001.fastq.gz", recs)
    write_fastq(tmp_path / "S1_S1_L001_I2_001.fastq.gz", recs)

    with caplog.at_level(logging.WARNING):
        source = DirectorySampleSource(tmp_path)

    assert source.sample_count == 1
    assert source.sample_names == ("S1_S1_L001",)
    assert "S1_S1_L001_I1_001.fastq.gz" in caplog.text
    assert "S1_S1_L001_I2_001.fastq.gz" in caplog.text


def test_qza_without_manifest_rejects_unpaired_and_skips_index_with_warning(
    tmp_path: Path,
    caplog: pytest.LogCaptureFixture,
) -> None:
    payload = b"@r1\nACGT\n+\nIIII\n"

    bad_qza = tmp_path / "no_manifest_bad.qza"
    with zipfile.ZipFile(bad_qza, "w") as zf:
        zf.writestr("uuid/data/S1_R1.fastq", payload)
        zf.writestr("uuid/data/S1_R2.fastq", payload)
        zf.writestr("uuid/data/stray.fastq", payload)
        zf.writestr("uuid/data/orphan_R1.fastq", payload)

    with pytest.raises(ValueError) as exc_info:
        Qiime2ArchiveSource(bad_qza)
    assert "stray.fastq" in str(exc_info.value)
    assert "orphan_R1.fastq" in str(exc_info.value)

    idx_qza = tmp_path / "no_manifest_index.qza"
    with zipfile.ZipFile(idx_qza, "w") as zf:
        zf.writestr("uuid/data/S1_L001_R1_001.fastq", payload)
        zf.writestr("uuid/data/S1_L001_R2_001.fastq", payload)
        zf.writestr("uuid/data/S1_L001_I1_001.fastq", payload)

    with caplog.at_level(logging.WARNING):
        source = Qiime2ArchiveSource(idx_qza)
    assert source.sample_count == 1
    assert "S1_L001_I1_001.fastq" in caplog.text


def test_directory_accepts_common_r1_r2_delimiters_and_suffixes(tmp_path: Path) -> None:
    recs = [("r1", "ACGT", "IIII")]
    pairs = [
        ("A_R1.trimmed.fastq.gz", "A_R2.trimmed.fastq.gz"),
        ("B.r1.fastq.gz", "B.r2.fastq.gz"),
        ("C-r1-clean.fq.gz", "C-r2-clean.fq.gz"),
        ("D_R1_001.fastq.gz", "D_R2_001.fastq.gz"),
        ("E.R1.paired.fq", "E.R2.paired.fq"),
        ("F_1.fq.gz", "F_2.fq.gz"),
        ("G_1_001.fastq.gz", "G_2_001.fastq.gz"),
    ]
    for r1_name, r2_name in pairs:
        write_fastq(tmp_path / r1_name, recs, compress=r1_name.endswith(".gz"))
        write_fastq(tmp_path / r2_name, recs, compress=r2_name.endswith(".gz"))

    source = DirectorySampleSource(tmp_path)
    assert source.sample_count == 7
    assert source.sample_names == ("A", "B", "C", "D", "E", "F", "G")


def test_directory_rejects_mismatched_suffix_after_tag_and_bare_suffixes(tmp_path: Path) -> None:
    recs = [("r1", "ACGT", "IIII")]
    write_fastq(tmp_path / "S1_R1.trimmed.fastq.gz", recs)
    write_fastq(tmp_path / "S1_R2.fastq.gz", recs)
    with pytest.raises(ValueError) as exc_info:
        DirectorySampleSource(tmp_path)
    assert "S1_R1.trimmed.fastq.gz" in str(exc_info.value)
    assert "S1_R2.fastq.gz" in str(exc_info.value)

    bare_dir = tmp_path / "bare"
    bare_dir.mkdir()
    write_fastq(bare_dir / "S2_1.trimmed.fastq.gz", recs)
    write_fastq(bare_dir / "S2_2.trimmed.fastq.gz", recs)
    with pytest.raises(ValueError) as bare_exc:
        DirectorySampleSource(bare_dir)
    assert "S2_1.trimmed.fastq.gz" in str(bare_exc.value)
    assert "S2_2.trimmed.fastq.gz" in str(bare_exc.value)


def test_directory_rejects_duplicate_pairs_for_same_sample(tmp_path: Path) -> None:
    recs = [("r1", "ACGT", "IIII")]
    write_fastq(tmp_path / "S1_R1.fastq.gz", recs)
    write_fastq(tmp_path / "S1_R2.fastq.gz", recs)
    write_fastq(tmp_path / "S1_R1.trimmed.fastq.gz", recs)
    write_fastq(tmp_path / "S1_R2.trimmed.fastq.gz", recs)

    with pytest.raises(ValueError) as exc_info:
        DirectorySampleSource(tmp_path)

    message = str(exc_info.value)
    assert "S1" in message
    assert "S1_R1.fastq.gz" in message
    assert "S1_R2.fastq.gz" in message
    assert "S1_R1.trimmed.fastq.gz" in message
    assert "S1_R2.trimmed.fastq.gz" in message

import gzip
import json
import random
import subprocess
import sys
import zipfile
from pathlib import Path

import pytest

from cognita.cli import main
from tests.conftest import build_synthetic_qza, revcomp, write_fastq


def _build_v4_dataset(tmp_path: Path) -> Path:
    rng = random.Random(101)
    q_good = chr(33 + 38)
    q_tail = chr(33 + 12)
    r1_recs: list[tuple[str, str, str]] = []
    r2_recs: list[tuple[str, str, str]] = []

    for i in range(60):
        amp = "".join(rng.choices("ACGT", k=253))
        r1_recs.append((f"v4_{i}", amp[:200], q_good * 180 + q_tail * 20))
        r2_recs.append((f"v4_{i}", revcomp(amp[-200:]), q_good * 150 + q_tail * 50))

    return build_synthetic_qza(tmp_path / "demux-v4.qza", {"sample1": (r1_recs, r2_recs)})


def test_cli_json_output_without_primers_or_amplicon_length(
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    qza_path = _build_v4_dataset(tmp_path)
    exit_code = main(["-i", str(qza_path), "--top", "5"])
    assert exit_code == 0

    payload = json.loads(capsys.readouterr().out)
    assert payload["tool"] == "cognita"
    assert payload["samples_processed"] == 1
    assert payload["total_read_pairs"] == 60
    assert payload["amplicon"]["source"] == "estimated"
    assert payload["amplicon"]["length"] == 253
    assert payload["best"]["rank"] == 1
    assert payload["best"]["retention_pct"] == 100.0
    assert len(payload["rankings"]) == 5
    assert payload["rankings"][0] == payload["best"]


def test_cli_writes_atomic_output_file_and_qiime2_flags(
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    rng = random.Random(55)
    amp = "".join(rng.choices("ACGT", k=253))
    r1_path = write_fastq(tmp_path / "a_R1.fastq.gz", [("r1", amp[:200], "I" * 200)])
    r2_path = write_fastq(tmp_path / "a_R2.fastq.gz", [("r1", revcomp(amp[-200:]), "I" * 200)])

    out_json = tmp_path / "result.json"
    assert main(["-1", str(r1_path), "-2", str(r2_path), "-a", "253", "-o", str(out_json)]) == 0
    data = json.loads(out_json.read_text(encoding="utf-8"))
    assert data["amplicon"]["source"] == "user"
    assert data["amplicon"]["length"] == 253

    assert main(["-1", str(r1_path), "-2", str(r2_path), "-a", "253", "--qiime2-flags"]) == 0
    flags = capsys.readouterr().out.strip()
    assert "--p-trunc-len-f" in flags
    assert "--p-trunc-len-r" in flags
    assert "--p-max-ee-f" in flags


def test_cli_emits_warning_on_low_retention(
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    rng = random.Random(88)
    q_bad = chr(33 + 2)
    r1_recs = [(f"r_{i}", "".join(rng.choices("ACGT", k=200)), q_bad * 200) for i in range(10)]
    r2_recs = [(f"r_{i}", "".join(rng.choices("ACGT", k=200)), q_bad * 200) for i in range(10)]
    r1_path = write_fastq(tmp_path / "low_R1.fastq.gz", r1_recs)
    r2_path = write_fastq(tmp_path / "low_R2.fastq.gz", r2_recs)

    assert main(["-1", str(r1_path), "-2", str(r2_path), "-a", "250"]) == 0
    payload = json.loads(capsys.readouterr().out)
    assert payload["best"]["retention_pct"] == 0.0
    assert any("Low predicted retention" in w for w in payload["warnings"])


def test_cli_returns_nonzero_on_missing_input() -> None:
    assert main(["-i", "/nonexistent/path/to/reads"]) == 1


def test_cli_swapping_sample_names_preserves_amplicon_and_best_result(
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    rng = random.Random(2027)
    q_good = chr(33 + 38)
    q_bad = chr(33 + 5)

    # Sample 1: 250 bp amplicon, R1 good to 170, R2 good to 140.
    s1_r1: list[tuple[str, str, str]] = []
    s1_r2: list[tuple[str, str, str]] = []
    # Sample 2: 280 bp amplicon, R1 good to 150, R2 good to 180.
    s2_r1: list[tuple[str, str, str]] = []
    s2_r2: list[tuple[str, str, str]] = []

    for i in range(80):
        amp1 = "".join(rng.choices("ACGT", k=250))
        s1_r1.append((f"s1_{i}", amp1[:200], q_good * 170 + q_bad * 30))
        s1_r2.append((f"s1_{i}", revcomp(amp1[-200:]), q_good * 140 + q_bad * 60))

        amp2 = "".join(rng.choices("ACGT", k=280))
        s2_r1.append((f"s2_{i}", amp2[:200], q_good * 150 + q_bad * 50))
        s2_r2.append((f"s2_{i}", revcomp(amp2[-200:]), q_good * 180 + q_bad * 20))

    dir_ab = tmp_path / "order_ab"
    dir_ba = tmp_path / "order_ba"
    dir_ab.mkdir()
    dir_ba.mkdir()

    write_fastq(dir_ab / "A_R1.fastq.gz", s1_r1)
    write_fastq(dir_ab / "A_R2.fastq.gz", s1_r2)
    write_fastq(dir_ab / "B_R1.fastq.gz", s2_r1)
    write_fastq(dir_ab / "B_R2.fastq.gz", s2_r2)

    write_fastq(dir_ba / "A_R1.fastq.gz", s2_r1)
    write_fastq(dir_ba / "A_R2.fastq.gz", s2_r2)
    write_fastq(dir_ba / "B_R1.fastq.gz", s1_r1)
    write_fastq(dir_ba / "B_R2.fastq.gz", s1_r2)

    assert main(["-i", str(dir_ab), "--amplicon-sample-pairs", "41", "--max-reads", "41"]) == 0
    out_ab = json.loads(capsys.readouterr().out)

    assert main(["-i", str(dir_ba), "--amplicon-sample-pairs", "41", "--max-reads", "41"]) == 0
    out_ba = json.loads(capsys.readouterr().out)

    assert out_ab["amplicon"]["length"] == out_ba["amplicon"]["length"]
    assert out_ab["best"] == out_ba["best"]


def _run_cli_subprocess(args: list[str]) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [sys.executable, "-m", "cognita.cli", *args],
        capture_output=True,
        text=True,
        check=False,
    )


def _assert_single_clean_error(
    result: subprocess.CompletedProcess[str],
    expected_names: tuple[str, ...],
) -> None:
    assert result.returncode == 1
    assert "Traceback" not in result.stderr
    lines = [line for line in result.stderr.splitlines() if line.strip()]
    assert len(lines) == 1
    assert lines[0].startswith("ERROR: ")
    for name in expected_names:
        assert name in lines[0]


def test_cli_clean_errors_for_corrupt_and_malformed_inputs(tmp_path: Path) -> None:
    good_fastq = b"@r1\n" + b"ACGT" * 50 + b"\n+\n" + b"I" * 200 + b"\n"
    good_gz = gzip.compress(good_fastq)

    # 1. Truncated gzip
    trunc_r1 = tmp_path / "trunc_R1.fastq.gz"
    trunc_r2 = tmp_path / "trunc_R2.fastq.gz"
    trunc_r1.write_bytes(good_gz[:-5])
    trunc_r2.write_bytes(good_gz)
    _assert_single_clean_error(
        _run_cli_subprocess(["-1", str(trunc_r1), "-2", str(trunc_r2), "-a", "250"]),
        (trunc_r1.name, trunc_r2.name),
    )

    # 2. Corrupt gzip
    corrupt_r1 = tmp_path / "corrupt_R1.fastq.gz"
    corrupt_r2 = tmp_path / "corrupt_R2.fastq.gz"
    corrupt_r1.write_bytes(b"\x1f\x8b\x08\x00corrupt deflate payload")
    corrupt_r2.write_bytes(good_gz)
    _assert_single_clean_error(
        _run_cli_subprocess(["-1", str(corrupt_r1), "-2", str(corrupt_r2), "-a", "250"]),
        (corrupt_r1.name, corrupt_r2.name),
    )

    # 3. Malformed FASTQ
    mal_r1 = tmp_path / "malformed_R1.fastq"
    mal_r2 = tmp_path / "malformed_R2.fastq"
    mal_r1.write_bytes(b"NOT_AT_HEADER\nACGT\n+\nIIII\n")
    mal_r2.write_bytes(good_fastq)
    _assert_single_clean_error(
        _run_cli_subprocess(["-1", str(mal_r1), "-2", str(mal_r2), "-a", "250"]),
        (mal_r1.name, mal_r2.name),
    )

    # 4. Unequal R1/R2 counts
    uneq_r1 = tmp_path / "unequal_R1.fastq"
    uneq_r2 = tmp_path / "unequal_R2.fastq"
    uneq_r1.write_bytes(good_fastq * 2)
    uneq_r2.write_bytes(good_fastq)
    _assert_single_clean_error(
        _run_cli_subprocess(["-1", str(uneq_r1), "-2", str(uneq_r2), "-a", "250"]),
        (uneq_r1.name, uneq_r2.name),
    )

    # 5a. Damaged .qza (truncated zip)
    bad_qza = tmp_path / "damaged.qza"
    bad_qza.write_bytes(b"PK\x03\x04truncated zip bytes")
    _assert_single_clean_error(
        _run_cli_subprocess(["-i", str(bad_qza), "-a", "250"]),
        (bad_qza.name,),
    )

    # 5b. Damaged .qza (valid zip, corrupt member CRC)
    crc_qza = tmp_path / "bad_crc.qza"
    with zipfile.ZipFile(crc_qza, "w", compression=zipfile.ZIP_STORED) as zf:
        zf.writestr("u/data/s_R1.fastq.gz", good_gz)
        zf.writestr("u/data/s_R2.fastq.gz", good_gz)
    raw = bytearray(crc_qza.read_bytes())
    pos = raw.find(good_gz)
    raw[pos + len(good_gz) - 1] ^= 0xFF
    crc_qza.write_bytes(bytes(raw))
    _assert_single_clean_error(
        _run_cli_subprocess(["-i", str(crc_qza), "-a", "250"]),
        (crc_qza.name,),
    )

    # 5c. Damaged .qza (MANIFEST points to missing member)
    missing_qza = tmp_path / "missing_member.qza"
    with zipfile.ZipFile(missing_qza, "w") as zf:
        zf.writestr(
            "u/data/MANIFEST",
            "sample-id,filename,direction\ns1,s1_R1.fastq.gz,forward\ns1,s1_R2.fastq.gz,reverse\n",
        )
    _assert_single_clean_error(
        _run_cli_subprocess(["-i", str(missing_qza), "-a", "250"]),
        (missing_qza.name,),
    )

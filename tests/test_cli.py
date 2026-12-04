import json
import random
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

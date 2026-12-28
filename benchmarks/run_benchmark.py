#!/usr/bin/env python3
import argparse
import csv
import importlib.metadata
import json
import logging
import os
import platform
import shutil
import statistics
import subprocess
import sys
import tempfile
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Final, Literal, TypedDict, cast

from benchmarks.simulate import (
    DRR072279_R1_SHA256,
    DRR072279_R2_SHA256,
    MISEQ_SOP_SHA256,
    RDP_SHA256,
    REGION_SPECS,
    RegionName,
    RegionSpec,
    SimulatedDataset,
    TruthSequence,
    edit_distance,
    ensure_raw_data,
    select_truth_sequences,
    simulate_dataset,
)
from cognita import __version__ as COGNITA_VERSION

logger: logging.Logger = logging.getLogger("cognita.benchmark")

type MethodName = Literal["cognita", "figaro", "fixed_preset", "no_truncation"]

DEFAULT_SEEDS: Final[tuple[int, ...]] = (101, 202, 303)
REGIONS: Final[tuple[RegionName, ...]] = ("V4", "V3-V4")
METHODS: Final[tuple[MethodName, ...]] = ("cognita", "figaro", "fixed_preset", "no_truncation")
DEFAULT_TRUNC_Q: Final[int] = 2


@dataclass(slots=True, frozen=True)
class MeasuredRun:
    returncode: int
    stdout: str
    stderr: str
    runtime_s: float
    peak_mem_mb: float


@dataclass(slots=True, frozen=True)
class TrimSelection:
    trunc_len_f: int
    trunc_len_r: int
    max_ee_f: int
    max_ee_r: int
    trunc_q: int
    estimated_amplicon_len: int | None
    predicted_retention_pct: float | None
    tool_runtime_s: float | None
    tool_peak_mem_mb: float | None
    error: str | None = None


class _CondaMetaJson(TypedDict, total=False):
    version: str


class _FalseAsvJson(TypedDict):
    sequence: str
    count: int


class _Dada2Json(TypedDict):
    status: str
    dada2_version: str
    r_version: str
    truth_count: int
    reads_in: int
    reads_filtered: int
    pct_reads_filtered: float
    reads_merged: int
    reads_final: int
    pct_reads_final: float
    true_asvs: int
    false_asvs: int
    reads_true_asvs: int
    reads_false_asvs: int
    false_asv_records: list[_FalseAsvJson]


class _CognitaBestJson(TypedDict):
    trunc_len_f: int
    trunc_len_r: int
    max_ee_f: int
    max_ee_r: int
    retention_pct: float


class _CognitaAmpliconJson(TypedDict):
    length: int


class _CognitaReportJson(TypedDict):
    best: _CognitaBestJson
    amplicon: _CognitaAmpliconJson
    trunc_q: int


class _FigaroEntryJson(TypedDict):
    trimPosition: list[int]
    maxExpectedError: list[int]
    readRetentionPercent: float


@dataclass(slots=True, frozen=True)
class BenchmarkRow:
    region: RegionName
    seed: int
    method: MethodName
    status: str
    true_amplicon_len: int
    estimated_amplicon_len: int | None
    trunc_len_f: int | None
    trunc_len_r: int | None
    max_ee_f: int | None
    max_ee_r: int | None
    trunc_q: int
    truth_asvs: int
    true_asvs: int
    false_asvs: int
    reads_in: int
    reads_filtered: int
    pct_reads_filtered: float
    reads_merged: int
    reads_final: int
    pct_reads_final: float
    predicted_retention_pct: float | None
    retention_diff_pp: float | None
    tool_runtime_s: float | None
    tool_peak_mem_mb: float | None
    dada2_runtime_s: float | None
    dada2_peak_mem_mb: float | None


@dataclass(slots=True, frozen=True)
class FalseAsvRow:
    region: RegionName
    seed: int
    method: MethodName
    sequence: str
    count: int
    edit_distance_to_nearest_truth: int


@dataclass(slots=True, frozen=True)
class ToolVersions:
    cognita: str
    python: str
    numpy: str
    dnaio: str
    figaro: str
    r_version: str
    dada2: str
    platform_info: str


def _run_measured(cmd: list[str], cwd: Path | None = None) -> MeasuredRun:
    with (
        tempfile.TemporaryFile(mode="w+b") as out_fh,
        tempfile.TemporaryFile(mode="w+b") as err_fh,
    ):
        t0: float = time.perf_counter()
        proc = subprocess.Popen(cmd, stdout=out_fh, stderr=err_fh, cwd=cwd)
        _, wait_status, rusage = os.wait4(proc.pid, 0)
        elapsed: float = time.perf_counter() - t0
        returncode: int = os.waitstatus_to_exitcode(wait_status)
        proc.returncode = returncode

        out_fh.seek(0)
        err_fh.seek(0)
        stdout_text: str = out_fh.read().decode("utf-8", errors="replace")
        stderr_text: str = err_fh.read().decode("utf-8", errors="replace")
        # Linux ru_maxrss is reported in KiB.
        peak_mem_mb: float = rusage.ru_maxrss / 1024.0
        return MeasuredRun(
            returncode=returncode,
            stdout=stdout_text,
            stderr=stderr_text,
            runtime_s=elapsed,
            peak_mem_mb=peak_mem_mb,
        )


def _ensure_mamba_env(env_dir: Path, env_yml: Path) -> None:
    rscript: Path = env_dir / "bin" / "Rscript"
    figaro_py: Path = env_dir / "bin" / "figaro.py"
    if rscript.is_file() and figaro_py.is_file():
        return

    micromamba: str | None = shutil.which("micromamba")
    if micromamba is None:
        raise FileNotFoundError(
            "micromamba not found on PATH; install micromamba or create benchmarks/.env "
            f"from {env_yml}"
        )
    logger.info("Creating benchmark environment at %s from %s", env_dir, env_yml)
    subprocess.run(
        [micromamba, "create", "-y", "-p", str(env_dir), "-f", str(env_yml)],
        check=True,
    )


def _detect_versions(env_dir: Path) -> ToolVersions:
    r_out = subprocess.run(
        [
            str(env_dir / "bin" / "Rscript"),
            "-e",
            'cat(paste(R.version$major, R.version$minor, sep="."), '
            'as.character(packageVersion("dada2")), sep="\\n")',
        ],
        capture_output=True,
        text=True,
        check=True,
    )
    r_lines: list[str] = [line.strip() for line in r_out.stdout.splitlines() if line.strip()]
    r_ver: str = r_lines[0] if len(r_lines) >= 1 else "unknown"
    dada2_ver: str = r_lines[1] if len(r_lines) >= 2 else "unknown"

    figaro_meta: list[Path] = sorted((env_dir / "conda-meta").glob("figaro-*.json"))
    figaro_ver: str = "unknown"
    if figaro_meta:
        meta_obj = cast(_CondaMetaJson, json.loads(figaro_meta[0].read_text(encoding="utf-8")))
        figaro_ver = meta_obj.get("version", "unknown")

    return ToolVersions(
        cognita=COGNITA_VERSION,
        python=platform.python_version(),
        numpy=importlib.metadata.version("numpy"),
        dnaio=importlib.metadata.version("dnaio"),
        figaro=figaro_ver,
        r_version=r_ver,
        dada2=dada2_ver,
        platform_info=f"{platform.system()} ({platform.machine()})",
    )


def _select_cognita(dataset: SimulatedDataset) -> TrimSelection:
    run: MeasuredRun = _run_measured(
        [sys.executable, "-m", "cognita.cli", "-i", str(dataset.fastq_dir)]
    )
    if run.returncode != 0:
        err: str = " ".join(run.stderr.splitlines()).strip() or f"exit {run.returncode}"
        return TrimSelection(
            trunc_len_f=0,
            trunc_len_r=0,
            max_ee_f=0,
            max_ee_r=0,
            trunc_q=DEFAULT_TRUNC_Q,
            estimated_amplicon_len=None,
            predicted_retention_pct=None,
            tool_runtime_s=run.runtime_s,
            tool_peak_mem_mb=run.peak_mem_mb,
            error=f"cognita_failed: {err}",
        )

    payload = cast(_CognitaReportJson, json.loads(run.stdout))
    best: _CognitaBestJson = payload["best"]
    return TrimSelection(
        trunc_len_f=best["trunc_len_f"],
        trunc_len_r=best["trunc_len_r"],
        max_ee_f=best["max_ee_f"],
        max_ee_r=best["max_ee_r"],
        trunc_q=payload["trunc_q"],
        estimated_amplicon_len=payload["amplicon"]["length"],
        predicted_retention_pct=float(best["retention_pct"]),
        tool_runtime_s=run.runtime_s,
        tool_peak_mem_mb=run.peak_mem_mb,
    )


def _select_figaro(dataset: SimulatedDataset, env_dir: Path, out_dir: Path) -> TrimSelection:
    if out_dir.exists():
        shutil.rmtree(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    # FIGARO 1.1.2 rejects -f 0 -r 0 ("must be a positive integer"), so -f 1 -r 1
    # is the minimum primer length FIGARO accepts for primer-removed reads.
    run: MeasuredRun = _run_measured(
        [
            str(env_dir / "bin" / "python"),
            str(env_dir / "bin" / "figaro.py"),
            "-i",
            str(dataset.fastq_dir),
            "-o",
            str(out_dir),
            "-a",
            str(dataset.true_amplicon_length),
            "-f",
            "1",
            "-r",
            "1",
            "-F",
            "illumina",
        ]
    )
    trim_json: Path = out_dir / "trimParameters.json"
    if run.returncode != 0 or not trim_json.is_file():
        err: str = " ".join(run.stderr.splitlines()).strip() or f"exit {run.returncode}"
        return TrimSelection(
            trunc_len_f=0,
            trunc_len_r=0,
            max_ee_f=0,
            max_ee_r=0,
            trunc_q=DEFAULT_TRUNC_Q,
            estimated_amplicon_len=None,
            predicted_retention_pct=None,
            tool_runtime_s=run.runtime_s,
            tool_peak_mem_mb=run.peak_mem_mb,
            error=f"figaro_failed: {err[:240]}",
        )

    entries = cast(list[_FigaroEntryJson], json.loads(trim_json.read_text(encoding="utf-8")))
    if not entries:
        return TrimSelection(
            trunc_len_f=0,
            trunc_len_r=0,
            max_ee_f=0,
            max_ee_r=0,
            trunc_q=DEFAULT_TRUNC_Q,
            estimated_amplicon_len=None,
            predicted_retention_pct=None,
            tool_runtime_s=run.runtime_s,
            tool_peak_mem_mb=run.peak_mem_mb,
            error="figaro_failed: empty trimParameters.json",
        )

    top: _FigaroEntryJson = entries[0]
    return TrimSelection(
        trunc_len_f=top["trimPosition"][0],
        trunc_len_r=top["trimPosition"][1],
        max_ee_f=top["maxExpectedError"][0],
        max_ee_r=top["maxExpectedError"][1],
        trunc_q=DEFAULT_TRUNC_Q,
        estimated_amplicon_len=None,
        predicted_retention_pct=float(top["readRetentionPercent"]),
        tool_runtime_s=run.runtime_s,
        tool_peak_mem_mb=run.peak_mem_mb,
    )


def _select_parameters(
    method: MethodName,
    spec: RegionSpec,
    dataset: SimulatedDataset,
    env_dir: Path,
    method_dir: Path,
) -> TrimSelection:
    match method:
        case "cognita":
            return _select_cognita(dataset)
        case "figaro":
            return _select_figaro(dataset, env_dir, method_dir / "figaro_out")
        case "fixed_preset":
            return TrimSelection(
                trunc_len_f=spec.preset_trunc_f,
                trunc_len_r=spec.preset_trunc_r,
                max_ee_f=spec.preset_max_ee_f,
                max_ee_r=spec.preset_max_ee_r,
                trunc_q=DEFAULT_TRUNC_Q,
                estimated_amplicon_len=None,
                predicted_retention_pct=None,
                tool_runtime_s=None,
                tool_peak_mem_mb=None,
            )
        case "no_truncation":
            return TrimSelection(
                trunc_len_f=0,
                trunc_len_r=0,
                max_ee_f=2,
                max_ee_r=2,
                trunc_q=DEFAULT_TRUNC_Q,
                estimated_amplicon_len=None,
                predicted_retention_pct=None,
                tool_runtime_s=None,
                tool_peak_mem_mb=None,
            )


def _run_dada2_eval(
    env_dir: Path,
    dada2_script: Path,
    dataset: SimulatedDataset,
    truth_seqs: list[TruthSequence],
    selection: TrimSelection,
    method: MethodName,
    method_dir: Path,
    threads: int,
) -> tuple[BenchmarkRow, list[FalseAsvRow]]:
    if selection.error is not None:
        return (
            BenchmarkRow(
                region=dataset.region,
                seed=dataset.seed,
                method=method,
                status=selection.error,
                true_amplicon_len=dataset.true_amplicon_length,
                estimated_amplicon_len=selection.estimated_amplicon_len,
                trunc_len_f=None,
                trunc_len_r=None,
                max_ee_f=None,
                max_ee_r=None,
                trunc_q=selection.trunc_q,
                truth_asvs=25,
                true_asvs=0,
                false_asvs=0,
                reads_in=dataset.total_pairs,
                reads_filtered=0,
                pct_reads_filtered=0.0,
                reads_merged=0,
                reads_final=0,
                pct_reads_final=0.0,
                predicted_retention_pct=selection.predicted_retention_pct,
                retention_diff_pp=None,
                tool_runtime_s=selection.tool_runtime_s,
                tool_peak_mem_mb=selection.tool_peak_mem_mb,
                dada2_runtime_s=None,
                dada2_peak_mem_mb=None,
            ),
            [],
        )

    dada2_work: Path = method_dir / "dada2_work"
    if dada2_work.exists():
        shutil.rmtree(dada2_work)
    dada2_work.mkdir(parents=True, exist_ok=True)
    out_json: Path = method_dir / "dada2_result.json"

    run: MeasuredRun = _run_measured(
        [
            str(env_dir / "bin" / "Rscript"),
            str(dada2_script),
            "--input-dir",
            str(dataset.fastq_dir),
            "--work-dir",
            str(dada2_work),
            "--truth-fasta",
            str(dataset.truth_fasta),
            "--trunc-f",
            str(selection.trunc_len_f),
            "--trunc-r",
            str(selection.trunc_len_r),
            "--max-ee-f",
            str(selection.max_ee_f),
            "--max-ee-r",
            str(selection.max_ee_r),
            "--trunc-q",
            str(selection.trunc_q),
            "--threads",
            str(threads),
            "--seed",
            str(dataset.seed),
            "--output-json",
            str(out_json),
        ]
    )

    if run.returncode != 0 or not out_json.is_file():
        err: str = " ".join(run.stderr.splitlines()).strip() or f"exit {run.returncode}"
        return (
            BenchmarkRow(
                region=dataset.region,
                seed=dataset.seed,
                method=method,
                status=f"dada2_process_failed: {err[:240]}",
                true_amplicon_len=dataset.true_amplicon_length,
                estimated_amplicon_len=selection.estimated_amplicon_len,
                trunc_len_f=selection.trunc_len_f,
                trunc_len_r=selection.trunc_len_r,
                max_ee_f=selection.max_ee_f,
                max_ee_r=selection.max_ee_r,
                trunc_q=selection.trunc_q,
                truth_asvs=25,
                true_asvs=0,
                false_asvs=0,
                reads_in=dataset.total_pairs,
                reads_filtered=0,
                pct_reads_filtered=0.0,
                reads_merged=0,
                reads_final=0,
                pct_reads_final=0.0,
                predicted_retention_pct=selection.predicted_retention_pct,
                retention_diff_pp=None,
                tool_runtime_s=selection.tool_runtime_s,
                tool_peak_mem_mb=selection.tool_peak_mem_mb,
                dada2_runtime_s=run.runtime_s,
                dada2_peak_mem_mb=run.peak_mem_mb,
            ),
            [],
        )

    res = cast(_Dada2Json, json.loads(out_json.read_text(encoding="utf-8")))
    pct_filtered: float = float(res["pct_reads_filtered"])
    ret_diff: float | None = (
        selection.predicted_retention_pct - pct_filtered
        if selection.predicted_retention_pct is not None
        else None
    )
    false_rows: list[FalseAsvRow] = [
        FalseAsvRow(
            region=dataset.region,
            seed=dataset.seed,
            method=method,
            sequence=rec["sequence"],
            count=rec["count"],
            edit_distance_to_nearest_truth=min(
                edit_distance(rec["sequence"], truth.sequence) for truth in truth_seqs
            ),
        )
        for rec in res["false_asv_records"]
    ]
    return (
        BenchmarkRow(
            region=dataset.region,
            seed=dataset.seed,
            method=method,
            status=res["status"],
            true_amplicon_len=dataset.true_amplicon_length,
            estimated_amplicon_len=selection.estimated_amplicon_len,
            trunc_len_f=selection.trunc_len_f,
            trunc_len_r=selection.trunc_len_r,
            max_ee_f=selection.max_ee_f,
            max_ee_r=selection.max_ee_r,
            trunc_q=selection.trunc_q,
            truth_asvs=res["truth_count"],
            true_asvs=res["true_asvs"],
            false_asvs=res["false_asvs"],
            reads_in=res["reads_in"],
            reads_filtered=res["reads_filtered"],
            pct_reads_filtered=pct_filtered,
            reads_merged=res["reads_merged"],
            reads_final=res["reads_final"],
            pct_reads_final=float(res["pct_reads_final"]),
            predicted_retention_pct=selection.predicted_retention_pct,
            retention_diff_pp=ret_diff,
            tool_runtime_s=selection.tool_runtime_s,
            tool_peak_mem_mb=selection.tool_peak_mem_mb,
            dada2_runtime_s=run.runtime_s,
            dada2_peak_mem_mb=run.peak_mem_mb,
        ),
        false_rows,
    )


def _fmt_opt_float(val: float | None, decimals: int = 2) -> str:
    return "" if val is None else f"{val:.{decimals}f}"


def _fmt_opt_int(val: int | None) -> str:
    return "" if val is None else str(val)


def _write_csv(path: Path, rows: list[BenchmarkRow]) -> None:
    fieldnames: list[str] = [
        "region",
        "seed",
        "method",
        "status",
        "true_amplicon_len",
        "estimated_amplicon_len",
        "trunc_len_f",
        "trunc_len_r",
        "max_ee_f",
        "max_ee_r",
        "trunc_q",
        "truth_asvs",
        "true_asvs",
        "false_asvs",
        "reads_in",
        "reads_filtered",
        "pct_reads_filtered",
        "reads_merged",
        "reads_final",
        "pct_reads_final",
        "predicted_retention_pct",
        "retention_diff_pp",
        "tool_runtime_s",
        "tool_peak_mem_mb",
        "dada2_runtime_s",
        "dada2_peak_mem_mb",
    ]
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(
        mode="w",
        encoding="utf-8",
        newline="",
        dir=path.parent,
        prefix=f".{path.name}.",
        suffix=".tmp",
        delete=False,
    ) as tmp:
        tmp_path = Path(tmp.name)
        writer = csv.DictWriter(tmp, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow(
                {
                    "region": row.region,
                    "seed": row.seed,
                    "method": row.method,
                    "status": row.status,
                    "true_amplicon_len": row.true_amplicon_len,
                    "estimated_amplicon_len": _fmt_opt_int(row.estimated_amplicon_len),
                    "trunc_len_f": _fmt_opt_int(row.trunc_len_f),
                    "trunc_len_r": _fmt_opt_int(row.trunc_len_r),
                    "max_ee_f": _fmt_opt_int(row.max_ee_f),
                    "max_ee_r": _fmt_opt_int(row.max_ee_r),
                    "trunc_q": row.trunc_q,
                    "truth_asvs": row.truth_asvs,
                    "true_asvs": row.true_asvs,
                    "false_asvs": row.false_asvs,
                    "reads_in": row.reads_in,
                    "reads_filtered": row.reads_filtered,
                    "pct_reads_filtered": f"{row.pct_reads_filtered:.2f}",
                    "reads_merged": row.reads_merged,
                    "reads_final": row.reads_final,
                    "pct_reads_final": f"{row.pct_reads_final:.2f}",
                    "predicted_retention_pct": _fmt_opt_float(row.predicted_retention_pct, 2),
                    "retention_diff_pp": _fmt_opt_float(row.retention_diff_pp, 2),
                    "tool_runtime_s": _fmt_opt_float(row.tool_runtime_s, 3),
                    "tool_peak_mem_mb": _fmt_opt_float(row.tool_peak_mem_mb, 2),
                    "dada2_runtime_s": _fmt_opt_float(row.dada2_runtime_s, 2),
                    "dada2_peak_mem_mb": _fmt_opt_float(row.dada2_peak_mem_mb, 2),
                }
            )
    tmp_path.replace(path)


def _write_false_asvs_csv(path: Path, rows: list[FalseAsvRow]) -> None:
    fieldnames: list[str] = [
        "region",
        "seed",
        "method",
        "sequence",
        "count",
        "edit_distance_to_nearest_truth",
    ]
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(
        mode="w",
        encoding="utf-8",
        newline="",
        dir=path.parent,
        prefix=f".{path.name}.",
        suffix=".tmp",
        delete=False,
    ) as tmp:
        tmp_path = Path(tmp.name)
        writer = csv.DictWriter(tmp, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow(
                {
                    "region": row.region,
                    "seed": row.seed,
                    "method": row.method,
                    "sequence": row.sequence,
                    "count": row.count,
                    "edit_distance_to_nearest_truth": row.edit_distance_to_nearest_truth,
                }
            )
    tmp_path.replace(path)


def _mean_str(values: list[float], decimals: int = 2) -> str:
    if not values:
        return "—"
    return f"{statistics.mean(values):.{decimals}f}"


def _write_summary(
    path: Path,
    rows: list[BenchmarkRow],
    false_asv_rows: list[FalseAsvRow],
    versions: ToolVersions,
    seeds: tuple[int, ...],
    region_stats: dict[RegionName, tuple[int, int, int, float]],
    threads: int,
) -> None:
    lines: list[str] = [
        "# Benchmark Summary",
        "",
        "## Reproduce",
        "",
        "Requires `uv` and `micromamba` on `PATH` (automatically creates `benchmarks/.env` "
        "from `benchmarks/environment.yml`).",
        "",
        "```bash",
        "uv run python -m benchmarks.run_benchmark",
        "```",
        "",
        "Full per-run data: `benchmarks/results.csv`. False ASVs: `benchmarks/false_asvs.csv`.",
        "",
        "## Versions and Seeds",
        "",
        f"- **cognita**: `{versions.cognita}` "
        f"(Python `{versions.python}`, numpy `{versions.numpy}`, dnaio `{versions.dnaio}`)",
        f"- **FIGARO**: `{versions.figaro}` (invoked with true max amplicon length `-a` and "
        "`-f 1 -r 1`, the minimum primer length FIGARO 1.1.2 accepts for primer-removed reads)",
        f"- **DADA2**: `{versions.dada2}` "
        f"(R `{versions.r_version}`, `{threads}` threads, shared `benchmarks/run_dada2.R`)",
        f"- **Platform**: `{versions.platform_info}`",
        f"- **Random seeds per region**: `{', '.join(str(s) for s in seeds)}`",
        "",
        "## Synthetic Ground-Truth Data",
        "",
        "- **16S reference**: RDP Release 19 (`rdp_19_toSpecies_trainset.fa.gz`, "
        f"Zenodo `10.5281/zenodo.14168771`, SHA-256 `{RDP_SHA256[:16]}...`).",
        "- **Real MiSeq quality profiles**:",
        "  - V4 (2x250): Mothur/DADA2 MiSeq SOP "
        f"(`miseqsopdata.zip`, SHA-256 `{MISEQ_SOP_SHA256[:16]}...`).",
        "  - V3-V4 (2x300): ENA `DRR072279` (`PRJDB5177`, "
        f"SHA-256 R1 `{DRR072279_R1_SHA256[:16]}...`, R2 `{DRR072279_R2_SHA256[:16]}...`).",
        "- **Simulation**: 25 primer-removed sequences per region (>3% pairwise edit divergence), "
        "4 samples x 8,000 pairs per seed with log-normal uneven abundances, base substitutions "
        "sampled at exact Phred error probability 10^(-Q/10).",
    ]

    for region in REGIONS:
        min_l, med_l, max_l, min_div = region_stats[region]
        lines.append(
            f"- **{region} truth set**: 25 sequences, length {min_l}-{max_l} bp "
            f"(median {med_l} bp), min pairwise divergence {min_div * 100:.2f}%."
        )

    lines.extend(
        [
            "",
            "## Results (Mean Across 3 Seeds)",
            "",
        ]
    )

    header_cols: tuple[str, ...] = (
        "Method",
        "OK",
        "True ASVs (/25)",
        "False ASVs",
        "Filtered %",
        "Final %",
        "Pred. Ret. %",
        "Pred - Actual (pp)",
        "Tool Time (s)",
        "Tool Peak Mem (MB)",
        "DADA2 Time (s)",
        "DADA2 Peak Mem (MB)",
    )
    table_header: str = "| " + " | ".join(header_cols) + " |"
    table_sep: str = "| --- | " + " | ".join(["---:"] * (len(header_cols) - 1)) + " |"

    for region in REGIONS:
        lines.extend([f"### {region}", "", table_header, table_sep])
        for method in METHODS:
            subset: list[BenchmarkRow] = [
                r for r in rows if r.region == region and r.method == method
            ]
            ok_count: int = sum(1 for r in subset if r.status == "ok")
            pred_vals: list[float] = [
                r.predicted_retention_pct for r in subset if r.predicted_retention_pct is not None
            ]
            diff_vals: list[float] = [
                r.retention_diff_pp for r in subset if r.retention_diff_pp is not None
            ]
            tool_t: list[float] = [r.tool_runtime_s for r in subset if r.tool_runtime_s is not None]
            tool_m: list[float] = [
                r.tool_peak_mem_mb for r in subset if r.tool_peak_mem_mb is not None
            ]
            dada_t: list[float] = [
                r.dada2_runtime_s for r in subset if r.dada2_runtime_s is not None
            ]
            dada_m: list[float] = [
                r.dada2_peak_mem_mb for r in subset if r.dada2_peak_mem_mb is not None
            ]
            lines.append(
                f"| `{method}` | {ok_count}/{len(subset)} | "
                f"{_mean_str([float(r.true_asvs) for r in subset], 1)} | "
                f"{_mean_str([float(r.false_asvs) for r in subset], 1)} | "
                f"{_mean_str([r.pct_reads_filtered for r in subset], 2)} | "
                f"{_mean_str([r.pct_reads_final for r in subset], 2)} | "
                f"{_mean_str(pred_vals, 2)} | "
                f"{_mean_str(diff_vals, 2)} | "
                f"{_mean_str(tool_t, 2)} | "
                f"{_mean_str(tool_m, 1)} | "
                f"{_mean_str(dada_t, 2)} | "
                f"{_mean_str(dada_m, 1)} |"
            )
        lines.append("")

    failures: list[BenchmarkRow] = [r for r in rows if r.status != "ok"]
    lines.extend(["## Failures and Notes", ""])
    if failures:
        lines.extend(
            f"- **{row.region} / seed `{row.seed}` / `{row.method}`**: `{row.status}`"
            for row in failures
        )
    else:
        lines.append("- All runs completed with `status=ok`.")
    if false_asv_rows:
        lines.extend(
            f"- **False ASV ({row.region} / seed `{row.seed}` / `{row.method}`)**: "
            f"count={row.count}, length={len(row.sequence)} bp, "
            f"edit distance to nearest truth={row.edit_distance_to_nearest_truth} "
            "(sequence in `benchmarks/false_asvs.csv`)."
            for row in false_asv_rows
        )
    else:
        lines.append("- No false ASVs were produced in any run.")
    lines.append("- Results are from simulated data only and do not establish an overall winner.")
    lines.append(
        "- `no_truncation` uses DADA2's `truncLen=c(0, 0)` with standard "
        "`maxEE=c(2, 2)` and `truncQ=2`."
    )
    lines.append(
        "- `fixed_preset` uses V4 `240/160` (`maxEE=2/2`) and V3-V4 `280/220` "
        "(`maxEE=2/5`), `truncQ=2`."
    )
    lines.append("")

    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(
        mode="w",
        encoding="utf-8",
        dir=path.parent,
        prefix=f".{path.name}.",
        suffix=".tmp",
        delete=False,
    ) as tmp:
        tmp_path = Path(tmp.name)
        tmp.write("\n".join(lines))
    tmp_path.replace(path)


def _parse_seeds(raw: str) -> tuple[int, ...]:
    parts: list[str] = [p.strip() for p in raw.split(",") if p.strip()]
    if not parts:
        raise argparse.ArgumentTypeError("--seeds must contain at least one integer")
    return tuple(int(p) for p in parts)


def build_parser() -> argparse.ArgumentParser:
    repo_root: Path = Path(__file__).resolve().parent.parent
    bench_dir: Path = repo_root / "benchmarks"
    parser = argparse.ArgumentParser(
        prog="run_benchmark",
        description="Run reproducible 16S V4 and V3-V4 DADA2 trimming benchmark.",
    )
    parser.add_argument(
        "--seeds",
        type=_parse_seeds,
        default=DEFAULT_SEEDS,
        help="Comma-separated random seeds per region. Default: 101,202,303.",
    )
    parser.add_argument(
        "--threads",
        type=int,
        default=4,
        help="Threads passed to DADA2 multithread. Default: 4.",
    )
    parser.add_argument(
        "--work-dir",
        type=Path,
        default=bench_dir / "work",
        help="Working directory for cached raw data and simulated FASTQs.",
    )
    parser.add_argument(
        "--output-csv",
        type=Path,
        default=bench_dir / "results.csv",
        help="Output CSV path. Default: benchmarks/results.csv.",
    )
    parser.add_argument(
        "--output-false-asvs",
        type=Path,
        default=bench_dir / "false_asvs.csv",
        help="Output false ASVs CSV path. Default: benchmarks/false_asvs.csv.",
    )
    parser.add_argument(
        "--output-summary",
        type=Path,
        default=bench_dir / "SUMMARY.md",
        help="Output Markdown summary path. Default: benchmarks/SUMMARY.md.",
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    logging.basicConfig(
        level=logging.INFO,
        format="%(levelname)s: %(message)s",
        stream=sys.stderr,
    )

    repo_root: Path = Path(__file__).resolve().parent.parent
    bench_dir: Path = repo_root / "benchmarks"
    env_dir: Path = bench_dir / ".env"
    env_yml: Path = bench_dir / "environment.yml"
    dada2_script: Path = bench_dir / "run_dada2.R"

    _ensure_mamba_env(env_dir, env_yml)
    versions: ToolVersions = _detect_versions(env_dir)
    logger.info(
        "Tool versions: cognita=%s, figaro=%s, R=%s, dada2=%s",
        versions.cognita,
        versions.figaro,
        versions.r_version,
        versions.dada2,
    )

    raw_dir: Path = args.work_dir / "raw"
    rdp_path, sop_pairs, drr_pair = ensure_raw_data(raw_dir, repo_root)

    truth_by_region: dict[RegionName, tuple[list[TruthSequence], float]] = {}
    region_stats: dict[RegionName, tuple[int, int, int, float]] = {}
    for region in REGIONS:
        spec: RegionSpec = REGION_SPECS[region]
        truth_seqs, min_div = select_truth_sequences(rdp_path, spec)
        lengths: list[int] = [len(t.sequence) for t in truth_seqs]
        truth_by_region[region] = (truth_seqs, min_div)
        region_stats[region] = (
            min(lengths),
            round(statistics.median(lengths)),
            max(lengths),
            min_div,
        )
        logger.info(
            "Selected %d %s truth sequences: len %d..%d (median %d), min div %.2f%%",
            len(truth_seqs),
            region,
            min(lengths),
            max(lengths),
            round(statistics.median(lengths)),
            min_div * 100.0,
        )

    rows: list[BenchmarkRow] = []
    false_asv_rows: list[FalseAsvRow] = []
    for region in REGIONS:
        spec = REGION_SPECS[region]
        truth_seqs, min_div = truth_by_region[region]
        qual_sources: list[tuple[Path, Path]] = sop_pairs if region == "V4" else [drr_pair]
        for seed in args.seeds:
            run_root: Path = args.work_dir / f"{region}_seed{seed}"
            dataset: SimulatedDataset = simulate_dataset(
                spec=spec,
                truth_seqs=truth_seqs,
                min_pairwise_div=min_div,
                quality_sources=qual_sources,
                seed=seed,
                out_dir=run_root,
            )
            logger.info(
                "Prepared %s seed=%d (%d pairs, true amplicon len=%d)",
                region,
                seed,
                dataset.total_pairs,
                dataset.true_amplicon_length,
            )
            for method in METHODS:
                method_dir: Path = run_root / method
                selection: TrimSelection = _select_parameters(
                    method=method,
                    spec=spec,
                    dataset=dataset,
                    env_dir=env_dir,
                    method_dir=method_dir,
                )
                row, method_false_asvs = _run_dada2_eval(
                    env_dir=env_dir,
                    dada2_script=dada2_script,
                    dataset=dataset,
                    truth_seqs=truth_seqs,
                    selection=selection,
                    method=method,
                    method_dir=method_dir,
                    threads=args.threads,
                )
                rows.append(row)
                false_asv_rows.extend(method_false_asvs)
                logger.info(
                    "%s seed=%d %-13s status=%s trunc=%s/%s maxEE=%s/%s "
                    "ASVs=%d true/%d false filt=%.1f%% final=%.1f%%",
                    region,
                    seed,
                    method,
                    row.status,
                    row.trunc_len_f,
                    row.trunc_len_r,
                    row.max_ee_f,
                    row.max_ee_r,
                    row.true_asvs,
                    row.false_asvs,
                    row.pct_reads_filtered,
                    row.pct_reads_final,
                )

    _write_csv(args.output_csv, rows)
    _write_false_asvs_csv(args.output_false_asvs, false_asv_rows)
    _write_summary(
        path=args.output_summary,
        rows=rows,
        false_asv_rows=false_asv_rows,
        versions=versions,
        seeds=args.seeds,
        region_stats=region_stats,
        threads=args.threads,
    )
    logger.info(
        "Wrote %s, %s, and %s", args.output_csv, args.output_false_asvs, args.output_summary
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

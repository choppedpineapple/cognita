import argparse
import json
import logging
import sys
import tempfile
from pathlib import Path

from cognita import __version__
from cognita.amplicon import AmpliconEstimator
from cognita.discovery import SampleSource, open_sample_source
from cognita.models import AmpliconEstimate, AnalysisReport, QualityProfile, TrimCandidate
from cognita.optimizer import TrimOptimizer
from cognita.profiler import QualityProfiler

logger: logging.Logger = logging.getLogger("cognita")


def _parse_max_ee_values(raw: str) -> tuple[int, ...]:
    parts: list[str] = [p.strip() for p in raw.split(",") if p.strip()]
    if not parts:
        raise argparse.ArgumentTypeError("--max-ee must contain at least one positive integer")
    values: list[int] = []
    for part in parts:
        try:
            val: int = int(part)
        except ValueError as exc:
            raise argparse.ArgumentTypeError(f"Invalid integer in --max-ee: '{part}'") from exc
        if val <= 0:
            raise argparse.ArgumentTypeError(f"--max-ee values must be positive, got {val}")
        values.append(val)
    return tuple(sorted(set(values)))


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="cognita",
        description=(
            "Fast streaming trimming parameter predictor for paired-end 16S rRNA "
            "denoising with DADA2 / QIIME 2."
        ),
    )
    parser.add_argument(
        "-i",
        "--input",
        type=Path,
        default=None,
        help="Input directory of paired FASTQ(.gz) files or a QIIME 2 demux .qza archive.",
    )
    parser.add_argument(
        "-1",
        "--r1",
        type=Path,
        default=None,
        help="Forward FASTQ(.gz) file (use together with --r2 instead of --input).",
    )
    parser.add_argument(
        "-2",
        "--r2",
        type=Path,
        default=None,
        help="Reverse FASTQ(.gz) file (use together with --r1 instead of --input).",
    )
    parser.add_argument(
        "-a",
        "--amplicon-length",
        type=int,
        default=None,
        help=(
            "Expected biological amplicon length in bp (excluding primers if --trim-left-f/r "
            "are given). If omitted, cognita estimates it directly from overlapping read pairs."
        ),
    )
    parser.add_argument(
        "-f",
        "--trim-left-f",
        "--forward-primer-length",
        dest="trim_left_f",
        type=int,
        default=0,
        help=(
            "Bases to trim from the 5' end of forward reads "
            "(e.g. forward primer length). Default: 0."
        ),
    )
    parser.add_argument(
        "-r",
        "--trim-left-r",
        "--reverse-primer-length",
        dest="trim_left_r",
        type=int,
        default=0,
        help=(
            "Bases to trim from the 5' end of reverse reads "
            "(e.g. reverse primer length). Default: 0."
        ),
    )
    parser.add_argument(
        "--min-overlap",
        type=int,
        default=20,
        help="Minimum paired-end overlap in bp required for DADA2 merging. Default: 20.",
    )
    parser.add_argument(
        "--max-ee",
        type=_parse_max_ee_values,
        default=(1, 2, 3, 4, 5),
        help=(
            "Comma-separated maxEE thresholds to evaluate (e.g. '2' or '1,2,3,4,5'). "
            "Default: 1,2,3,4,5."
        ),
    )
    parser.add_argument(
        "--amplicon-percentile",
        type=float,
        default=95.0,
        help=(
            "Percentile of inferred insert lengths used when estimating amplicon length. "
            "Default: 95."
        ),
    )
    parser.add_argument(
        "--amplicon-sample-pairs",
        type=int,
        default=4000,
        help="Read pairs sampled for automatic amplicon length estimation. Default: 4000.",
    )
    parser.add_argument(
        "--max-reads",
        type=int,
        default=None,
        help=(
            "Optional cap on total read pairs profiled, split evenly across samples "
            "(default: stream all read pairs)."
        ),
    )
    parser.add_argument(
        "--trunc-q",
        type=int,
        default=2,
        help=(
            "Truncate reads at the first base with Phred quality <= trunc-q "
            "(matches DADA2 --p-trunc-q; set 0 to disable). Default: 2."
        ),
    )
    parser.add_argument(
        "--allow-n",
        action="store_true",
        help="Do not discard reads containing ambiguous N bases (DADA2 default is maxN=0).",
    )
    parser.add_argument(
        "--top",
        type=int,
        default=10,
        help="Number of ranked parameter sets to include in JSON output. Default: 10.",
    )
    parser.add_argument(
        "-o",
        "--output",
        type=Path,
        default=None,
        help="Write JSON report to this path atomically (default: stdout).",
    )
    parser.add_argument(
        "--qiime2-flags",
        action="store_true",
        help="Print only the top-ranked qiime dada2 denoise-paired flags to stdout.",
    )
    parser.add_argument(
        "-v",
        "--verbose",
        action="store_true",
        help="Enable progress logging to stderr.",
    )
    parser.add_argument(
        "--version",
        action="version",
        version=f"cognita {__version__}",
    )
    return parser


def _write_text_atomic(path: Path, content: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(
        mode="w",
        encoding="utf-8",
        dir=path.parent,
        prefix=f".{path.name}.",
        suffix=".tmp",
        delete=False,
    ) as tmp_file:
        tmp_path = Path(tmp_file.name)
        tmp_file.write(content)
    tmp_path.replace(path)


def _collect_warnings(amplicon: AmpliconEstimate, best: TrimCandidate) -> tuple[str, ...]:
    warnings: list[str] = []
    if amplicon.source == "estimated" and amplicon.sampled_pairs > 0:
        merge_rate: float = amplicon.merged_pairs / amplicon.sampled_pairs
        if merge_rate < 0.30:
            warnings.append(
                f"Low overlap rate during amplicon estimation ({merge_rate * 100:.1f}%); "
                "verify --amplicon-length manually."
            )
        if (
            amplicon.median is not None
            and amplicon.p95 is not None
            and (amplicon.p95 - amplicon.median) > 40
        ):
            warnings.append(
                f"Wide estimated amplicon length spread (median={amplicon.median} bp, "
                f"p95={amplicon.p95} bp); inspect for primer dimers or mixed targets."
            )
    if best.retention_pct < 50.0:
        warnings.append(
            f"Low predicted retention ({best.retention_pct:.1f}%); consider relaxing "
            "--max-ee (e.g. 1,2,3,4,5) or lowering --min-overlap (minimum 12 for DADA2)."
        )
    return tuple(warnings)


def run_analysis(args: argparse.Namespace) -> AnalysisReport:
    source: SampleSource = open_sample_source(
        input_path=args.input,
        r1_path=args.r1,
        r2_path=args.r2,
    )
    logger.info("Discovered %d sample(s) from %s", source.sample_count, source.description)

    amplicon: AmpliconEstimate
    if args.amplicon_length is not None:
        if args.amplicon_length <= 0:
            raise ValueError("--amplicon-length must be a positive integer")
        amplicon = AmpliconEstimate(
            length=args.amplicon_length,
            source="user",
            sampled_pairs=0,
            merged_pairs=0,
            median=None,
            p95=None,
            p99=None,
            min_length=None,
            max_length=None,
        )
    else:
        logger.info(
            "Estimating amplicon length from up to %d read pairs", args.amplicon_sample_pairs
        )
        estimator = AmpliconEstimator(
            max_pairs=args.amplicon_sample_pairs,
            target_percentile=args.amplicon_percentile,
        )
        amplicon = estimator.estimate(source)
        logger.info(
            "Estimated amplicon length: %d bp (median=%s, p95=%s, merged=%d/%d)",
            amplicon.length,
            amplicon.median,
            amplicon.p95,
            amplicon.merged_pairs,
            amplicon.sampled_pairs,
        )

    profiler = QualityProfiler(
        trim_left_f=args.trim_left_f,
        trim_left_r=args.trim_left_r,
        max_ee_values=args.max_ee,
        allow_n=args.allow_n,
        trunc_q=args.trunc_q,
        max_pairs=args.max_reads,
    )
    profile: QualityProfile = profiler.profile(source)
    logger.info(
        "Profiled %d read pairs (max lengths F=%d, R=%d)",
        profile.total_pairs,
        profile.max_len_f,
        profile.max_len_r,
    )

    optimizer = TrimOptimizer(min_overlap=args.min_overlap)
    rankings: tuple[TrimCandidate, ...] = optimizer.optimize(
        profile=profile,
        amplicon=amplicon,
        top_n=args.top,
    )
    if not rankings:
        raise ValueError("No valid trimming parameters found for the given constraints")

    warnings: tuple[str, ...] = _collect_warnings(amplicon, rankings[0])
    for warning in warnings:
        logger.warning("%s", warning)

    return AnalysisReport(
        tool="cognita",
        version=__version__,
        input_path=source.description,
        samples_processed=profile.samples_processed,
        total_read_pairs=profile.total_pairs,
        max_read_len_f=profile.max_len_f,
        max_read_len_r=profile.max_len_r,
        amplicon=amplicon,
        min_overlap=args.min_overlap,
        trim_left_f=profile.trim_left_f,
        trim_left_r=profile.trim_left_r,
        trunc_q=profile.trunc_q,
        best=rankings[0],
        rankings=rankings,
        warnings=warnings,
    )


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)

    logging.basicConfig(
        level=logging.INFO if args.verbose else logging.WARNING,
        format="%(levelname)s: %(message)s",
        stream=sys.stderr,
    )

    try:
        report: AnalysisReport = run_analysis(args)
        output_text: str = (
            f"{report.best.qiime2_flags(trunc_q=report.trunc_q)}\n"
            if args.qiime2_flags
            else f"{json.dumps(report.to_dict(), indent=2)}\n"
        )
        if args.output is not None:
            _write_text_atomic(args.output, output_text)
        else:
            sys.stdout.write(output_text)
    except (OSError, ValueError) as exc:
        logger.error("%s", " ".join(str(exc).splitlines()).strip())
        return 1

    return 0


if __name__ == "__main__":
    raise SystemExit(main())

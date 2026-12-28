# cognita

`cognita` is a command-line tool that ranks trimming (`truncLen`) and expected-error (`maxEE`) parameters for paired-end 16S rRNA denoising with DADA2 (including QIIME 2's `q2-dada2` plugin).

It is an alternative to FIGARO that works both with and without primer lengths or a known amplicon length.

## Where it fits in a 16S pipeline

```text
Paired-end FASTQ(.gz) or QIIME 2 demux .qza
    -> (optional) cutadapt primer removal
    -> cognita
    -> qiime dada2 denoise-paired / DADA2 filterAndTrim
```

## Features

- Works without primer lengths or amplicon length: when `-a` is omitted, estimates the sequenced amplicon length directly from overlapping read pairs (requires overlapping R1/R2 reads).
- Empirical joint retention: computes exact paired-end retention over the input reads for `trimLeft`, `truncLen`, `truncQ` (default 2), `maxEE`, and `maxN=0` using 2D histograms rather than a normal-distribution approximation. Note that PhiX filtering (`rm.phix`) is not modeled.
- Streaming with bounded memory: reads FASTQ and `.qza` files in small batches with `dnaio` and stores summary counts in 2D NumPy histograms, so memory stays constant with respect to read count.
- Direct QIIME 2 support: accepts a directory of paired FASTQ/FASTQ.GZ files, an explicit R1/R2 file pair, or a QIIME 2 demultiplexed `.qza` archive (`SampleData[PairedEndSequencesWithQuality]`) without extracting it to disk.
- Pipeline-friendly output: prints ranked parameter sets as JSON (best first) or prints `qiime dada2 denoise-paired` flags.

## Installation

Requires Python 3.13+ and [uv](https://docs.astral.sh/uv/) on Linux.

```bash
git clone https://github.com/choppedpineapple/cognita.git
cd cognita
uv sync
```

Run directly through `uv`:

```bash
uv run cognita --help
```

## Usage

### 1. Fully automatic (no primer lengths, no amplicon length)

Point `cognita` at a directory of paired FASTQ(.gz) files or a QIIME 2 demux `.qza`:

```bash
uv run cognita -i path/to/fastq_dir
uv run cognita -i demux-paired-end.qza
```

### 2. Explicit R1 and R2 files

```bash
uv run cognita -1 sample_R1.fastq.gz -2 sample_R2.fastq.gz
```

### 3. With primer lengths and/or known amplicon length

If primers are still in your reads and you want DADA2 to trim them with `trimLeft`, pass `-f` and `-r`. When `-a` is also provided, `-a` is the biological amplicon length excluding primers (same convention as FIGARO).

```bash
uv run cognita -i path/to/fastq_dir -f 17 -r 21 -a 428
```

If you know your primer lengths but want `cognita` to infer the amplicon length from the reads, omit `-a`:

```bash
uv run cognita -i path/to/fastq_dir -f 17 -r 21
```

### 4. Saving JSON or passing flags straight to QIIME 2

Write ranked JSON results to a file:

```bash
uv run cognita -i demux-paired-end.qza -o trim_params.json
```

Print only the top-ranked QIIME 2 `dada2 denoise-paired` flags:

```bash
uv run cognita -i demux-paired-end.qza --qiime2-flags
```

Restrict the `maxEE` search space (for example, DADA2's default `maxEE=2`):

```bash
uv run cognita -i demux-paired-end.qza --max-ee 2
```

## Input naming rules

When given a directory of FASTQ files or a `.qza` archive without a `MANIFEST`, `cognita` pairs files by filename:

- Supported extensions: `.fastq`, `.fq`, `.fastq.gz`, `.fq.gz` (case-insensitive).
- Paired tags: `R1`/`R2` or `r1`/`r2` delimited by `.`, `_`, or `-`, with optional delimited suffixes after the tag (for example `Sample_S1_L001_R1_001.fastq.gz`, `Sample_R1.trimmed.fastq.gz`, `Sample.r1.fq.gz`). Any text after the tag must match between mates.
- Bare `1`/`2` tags delimited by `.`, `_`, or `-` (with an optional numeric suffix such as `_001`) are also supported (for example `Sample_1.fq.gz` / `Sample_2.fq.gz`).
- Illumina index files (`I1`/`I2`) are skipped with a warning.
- No silent skipping: if any other FASTQ file cannot be paired, or if a single sample name yields multiple pairs (such as both raw and trimmed files in the same folder), `cognita` exits non-zero and lists every offending file.

## Even sampling

To keep results independent of sample filename order while streaming with bounded memory:

- **Amplicon length estimation (`--amplicon-sample-pairs`)**: samples `max(1, amplicon_sample_pairs // n_samples)` read pairs from every sample, stopping each file at its quota.
- **Quality profiling cap (`--max-reads`)**: when set, splits the cap the same way (`max_reads // n_samples` read pairs per sample) and stops reading each file at its quota. Fails with an error if `--max-reads` is smaller than the number of samples.

## Output format

By default, `cognita` writes JSON to stdout with the top recommendation in `best` and the full sorted list in `rankings` (best first):

```json
{
  "tool": "cognita",
  "version": "0.1.0",
  "input": "demux-paired-end.qza",
  "samples_processed": 61,
  "total_read_pairs": 42332,
  "max_read_len_f": 151,
  "max_read_len_r": 151,
  "amplicon": {
    "length": 254,
    "source": "estimated",
    "sampled_pairs": 4000,
    "merged_pairs": 3377,
    "median": 253,
    "p95": 254,
    "p99": 272,
    "min_length": 245,
    "max_length": 286
  },
  "min_overlap": 20,
  "trim_left_f": 0,
  "trim_left_r": 0,
  "trunc_q": 2,
  "warnings": [],
  "best": {
    "rank": 1,
    "trunc_len_f": 150,
    "trunc_len_r": 124,
    "trim_left_f": 0,
    "trim_left_r": 0,
    "max_ee_f": 2,
    "max_ee_r": 2,
    "retained_pairs": 40252,
    "retention_pct": 95.09,
    "overlap_bp": 20,
    "score": 93.09
  },
  "qiime2_dada2_flags": "--p-trim-left-f 0 --p-trim-left-r 0 --p-trunc-len-f 150 --p-trunc-len-r 124 --p-trunc-q 2 --p-max-ee-f 2 --p-max-ee-r 2",
  "rankings": [ ... ]
}
```

### Scoring

Each candidate `(trunc_len_f, trunc_len_r, max_ee_f, max_ee_r)` that satisfies the paired-end overlap requirement is scored as:

```text
score = retention_pct - ((max_ee_f - 1)^2 + (max_ee_r - 1)^2)
```

This rewards high read-pair retention while penalizing loose `maxEE` thresholds that admit noisy reads into DADA2's error model.

## Development

```bash
uv run ruff format src tests
uv run ruff check src tests
uv run ty check src tests
uv run pyrefly check --preset strict src tests
uv run pytest
```

## License

MIT License. See [LICENSE](LICENSE).

## How it was built

The author planned the workflow and designed each stage, then used Antigravity CLI to implement one stage at a time, testing each before moving on to the next. Custom skill files drive the agent's code review and testing, and custom instructions require full type annotations (variables and data structures, not just functions) while keeping memory use and speed in view for large paired-end FASTQ files and QIIME 2 artifacts. Code is checked with ruff, ty, pyrefly, and pytest.

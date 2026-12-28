# Benchmark Summary

## Reproduce

Requires `uv` and `micromamba` on `PATH` (automatically creates `benchmarks/.env` from `benchmarks/environment.yml`).

```bash
uv run python -m benchmarks.run_benchmark
```

Full per-run data: `benchmarks/results.csv`. False ASVs: `benchmarks/false_asvs.csv`.

## Versions and Seeds

- **cognita**: `1.0.0` (Python `3.13.12`, numpy `2.5.5`, dnaio `1.2.5`)
- **FIGARO**: `1.1.2` (invoked with true max amplicon length `-a` and `-f 1 -r 1`, the minimum primer length FIGARO 1.1.2 accepts for primer-removed reads)
- **DADA2**: `1.38.0` (R `4.5.2`, `4` threads, shared `benchmarks/run_dada2.R`)
- **Platform**: `Linux (x86_64)`
- **Random seeds per region**: `101, 202, 303`

## Synthetic Ground-Truth Data

- **16S reference**: RDP Release 19 (`rdp_19_toSpecies_trainset.fa.gz`, Zenodo `10.5281/zenodo.14168771`, SHA-256 `d079fb13548e03bd...`).
- **Real MiSeq quality profiles**:
  - V4 (2x250): Mothur/DADA2 MiSeq SOP (`miseqsopdata.zip`, SHA-256 `728f7544824f8ca0...`).
  - V3-V4 (2x300): ENA `DRR072279` (`PRJDB5177`, SHA-256 R1 `a4696836f578206f...`, R2 `4a930b8ba67a5539...`).
- **Simulation**: 25 primer-removed sequences per region (>3% pairwise edit divergence), 4 samples x 8,000 pairs per seed with log-normal uneven abundances, base substitutions sampled at exact Phred error probability 10^(-Q/10).
- **V4 truth set**: 25 sequences, length 251-254 bp (median 253 bp), min pairwise divergence 3.95%.
- **V3-V4 truth set**: 25 sequences, length 402-428 bp (median 407 bp), min pairwise divergence 4.42%.

## Results (Mean Across 3 Seeds)

### V4

| Method | OK | True ASVs (/25) | False ASVs | Filtered % | Final % | Pred. Ret. % | Pred - Actual (pp) | Tool Time (s) | Tool Peak Mem (MB) | DADA2 Time (s) | DADA2 Peak Mem (MB) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `cognita` | 3/3 | 25.0 | 0.3 | 98.34 | 98.32 | 98.35 | 0.00 | 0.70 | 79.0 | 16.99 | 948.6 |
| `figaro` | 3/3 | 25.0 | 0.0 | 94.24 | 94.24 | 94.44 | 0.20 | 22.30 | 151.0 | 16.45 | 990.0 |
| `fixed_preset` | 3/3 | 25.0 | 0.0 | 91.84 | 91.84 | — | — | — | — | 16.71 | 947.4 |
| `no_truncation` | 3/3 | 25.0 | 0.0 | 70.11 | 70.09 | — | — | — | — | 18.98 | 1102.6 |

### V3-V4

| Method | OK | True ASVs (/25) | False ASVs | Filtered % | Final % | Pred. Ret. % | Pred - Actual (pp) | Tool Time (s) | Tool Peak Mem (MB) | DADA2 Time (s) | DADA2 Peak Mem (MB) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `cognita` | 3/3 | 25.0 | 0.0 | 59.98 | 59.68 | 59.98 | -0.00 | 0.78 | 88.6 | 23.37 | 1223.2 |
| `figaro` | 3/3 | 25.0 | 0.0 | 75.71 | 75.32 | 75.78 | 0.07 | 19.34 | 134.9 | 27.92 | 1237.0 |
| `fixed_preset` | 3/3 | 24.7 | 0.0 | 23.29 | 22.00 | — | — | — | — | 16.95 | 1034.0 |
| `no_truncation` | 0/3 | 0.0 | 0.0 | 0.00 | 0.00 | — | — | — | — | 11.63 | 779.7 |

## Failures and Notes

- **V3-V4 / seed `101` / `no_truncation`**: `no_merged_reads`
- **V3-V4 / seed `202` / `no_truncation`**: `no_reads_after_filter`
- **V3-V4 / seed `303` / `no_truncation`**: `no_reads_after_filter`
- **False ASV (V4 / seed `202` / `cognita`)**: count=1, length=253 bp, edit distance to nearest truth=10 (sequence in `benchmarks/false_asvs.csv`).
- Results are from simulated data only and do not establish an overall winner.
- `no_truncation` uses DADA2's `truncLen=c(0, 0)` with standard `maxEE=c(2, 2)` and `truncQ=2`.
- `fixed_preset` uses V4 `240/160` (`maxEE=2/2`) and V3-V4 `280/220` (`maxEE=2/5`), `truncQ=2`.

# Benchmark Summary

## Reproduce

```bash
uv run python -m benchmarks.run_benchmark
```

Full per-run data: `benchmarks/results.csv`.

## Versions and Seeds

- **cognita**: `0.1.0` (Python `3.13.12`, numpy `2.5.5`, dnaio `1.2.5`)
- **FIGARO**: `1.1.2` (invoked with true max amplicon length `-a` and `-f 1 -r 1`, the minimum primer length FIGARO 1.1.2 accepts for primer-removed reads)
- **DADA2**: `1.38.0` (R `4.5.2`, `4` threads, shared `benchmarks/run_dada2.R`)
- **Platform**: `Linux 6.18.58.1-microsoft-standard-WSL2 (x86_64)`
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
| `cognita` | 3/3 | 25.0 | 0.3 | 98.34 | 98.32 | 98.35 | 0.00 | 0.75 | 82.7 | 16.90 | 962.7 |
| `figaro` | 3/3 | 25.0 | 0.0 | 94.24 | 94.24 | 94.44 | 0.20 | 23.35 | 151.2 | 16.97 | 969.2 |
| `fixed_preset` | 3/3 | 25.0 | 0.0 | 91.84 | 91.84 | — | — | — | — | 19.99 | 990.4 |
| `no_truncation` | 3/3 | 25.0 | 0.0 | 70.11 | 70.09 | — | — | — | — | 24.30 | 1103.3 |

### V3-V4

| Method | OK | True ASVs (/25) | False ASVs | Filtered % | Final % | Pred. Ret. % | Pred - Actual (pp) | Tool Time (s) | Tool Peak Mem (MB) | DADA2 Time (s) | DADA2 Peak Mem (MB) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `cognita` | 3/3 | 25.0 | 0.0 | 59.98 | 59.68 | 59.98 | -0.00 | 0.90 | 89.2 | 24.34 | 1194.9 |
| `figaro` | 3/3 | 25.0 | 0.0 | 75.71 | 75.32 | 75.78 | 0.07 | 19.77 | 136.1 | 27.05 | 1207.4 |
| `fixed_preset` | 3/3 | 24.7 | 0.0 | 23.29 | 22.00 | — | — | — | — | 17.98 | 1030.2 |
| `no_truncation` | 0/3 | 0.0 | 0.0 | 0.00 | 0.00 | — | — | — | — | 11.81 | 777.5 |

## Failures and Notes

- **V3-V4 / seed `101` / `no_truncation`**: `no_merged_reads`
- **V3-V4 / seed `202` / `no_truncation`**: `no_reads_after_filter`
- **V3-V4 / seed `303` / `no_truncation`**: `no_reads_after_filter`
- `no_truncation` uses DADA2's `truncLen=c(0, 0)` with standard `maxEE=c(2, 2)` and `truncQ=2`.
- `fixed_preset` uses V4 `240/160` (`maxEE=2/2`) and V3-V4 `280/220` (`maxEE=2/5`), `truncQ=2`.

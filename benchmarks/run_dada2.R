#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dada2)
  library(jsonlite)
})

parse_args <- function(args) {
  opts <- list()
  i <- 1L
  while (i <= length(args)) {
    key <- args[[i]]
    if (!startsWith(key, "--") || i == length(args)) {
      stop(paste("Invalid argument:", key))
    }
    opts[[substring(key, 3L)]] <- args[[i + 1L]]
    i <- i + 2L
  }
  required <- c(
    "input-dir",
    "work-dir",
    "truth-fasta",
    "trunc-f",
    "trunc-r",
    "max-ee-f",
    "max-ee-r",
    "trunc-q",
    "threads",
    "seed",
    "output-json"
  )
  missing <- setdiff(required, names(opts))
  if (length(missing) > 0L) {
    stop(paste("Missing required arguments:", paste(missing, collapse = ", ")))
  }
  opts
}

read_fasta_sequences <- function(path) {
  lines <- readLines(path, warn = FALSE)
  seqs <- character(0)
  current <- character(0)
  for (line in lines) {
    if (startsWith(line, ">")) {
      if (length(current) > 0L) {
        seqs <- c(seqs, toupper(paste(current, collapse = "")))
        current <- character(0)
      }
    } else if (nzchar(trimws(line))) {
      current <- c(current, trimws(line))
    }
  }
  if (length(current) > 0L) {
    seqs <- c(seqs, toupper(paste(current, collapse = "")))
  }
  unique(seqs)
}

write_result <- function(path, payload) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp_path <- paste0(path, ".tmp")
  write_json(payload, tmp_path, auto_unbox = TRUE, pretty = TRUE, digits = 6, na = "null")
  file.rename(tmp_path, path)
}

main <- function() {
  opts <- parse_args(commandArgs(trailingOnly = TRUE))

  input_dir <- opts[["input-dir"]]
  work_dir <- opts[["work-dir"]]
  truth_fasta <- opts[["truth-fasta"]]
  trunc_f <- as.integer(opts[["trunc-f"]])
  trunc_r <- as.integer(opts[["trunc-r"]])
  max_ee_f <- as.numeric(opts[["max-ee-f"]])
  max_ee_r <- as.numeric(opts[["max-ee-r"]])
  trunc_q <- as.integer(opts[["trunc-q"]])
  threads <- as.integer(opts[["threads"]])
  seed <- as.integer(opts[["seed"]])
  output_json <- opts[["output-json"]]

  set.seed(seed)
  truth_seqs <- read_fasta_sequences(truth_fasta)

  fnFs <- sort(list.files(input_dir, pattern = "_R1_001\\.fastq\\.gz$", full.names = TRUE))
  fnRs <- sort(list.files(input_dir, pattern = "_R2_001\\.fastq\\.gz$", full.names = TRUE))
  if (length(fnFs) == 0L || length(fnFs) != length(fnRs)) {
    stop("Input directory does not contain matching paired *_R1_001.fastq.gz / *_R2_001.fastq.gz files")
  }

  sample_names <- sub("_R1_001\\.fastq\\.gz$", "", basename(fnFs))
  filt_dir <- file.path(work_dir, "filtered")
  dir.create(filt_dir, recursive = TRUE, showWarnings = FALSE)
  filtFs <- file.path(filt_dir, paste0(sample_names, "_F_filt.fastq.gz"))
  filtRs <- file.path(filt_dir, paste0(sample_names, "_R_filt.fastq.gz"))
  names(filtFs) <- sample_names
  names(filtRs) <- sample_names

  result <- list(
    status = "ok",
    dada2_version = as.character(packageVersion("dada2")),
    r_version = paste(R.version$major, R.version$minor, sep = "."),
    truth_count = length(truth_seqs),
    reads_in = 0L,
    reads_filtered = 0L,
    pct_reads_filtered = 0.0,
    reads_merged = 0L,
    reads_final = 0L,
    pct_reads_final = 0.0,
    true_asvs = 0L,
    false_asvs = 0L,
    reads_true_asvs = 0L,
    reads_false_asvs = 0L,
    false_asv_records = list()
  )

  tryCatch(
    {
      out <- filterAndTrim(
        fnFs,
        filtFs,
        fnRs,
        filtRs,
        truncLen = c(trunc_f, trunc_r),
        maxN = 0,
        maxEE = c(max_ee_f, max_ee_r),
        truncQ = trunc_q,
        rm.phix = TRUE,
        compress = TRUE,
        multithread = threads
      )

      reads_in <- as.integer(sum(out[, "reads.in"]))
      reads_filtered <- as.integer(sum(out[, "reads.out"]))
      result$reads_in <- reads_in
      result$reads_filtered <- reads_filtered
      result$pct_reads_filtered <- if (reads_in > 0L) (100.0 * reads_filtered / reads_in) else 0.0

      keep <- (out[, "reads.out"] > 0L) & file.exists(filtFs) & file.exists(filtRs)
      if (!any(keep)) {
        result$status <- "no_reads_after_filter"
        write_result(output_json, result)
        quit(status = 0L)
      }

      filtFs_keep <- filtFs[keep]
      filtRs_keep <- filtRs[keep]

      errF <- learnErrors(filtFs_keep, multithread = threads, verbose = FALSE)
      errR <- learnErrors(filtRs_keep, multithread = threads, verbose = FALSE)

      dadaFs <- dada(filtFs_keep, err = errF, multithread = threads, verbose = FALSE)
      dadaRs <- dada(filtRs_keep, err = errR, multithread = threads, verbose = FALSE)

      mergers <- mergePairs(dadaFs, filtFs_keep, dadaRs, filtRs_keep, verbose = FALSE)
      seqtab <- makeSequenceTable(mergers)
      if (length(seqtab) == 0L || ncol(seqtab) == 0L || sum(seqtab) == 0L) {
        result$status <- "no_merged_reads"
        write_result(output_json, result)
        quit(status = 0L)
      }

      result$reads_merged <- as.integer(sum(seqtab))
      seqtab_nochim <- removeBimeraDenovo(
        seqtab,
        method = "consensus",
        multithread = threads,
        verbose = FALSE
      )

      if (length(seqtab_nochim) == 0L || ncol(seqtab_nochim) == 0L || sum(seqtab_nochim) == 0L) {
        result$status <- "no_nonchim_reads"
        write_result(output_json, result)
        quit(status = 0L)
      }

      asv_seqs <- colnames(seqtab_nochim)
      asv_counts <- colSums(seqtab_nochim)
      is_true <- asv_seqs %in% truth_seqs

      reads_final <- as.integer(sum(asv_counts))
      result$reads_final <- reads_final
      result$pct_reads_final <- if (reads_in > 0L) (100.0 * reads_final / reads_in) else 0.0
      result$true_asvs <- as.integer(sum(is_true))
      result$false_asvs <- as.integer(sum(!is_true))
      result$reads_true_asvs <- as.integer(sum(asv_counts[is_true]))
      result$reads_false_asvs <- as.integer(sum(asv_counts[!is_true]))
      false_idx <- which(!is_true)
      if (length(false_idx) > 0L) {
        false_ord <- false_idx[order(asv_counts[false_idx], decreasing = TRUE)]
        result$false_asv_records <- lapply(false_ord, function(i) {
          list(
            sequence = unname(asv_seqs[[i]]),
            count = as.integer(unname(asv_counts[[i]]))
          )
        })
      }
    },
    error = function(e) {
      result$status <<- paste("dada2_error:", conditionMessage(e))
    }
  )

  write_result(output_json, result)
}

main()

#!/usr/bin/env Rscript
# PULSAR v0.27 Wave 0 P0.5 — OUTRIDER BH-vs-BY Calibration Audit Driver
#
# Runs a 2x2x2 factorial comparison between PULSAR (`pulsar outrider --null nb-ae`)
# and Bioconductor R `OUTRIDER` across:
#   1. FDR method:      BH | BY  (at padj <= 0.05, |log2_fc| >= 0)
#   2. Gene set:        native | shared
#   3. Latent dim q:    auto | matched
#
# Supports two modes:
#   --mode b7     Run on an existing B7 N=100 cohort (counts matrix + per-sample *.genes.tsv).
#   --mode synth  Generate a deterministic B7-parameterized N=100 NB-latent-factor cohort
#                 with planted ground-truth expression outliers (seed-pinned), then run the
#                 full 2x2x2 factorial with exact Precision / Recall / F1 scoring.
#
# Usage:
#   Rscript scripts/oracles/outrider_bh_by.R \
#     --mode b7 \
#     --counts /path/to/b7_n100_counts.tsv \
#     --pulsar-dir /path/to/b7/sr \
#     --pulsar-bin /path/to/pulsar \
#     --out-dir /path/to/out_b7 \
#     --threads 16 --seed 202705
#
#   Rscript scripts/oracles/outrider_bh_by.R \
#     --mode synth \
#     --pulsar-bin /path/to/pulsar \
#     --out-dir /path/to/out_synth \
#     --threads 16 --seed 202705

suppressPackageStartupMessages({
  library(OUTRIDER)
  library(BiocParallel)
  library(jsonlite)
})

parse_args <- function(argv) {
  opts <- list(
    mode = "b7",
    counts = NULL,
    pulsar_dir = NULL,
    pulsar_bin = "pulsar",
    out_dir = "results/raw/outrider_bh_by",
    truth = NULL,
    exclude = NULL,
    threads = 16L,
    seed = 202705L,
    fdr_cutoff = 0.05,
    n_samples = 100L,
    n_expressed = 15000L,
    n_low = 10000L,
    q_true = 6L,
    outlier_freq = 1e-3
  )
  i <- 1L
  while (i <= length(argv)) {
    k <- argv[i]
    if (!startsWith(k, "--")) stop("Unexpected positional arg: ", k)
    key <- gsub("-", "_", substring(k, 3L))
    if (i == length(argv)) stop("Missing value for ", k)
    val <- argv[i + 1L]
    i <- i + 2L
    if (key %in% c("threads", "seed", "n_samples", "n_expressed", "n_low", "q_true")) {
      opts[[key]] <- as.integer(val)
    } else if (key %in% c("fdr_cutoff", "outlier_freq")) {
      opts[[key]] <- as.numeric(val)
    } else if (key %in% names(opts)) {
      opts[[key]] <- val
    } else {
      stop("Unknown flag: ", k)
    }
  }
  opts
}

strip_version <- function(g) sub("\\.[0-9]+(?=(_PAR_Y)?$)", "", g, perl = TRUE)

make_key <- function(sample, gene) paste0(sample, "\t", strip_version(gene))

write_genes_tsv_dir <- function(count_mat, out_dir) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  genes <- rownames(count_mat)
  samples <- colnames(count_mat)
  paths <- character(length(samples))
  names(paths) <- samples
  for (j in seq_along(samples)) {
    s <- samples[j]
    cnt <- as.integer(count_mat[, j])
    tot <- sum(cnt)
    tpm <- if (tot > 0) (cnt / tot) * 1e6 else rep(0.0, length(cnt))
    sdir <- file.path(out_dir, s)
    dir.create(sdir, recursive = TRUE, showWarnings = FALSE)
    p <- file.path(sdir, paste0(s, ".genes.tsv"))
    df <- data.frame(
      gene_id = genes,
      gene_name = genes,
      chrom = "chr1",
      strand = "+",
      raw_fragments = cnt,
      tpm = sprintf("%.6f", tpm),
      ase_padj_fdr = 1.0,
      stringsAsFactors = FALSE
    )
    write.table(df, p, sep = "\t", quote = FALSE, row.names = FALSE)
    paths[s] <- p
  }
  paths
}

generate_synth_cohort <- function(opts) {
  set.seed(opts$seed)
  N <- opts$n_samples
  G_exp <- opts$n_expressed
  G_low <- opts$n_low
  G <- G_exp + G_low
  q_true <- opts$q_true

  n_ctrl <- as.integer(round(N * 0.8))
  n_case <- N - n_ctrl
  samples <- c(sprintf("CTRL_%02d", seq_len(n_ctrl)), sprintf("CASE_%02d", seq_len(n_case)))
  genes <- sprintf("ENSG%011d.1", seq_len(G))

  # Size factors and latent confounders
  sf <- exp(rnorm(N, mean = 0, sd = 0.25))
  sf <- sf / exp(mean(log(sf)))
  H <- matrix(rnorm(N * q_true, mean = 0, sd = 1.0), nrow = q_true, ncol = N)
  W <- matrix(rnorm(G * q_true, mean = 0, sd = 0.30), nrow = G, ncol = q_true)
  eta_conf <- W %*% H

  # Baseline log-expression: expressed genes (median >= ~20..5000), low-count genes (0..5)
  mu_exp <- exp(rnorm(G_exp, mean = log(120), sd = 1.15))
  mu_exp <- pmax(mu_exp, 25.0)
  mu_low <- exp(rnorm(G_low, mean = log(1.8), sd = 0.90))
  mu_low <- pmin(mu_low, 7.0)
  base_mu <- c(mu_exp, mu_low)

  # Negative-binomial dispersion theta (size parameter)
  theta <- exp(rnorm(G, mean = log(25), sd = 0.55))
  theta <- pmax(pmin(theta, 200.0), 3.0)

  # Expected count matrix without outliers
  log_mu <- outer(log(base_mu), log(sf), "+") + eta_conf
  mu_mat <- exp(log_mu)

  # Plant expression outliers on expressed genes only (Brechtmann 2018 / B7-like)
  n_cells_exp <- G_exp * N
  hit_idx <- which(runif(n_cells_exp) < opts$outlier_freq)
  hit_g <- ((hit_idx - 1L) %% G_exp) + 1L
  hit_s <- ((hit_idx - 1L) %/% G_exp) + 1L
  z_mag <- rlnorm(length(hit_idx), meanlog = log(4.0), sdlog = log(1.4))
  z_sign <- sample(c(-1.0, 1.0), length(hit_idx), replace = TRUE)
  z_val <- z_mag * z_sign

  # Per-gene log-SD of clean log-mu (used to scale z into fold-change)
  gene_sd <- apply(log_mu[seq_len(G_exp), , drop = FALSE], 1, sd)
  gene_sd <- pmax(gene_sd, 0.35)
  mu_out <- mu_mat
  for (k in seq_along(hit_idx)) {
    g <- hit_g[k]
    s <- hit_s[k]
    fc <- exp(z_val[k] * gene_sd[g])
    mu_out[g, s] <- pmin(pmax(mu_mat[g, s] * fc, 0.01), 1e7)
  }

  # Sample NB counts
  cnt <- matrix(
    rnbinom(G * N, mu = as.vector(mu_out), size = rep(theta, times = N)),
    nrow = G, ncol = N,
    dimnames = list(genes, samples)
  )

  truth_df <- data.frame(
    sample_id = samples[hit_s],
    gene_id = genes[hit_g],
    z_planted = round(z_val, 4),
    stringsAsFactors = FALSE
  )

  # Write counts matrix, truth TSV, and per-sample .genes.tsv
  dir.create(opts$out_dir, recursive = TRUE, showWarnings = FALSE)
  counts_path <- file.path(opts$out_dir, "synth_n100_counts.tsv")
  write.table(
    cbind(gene_id = rownames(cnt), as.data.frame(cnt, check.names = FALSE)),
    counts_path, sep = "\t", quote = FALSE, row.names = FALSE
  )
  truth_path <- file.path(opts$out_dir, "truth_expression_outliers.tsv")
  write.table(truth_df, truth_path, sep = "\t", quote = FALSE, row.names = FALSE)
  genes_dir <- file.path(opts$out_dir, "genes_native")
  sample_paths <- write_genes_tsv_dir(cnt, genes_dir)

  list(
    count_mat = cnt,
    sample_paths = sample_paths,
    truth_keys = unique(make_key(truth_df$sample_id, truth_df$gene_id)),
    excl_keys = character(0),
    counts_path = counts_path,
    truth_path = truth_path
  )
}

run_pulsar_outrider <- function(pulsar_bin, sample_paths, out_tsv, fdr_method,
                                latent_q = NULL, min_median = 10.0, threads = 16L,
                                fdr_cutoff = 0.05) {
  args <- c(
    "outrider",
    "--null", "nb-ae",
    "--fdr-method", tolower(fdr_method),
    "--max-fdr", format(fdr_cutoff, scientific = FALSE),
    "--min-abs-log2fc", "0",
    "--min-median-count", format(min_median, scientific = FALSE)
  )
  if (!is.null(latent_q)) {
    args <- c(args, "--latent-q", as.character(as.integer(latent_q)))
  }
  args <- c(args, "-o", out_tsv, paste0(names(sample_paths), "=", unname(sample_paths)))

  t0 <- proc.time()[["elapsed"]]
  env <- c(paste0("RAYON_NUM_THREADS=", as.integer(threads)))
  status <- system2(pulsar_bin, args = args, env = env,
                    stdout = paste0(out_tsv, ".stdout"),
                    stderr = paste0(out_tsv, ".stderr"))
  wall_s <- proc.time()[["elapsed"]] - t0
  if (!identical(status, 0L)) {
    stop("pulsar outrider failed (status=", status, "): ", out_tsv)
  }

  lq_path <- paste0(out_tsv, ".latent_q.tsv")
  lq_df <- read.delim(lq_path, stringsAsFactors = FALSE)
  chosen_q <- as.integer(lq_df$latent_q[1])
  q_source <- as.character(lq_df$source[1])

  res <- read.delim(out_tsv, stringsAsFactors = FALSE)
  keys <- if (nrow(res) > 0) unique(make_key(res$sample, res$gene_id)) else character(0)
  list(
    calls = keys,
    n_calls = length(keys),
    q = chosen_q,
    q_source = q_source,
    wall_s = wall_s,
    path = out_tsv
  )
}

run_r_outrider_fit <- function(count_mat, q_val, threads = 16L, seed = 202705L, fdr_cutoff = 0.05) {
  set.seed(seed)
  ods <- OutriderDataSet(countData = count_mat)
  bp <- MulticoreParam(workers = as.integer(threads), RNGseed = as.integer(seed))
  t0 <- proc.time()[["elapsed"]]
  ods <- estimateSizeFactors(ods)
  if (is.null(q_val)) {
    # R OUTRIDER automatic q selection via estimateBestQ on candidate grid
    # (mirrors Brechtmann 2018 findEncodingDim; bounded grid for runtime tractability)
    ods <- findEncodingDim_safe(ods, bp, seed)
    chosen_q <- as.integer(getBestQ(ods))
    ods <- controlForConfounders(ods, q = chosen_q, implementation = "autoencoder", BPPARAM = bp)
  } else {
    chosen_q <- as.integer(q_val)
    ods <- controlForConfounders(ods, q = chosen_q, implementation = "autoencoder", BPPARAM = bp)
  }
  ods <- computePvalues(ods, method = "BY", BPPARAM = bp)
  ods <- computeZscores(ods)
  wall_s <- proc.time()[["elapsed"]] - t0

  res_by <- as.data.frame(results(ods, padjCutoff = fdr_cutoff, zScoreCutoff = 0))
  keys_by <- if (nrow(res_by) > 0) unique(make_key(res_by$sampleID, res_by$geneID)) else character(0)

  ods_bh <- computePvalues(ods, method = "BH", BPPARAM = bp)
  res_bh <- as.data.frame(results(ods_bh, padjCutoff = fdr_cutoff, zScoreCutoff = 0))
  keys_bh <- if (nrow(res_bh) > 0) unique(make_key(res_bh$sampleID, res_bh$geneID)) else character(0)

  list(
    q = chosen_q,
    n_genes = nrow(ods),
    wall_s = wall_s,
    BH = list(calls = keys_bh, n_calls = length(keys_bh), df = res_bh),
    BY = list(calls = keys_by, n_calls = length(keys_by), df = res_by)
  )
}

findEncodingDim_safe <- function(ods, bp, seed) {
  # OUTRIDER 1.28.1 uses estimateBestQ(ods, useOHT=TRUE, BPPARAM=bp)
  set.seed(seed)
  res <- estimateBestQ(ods, BPPARAM = bp)
  if (inherits(res, "OutriderDataSet")) {
    return(res)
  }
  q_est <- as.integer(res[[1]])
  metadata(ods)[["optimalEncDim"]] <- q_est
  ods
}

score_calls <- function(calls, truth_keys, excl_keys) {
  if (is.null(truth_keys)) {
    return(list(tp = NA_integer_, fp = NA_integer_, precision = NA_real_,
                recall = NA_real_, f1 = NA_real_))
  }
  eval_calls <- setdiff(calls, excl_keys)
  tp <- length(intersect(eval_calls, truth_keys))
  fp <- length(setdiff(eval_calls, truth_keys))
  prec <- if ((tp + fp) > 0L) tp / (tp + fp) else NA_real_
  rec <- if (length(truth_keys) > 0L) tp / length(truth_keys) else NA_real_
  f1 <- if (!is.na(prec) && !is.na(rec) && (prec + rec) > 0) 2 * prec * rec / (prec + rec) else 0.0
  list(tp = tp, fp = fp, precision = prec, recall = rec, f1 = f1)
}

main <- function() {
  opts <- parse_args(commandArgs(trailingOnly = TRUE))
  dir.create(opts$out_dir, recursive = TRUE, showWarnings = FALSE)
  cat(sprintf("OUTRIDER version: %s | R: %s | mode: %s | seed: %d | threads: %d\n",
              as.character(packageVersion("OUTRIDER")), R.version.string,
              opts$mode, opts$seed, opts$threads))

  if (opts$mode == "synth") {
    data <- generate_synth_cohort(opts)
    cnt_raw <- data$count_mat
    native_paths <- data$sample_paths
    truth_keys <- data$truth_keys
    excl_keys <- data$excl_keys
  } else {
    if (is.null(opts$counts) || is.null(opts$pulsar_dir)) {
      stop("--mode b7 requires --counts and --pulsar-dir")
    }
    df <- read.delim(opts$counts, row.names = 1, check.names = FALSE)
    cnt_raw <- as.matrix(df)
    storage.mode(cnt_raw) <- "integer"
    samples <- colnames(cnt_raw)
    native_paths <- setNames(
      file.path(opts$pulsar_dir, samples, paste0(samples, ".genes.tsv")),
      samples
    )
    missing_p <- native_paths[!file.exists(native_paths)]
    if (length(missing_p) > 0) stop("Missing PULSAR genes.tsv files, e.g.: ", missing_p[1])

    truth_keys <- NULL
    excl_keys <- character(0)
    if (!is.null(opts$truth) && file.exists(opts$truth)) {
      tr <- read.delim(opts$truth, stringsAsFactors = FALSE)
      truth_keys <- unique(make_key(tr$sample_id, tr$gene_id))
    }
    if (!is.null(opts$exclude) && file.exists(opts$exclude)) {
      ev <- read.delim(opts$exclude, stringsAsFactors = FALSE)
      excl_keys <- setdiff(unique(make_key(ev$sample_id, ev$gene_id)), truth_keys)
    }
  }

  # Determine native gene sets and shared gene intersection
  pulsar_med <- apply(cnt_raw, 1, median)
  pulsar_native_genes <- rownames(cnt_raw)[pulsar_med >= 10.0]

  ods_tmp <- OutriderDataSet(countData = cnt_raw)
  ods_tmp <- filterExpression(ods_tmp, minCounts = TRUE, filterGenes = TRUE)
  r_native_genes <- rownames(ods_tmp)

  shared_genes <- intersect(pulsar_native_genes, r_native_genes)
  cat(sprintf("Genes: total=%d | PULSAR_native(med>=10)=%d | R_native=%d | shared=%d\n",
              nrow(cnt_raw), length(pulsar_native_genes), length(r_native_genes), length(shared_genes)))

  cnt_r_native <- cnt_raw[r_native_genes, , drop = FALSE]
  cnt_shared <- cnt_raw[shared_genes, , drop = FALSE]

  # Materialize shared-gene .genes.tsv directory for PULSAR
  shared_dir <- file.path(opts$out_dir, "genes_shared")
  shared_paths <- write_genes_tsv_dir(cnt_shared, shared_dir)

  # --- Step 1: Run PULSAR auto-q first to obtain q_pulsar_auto for native & shared ---
  p_nat_auto_bh <- run_pulsar_outrider(
    opts$pulsar_bin, native_paths, file.path(opts$out_dir, "pulsar_native_auto_bh.tsv"),
    "bh", latent_q = NULL, min_median = 10.0, threads = opts$threads, fdr_cutoff = opts$fdr_cutoff
  )
  p_nat_auto_by <- run_pulsar_outrider(
    opts$pulsar_bin, native_paths, file.path(opts$out_dir, "pulsar_native_auto_by.tsv"),
    "by", latent_q = NULL, min_median = 10.0, threads = opts$threads, fdr_cutoff = opts$fdr_cutoff
  )
  p_shr_auto_bh <- run_pulsar_outrider(
    opts$pulsar_bin, shared_paths, file.path(opts$out_dir, "pulsar_shared_auto_bh.tsv"),
    "bh", latent_q = NULL, min_median = 0.0, threads = opts$threads, fdr_cutoff = opts$fdr_cutoff
  )
  p_shr_auto_by <- run_pulsar_outrider(
    opts$pulsar_bin, shared_paths, file.path(opts$out_dir, "pulsar_shared_auto_by.tsv"),
    "by", latent_q = NULL, min_median = 0.0, threads = opts$threads, fdr_cutoff = opts$fdr_cutoff
  )

  q_match_nat <- p_nat_auto_bh$q
  q_match_shr <- p_shr_auto_bh$q
  cat(sprintf("PULSAR auto q: native=%d (%s) | shared=%d (%s)\n",
              q_match_nat, p_nat_auto_bh$q_source, q_match_shr, p_shr_auto_bh$q_source))

  # PULSAR matched-q (explicit --latent-q = q_match)
  p_nat_match_bh <- run_pulsar_outrider(
    opts$pulsar_bin, native_paths, file.path(opts$out_dir, "pulsar_native_matched_bh.tsv"),
    "bh", latent_q = q_match_nat, min_median = 10.0, threads = opts$threads, fdr_cutoff = opts$fdr_cutoff
  )
  p_nat_match_by <- run_pulsar_outrider(
    opts$pulsar_bin, native_paths, file.path(opts$out_dir, "pulsar_native_matched_by.tsv"),
    "by", latent_q = q_match_nat, min_median = 10.0, threads = opts$threads, fdr_cutoff = opts$fdr_cutoff
  )
  p_shr_match_bh <- run_pulsar_outrider(
    opts$pulsar_bin, shared_paths, file.path(opts$out_dir, "pulsar_shared_matched_bh.tsv"),
    "bh", latent_q = q_match_shr, min_median = 0.0, threads = opts$threads, fdr_cutoff = opts$fdr_cutoff
  )
  p_shr_match_by <- run_pulsar_outrider(
    opts$pulsar_bin, shared_paths, file.path(opts$out_dir, "pulsar_shared_matched_by.tsv"),
    "by", latent_q = q_match_shr, min_median = 0.0, threads = opts$threads, fdr_cutoff = opts$fdr_cutoff
  )

  # --- Step 2: Run R OUTRIDER fits (native/shared x auto/matched) ---
  cat("Running R OUTRIDER: native + auto...\n")
  r_nat_auto <- run_r_outrider_fit(cnt_r_native, q_val = NULL, threads = opts$threads, seed = opts$seed, fdr_cutoff = opts$fdr_cutoff)
  cat(sprintf("  R native auto q=%d (%.1fs): BH=%d, BY=%d\n",
              r_nat_auto$q, r_nat_auto$wall_s, r_nat_auto$BH$n_calls, r_nat_auto$BY$n_calls))

  if (r_nat_auto$q == q_match_nat) {
    r_nat_match <- r_nat_auto
  } else {
    cat(sprintf("Running R OUTRIDER: native + matched (q=%d)...\n", q_match_nat))
    r_nat_match <- run_r_outrider_fit(cnt_r_native, q_val = q_match_nat, threads = opts$threads, seed = opts$seed, fdr_cutoff = opts$fdr_cutoff)
    cat(sprintf("  R native matched q=%d (%.1fs): BH=%d, BY=%d\n",
                r_nat_match$q, r_nat_match$wall_s, r_nat_match$BH$n_calls, r_nat_match$BY$n_calls))
  }

  cat("Running R OUTRIDER: shared + auto...\n")
  r_shr_auto <- run_r_outrider_fit(cnt_shared, q_val = NULL, threads = opts$threads, seed = opts$seed, fdr_cutoff = opts$fdr_cutoff)
  cat(sprintf("  R shared auto q=%d (%.1fs): BH=%d, BY=%d\n",
              r_shr_auto$q, r_shr_auto$wall_s, r_shr_auto$BH$n_calls, r_shr_auto$BY$n_calls))

  if (r_shr_auto$q == q_match_shr) {
    r_shr_match <- r_shr_auto
  } else {
    cat(sprintf("Running R OUTRIDER: shared + matched (q=%d)...\n", q_match_shr))
    r_shr_match <- run_r_outrider_fit(cnt_shared, q_val = q_match_shr, threads = opts$threads, seed = opts$seed, fdr_cutoff = opts$fdr_cutoff)
    cat(sprintf("  R shared matched q=%d (%.1fs): BH=%d, BY=%d\n",
                r_shr_match$q, r_shr_match$wall_s, r_shr_match$BH$n_calls, r_shr_match$BY$n_calls))
  }

  # Save R call tables
  write.table(r_nat_auto$BH$df, file.path(opts$out_dir, "r_native_auto_bh.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(r_nat_auto$BY$df, file.path(opts$out_dir, "r_native_auto_by.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(r_nat_match$BH$df, file.path(opts$out_dir, "r_native_matched_bh.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(r_nat_match$BY$df, file.path(opts$out_dir, "r_native_matched_by.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(r_shr_auto$BH$df, file.path(opts$out_dir, "r_shared_auto_bh.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(r_shr_auto$BY$df, file.path(opts$out_dir, "r_shared_auto_by.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(r_shr_match$BH$df, file.path(opts$out_dir, "r_shared_matched_bh.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(r_shr_match$BY$df, file.path(opts$out_dir, "r_shared_matched_by.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

  # --- Step 3: Assemble 2x2x2 factorial table ---
  cells <- list(
    list(fdr = "BH", gene_set = "native", q_mode = "auto",    p = p_nat_auto_bh,  r = r_nat_auto,  r_fdr = "BH"),
    list(fdr = "BY", gene_set = "native", q_mode = "auto",    p = p_nat_auto_by,  r = r_nat_auto,  r_fdr = "BY"),
    list(fdr = "BH", gene_set = "native", q_mode = "matched", p = p_nat_match_bh, r = r_nat_match, r_fdr = "BH"),
    list(fdr = "BY", gene_set = "native", q_mode = "matched", p = p_nat_match_by, r = r_nat_match, r_fdr = "BY"),
    list(fdr = "BH", gene_set = "shared", q_mode = "auto",    p = p_shr_auto_bh,  r = r_shr_auto,  r_fdr = "BH"),
    list(fdr = "BY", gene_set = "shared", q_mode = "auto",    p = p_shr_auto_by,  r = r_shr_auto,  r_fdr = "BY"),
    list(fdr = "BH", gene_set = "shared", q_mode = "matched", p = p_shr_match_bh, r = r_shr_match, r_fdr = "BH"),
    list(fdr = "BY", gene_set = "shared", q_mode = "matched", p = p_shr_match_by, r = r_shr_match, r_fdr = "BY")
  )

  rows <- lapply(cells, function(c) {
    p_calls <- c$p$calls
    r_calls <- c$r[[c$r_fdr]]$calls
    inter <- length(intersect(p_calls, r_calls))
    uni <- length(union(p_calls, r_calls))
    jacc <- if (uni > 0L) inter / uni else NA_real_
    rel_diff <- if (length(r_calls) > 0L) (length(p_calls) - length(r_calls)) / length(r_calls) else NA_real_

    sp <- score_calls(p_calls, truth_keys, excl_keys)
    sr <- score_calls(r_calls, truth_keys, excl_keys)

    data.frame(
      fdr = c$fdr,
      gene_set = c$gene_set,
      q_mode = c$q_mode,
      pulsar_q = c$p$q,
      r_q = c$r$q,
      pulsar_calls = length(p_calls),
      r_calls = length(r_calls),
      rel_call_diff_pct = round(100 * rel_diff, 2),
      within_10pct_gate = !is.na(rel_diff) && abs(rel_diff) <= 0.10,
      shared_calls = inter,
      jaccard = round(jacc, 4),
      pulsar_tp = sp$tp,
      pulsar_fp = sp$fp,
      pulsar_prec = round(sp$precision, 4),
      pulsar_rec = round(sp$recall, 4),
      pulsar_f1 = round(sp$f1, 4),
      r_tp = sr$tp,
      r_fp = sr$fp,
      r_prec = round(sr$precision, 4),
      r_rec = round(sr$recall, 4),
      r_f1 = round(sr$f1, 4),
      pulsar_wall_s = round(c$p$wall_s, 2),
      r_wall_s = round(c$r$wall_s, 2),
      stringsAsFactors = FALSE
    )
  })
  summary_df <- do.call(rbind, rows)

  tsv_out <- file.path(opts$out_dir, "factorial_summary.tsv")
  write.table(summary_df, tsv_out, sep = "\t", quote = FALSE, row.names = FALSE)

  meta <- list(
    mode = opts$mode,
    seed = opts$seed,
    threads = opts$threads,
    fdr_cutoff = opts$fdr_cutoff,
    r_version = R.version.string,
    outrider_version = as.character(packageVersion("OUTRIDER")),
    n_samples = ncol(cnt_raw),
    n_genes_total = nrow(cnt_raw),
    n_genes_pulsar_native = length(pulsar_native_genes),
    n_genes_r_native = length(r_native_genes),
    n_genes_shared = length(shared_genes),
    n_truth = if (is.null(truth_keys)) NA_integer_ else length(truth_keys),
    factorial = summary_df
  )
  json_out <- file.path(opts$out_dir, "factorial_summary.json")
  write_json(meta, json_out, pretty = TRUE, auto_unbox = TRUE, na = "null")

  cat("\n=== 2x2x2 Factorial Summary ===\n")
  print(summary_df, row.names = FALSE)
  cat("\nWrote:\n  ", tsv_out, "\n  ", json_out, "\n")
}

main()

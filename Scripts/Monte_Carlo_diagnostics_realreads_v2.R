# =============================================================================
# Monte_Carlo_diagnostics_realreads_v2.R
#
# Runs the EXISTING diagnostics (Scripts/Monte_Carlo_diagnostics.R, unchanged)
# on the output of Monte_Carlo_Generation_realreads_v1.R, one depth step at a
# time.  It sources the existing script with DEFINE_ONLY = TRUE, so every test
# is computed by exactly the same functions as before; this file only points
# them at each depth directory, runs the chunks, and merges.
#
# v2: the full-run projection printed after a smoke run is now based on the
#     summed chunk times.  v1 scaled wall time, which overstated it because the
#     smoke run leaves cores idle.  Nothing else changed.
#
# OUTPUT
#   <ROOT>/<depth>/diagnostics/chunks/chunk_<input>_<rule>.rds
#   <ROOT>/<depth>/diagnostics/<slot>.rds        one depth, all inputs and rules
#   <ROOT>/diagnostics_all/<slot>.rds            all depths, with two extra
#                                                columns: depth_label, depth
#                                                (reads per plant; NA = native)
#
# USAGE (from the repo root)
#   Rscript Scripts/Monte_Carlo_diagnostics_realreads_v2.R smoke
#   Rscript Scripts/Monte_Carlo_diagnostics_realreads_v2.R run
#   Rscript Scripts/Monte_Carlo_diagnostics_realreads_v2.R run depth_002000,depth_004000
#     smoke : reads <ROOT>_smoke; same settings as run, so its timing can be
#             scaled up (a projection for the full run is printed at the end)
#     run   : full; finished chunks are kept, so it can be re-run to resume
#     an optional second argument limits the run to the listed depth folders
# =============================================================================

# ---- USER PARAMETERS --------------------------------------------------------
ROOT          <- "Processed_data/MonteCarlo_realreads_v1"
DIAG_SCRIPT   <- "Scripts/Monte_Carlo_diagnostics.R"
RR_CORES      <- 20L
RR_PERMS      <- 199
RR_SINGLETONS <- c(FALSE, TRUE)   # FALSE alone skips the singletons-removed repeat (about half the time)
# -----------------------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)
MODE <- if (length(args)) tolower(args[1]) else ""
if (!MODE %in% c("smoke", "run")) stop("usage: Rscript <this script> smoke|run [depth_label,depth_label,...]")
ONLY_DEPTHS <- if (length(args) >= 2) strsplit(args[2], ",")[[1]] else NULL
if (nzchar(Sys.getenv("RR_OUTPUT_ROOT"))) ROOT     <- Sys.getenv("RR_OUTPUT_ROOT")
if (nzchar(Sys.getenv("RR_N_CORES")))     RR_CORES <- as.integer(Sys.getenv("RR_N_CORES"))
if (nzchar(Sys.getenv("RR_PERMS")))       RR_PERMS <- as.integer(Sys.getenv("RR_PERMS"))
if (MODE == "smoke") ROOT <- paste0(ROOT, "_smoke")
if (!dir.exists(ROOT)) stop("not found: ", ROOT, "  (run the generation script first)")
if (!file.exists(DIAG_SCRIPT)) stop("not found: ", DIAG_SCRIPT, "  (run from the repo root)")

# ---- load the existing diagnostics functions, unchanged ---------------------
DEFINE_ONLY <- TRUE
source(DIAG_SCRIPT)
N_CORES      <- RR_CORES
PERMUTATIONS <- RR_PERMS
SINGLETON_SETTINGS <- RR_SINGLETONS
OVERWRITE    <- (MODE == "smoke")
options(width = 200)

depth_dirs <- sort(list.dirs(ROOT, recursive = FALSE, full.names = FALSE))
depth_dirs <- depth_dirs[grepl("^depth_", depth_dirs)]
if (!is.null(ONLY_DEPTHS)) {
  miss <- setdiff(ONLY_DEPTHS, depth_dirs)
  if (length(miss)) stop("no such depth folder(s): ", paste(miss, collapse = ", "))
  depth_dirs <- intersect(depth_dirs, ONLY_DEPTHS)
}
if (!length(depth_dirs)) stop("no depth_* folders under ", ROOT)
depth_value <- function(lbl) if (lbl == "depth_native") NA_real_ else as.numeric(sub("^depth_", "", lbl))

parse_mc_name <- function(f) {
  s <- sub("\\.rds$", "", sub("^MC_", "", basename(f)))
  inp <- ALL_INPUTS[order(-nchar(ALL_INPUTS))]
  hit <- inp[vapply(inp, function(i) startsWith(s, paste0(i, "_")), TRUE)]
  if (!length(hit)) return(c(input = NA_character_, rule = NA_character_))
  c(input = hit[1], rule = substring(s, nchar(hit[1]) + 2L))
}

SLOTS <- c(
  "permanova_full", "permanova_marg_habitat", "permanova_marg_site",
  "permanova_marg_elev", "permanova_pairwise",
  "dbrda_habitat_site", "dbrda_elev_site",
  "betadisper_habitat", "betadisper_site",
  "mantel_elev", "nmds_stress",
  "betadiv_baselga", "centroid_lm", "centroid_turnover",
  "alpha", "alpha_phylo", "gamma", "gamma_phylo",
  "gamma_asymp", "gamma_phylo_asymp",
  "hill_parallelism", "lineage_beta_reg", "gllvm_habitat",
  "unifrac_unweighted", "unifrac_weighted",
  "unifrac_betadisper_uw", "unifrac_betadisper_w",
  "nri_nti", "beta_nti",
  "soil_root_permanova", "soil_alpha",
  "indicator", "indicator_summary",
  "cwr", "ccr", "dropped")

cat(sprintf("\nReal-reads diagnostics   mode = %s   root = %s\n", MODE, ROOT))
cat(sprintf("  depth folders: %s\n  permutations = %d   cores = %d   overwrite finished chunks = %s\n\n",
            paste(depth_dirs, collapse = ", "), PERMUTATIONS, N_CORES, OVERWRITE))
overall_t0 <- Sys.time()
n_chunks_total <- 0L; cpu_min_total <- 0; n_datasets_total <- 0

for (dl in depth_dirs) {
  MC_DIR     <- file.path(ROOT, dl)
  OUTPUT_DIR <- file.path(MC_DIR, "diagnostics")
  CHUNKS_DIR <- file.path(OUTPUT_DIR, "chunks")
  dir.create(CHUNKS_DIR, recursive = TRUE, showWarnings = FALSE)

  files <- list.files(MC_DIR, pattern = "^MC_.*\\.rds$")
  if (!length(files)) { cat(sprintf("== %s: no MC files, skipped\n", dl)); next }
  pm <- t(vapply(files, parse_mc_name, c(input = "", rule = "")))
  chunks <- data.frame(input = pm[, "input"], rule = pm[, "rule"], stringsAsFactors = FALSE)
  chunks <- chunks[!is.na(chunks$input), , drop = FALSE]
  chunks$out <- file.path(CHUNKS_DIR, sprintf("chunk_%s_%s.rds", chunks$input, chunks$rule))
  cat(sprintf("== %s: %d chunks\n", dl, nrow(chunks)))
  n_chunks_total <- n_chunks_total + nrow(chunks)

  run_one_chunk <- function(i) {
    out <- tryCatch(process_chunk(chunks$input[i], chunks$rule[i]),
                    error = function(e) list(skipped = FALSE, error = conditionMessage(e)))
    cat(sprintf("  [%s] %-13s %-24s %-11s iters=%s  %.2f min\n",
                if (isTRUE(out$skipped)) "skip" else if (!is.null(out$error)) "ERR " else "done",
                dl, chunks$input[i], chunks$rule[i],
                if (!is.null(out$n_iters)) out$n_iters else "-",
                if (!is.null(out$elapsed)) out$elapsed else 0))
    if (!is.null(out$error)) cat(sprintf("        -> %s\n", out$error))
    c(if (!is.null(out$elapsed)) out$elapsed else NA_real_,
      if (!is.null(out$n_iters)) out$n_iters else NA_real_)
  }
  t0 <- Sys.time()
  timing <- if (N_CORES > 1L) {
    parallel::mclapply(seq_len(nrow(chunks)), run_one_chunk,
                       mc.cores = N_CORES, mc.preschedule = FALSE)
  } else lapply(seq_len(nrow(chunks)), run_one_chunk)
  timing <- timing[vapply(timing, function(z) is.numeric(z) && length(z) == 2L && !anyNA(z), TRUE)]
  if (length(timing)) {
    cpu_min_total    <- cpu_min_total    + sum(vapply(timing, `[`, 0, 1))
    n_datasets_total <- n_datasets_total + sum(vapply(timing, `[`, 0, 2))
  }

  # read every chunk back; anything missing or unreadable is redone one at a time
  read_chunk <- function(p) if (file.exists(p)) tryCatch(readRDS(p), error = function(e) NULL) else NULL
  all_chunks <- lapply(chunks$out, read_chunk)
  bad <- which(vapply(all_chunks, is.null, TRUE))
  if (length(bad)) {
    cat(sprintf("  %d chunk(s) missing or unreadable; redoing them one at a time\n", length(bad)))
    keep_overwrite <- OVERWRITE; OVERWRITE <- TRUE
    for (i in bad) { unlink(chunks$out[i]); run_one_chunk(i); all_chunks[[i]] <- read_chunk(chunks$out[i]) }
    OVERWRITE <- keep_overwrite
    still <- which(vapply(all_chunks, is.null, TRUE))
    if (length(still)) cat(sprintf("  *** still failing: %s\n",
                                   paste(basename(chunks$out[still]), collapse = ", ")))
  }

  n_slots <- 0L
  for (slot in SLOTS) {
    dfs <- lapply(all_chunks, function(x) if (is.null(x)) NULL else x[[slot]])
    dfs <- dfs[!vapply(dfs, is.null, logical(1))]
    if (!length(dfs)) next
    combined <- dplyr::bind_rows(dfs)
    combined$depth_label <- dl
    combined$depth       <- depth_value(dl)
    saveRDS(combined, file.path(OUTPUT_DIR, sprintf("%s.rds", slot)))
    n_slots <- n_slots + 1L
  }
  rm(all_chunks); invisible(gc())
  cat(sprintf("== %s done: %d result tables, %.1f min\n\n", dl, n_slots,
              as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}

# ---- merge across depths (every depth folder that has results) --------------
ALL_DIR <- file.path(ROOT, "diagnostics_all")
dir.create(ALL_DIR, recursive = TRUE, showWarnings = FALSE)
have <- sort(list.dirs(ROOT, recursive = FALSE, full.names = FALSE))
have <- have[grepl("^depth_", have) & dir.exists(file.path(ROOT, have, "diagnostics"))]
cat("Merging across depth steps: ", paste(have, collapse = ", "), "\n", sep = "")
for (slot in SLOTS) {
  paths <- file.path(ROOT, have, "diagnostics", sprintf("%s.rds", slot))
  paths <- paths[file.exists(paths)]
  if (!length(paths)) next
  combined <- dplyr::bind_rows(lapply(paths, readRDS))
  saveRDS(combined, file.path(ALL_DIR, sprintf("%s.rds", slot)))
  cat(sprintf("  %-24s %9d rows\n", slot, nrow(combined)))
  rm(combined); invisible(gc())
}

# ---- first look -------------------------------------------------------------
wide <- function(df, value, fun = median) {
  ag <- aggregate(df[[value]], list(rule = df$rule, depth_label = df$depth_label), fun)
  w  <- reshape(ag, idvar = "rule", timevar = "depth_label", direction = "wide")
  names(w) <- sub("^x\\.", "", names(w))
  w[order(w$rule), c("rule", sort(setdiff(names(w), "rule")))]
}
f_alpha <- file.path(ALL_DIR, "alpha.rds")
if (file.exists(f_alpha)) {
  a <- readRDS(f_alpha)
  top_np <- max(a$n_plants)
  a <- a[a$n_plants == top_np & !a$is_point_estimate & !a$singletons_removed, ]
  cat(sprintf("\nMedian reads per plant actually analysed (n_plants = %d; filter designs lose reads to the filter):\n", top_np))
  print(wide(a, "read_depth"), row.names = FALSE)
  cat("\nMedian OTUs per plant:\n")
  print(wide(a, "q0"), row.names = FALSE)
  rm(a)
}
f_pm <- file.path(ALL_DIR, "permanova_marg_habitat.rds")
if (file.exists(f_pm)) {
  p <- readRDS(f_pm)
  p <- p[p$term == "habitat" & p$family == "rclr" & !p$singletons_removed &
         !p$is_point_estimate & p$n_plants == max(p$n_plants), ]
  cat("\nHabitat PERMANOVA (rclr), share of iterations with p < 0.05:\n")
  print(wide(p, "p", function(v) round(mean(v < 0.05), 3)), row.names = FALSE)
}
f_cw <- file.path(ALL_DIR, "cwr.rds"); f_cc <- file.path(ALL_DIR, "ccr.rds")
if (file.exists(f_cw)) cat("\nwithin-root consistency: PCRs per root found =",
                           paste(sort(unique(readRDS(f_cw)$n_pcrs_total)), collapse = ", "), "\n")
if (file.exists(f_cc)) cat("cross-root consistency: roots per plant found =",
                           paste(sort(unique(readRDS(f_cc)$n_roots_total)), collapse = ", "), "\n")

wall_min <- as.numeric(difftime(Sys.time(), overall_t0, units = "mins"))
if (MODE == "smoke" && n_datasets_total > 0) {
  # full run: 6 inputs, and 200 iterations x 5 plant levels + 1 = 1001 datasets per chunk
  sec_per_dataset <- 60 * cpu_min_total / n_datasets_total
  full_datasets   <- n_chunks_total * 6 * 1001
  cat(sprintf("\nTiming: %.1f s of one core per simulated dataset (%d datasets in %d chunks).\n",
              sec_per_dataset, as.integer(n_datasets_total), n_chunks_total))
  cat(sprintf("Rough projection for the full run (6 inputs, 200 iterations, 5 plant levels) on %d cores: about %.0f hours\n",
              N_CORES, sec_per_dataset * full_datasets / 3600 / N_CORES))
  cat("  halving ITERATIONS, or RR_SINGLETONS <- FALSE, each roughly halves that.\n")
}
cat(sprintf("\nAll done.  Wall time %.1f min\nresults: %s\n", wall_min, ALL_DIR))

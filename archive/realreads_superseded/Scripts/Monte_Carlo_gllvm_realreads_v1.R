# =============================================================================
# Monte_Carlo_gllvm_realreads_v1.R
#
# GLLVM habitat model on the PCR-level rows written by
# Monte_Carlo_Generation_realreads_v2.R, to show what fewer roots, fewer PCRs
# and PCR tags do to a model-based analysis.
#
# For every design that has PCR-level rows, at native depth and the full plant
# set, the same libraries are analysed two ways:
#
#   PCR tags used      one row per PCR
#   PCR tags not used  one row per root library (PCR rows summed within root)
#
# Model (as in fn_gllvm_habitat of Monte_Carlo_diagnostics.R): genus counts,
# negative binomial, ~ habitat, one latent variable, offset log(row total).
# Random row effects follow what the rows can support:
#   >= 2 rows per root and 2 roots per plant  ->  plant + root
#   >= 2 rows per plant otherwise             ->  plant
#   1 row per plant                           ->  none
# If the intended structure fails to fit, the next simpler one is tried and the
# structure actually used is recorded.
#
# Each fit is compared with the REFERENCE for the same input: 2 roots x 4 PCRs,
# PCR tags used, all plants (the point estimate of design d).
#
# OUTPUT  (<ROOT>/gllvm/)
#   fits/<job>.rds            one file per fit (re-running skips finished fits)
#   gllvm_coefficients.rds    every genus x habitat coefficient from every fit
#   gllvm_fit_log.csv         one row per fit: rows, genera, row effects, minutes
#   gllvm_vs_reference.csv    one row per fit x habitat term: agreement with the reference
#   gllvm_summary.csv         medians by design x tags x habitat term
#
# USAGE (from the repo root)
#   Rscript Scripts/Monte_Carlo_gllvm_realreads_v1.R smoke
#   Rscript Scripts/Monte_Carlo_gllvm_realreads_v1.R run
#     smoke : reads <ROOT>_smoke, one input, point estimate + 1 iteration;
#             prints minutes per fit and a projection for the full run
# =============================================================================

Sys.setenv(VECLIB_MAXIMUM_THREADS = "1", OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1")

# ---- USER PARAMETERS --------------------------------------------------------
ROOT            <- "Processed_data/MonteCarlo_realreads_v1"
DEPTH_LABEL     <- "depth_native"
GLLVM_ITERS     <- 20            # iterations per design (plus the point estimate)
TOP_N_GENERA    <- 100L          # most abundant genera modelled
MIN_PREVALENCE  <- 5L            # genus must occur in at least this many rows
MIN_TOTAL_COUNT <- 10L
TAXON_RANK      <- "Genus"
INPUTS_TO_RUN   <- NULL          # NULL = every input found
RULES_TO_RUN    <- c("a1", "d", "pool_1r_2p", "pool_1r_3p", "pool_1r_4p", "lpr_2r_2p", "lpr_2r_3p")
REFERENCE_RULE  <- "d"
NO_RANDOMNESS   <- c("d")        # designs with identical data in every full-plant iteration at native depth
ALPHA           <- 0.05          # after Benjamini-Hochberg within a fit and habitat term
FIT_TIMEOUT_MIN <- 120
N_CORES         <- 20L
# -----------------------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)
MODE <- if (length(args)) tolower(args[1]) else ""
if (!MODE %in% c("smoke", "run")) stop("usage: Rscript <this script> smoke|run")
if (nzchar(Sys.getenv("RR_OUTPUT_ROOT"))) ROOT         <- Sys.getenv("RR_OUTPUT_ROOT")
if (nzchar(Sys.getenv("RR_N_CORES")))     N_CORES      <- as.integer(Sys.getenv("RR_N_CORES"))
if (nzchar(Sys.getenv("RR_TOP_N")))       TOP_N_GENERA <- as.integer(Sys.getenv("RR_TOP_N"))
FULL_ITERS <- GLLVM_ITERS
if (MODE == "smoke") { ROOT <- paste0(ROOT, "_smoke"); GLLVM_ITERS <- 1; INPUTS_TO_RUN <- "fullps_nopool" }

suppressPackageStartupMessages({ library(phyloseq); library(dplyr) })
if (!requireNamespace("gllvm", quietly = TRUE)) stop("package gllvm is not installed: install.packages(\"gllvm\")")
suppressPackageStartupMessages(library(gllvm))
options(stringsAsFactors = FALSE, width = 220)

ALL_INPUTS <- c("fullps_nopool", "fullps_pool", "fullps_pspool",
                "fullps_nopool_withsoil", "fullps_pool_withsoil", "fullps_pspool_withsoil")
DESIGN <- c(a1 = "2 roots x 1 PCR each", d = "2 roots x 4 PCRs each",
            pool_1r_2p = "1 root x 2 PCRs", pool_1r_3p = "1 root x 3 PCRs", pool_1r_4p = "1 root x 4 PCRs",
            lpr_2r_2p = "2 roots x 2 PCRs each", lpr_2r_3p = "2 roots x 3 PCRs each")

MC_DIR  <- file.path(ROOT, DEPTH_LABEL)
OUT_DIR <- file.path(ROOT, "gllvm"); FIT_DIR <- file.path(OUT_DIR, "fits")
if (!dir.exists(MC_DIR)) stop("not found: ", MC_DIR)
dir.create(FIT_DIR, recursive = TRUE, showWarnings = FALSE)
if (MODE == "smoke") unlink(list.files(FIT_DIR, full.names = TRUE))

inputs <- if (is.null(INPUTS_TO_RUN)) ALL_INPUTS else INPUTS_TO_RUN
cat(sprintf("GLLVM on real-read designs   mode = %s   gllvm %s\n  source = %s\n  top %d genera, %d iteration(s) per design + point estimate, %d cores\n\n",
            MODE, as.character(packageVersion("gllvm")), MC_DIR, TOP_N_GENERA, GLLVM_ITERS, N_CORES))
overall_t0 <- Sys.time()

# ---- 1. pull the PCR-level rows out of the MC files as genus tables ----------
genus_table <- function(ps) {
  X  <- as(otu_table(ps), "matrix"); if (taxa_are_rows(ps)) X <- t(X)
  sd <- as(sample_data(ps), "data.frame")
  tt <- as(tax_table(ps), "matrix")
  if (!(TAXON_RANK %in% colnames(tt))) stop("rank ", TAXON_RANK, " not in tax_table")
  g  <- tt[colnames(X), TAXON_RANK]
  ok <- !is.na(g) & nzchar(g) & g != "unidentified"
  Y  <- t(rowsum(t(X[, ok, drop = FALSE]), g[ok]))
  storage.mode(Y) <- "numeric"
  list(Y = Y, meta = data.frame(plant_id = as.character(sd$Individual_ID), root_id = as.character(sd$root_id),
                                habitat = as.character(sd$habitat), row.names = rownames(X)))
}

jobs <- list()
cat("Reading PCR-level rows...\n")
for (inp in inputs) for (rl in RULES_TO_RUN) {
  f <- file.path(MC_DIR, sprintf("MC_%s_%s.rds", inp, rl))
  if (!file.exists(f)) next
  x  <- readRDS(f)
  np <- grep("^n_plants_", names(x), value = TRUE)
  np <- np[which.max(as.integer(sub("n_plants_", "", np)))]
  slots <- list()
  if (!is.null(x$point_estimate$iter_1$long)) slots[["point"]] <- x$point_estimate$iter_1$long
  if (!(rl %in% NO_RANDOMNESS) && length(np)) for (k in seq_len(GLLVM_ITERS)) {
    pl <- x[[np]][[sprintf("iter_%d", k)]]$long
    if (!is.null(pl)) slots[[sprintf("iter_%d", k)]] <- pl
  }
  for (sn in names(slots)) {
    gt <- genus_table(slots[[sn]])
    rows_per_root <- max(table(gt$meta$root_id))
    forms <- if (rows_per_root >= 2) c("used", "not used") else "used"   # 1 PCR per root: tags change nothing
    for (fm in forms) jobs[[length(jobs) + 1L]] <- list(
      id = sprintf("%s__%s__%s__%s", inp, rl, sn, sub(" ", "", fm)),
      input = inp, rule = rl, slot = sn, pcr_tags = fm, Y = gt$Y, meta = gt$meta)
  }
  cat(sprintf("  %-24s %-11s %d dataset(s) with PCR-level rows\n", inp, rl, length(slots)))
  rm(x, slots); invisible(gc())
}
if (!length(jobs)) stop("no PCR-level rows found under ", MC_DIR, " (was it generated with realreads_v2?)")
cat(sprintf("\n%d fits to run\n", length(jobs)))

# ---- 2. one fit --------------------------------------------------------------
fit_one <- function(job) {
  out_file <- file.path(FIT_DIR, paste0(job$id, ".rds"))
  if (file.exists(out_file)) return(invisible("skip"))
  t0 <- Sys.time()
  Y <- job$Y; meta <- job$meta
  if (job$pcr_tags == "not used") {                 # sum PCR rows within root
    Y <- rowsum(Y, meta$root_id)
    meta <- meta[match(rownames(Y), meta$root_id), , drop = FALSE]
  }
  keep <- (colSums(Y > 0) >= MIN_PREVALENCE) & (colSums(Y) >= MIN_TOTAL_COUNT)
  Y <- Y[, keep, drop = FALSE]
  if (ncol(Y) > TOP_N_GENERA) Y <- Y[, order(colSums(Y), decreasing = TRUE)[seq_len(TOP_N_GENERA)], drop = FALSE]
  rs <- rowSums(Y) > 0
  Y <- Y[rs, , drop = FALSE]; meta <- meta[rs, , drop = FALSE]
  meta$habitat <- factor(meta$habitat); meta$plant_id <- factor(meta$plant_id); meta$root_id <- factor(meta$root_id)
  log_row <- data.frame(id = job$id, input = job$input, rule = job$rule, design = unname(DESIGN[job$rule]),
                        pcr_tags = job$pcr_tags, slot = job$slot, n_rows = nrow(Y), n_plants = nlevels(meta$plant_id),
                        n_genera = ncol(Y), row_effects = NA_character_, status = "failed", minutes = NA_real_)
  res <- NULL
  if (ncol(Y) >= 2 && nrow(Y) >= 8 && nlevels(meta$habitat) >= 2) {
    rows_per_plant <- max(table(meta$plant_id)); rows_per_root <- max(table(meta$root_id))
    roots_per_plant <- max(tapply(as.character(meta$root_id), meta$plant_id, function(v) length(unique(v))))
    structures <- c(if (rows_per_root >= 2 && roots_per_plant >= 2) "plant + root",
                    if (rows_per_plant >= 2) "plant", "none")
    for (st in structures) {
      mod <- tryCatch({
        setTimeLimit(elapsed = FIT_TIMEOUT_MIN * 60, transient = TRUE)
        a <- list(y = Y, X = data.frame(habitat = meta$habitat), formula = ~ habitat,
                  family = "negative.binomial", num.lv = 1L, offset = log(rowSums(Y)), seed = 12345L)
        if (st == "plant + root") { a$studyDesign <- data.frame(plant_id = meta$plant_id, root_id = meta$root_id)
                                    a$row.eff <- ~ (1 | plant_id) + (1 | root_id) }
        if (st == "plant")        { a$studyDesign <- data.frame(plant_id = meta$plant_id)
                                    a$row.eff <- ~ (1 | plant_id) }
        do.call(gllvm::gllvm, a)
      }, error = function(e) NULL)
      setTimeLimit(elapsed = Inf)
      if (!is.null(mod) && !is.null(mod$params$Xcoef)) {
        est <- mod$params$Xcoef; se <- mod$sd$Xcoef
        res <- do.call(rbind, lapply(colnames(est), function(tm) {
          s <- if (!is.null(se)) se[, tm] else rep(NA_real_, nrow(est))
          z <- ifelse(is.na(s) | s <= 0, NA_real_, est[, tm] / s)
          data.frame(lineage = rownames(est), term = tm, estimate = est[, tm], se = s, z = z,
                     p = 2 * pnorm(-abs(z)), row.names = NULL)
        }))
        res$p_adj <- ave(res$p, res$term, FUN = function(v) p.adjust(v, "BH"))
        log_row$row_effects <- st; log_row$status <- "ok"
        break
      }
    }
  } else log_row$status <- "too little data"
  log_row$minutes <- round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 2)
  if (!is.null(res)) res <- cbind(log_row[rep(1, nrow(res)), c("id", "input", "rule", "design", "pcr_tags", "slot")], res)
  saveRDS(list(log = log_row, coef = res), paste0(out_file, ".tmp")); file.rename(paste0(out_file, ".tmp"), out_file)
  cat(sprintf("  [%s] %-58s rows=%d genera=%d effects=%s  %.1f min\n", log_row$status, job$id,
              log_row$n_rows, log_row$n_genera, log_row$row_effects, log_row$minutes))
  invisible("done")
}

# biggest jobs first
jobs <- jobs[order(-vapply(jobs, function(j) nrow(j$Y) * (j$pcr_tags == "used") + nrow(j$Y) / 4, 0))]
if (N_CORES > 1L) {
  invisible(parallel::mclapply(jobs, fit_one, mc.cores = N_CORES, mc.preschedule = FALSE))
} else invisible(lapply(jobs, fit_one))
# a lost worker leaves no file: redo those here, one at a time
left <- jobs[!file.exists(file.path(FIT_DIR, paste0(vapply(jobs, `[[`, "", "id"), ".rds")))]
if (length(left)) { cat(sprintf("\n%d fit(s) left no result; redoing one at a time\n", length(left))); invisible(lapply(left, fit_one)) }

# ---- 3. collect and compare with the reference -------------------------------
fits <- lapply(list.files(FIT_DIR, pattern = "\\.rds$", full.names = TRUE), readRDS)
fit_log <- bind_rows(lapply(fits, `[[`, "log"))
coefs   <- bind_rows(lapply(fits, `[[`, "coef"))
write.csv(fit_log[order(fit_log$input, fit_log$rule, fit_log$pcr_tags, fit_log$slot), ],
          file.path(OUT_DIR, "gllvm_fit_log.csv"), row.names = FALSE)
if (!nrow(coefs)) stop("no fit succeeded; see ", file.path(OUT_DIR, "gllvm_fit_log.csv"))
saveRDS(coefs, file.path(OUT_DIR, "gllvm_coefficients.rds"))

ref <- coefs[coefs$rule == REFERENCE_RULE & coefs$pcr_tags == "used" & coefs$slot == "point", ]
cmp <- bind_rows(lapply(split(coefs, coefs$id), function(d) {
  bind_rows(lapply(split(d, d$term), function(dt) {
    r <- ref[ref$input == dt$input[1] & ref$term == dt$term[1], ]
    base <- dt[1, c("id", "input", "rule", "design", "pcr_tags", "slot", "term")]
    base$n_genera <- nrow(dt); base$n_significant <- sum(dt$p_adj < ALPHA, na.rm = TRUE)
    if (!nrow(r)) return(base)
    m <- merge(dt[, c("lineage", "estimate", "se", "p_adj")], r[, c("lineage", "estimate", "se", "p_adj")],
               by = "lineage", suffixes = c("", "_ref"))
    s <- !is.na(m$p_adj) & m$p_adj < ALPHA; sr <- !is.na(m$p_adj_ref) & m$p_adj_ref < ALPHA
    base$genera_shared_with_ref  <- nrow(m)
    base$ref_significant         <- sum(sr)
    base$ref_significant_recovered <- sum(s & sr)
    base$significant_not_in_ref  <- sum(s & !sr)
    base$jaccard_significant     <- if (sum(s | sr)) sum(s & sr) / sum(s | sr) else NA_real_
    base$same_sign_among_ref_sig <- if (sum(sr)) mean(sign(m$estimate[sr]) == sign(m$estimate_ref[sr])) else NA_real_
    base$estimate_correlation    <- if (nrow(m) > 2) suppressWarnings(cor(m$estimate, m$estimate_ref)) else NA_real_
    base$se_ratio_to_ref         <- median(m$se / m$se_ref, na.rm = TRUE)
    base
  }))
}))
write.csv(cmp, file.path(OUT_DIR, "gllvm_vs_reference.csv"), row.names = FALSE)

num <- setdiff(names(cmp)[vapply(cmp, is.numeric, TRUE)], character())
summ <- cmp %>% group_by(design, pcr_tags, term) %>%
  summarise(n_fits = n(), across(all_of(num), ~ round(median(.x, na.rm = TRUE), 3)), .groups = "drop") %>%
  arrange(term, desc(design), desc(pcr_tags))
write.csv(summ, file.path(OUT_DIR, "gllvm_summary.csv"), row.names = FALSE)

cat("\nFits by design, tags and random row effects actually used:\n")
print(as.data.frame(fit_log %>% group_by(design, pcr_tags, row_effects, status) %>%
                      summarise(fits = n(), rows = median(n_rows), genera = median(n_genera),
                                median_minutes = median(minutes), .groups = "drop")), row.names = FALSE)
cat(sprintf("\nMedians by design (reference = %s, PCR tags used, all plants; alpha = %.2f after BH):\n", DESIGN[REFERENCE_RULE], ALPHA))
print(as.data.frame(summ[, intersect(c("design", "pcr_tags", "term", "n_fits", "n_significant", "ref_significant",
                                       "ref_significant_recovered", "significant_not_in_ref", "jaccard_significant",
                                       "same_sign_among_ref_sig", "estimate_correlation", "se_ratio_to_ref"), names(summ))]),
      row.names = FALSE)

if (MODE == "smoke") {
  ok <- fit_log[fit_log$status == "ok", ]
  per_design <- tapply(ok$minutes, paste(ok$rule, ok$pcr_tags), mean)
  n_inputs <- 6
  full_cpu_min <- sum(vapply(names(per_design), function(k) {
    rl <- strsplit(k, " ")[[1]][1]
    per_design[[k]] * n_inputs * (if (rl %in% NO_RANDOMNESS) 1 else (FULL_ITERS + 1))
  }, 0))
  cat(sprintf("\nRough projection for the full run (6 inputs, %d iterations) on %d cores: about %.1f hours\n",
              FULL_ITERS, N_CORES, full_cpu_min / 60 / N_CORES))
}
cat(sprintf("\nAll done.  Wall time %.1f min\nresults: %s\n",
            as.numeric(difftime(Sys.time(), overall_t0, units = "mins")), OUT_DIR))

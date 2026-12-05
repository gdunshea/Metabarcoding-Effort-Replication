# =============================================================================
# soil_patch.R
#
# Re-runs ONLY the soil_root_permanova and soil_alpha analyses on the
# withsoil chunks, updates the existing diagnostics chunk RDS files in place,
# then re-merges the top-level soil_*.rds output files.
#
# Why: the first Monte_Carlo_diagnostics.R run had a bug where soil functions
# received the root-only-prepped phyloseq (which has no soil samples after
# .prep_root_only).  Both functions returned NULL for every cell, producing
# soil_root_permanova = NULL and soil_alpha = NULL in the merged outputs.
# This patch fixes only those two slots, leaving every other analysis output
# untouched -- so we recover the soil contrasts without redoing the 23 hours
# of compute for everything else.
#
# Run from the repo root:
#   cd ~/data/glennsdata/Metabarcoding-replication
#   Rscript Scripts/soil_patch.R 2>&1 | tee log_soil_patch_$(date +%Y%m%d_%H%M).txt
# =============================================================================

Sys.setenv(VECLIB_MAXIMUM_THREADS = "1",
           OMP_NUM_THREADS        = "1",
           OPENBLAS_NUM_THREADS   = "1")

suppressPackageStartupMessages({
  library(phyloseq)
  library(vegan)
  library(dplyr)
})

# ---- Parameters -------------------------------------------------------------
MC_DIR        <- "Processed_data/MonteCarlo"
DIAG_DIR      <- "Processed_data/MonteCarlo/diagnostics"
CHUNKS_DIR    <- file.path(DIAG_DIR, "chunks")
PERMUTATIONS  <- 199
N_CORES       <- 20L

SINGLETON_SETTINGS <- c(FALSE, TRUE)

WITHSOIL_INPUTS <- c("fullps_nopool_withsoil",
                     "fullps_pool_withsoil",
                     "fullps_pspool_withsoil")
ALL_RULES <- c("a","a1","b","b1","c","c2","d",
               "pool_1r_2p","pool_1r_3p","pool_1r_4p","pool_2r_2p","pool_2r_3p",
               "lpr_2r_2p","lpr_2r_3p","lpr_2r_4p")

# ---- Helpers (transcribed from Monte_Carlo_diagnostics.R) -------------------

.hill_q012 <- function(x) {
  x <- x[x > 0]
  if (length(x) == 0) return(c(q0 = 0, q1 = 0, q2 = 0))
  p <- x / sum(x)
  c(q0 = length(p),
    q1 = exp(-sum(p * log(p))),
    q2 = 1 / sum(p^2))
}

fn_soil_root_permanova <- function(ps, perm = PERMUTATIONS) {
  tryCatch({
    sd <- as(sample_data(ps), "data.frame")
    if (!"root_rep_num" %in% names(sd)) return(NULL)
    if (!any(is.na(sd$root_rep_num))) return(NULL)

    sd$sample_type <- ifelse(is.na(sd$root_rep_num), "soil", "root")
    sample_data(ps) <- sample_data(sd)
    ps <- prune_taxa(taxa_sums(ps) > 0, ps)
    ps <- prune_samples(sample_sums(ps) > 0, ps)
    if (nsamples(ps) < 6) return(NULL)

    sd <- as(sample_data(ps), "data.frame")
    if (length(unique(sd$sample_type)) < 2) return(NULL)
    X <- as(otu_table(ps), "matrix"); if (taxa_are_rows(ps)) X <- t(X)
    d <- vegan::vegdist(X, method = "robust.aitchison")

    res <- vegan::adonis2(d ~ sample_type, data = sd,
                          by = "terms", permutations = perm)
    data.frame(term = rownames(res),
               Df = res$Df, R2 = res$R2,
               F_stat = res$`F`, p = res$`Pr(>F)`,
               stringsAsFactors = FALSE)
  }, error = function(e) NULL)
}

fn_soil_alpha <- function(ps) {
  tryCatch({
    sd <- as(sample_data(ps), "data.frame")
    if (!"root_rep_num" %in% names(sd)) return(NULL)
    soil_idx <- which(is.na(sd$root_rep_num))
    if (length(soil_idx) == 0) return(NULL)
    ps_soil <- prune_samples(rownames(sd)[soil_idx], ps)
    ps_soil <- prune_taxa(taxa_sums(ps_soil) > 0, ps_soil)
    ps_soil <- prune_samples(sample_sums(ps_soil) > 0, ps_soil)
    if (nsamples(ps_soil) == 0) return(NULL)
    sd <- as(sample_data(ps_soil), "data.frame")
    X  <- as(otu_table(ps_soil), "matrix"); if (taxa_are_rows(ps_soil)) X <- t(X)
    hills <- t(apply(X, 1, .hill_q012))
    depth <- rowSums(X)
    sd_match <- sd[match(rownames(X), rownames(sd)), , drop = FALSE]
    data.frame(
      sample_id     = rownames(X),
      Individual_ID = sd_match$Individual_ID,
      habitat       = as.character(sd_match$habitat),
      site          = as.character(sd_match$site),
      elevation     = sd_match$elevation,
      q0 = hills[, "q0"], q1 = hills[, "q1"], q2 = hills[, "q2"],
      read_depth    = depth,
      stringsAsFactors = FALSE)
  }, error = function(e) NULL)
}

# ---- Patch one chunk --------------------------------------------------------

patch_chunk <- function(input_name, rule_name) {
  t0 <- Sys.time()
  mc_file    <- file.path(MC_DIR,
                          sprintf("MC_%s_%s.rds", input_name, rule_name))
  chunk_file <- file.path(CHUNKS_DIR,
                          sprintf("chunk_%s_%s.rds", input_name, rule_name))

  if (!file.exists(mc_file))    return(list(skipped = TRUE, reason = "no_mc_file"))
  if (!file.exists(chunk_file)) return(list(skipped = TRUE, reason = "no_chunk_file"))

  res   <- readRDS(mc_file)
  chunk <- readRDS(chunk_file)

  soil_pm <- list()
  soil_al <- list()

  for (np in names(res)) for (it in names(res[[np]])) {
    pair <- res[[np]][[it]]
    ps_c <- pair$collapsed
    if (is.null(ps_c)) next

    for (sing in SINGLETON_SETTINGS) {
      # Singleton removal on the FULL phyloseq (keeps soil samples), not the
      # root-only-prepped one (which is what the bug in the main script did).
      ps_full <- if (sing) {
        ps_tmp <- prune_taxa(taxa_sums(ps_c) > 1L, ps_c)
        prune_samples(sample_sums(ps_tmp) > 0, ps_tmp)
      } else ps_c

      pm <- fn_soil_root_permanova(ps_full)
      al <- fn_soil_alpha(ps_full)

      np_int <- as.integer(sub("n_plants_", "", np))
      it_int <- as.integer(sub("iter_", "", it))

      if (!is.null(pm) && nrow(pm) > 0) {
        pm$n_plants           <- np_int
        pm$iter               <- it_int
        pm$family             <- NA_character_
        pm$singletons_removed <- sing
        soil_pm[[length(soil_pm) + 1L]] <- pm
      }
      if (!is.null(al) && nrow(al) > 0) {
        al$n_plants           <- np_int
        al$iter               <- it_int
        al$family             <- NA_character_
        al$singletons_removed <- sing
        soil_al[[length(soil_al) + 1L]] <- al
      }
    }
  }

  soil_pm_df <- if (length(soil_pm) > 0) dplyr::bind_rows(soil_pm) else NULL
  soil_al_df <- if (length(soil_al) > 0) dplyr::bind_rows(soil_al) else NULL

  if (!is.null(soil_pm_df)) {
    soil_pm_df$input <- input_name
    soil_pm_df$rule  <- rule_name
  }
  if (!is.null(soil_al_df)) {
    soil_al_df$input <- input_name
    soil_al_df$rule  <- rule_name
  }

  # Replace ONLY the soil slots in the existing chunk RDS; everything else stays.
  chunk$soil_root_permanova <- soil_pm_df
  chunk$soil_alpha          <- soil_al_df
  saveRDS(chunk, chunk_file)

  list(skipped   = FALSE,
       file      = chunk_file,
       n_pm_rows = if (is.null(soil_pm_df)) 0L else nrow(soil_pm_df),
       n_al_rows = if (is.null(soil_al_df)) 0L else nrow(soil_al_df),
       elapsed   = as.numeric(difftime(Sys.time(), t0, units = "mins")))
}

# ---- Run --------------------------------------------------------------------

chunks <- expand.grid(input = WITHSOIL_INPUTS, rule = ALL_RULES,
                      stringsAsFactors = FALSE)
chunks$mc_file <- file.path(MC_DIR,
                            sprintf("MC_%s_%s.rds", chunks$input, chunks$rule))
chunks <- chunks[file.exists(chunks$mc_file), , drop = FALSE]

cat(sprintf("Soil patch across %d withsoil (input, rule) chunks\n", nrow(chunks)))
cat(sprintf("  permutations = %d, N_CORES = %d\n\n", PERMUTATIONS, N_CORES))

run_one <- function(i) {
  out <- tryCatch(
    patch_chunk(chunks$input[i], chunks$rule[i]),
    error = function(e) list(skipped = FALSE, error = conditionMessage(e))
  )
  cat(sprintf("[%s] %-26s | %-10s  pm=%5s al=%5s  elapsed=%.2f min\n",
              if (isTRUE(out$skipped))       "skip"
              else if (!is.null(out$error))  "ERR "
              else                           "done",
              chunks$input[i], chunks$rule[i],
              if (!is.null(out$n_pm_rows)) out$n_pm_rows else "-",
              if (!is.null(out$n_al_rows)) out$n_al_rows else "-",
              if (!is.null(out$elapsed))   out$elapsed   else 0))
  if (!is.null(out$error)) cat(sprintf("        -> %s\n", out$error))
  out
}

t0 <- Sys.time()
if (N_CORES > 1L) {
  parallel::mclapply(seq_len(nrow(chunks)), run_one,
                     mc.cores       = N_CORES,
                     mc.preschedule = FALSE)
} else {
  for (i in seq_len(nrow(chunks))) run_one(i)
}
cat(sprintf("\nWall time: %.1f minutes\n",
            as.numeric(difftime(Sys.time(), t0, units = "mins"))))

# ---- Re-merge top-level soil_*.rds -----------------------------------------

cat("\nRe-merging soil slots into top-level RDS files...\n")
chunk_files <- list.files(CHUNKS_DIR, pattern = "^chunk_.*\\.rds$",
                          full.names = TRUE)

for (slot in c("soil_root_permanova", "soil_alpha")) {
  dfs <- lapply(chunk_files, function(f) readRDS(f)[[slot]])
  dfs <- dfs[!vapply(dfs, is.null, logical(1))]
  if (length(dfs) == 0) {
    cat(sprintf("  %-22s (none)\n", slot)); next
  }
  combined <- dplyr::bind_rows(dfs)
  out_path <- file.path(DIAG_DIR, sprintf("%s.rds", slot))
  saveRDS(combined, out_path)
  cat(sprintf("  %-22s %8d rows -> %s\n", slot, nrow(combined), out_path))
}

cat("\nSoil patch done.\n")

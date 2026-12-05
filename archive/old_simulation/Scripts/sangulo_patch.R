#!/usr/bin/env Rscript
# =============================================================================
# sangulo_patch.R
#
# Targeted recompute of ONLY the four Sangulo slots that changed:
#   centroid_turnover   (Sangulo 4.3, now habitat*site on per-sample centroid d)
#   hill_parallelism    (Sangulo 5.3, now habitat*site)
#   lineage_beta_reg    (Sangulo 6.1, now per-ORDER cross-gradient)
#   gllvm_habitat        (Sangulo Fig 4C, NEW slot)
#
# Every other slot (PERMANOVA, dbRDA, betadisper, ANOSIM, Mantel, NMDS, alpha,
# gamma, gamma_asymp, indicator, betadiv_baselga, centroid_lm, unifrac, soil_*,
# cwr, ccr, dropped) is byte-for-byte identical to the existing run, so this
# patch leaves those chunk slots untouched and only overwrites the four above.
#
# This mirrors the soil_patch.R approach used earlier: load each existing
# chunk RDS, recompute the affected functions across all (n_plants, iter),
# replace only those slots, re-save the chunk, then re-merge ONLY the four
# affected top-level slot files.
#
# RUNTIME: the lm-based slots (centroid/hill/lineage) are cheap (~15 min total
# across all chunks).  gllvm_habitat dominates: ~10,800 fits (9 long-form rules
# x 6 inputs x 200 iter x 1 plant-level) at ~20s each => ~3 hours at N_CORES=20.
# Set RUN_GLLVM <- FALSE below to skip GLLVM and finish in ~15 min.
#
# USAGE (from the repo root on astbury):
#   Rscript sangulo_patch.R
# =============================================================================

# ---- 1. Source the corrected diagnostics in DEFINE_ONLY mode ----------------
# This loads every function + helper + config (FAMILIES, SINGLETON_SETTINGS,
# prep_bundle, .prep_root_only, .remove_singletons, fn_centroid_turnover,
# fn_hill_parallelism, fn_lineage_beta_regression, fn_gllvm_habitat, ...)
# without triggering the chunk loop or merge.
DEFINE_ONLY <- TRUE
source("Monte_Carlo_diagnostics.R")

# ---- 2. Patch configuration -------------------------------------------------
# Inherit MC_DIR, OUTPUT_DIR, CHUNKS_DIR, FAMILIES, SINGLETON_SETTINGS,
# GLLVM_NPLANTS_MIN, RUN_GLLVM, ALL_INPUTS, ALL_RULES from the sourced file.
PATCH_SLOTS <- c("centroid_turnover", "hill_parallelism",
                 "lineage_beta_reg", "gllvm_habitat")

cat("=== sangulo_patch.R ===\n")
cat(sprintf("  MC_DIR     = %s\n", MC_DIR))
cat(sprintf("  CHUNKS_DIR = %s\n", CHUNKS_DIR))
cat(sprintf("  N_CORES    = %d\n", N_CORES))
cat(sprintf("  RUN_GLLVM  = %s (n_plants >= %d)\n", RUN_GLLVM, GLLVM_NPLANTS_MIN))
cat(sprintf("  patching slots: %s\n\n", paste(PATCH_SLOTS, collapse = ", ")))

# ---- 3. Per-chunk recompute -------------------------------------------------
patch_one_chunk <- function(input_name, rule_name) {
  chunk_file <- file.path(CHUNKS_DIR,
                          sprintf("chunk_%s_%s.rds", input_name, rule_name))
  mc_file    <- file.path(MC_DIR,
                          sprintf("MC_%s_%s.rds", input_name, rule_name))
  if (!file.exists(chunk_file)) {
    return(list(skipped = TRUE, reason = "no_chunk"))
  }
  if (!file.exists(mc_file)) {
    return(list(skipped = TRUE, reason = "no_mc_input"))
  }

  t0    <- Sys.time()
  chunk <- readRDS(chunk_file)
  res   <- readRDS(mc_file)

  # Fresh collectors for only the patched slots.
  collect <- setNames(vector("list", length(PATCH_SLOTS)), PATCH_SLOTS)
  for (s in PATCH_SLOTS) collect[[s]] <- list()

  add <- function(slot, df, np, it, family = NA_character_,
                  singletons_removed = NA) {
    if (is.null(df) || nrow(df) == 0) return()
    df$n_plants           <- as.integer(sub("n_plants_", "", np))
    df$iter               <- as.integer(sub("iter_", "", it))
    df$family             <- family
    df$singletons_removed <- singletons_removed
    collect[[slot]][[length(collect[[slot]]) + 1L]] <<- df
  }

  for (np in names(res)) for (it in names(res[[np]])) {
    pair <- res[[np]][[it]]
    ps_c <- pair$collapsed
    if (is.null(ps_c)) next

    # ---- centroid_turnover: community-level, family x singleton (4 combos) --
    for (family in FAMILIES) {
      for (sing in SINGLETON_SETTINGS) {
        bundle <- prep_bundle(ps_c, family = family, singletons_removed = sing)
        add("centroid_turnover", fn_centroid_turnover(bundle),
            np, it, family, sing)
      }
    }

    # ---- hill_parallelism + lineage_beta_reg: singleton-only (2 combos) -----
    for (sing in SINGLETON_SETTINGS) {
      ps_sing <- if (sing) .remove_singletons(.prep_root_only(ps_c))
                 else      .prep_root_only(ps_c)
      add("hill_parallelism", fn_hill_parallelism(ps_sing),
          np, it, NA_character_, sing)
      add("lineage_beta_reg", fn_lineage_beta_regression(ps_sing),
          np, it, NA_character_, sing)
    }

    # ---- gllvm_habitat: long-form rules only, gated to n_plants level -------
    if (RUN_GLLVM &&
        !is.null(pair$long) &&
        as.integer(sub("n_plants_", "", np)) >= GLLVM_NPLANTS_MIN) {
      add("gllvm_habitat", fn_gllvm_habitat(pair$long), np, it)
    }
  }

  # Bind each patched slot and overwrite it in the existing chunk object.
  # CRITICAL: stamp the chunk identity (input + rule) onto each row, matching
  # what process_chunk() does at the end of its function body.  Without this,
  # the top-level merge produces frames without `rule` / `input` columns and
  # the summarise script's left_join on those columns fails.
  for (s in PATCH_SLOTS) {
    if (length(collect[[s]]) > 0) {
      df <- dplyr::bind_rows(collect[[s]])
      df$input    <- input_name
      df$rule     <- rule_name
      chunk[[s]]  <- df
    } else {
      chunk[[s]] <- NULL   # e.g. gllvm for non-long-form rules
    }
  }

  saveRDS(chunk, chunk_file)
  list(skipped = FALSE,
       elapsed = as.numeric(difftime(Sys.time(), t0, units = "mins")),
       rows = vapply(PATCH_SLOTS,
                     function(s) if (is.null(chunk[[s]])) 0L else nrow(chunk[[s]]),
                     integer(1)))
}

inputs <- ALL_INPUTS
rules  <- ALL_RULES
chunks <- expand.grid(input = inputs, rule = rules, stringsAsFactors = FALSE)
chunks$chunk_file <- file.path(CHUNKS_DIR,
                               sprintf("chunk_%s_%s.rds", chunks$input, chunks$rule))
chunks <- chunks[file.exists(chunks$chunk_file), , drop = FALSE]
cat(sprintf("Patching %d existing chunk files...\n\n", nrow(chunks)))

run_one <- function(i) {
  out <- tryCatch(
    patch_one_chunk(chunks$input[i], chunks$rule[i]),
    error = function(e) list(skipped = FALSE, error = conditionMessage(e))
  )
  tag <- if (isTRUE(out$skipped)) "skip"
         else if (!is.null(out$error)) "ERR "
         else "done"
  cat(sprintf("[%s] %-26s | %-10s  elapsed=%.2f min\n",
              tag, chunks$input[i], chunks$rule[i],
              if (!is.null(out$elapsed)) out$elapsed else 0))
  if (!is.null(out$error)) cat(sprintf("        -> %s\n", out$error))
  out
}

t0 <- Sys.time()
if (N_CORES > 1L) {
  parallel::mclapply(seq_len(nrow(chunks)), run_one,
                     mc.cores = N_CORES, mc.preschedule = FALSE)
} else {
  for (i in seq_len(nrow(chunks))) run_one(i)
}
cat(sprintf("\nChunk patch wall time: %.1f minutes\n",
            as.numeric(difftime(Sys.time(), t0, units = "mins"))))

# ---- 4. Re-merge ONLY the four affected top-level slot files ----------------
cat("\nRe-merging patched slots into final result frames...\n")
chunk_files <- list.files(CHUNKS_DIR, pattern = "^chunk_.*\\.rds$",
                          full.names = TRUE)
all_chunks  <- lapply(chunk_files, readRDS)

for (slot in PATCH_SLOTS) {
  dfs <- lapply(all_chunks, function(x) x[[slot]])
  dfs <- dfs[!vapply(dfs, is.null, logical(1))]
  if (length(dfs) == 0) {
    cat(sprintf("  %-24s (none)\n", slot)); next
  }
  combined <- dplyr::bind_rows(dfs)
  out_path <- file.path(OUTPUT_DIR, sprintf("%s.rds", slot))
  saveRDS(combined, out_path)
  cat(sprintf("  %-24s %8d rows -> %s\n", slot, nrow(combined), out_path))
}

cat("\nPatch complete. Now rerun Monte_Carlo_summarise.R to regenerate the\n")
cat("Section 13-16 tables and figures.\n")

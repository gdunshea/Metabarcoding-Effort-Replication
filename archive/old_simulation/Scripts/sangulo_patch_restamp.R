#!/usr/bin/env Rscript
# =============================================================================
# sangulo_patch_restamp.R
#
# Fixes the missing `rule` and `input` columns on the four slots that
# sangulo_patch.R overwrote.  The recomputed dataframes are numerically
# correct but were saved without the chunk-identity stamping that the
# original process_chunk() applies as its final step.  This script:
#   1. Iterates over every chunk_<input>_<rule>.rds in CHUNKS_DIR.
#   2. For each of the 4 patched slots that exists in the chunk, attaches
#      df$input and df$rule from the filename.
#   3. Re-saves the chunk.
#   4. Re-merges the four top-level slot files at OUTPUT_DIR.
#
# No recomputation; runtime ~30 seconds.
# =============================================================================

suppressPackageStartupMessages(library(dplyr))

MC_DIR     <- "Processed_data/MonteCarlo"
OUTPUT_DIR <- "Processed_data/MonteCarlo/diagnostics"
CHUNKS_DIR <- file.path(OUTPUT_DIR, "chunks")

PATCH_SLOTS <- c("centroid_turnover", "hill_parallelism",
                 "lineage_beta_reg", "gllvm_habitat")

chunk_files <- list.files(CHUNKS_DIR, pattern = "^chunk_.*\\.rds$",
                          full.names = TRUE)
cat(sprintf("Re-stamping %d chunk files for %d slots\n\n",
            length(chunk_files), length(PATCH_SLOTS)))

# Parse input + rule from filename: chunk_<input>_<rule>.rds
# The input names contain underscores (fullps_nopool, fullps_pool_withsoil, ...)
# so we anchor on the known ALL_RULES list to disambiguate the rule suffix.
ALL_RULES <- c("a","a1","b","b1","c","c2","d",
               "pool_1r_2p","pool_1r_3p","pool_1r_4p",
               "pool_2r_2p","pool_2r_3p",
               "lpr_2r_2p","lpr_2r_3p","lpr_2r_4p")
# Match longer rules first so "pool_1r_2p" doesn't match as "p".
ALL_RULES <- ALL_RULES[order(-nchar(ALL_RULES))]

parse_chunk_id <- function(path) {
  base <- sub("\\.rds$", "", basename(path))
  base <- sub("^chunk_", "", base)
  for (r in ALL_RULES) {
    suffix <- paste0("_", r)
    if (endsWith(base, suffix)) {
      input <- substr(base, 1L, nchar(base) - nchar(suffix))
      return(list(input = input, rule = r))
    }
  }
  stop("Could not parse rule from chunk filename: ", path)
}

n_stamped <- 0L
for (cf in chunk_files) {
  id <- parse_chunk_id(cf)
  chunk <- readRDS(cf)
  changed <- FALSE
  for (s in PATCH_SLOTS) {
    if (is.null(chunk[[s]]) || nrow(chunk[[s]]) == 0L) next
    if (is.null(chunk[[s]]$input) || is.null(chunk[[s]]$rule)) {
      chunk[[s]]$input <- id$input
      chunk[[s]]$rule  <- id$rule
      changed <- TRUE
    }
  }
  if (changed) {
    saveRDS(chunk, cf)
    n_stamped <- n_stamped + 1L
  }
}
cat(sprintf("Re-stamped %d chunk files.\n\n", n_stamped))

# Re-merge the four affected top-level slot files.
cat("Re-merging patched slots...\n")
all_chunks <- lapply(chunk_files, readRDS)
for (slot in PATCH_SLOTS) {
  dfs <- lapply(all_chunks, function(x) x[[slot]])
  dfs <- dfs[!vapply(dfs, is.null, logical(1))]
  if (length(dfs) == 0L) {
    cat(sprintf("  %-24s (none)\n", slot)); next
  }
  combined <- dplyr::bind_rows(dfs)
  out_path <- file.path(OUTPUT_DIR, sprintf("%s.rds", slot))
  saveRDS(combined, out_path)
  cat(sprintf("  %-24s %8d rows -> %s\n", slot, nrow(combined), out_path))
}

cat("\nDone. Re-run Monte_Carlo_summarise.R now.\n")

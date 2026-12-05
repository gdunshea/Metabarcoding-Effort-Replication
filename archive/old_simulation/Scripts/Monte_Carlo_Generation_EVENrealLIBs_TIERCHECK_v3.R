# =============================================================================
# Monte_Carlo_Generation_EVENrealLIBs_TIERCHECK_v3.R
#
# Same instrumentation pattern as the v2 tier check, but using v3's
# per-library Chao1 extrapolation.  Validates that the hierarchical-tier
# OTU-identity sampling is firing in the expected proportions, and reports
# total new OTUs added (which should be MUCH smaller than v2's ~290k).
#
# USAGE (from repo root):
#   Rscript Scripts/Monte_Carlo_Generation_EVENrealLIBs_TIERCHECK_v3.R
# =============================================================================

ITERATIONS              <- 5
N_PLANTS_RANGE          <- 5
BOOTSTRAP_AT_FULL       <- TRUE
INPUT_DIR               <- "Processed_data"
OUTPUT_DIR              <- "Processed_data/MonteCarlo_evenLibs_TIERCHECK_v3"
CHAO1_REFERENCE_INPUT   <- "fullps_pool.rds"
SEED                    <- 42
SKIP_EXISTING           <- FALSE
N_CORES                 <- 1L
TEST_INPUTS             <- "fullps_nopool"
TEST_RULES              <- c("a", "lpr_2r_4p", "d")

suppressPackageStartupMessages({
  library(phyloseq); library(dplyr); library(vegan)
})
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

main_path <- "Scripts/Monte_Carlo_Generation_EVENrealLIBs_v3.R"
src <- readLines(main_path)
main_start <- grep("^# ---- Main run", src)[1]
param_start <- grep("^# ---- USER PARAMETERS", src)[1]
param_end   <- grep("^# ----------------+ *$", src)
param_end   <- param_end[param_end > param_start][1]
src_defs <- src[c(seq(1, param_start - 1L),
                  seq(param_end + 1L, main_start - 1L))]
con <- textConnection(src_defs)
src_text <- paste(readLines(con), collapse = "\n"); close(con)
eval(parse(text = src_text), envir = globalenv())

# ---- Instrumentation ------------------------------------------------------
TIER_COUNTER <- new.env(parent = emptyenv())
TIER_COUNTER$current_rule <- NA_character_
TIER_COUNTER$rules <- list()

reset_tier_counter <- function(rule_name) {
  TIER_COUNTER$current_rule <- rule_name
  if (is.null(TIER_COUNTER$rules[[rule_name]])) {
    TIER_COUNTER$rules[[rule_name]] <- list(
      t1 = 0L, t2 = 0L, t3 = 0L, global = 0L,
      libs_with_extrap = 0L, libs_no_extrap = 0L,
      total_new_otus = 0L
    )
  }
}

bump <- function(field, k = 1L) {
  rn <- TIER_COUNTER$current_rule
  TIER_COUNTER$rules[[rn]][[field]] <- TIER_COUNTER$rules[[rn]][[field]] + k
}

extrapolate_library <- function(counts, target_D,
                                 lib_pcr_ids, plant_id, root_ids,
                                 site, habitat,
                                 otu_full, root_meta, chao1_ref,
                                 global_abundance) {
  native_D <- as.integer(sum(counts))
  if (native_D <= 0L || target_D <= native_D) {
    if (target_D < native_D) {
      return(as.integer(suppressWarnings(
        vegan::rrarefy(matrix(counts, nrow = 1L), sample = target_D)
      )[1, ]))
    }
    bump("libs_no_extrap")
    return(as.integer(counts))
  }
  extra_reads <- target_D - native_D
  already_in_lib <- which(counts > 0L)
  n_new <- draw_n_new(lib_pcr_ids, chao1_ref, extra_reads,
                       length(already_in_lib))
  bump("libs_with_extrap")
  bump("total_new_otus", n_new)

  pick_tier <- function(tier_pcr_ids, excluded_otus) {
    tier_pcr_ids <- intersect(tier_pcr_ids, rownames(otu_full))
    if (length(tier_pcr_ids) == 0L) return(list(candidates = integer(),
                                                 weights = numeric()))
    tier_otu <- if (length(tier_pcr_ids) == 1L)
      otu_full[tier_pcr_ids, , drop = TRUE]
    else
      colSums(otu_full[tier_pcr_ids, , drop = FALSE])
    candidates <- setdiff(which(tier_otu > 0L), excluded_otus)
    list(candidates = candidates, weights = tier_otu[candidates])
  }

  t1 <- pick_tier(
    root_meta$pcr_sample_id[root_meta$root_id %in% root_ids &
                             !(root_meta$pcr_sample_id %in% lib_pcr_ids)],
    already_in_lib)
  t2 <- pick_tier(
    root_meta$pcr_sample_id[root_meta$plant_id == plant_id &
                             !(root_meta$pcr_sample_id %in% lib_pcr_ids)],
    c(already_in_lib, t1$candidates))
  t3 <- pick_tier(
    root_meta$pcr_sample_id[root_meta$site == site &
                             root_meta$habitat == habitat &
                             root_meta$plant_id != plant_id],
    c(already_in_lib, t1$candidates, t2$candidates))

  new_otus <- integer(); remaining <- n_new
  for (tier_name in c("t1", "t2", "t3")) {
    if (remaining == 0L) break
    tier <- get(tier_name)
    pool <- tier$candidates
    if (length(pool) == 0L) next
    take <- min(remaining, length(pool))
    drawn <- if (take == length(pool)) pool else
      sample(pool, take, prob = pmax(tier$weights, .Machine$double.eps),
              replace = FALSE)
    new_otus <- c(new_otus, drawn)
    bump(tier_name, length(drawn))
    remaining <- remaining - take
  }
  if (remaining > 0L) {
    global_pool <- setdiff(seq_along(counts), c(already_in_lib, new_otus))
    if (length(global_pool) > 0L) {
      take <- min(remaining, length(global_pool))
      drawn <- sample(global_pool, take,
                       prob = pmax(global_abundance[global_pool],
                                   .Machine$double.eps),
                       replace = FALSE)
      new_otus <- c(new_otus, drawn)
      bump("global", length(drawn))
    }
  }
  counts <- as.integer(counts)
  if (length(new_otus) > 0L) counts[new_otus] <- 1L
  reads_left <- extra_reads - length(new_otus)
  if (reads_left > 0L && length(already_in_lib) > 0L) {
    add <- as.integer(rmultinom(
      1, reads_left,
      counts[already_in_lib] / sum(counts[already_in_lib])
    )[, 1])
    counts[already_in_lib] <- counts[already_in_lib] + add
  }
  counts
}

# ---- Run ------------------------------------------------------------------
cat("=== TIER-FIRING SANITY CHECK (v3 with Chao1) ===\n\n")

cat("Building Chao1 reference...\n")
ref_path <- file.path(INPUT_DIR, CHAO1_REFERENCE_INPUT)
ref_ps   <- readRDS(ref_path)
ref_sd   <- as(sample_data(ref_ps), "data.frame")
ref_is_root <- !is.na(ref_sd$root_rep_num)
ref_otu <- as(otu_table(ref_ps), "matrix")
if (taxa_are_rows(ref_ps)) ref_otu <- t(ref_otu)
ref_otu <- ref_otu[ref_is_root, , drop = FALSE]
chao1_ref_global <- build_chao1_reference(ref_otu)

cat("\nLoading input...\n")
inputs_data <- lapply(setNames(TEST_INPUTS, TEST_INPUTS),
                      function(n) load_input(n, chao1_ref_global))

cat("\nRunning each rule with instrumented extrapolation...\n")
for (rn in TEST_RULES) for (inp in TEST_INPUTS) {
  reset_tier_counter(rn)
  cat(sprintf("  -> %s | %s ...", inp, rn))
  r <- suppressWarnings(process_combo(inp, rn, inputs_data))
  cat(sprintf("  [%s]\n", r$status))
}

cat("\n=== Tier-firing proportions per rule ===\n\n")
for (rn in TEST_RULES) {
  tc <- TIER_COUNTER$rules[[rn]]
  if (is.null(tc)) { cat(sprintf("[%s] NO DATA\n", rn)); next }
  total_otus <- tc$t1 + tc$t2 + tc$t3 + tc$global
  total_libs <- tc$libs_with_extrap + tc$libs_no_extrap
  cat(sprintf("--- Rule: %s ---\n", rn))
  cat(sprintf("  libraries processed: %d\n", total_libs))
  cat(sprintf("    extrapolated (target > native): %d (%.0f%%)\n",
              tc$libs_with_extrap,
              100 * tc$libs_with_extrap / max(total_libs, 1L)))
  cat(sprintf("    no extrap (target <= native)  : %d (%.0f%%)\n",
              tc$libs_no_extrap,
              100 * tc$libs_no_extrap / max(total_libs, 1L)))
  cat(sprintf("  total new OTUs added: %d\n", tc$total_new_otus))
  cat(sprintf("  new OTUs/extrap library (median proxy): %.1f\n",
              tc$total_new_otus / max(tc$libs_with_extrap, 1L)))
  if (total_otus > 0L) {
    cat(sprintf("  tier breakdown of new-OTU sources:\n"))
    cat(sprintf("    Tier 1 (other PCRs same root)   : %5d  (%5.1f%%)\n",
                tc$t1, 100 * tc$t1 / total_otus))
    cat(sprintf("    Tier 2 (other roots same plant) : %5d  (%5.1f%%)\n",
                tc$t2, 100 * tc$t2 / total_otus))
    cat(sprintf("    Tier 3 (other plants same loc)  : %5d  (%5.1f%%)\n",
                tc$t3, 100 * tc$t3 / total_otus))
    cat(sprintf("    Global fallback                 : %5d  (%5.1f%%)\n",
                tc$global, 100 * tc$global / total_otus))
  }
  cat("\n")
}

cat("Expected with v3:\n")
cat("  Total new OTUs much smaller than v2 (Chao1 gap median ~18 vs 150).\n")
cat("  Tier hierarchy: Tier 1 should dominate when material available.\n")
cat("  lpr_2r_4p: Tier 1 should still be 0% (root pool exhausts root PCRs).\n")

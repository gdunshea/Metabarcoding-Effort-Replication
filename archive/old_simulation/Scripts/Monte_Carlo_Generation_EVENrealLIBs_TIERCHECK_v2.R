# =============================================================================
# Monte_Carlo_Generation_EVENrealLIBs_TIERCHECK_v2.R
#
# Sanity check that the hierarchical-tier sampling in v2's extrapolate_library
# fires in the expected proportions for each rule:
#
#   - Rule `a` (1 root x 1 PCR per plant):
#       Tier 1 should supply most new OTUs (3 other PCRs from the same root
#       are available).  Tier 2 supplies the rest from the un-selected root's
#       4 PCRs.  Tier 3 rarely fires.
#
#   - Rule `lpr_2r_4p` (2 roots x 4 PCRs each, pooled per root):
#       Tier 1 is EMPTY because the library already contains all 4 PCRs from
#       its root.  All new OTUs come from tier 2 (the other root's PCRs) and
#       tier 3 (other plants in same site x habitat).
#
#   - Rule `d` (2 roots x 4 PCRs, each indexed individually):
#       The library = 1 PCR, so tier 1 has 3 candidates (the other 3 PCRs
#       from the same root) and tier 2 has 4 candidates (the other root).
#       Tier 1 should dominate.
#
# This script source()s the v2 file but REPLACES extrapolate_library with an
# instrumented version that records tier counts in a global counter.  Runs
# 1 input x 3 rules x n_plants=5 x 5 iterations, then prints per-rule tier
# proportions.
#
# Expected runtime: ~1-2 minutes
#
# USAGE (from repo root):
#   Rscript Scripts/Monte_Carlo_Generation_EVENrealLIBs_TIERCHECK_v2.R
# =============================================================================

# ---- Overrides ---------------------------------------------------------------
ITERATIONS              <- 5
N_PLANTS_RANGE          <- 5
BOOTSTRAP_AT_FULL       <- TRUE
INPUT_DIR               <- "Processed_data"
OUTPUT_DIR              <- "Processed_data/MonteCarlo_evenLibs_TIERCHECK_v2"
SEED                    <- 42
SKIP_EXISTING           <- FALSE
N_CORES                 <- 1L
N_TOP_PCRS_FOR_CURVE    <- 10L
ACCUM_GRID_POINTS       <- 25L
TEST_INPUTS             <- "fullps_nopool"
TEST_RULES              <- c("a", "lpr_2r_4p", "d")
# -----------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(phyloseq); library(dplyr); library(vegan)
})
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

# Source the v2 functions
main_path <- "Scripts/Monte_Carlo_Generation_EVENrealLIBs_v2.R"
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

# ---- INSTRUMENTED extrapolate_library --------------------------------------
# Same as v2 but records per-tier OTU contributions in a global counter
# keyed by the current rule_name (set by the wrapper below).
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
                                 otu_full, root_meta, accum_curve,
                                 global_abundance) {
  native_D <- as.integer(sum(counts))
  if (native_D <= 0L || target_D <= native_D) {
    if (target_D < native_D) {
      return(as.integer(vegan::rrarefy(matrix(counts, nrow = 1L),
                                        sample = target_D)[1, ]))
    }
    bump("libs_no_extrap")
    return(as.integer(counts))
  }

  extra_reads <- target_D - native_D
  expected <- expected_new_otus(accum_curve, native_D, target_D)
  n_new <- max(0L, as.integer(round(rnorm(1, expected$mean, expected$sd))))
  n_new <- min(n_new, extra_reads)
  bump("libs_with_extrap")
  bump("total_new_otus", n_new)
  already_in_lib <- which(counts > 0L)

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

  new_otus <- integer()
  remaining <- n_new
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
    bump(tier_name, length(drawn))     # <-- instrumentation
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
      bump("global", length(drawn))    # <-- instrumentation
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

# ---- Run ----------------------------------------------------------------
cat("=== TIER-FIRING SANITY CHECK ===\n\n")

cat("Loading input + accumulation curve...\n")
inputs_data <- lapply(setNames(TEST_INPUTS, TEST_INPUTS), load_input)

cat("\nRunning each rule with instrumented extrapolation...\n")
for (rn in TEST_RULES) for (inp in TEST_INPUTS) {
  reset_tier_counter(rn)
  cat(sprintf("  -> %s | %s ...", inp, rn))
  r <- suppressWarnings(process_combo(inp, rn, inputs_data))
  cat(sprintf("  [%s]\n", r$status))
}

# ---- Report -------------------------------------------------------------
cat("\n=== Tier-firing proportions per rule ===\n\n")
for (rn in TEST_RULES) {
  tc <- TIER_COUNTER$rules[[rn]]
  if (is.null(tc)) { cat(sprintf("[%s] NO DATA\n", rn)); next }
  total_otus <- tc$t1 + tc$t2 + tc$t3 + tc$global
  total_libs <- tc$libs_with_extrap + tc$libs_no_extrap
  cat(sprintf("--- Rule: %s ---\n", rn))
  cat(sprintf("  libraries processed (n=%d total):\n", total_libs))
  cat(sprintf("    extrapolated (target > native) : %d (%.0f%%)\n",
              tc$libs_with_extrap,
              100 * tc$libs_with_extrap / max(total_libs, 1L)))
  cat(sprintf("    no extrap (target <= native)   : %d (%.0f%%)\n",
              tc$libs_no_extrap,
              100 * tc$libs_no_extrap / max(total_libs, 1L)))
  cat(sprintf("  total new OTUs added (across all libs): %d\n",
              tc$total_new_otus))
  if (total_otus > 0L) {
    cat(sprintf("  tier breakdown of new-OTU sources:\n"))
    cat(sprintf("    Tier 1 (other PCRs same root)   : %6d  (%5.1f%%)\n",
                tc$t1, 100 * tc$t1 / total_otus))
    cat(sprintf("    Tier 2 (other roots same plant) : %6d  (%5.1f%%)\n",
                tc$t2, 100 * tc$t2 / total_otus))
    cat(sprintf("    Tier 3 (other plants same loc)  : %6d  (%5.1f%%)\n",
                tc$t3, 100 * tc$t3 / total_otus))
    cat(sprintf("    Global fallback                 : %6d  (%5.1f%%)\n",
                tc$global, 100 * tc$global / total_otus))
  } else {
    cat("  (no new OTUs needed -- all libs sequenced at or above target)\n")
  }
  cat("\n")
}

cat("Expected pattern:\n")
cat("  - rule `a`         : T1 dominates (3 other PCRs same root available),\n")
cat("                       T2 supplies the rest, T3 rare\n")
cat("  - rule `lpr_2r_4p` : T1 = 0 (root pool already includes all 4 PCRs);\n")
cat("                       T2 + T3 do the work\n")
cat("  - rule `d`         : T1 dominates (3 same-root PCRs not in this lib),\n")
cat("                       T2 supplies the rest\n")

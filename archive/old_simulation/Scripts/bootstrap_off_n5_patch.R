# =============================================================================
# bootstrap_off_n5_patch.R
#
# Targeted patch for the v3 Monte Carlo output.  For each existing
# MC_<input>_<rule>.rds file in Processed_data/MonteCarlo_evenLibs_v3/:
#
#   - Keep n_plants_1 through n_plants_4 slots unchanged (they were already
#     generated under sampling-without-replacement -- honest biological
#     variance -- and don't need to be redone).
#
#   - REPLACE n_plants_5 slot with 200 fresh iterations under
#     BOOTSTRAP_AT_FULL = FALSE (all 60 unique plants per iteration; iteration
#     variance comes from PCR selection + budget draws + Chao1 stochastic
#     extrapolation, not from resampling-with-replacement of plants).
#
#   - ADD a new point_estimate slot with 1 fully deterministic iteration
#     (median budget, deterministic PCR selection, mean Chao1 gap, top-weight
#     tier sampling, proportional read allocation) -- gives a single
#     reproducible p-value per rule per test, directly comparable to the
#     paper's single-p-value analyses on the same real data.
#
# Sources Monte_Carlo_Generation_EVENrealLIBs_v3.R with DEFINE_ONLY = TRUE so
# all function definitions and configuration load, but the main run block
# is skipped.
#
# Rerunning diagnostics from scratch on the patched files is required (the
# n_plants_5 rows shift and a new point_estimate slot is added).
# =============================================================================

MC_DIR      <- "Processed_data/MonteCarlo_evenLibs_v3"
N_CORES     <- 10L
GENERATION_SCRIPT <- "Scripts/Monte_Carlo_Generation_EVENrealLIBs_v3.R"

# ---- Source master Generation with DEFINE_ONLY guard ------------------------
DEFINE_ONLY <- TRUE
source(GENERATION_SCRIPT, local = FALSE)
# BOOTSTRAP_AT_FULL and INCLUDE_POINT_ESTIMATE are now defined in the master
# and default to FALSE and TRUE respectively.  We force them here so the
# patch behaviour is explicit regardless of what the master's config says.
BOOTSTRAP_AT_FULL      <- FALSE
INCLUDE_POINT_ESTIMATE <- TRUE

cat("bootstrap_off_n5_patch: regenerating n_plants_5 + point_estimate\n")
cat(sprintf("  MC dir              = %s\n", MC_DIR))
cat(sprintf("  BOOTSTRAP_AT_FULL   = %s\n", BOOTSTRAP_AT_FULL))
cat(sprintf("  INCLUDE_POINT_ESTIMATE = %s\n", INCLUDE_POINT_ESTIMATE))
cat(sprintf("  N_CORES             = %d\n\n", N_CORES))

# ---- Build chao1 reference and inputs (same as master's main run) ----------
cat("Building Chao1 reference from singleton-faithful source...\n")
ref_path <- file.path(INPUT_DIR, CHAO1_REFERENCE_INPUT)
ref_ps   <- readRDS(ref_path)
ref_sd   <- as(sample_data(ref_ps), "data.frame")
ref_is_root <- !is.na(ref_sd$root_rep_num)
ref_otu <- as(otu_table(ref_ps), "matrix")
if (taxa_are_rows(ref_ps)) ref_otu <- t(ref_otu)
ref_otu <- ref_otu[ref_is_root, , drop = FALSE]
chao1_ref_global <- build_chao1_reference(ref_otu)
rm(ref_ps, ref_otu); gc(verbose = FALSE)

cat("\nLoading inputs...\n")
inputs_data <- lapply(setNames(names(input_files), names(input_files)),
                      function(n) {
  cat(sprintf("  %s:\n", n))
  d <- load_input(n, chao1_ref_global)
  ed <- d$empirical_plant_depths
  cat(sprintf("    empirical per-plant depth: median=%d, IQR=[%d, %d]\n",
              as.integer(median(ed)),
              as.integer(quantile(ed, 0.25)),
              as.integer(quantile(ed, 0.75))))
  d
})

# ---- Per-combo patch: keep 1-4, replace 5, add point_estimate --------------
patch_one_combo <- function(input_name, rule_name, inputs_data) {
  data      <- inputs_data[[input_name]]
  rule      <- rules[[rule_name]]
  rule_idx  <- match(rule_name, names(rules))
  input_idx <- match(input_name, names(input_files))

  mc_path <- file.path(MC_DIR,
                       sprintf("MC_%s_%s.rds", input_name, rule_name))
  if (!file.exists(mc_path)) {
    return(list(input = input_name, rule = rule_name, status = "missing"))
  }

  existing <- readRDS(mc_path)
  rule_out <- existing[c("n_plants_1", "n_plants_2", "n_plants_3", "n_plants_4")]

  # --- 200 stochastic iterations at n_plants = 5 without bootstrap ----------
  iter_results <- vector("list", ITERATIONS)
  names(iter_results) <- sprintf("iter_%d", seq_len(ITERATIONS))
  for (it in seq_len(ITERATIONS)) {
    plant_seed  <- SEED + 1000000L * input_idx + 1000L * 5L + it
    pcr_seed    <- plant_seed + 100000000L * rule_idx
    budget_seed <- SEED * 7L + 1000000L * input_idx + 1000L * 5L + it
    selected_plants <- draw_plants(data$plants_by_loc, 5L,
                                   bootstrap_full = FALSE, plant_seed)
    plant_keys <- selected_plants  # no duplicates possible under bootstrap=FALSE
    set.seed(budget_seed)
    plant_budgets <- setNames(
      sample(data$empirical_plant_depths, length(plant_keys), replace = TRUE),
      plant_keys
    )
    sim <- simulate_one(data$otu_full, data$root_meta, selected_plants, rule,
                        pcr_seed,
                        plant_budgets = plant_budgets,
                        chao1_ref = data$chao1_ref,
                        global_abundance = data$global_abundance,
                        plant_loc_lookup = data$plant_loc_lookup,
                        deterministic = FALSE)
    iter_results[[it]] <- build_phyloseq(
      sim, data$full_sd, data$tt, soil = data$soil,
      lab_pool     = rule$lab_pool,
      include_long = has_long_form(rule),
      tree         = data$tree
    )
  }
  rule_out$n_plants_5 <- iter_results

  # --- Deterministic point estimate ---------------------------------------
  plant_seed  <- SEED + 1000000L * input_idx + 1000L * 5L + 999999L
  pcr_seed    <- plant_seed + 100000000L * rule_idx
  selected_plants <- draw_plants(data$plants_by_loc, 5L,
                                 bootstrap_full = FALSE, plant_seed)
  plant_keys <- selected_plants
  plant_budgets <- setNames(
    rep(as.integer(median(data$empirical_plant_depths)),
        length(plant_keys)),
    plant_keys
  )
  sim <- simulate_one(data$otu_full, data$root_meta, selected_plants, rule,
                      pcr_seed,
                      plant_budgets = plant_budgets,
                      chao1_ref = data$chao1_ref,
                      global_abundance = data$global_abundance,
                      plant_loc_lookup = data$plant_loc_lookup,
                      deterministic = TRUE)
  rule_out$point_estimate <- list(iter_1 = build_phyloseq(
    sim, data$full_sd, data$tt, soil = data$soil,
    lab_pool     = rule$lab_pool,
    include_long = has_long_form(rule),
    tree         = data$tree
  ))

  saveRDS(rule_out, mc_path)
  list(input = input_name, rule = rule_name, status = "done")
}

# ---- Run the patch across all (input, rule) combos -------------------------
combos <- expand.grid(input_name = names(input_files),
                      rule_name  = names(rules),
                      stringsAsFactors = FALSE)
cat(sprintf("\nPatching %d (input, rule) combos with %d cores...\n\n",
            nrow(combos), N_CORES))
overall_t0 <- Sys.time()

run_one <- function(i) {
  t0 <- Sys.time()
  out <- tryCatch(
    patch_one_combo(combos$input_name[i], combos$rule_name[i], inputs_data),
    error = function(e) list(input = combos$input_name[i],
                              rule = combos$rule_name[i],
                              status = "error",
                              msg = conditionMessage(e)))
  cat(sprintf("  [%s] %-26s | %-14s  %.1f min\n",
              out$status, out$input, out$rule,
              as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  if (!is.null(out$msg)) cat(sprintf("        -> %s\n", out$msg))
  out
}

if (N_CORES > 1L) {
  results <- parallel::mclapply(seq_len(nrow(combos)), run_one,
                                mc.cores      = N_CORES,
                                mc.preschedule = FALSE)
} else {
  results <- lapply(seq_len(nrow(combos)), run_one)
}

n_done <- sum(vapply(results, function(r) isTRUE(r$status == "done"), logical(1)))
n_err  <- sum(vapply(results, function(r) isTRUE(r$status == "error"), logical(1)))
n_missing <- sum(vapply(results, function(r) isTRUE(r$status == "missing"), logical(1)))

cat(sprintf("\nDone: %d   missing: %d   errors: %d\n", n_done, n_missing, n_err))
cat(sprintf("\n=== Patch done.  Wall time: %.1f min ===\n",
            as.numeric(difftime(Sys.time(), overall_t0, units = "mins"))))
cat(sprintf("Patched files in %s\n", MC_DIR))

# =============================================================================
# bootstrap_off_n5_rescue.R  (SERIAL VERSION)
# Runs the 8 failed combos ONE AT A TIME in the main R process.  No fork,
# no mclapply -- if anything blows up we'll see the real R error message.
# =============================================================================

MC_DIR            <- "Processed_data/MonteCarlo_evenLibs_v3"
GENERATION_SCRIPT <- "Scripts/Monte_Carlo_Generation_EVENrealLIBs_v3.R"

DEFINE_ONLY <- TRUE
source(GENERATION_SCRIPT, local = FALSE)
BOOTSTRAP_AT_FULL      <- FALSE
INCLUDE_POINT_ESTIMATE <- TRUE

# Failed combos from the main patch log
rerun_combos <- data.frame(
  input_name = c(
    "fullps_nopool",           "fullps_pspool_withsoil",
    "fullps_nopool_withsoil",  "fullps_nopool",
    "fullps_nopool_withsoil",  "fullps_pool_withsoil",
    "fullps_pspool",           "fullps_nopool"
  ),
  rule_name = c(
    "c",           "c",
    "c2",          "d",
    "d",           "c2",
    "d",           "pool_1r_2p"
  ),
  stringsAsFactors = FALSE
)

cat(sprintf("Rerunning %d failed combos SERIALLY (no fork)\n\n",
            nrow(rerun_combos)))
for (i in seq_len(nrow(rerun_combos))) {
  cat(sprintf("  %-26s | %s\n",
              rerun_combos$input_name[i], rerun_combos$rule_name[i]))
}
cat("\n")

# ---- Chao1 reference + load inputs (once) ---------------------------------
cat("Building Chao1 reference...\n")
ref_path <- file.path(INPUT_DIR, CHAO1_REFERENCE_INPUT)
ref_ps   <- readRDS(ref_path)
ref_sd   <- as(sample_data(ref_ps), "data.frame")
ref_is_root <- !is.na(ref_sd$root_rep_num)
ref_otu <- as(otu_table(ref_ps), "matrix")
if (taxa_are_rows(ref_ps)) ref_otu <- t(ref_otu)
ref_otu <- ref_otu[ref_is_root, , drop = FALSE]
chao1_ref_global <- build_chao1_reference(ref_otu)
rm(ref_ps, ref_otu); gc(verbose = FALSE)

inputs_needed <- unique(rerun_combos$input_name)
cat(sprintf("\nLoading %d inputs...\n", length(inputs_needed)))
inputs_data <- lapply(setNames(inputs_needed, inputs_needed), function(n) {
  cat(sprintf("  %s\n", n))
  load_input(n, chao1_ref_global)
})

# ---- Patch one combo ------------------------------------------------------
patch_one_combo <- function(input_name, rule_name, inputs_data) {
  data      <- inputs_data[[input_name]]
  rule      <- rules[[rule_name]]
  rule_idx  <- match(rule_name, names(rules))
  input_idx <- match(input_name, names(input_files))

  mc_path <- file.path(MC_DIR,
                       sprintf("MC_%s_%s.rds", input_name, rule_name))
  existing <- readRDS(mc_path)
  rule_out <- existing[c("n_plants_1", "n_plants_2", "n_plants_3", "n_plants_4")]

  iter_results <- vector("list", ITERATIONS)
  names(iter_results) <- sprintf("iter_%d", seq_len(ITERATIONS))
  for (it in seq_len(ITERATIONS)) {
    if (it %% 25 == 1L) cat(sprintf("    iter %d/%d\n", it, ITERATIONS))
    plant_seed  <- SEED + 1000000L * input_idx + 1000L * 5L + it
    pcr_seed    <- plant_seed + 100000000L * rule_idx
    budget_seed <- SEED * 7L + 1000000L * input_idx + 1000L * 5L + it
    selected_plants <- draw_plants(data$plants_by_loc, 5L,
                                   bootstrap_full = FALSE, plant_seed)
    plant_keys <- selected_plants
    set.seed(budget_seed)
    plant_budgets <- setNames(
      sample(data$empirical_plant_depths, length(plant_keys), replace = TRUE),
      plant_keys)
    sim <- simulate_one(data$otu_full, data$root_meta, selected_plants, rule,
                        pcr_seed, plant_budgets = plant_budgets,
                        chao1_ref = data$chao1_ref,
                        global_abundance = data$global_abundance,
                        plant_loc_lookup = data$plant_loc_lookup,
                        deterministic = FALSE)
    iter_results[[it]] <- build_phyloseq(
      sim, data$full_sd, data$tt, soil = data$soil,
      lab_pool = rule$lab_pool, include_long = has_long_form(rule),
      tree = data$tree)
  }
  rule_out$n_plants_5 <- iter_results

  cat("    point estimate\n")
  plant_seed  <- SEED + 1000000L * input_idx + 1000L * 5L + 999999L
  pcr_seed    <- plant_seed + 100000000L * rule_idx
  selected_plants <- draw_plants(data$plants_by_loc, 5L,
                                 bootstrap_full = FALSE, plant_seed)
  plant_keys <- selected_plants
  plant_budgets <- setNames(
    rep(as.integer(median(data$empirical_plant_depths)),
        length(plant_keys)),
    plant_keys)
  sim <- simulate_one(data$otu_full, data$root_meta, selected_plants, rule,
                      pcr_seed, plant_budgets = plant_budgets,
                      chao1_ref = data$chao1_ref,
                      global_abundance = data$global_abundance,
                      plant_loc_lookup = data$plant_loc_lookup,
                      deterministic = TRUE)
  rule_out$point_estimate <- list(iter_1 = build_phyloseq(
    sim, data$full_sd, data$tt, soil = data$soil,
    lab_pool = rule$lab_pool, include_long = has_long_form(rule),
    tree = data$tree))

  saveRDS(rule_out, mc_path)
  invisible(NULL)
}

# ---- Run each combo serially ---------------------------------------------
overall_t0 <- Sys.time()
for (i in seq_len(nrow(rerun_combos))) {
  input_name <- rerun_combos$input_name[i]
  rule_name  <- rerun_combos$rule_name[i]
  cat(sprintf("\n=== [%d/%d] %s | %s ===\n",
              i, nrow(rerun_combos), input_name, rule_name))
  t0 <- Sys.time()
  patch_one_combo(input_name, rule_name, inputs_data)
  cat(sprintf("  done in %.1f min\n",
              as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  gc(verbose = FALSE)
}

cat(sprintf("\n=== All done.  Total wall: %.1f min ===\n",
            as.numeric(difftime(Sys.time(), overall_t0, units = "mins"))))

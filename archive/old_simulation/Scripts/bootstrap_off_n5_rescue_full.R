# =============================================================================
# bootstrap_off_n5_rescue_full.R
# The 8 target files were truncated by runaway mclapply workers.  Delete them
# and regenerate FROM SCRATCH using process_combo() -- serial, no fork.
# =============================================================================

MC_DIR            <- "Processed_data/MonteCarlo_evenLibs_v3"
GENERATION_SCRIPT <- "Scripts/Monte_Carlo_Generation_EVENrealLIBs_v3.R"

DEFINE_ONLY <- TRUE
source(GENERATION_SCRIPT, local = FALSE)
BOOTSTRAP_AT_FULL      <- FALSE
INCLUDE_POINT_ESTIMATE <- TRUE
SKIP_EXISTING          <- FALSE   # force regeneration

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

cat(sprintf("Full regenerate for %d corrupted combos (serial)\n\n",
            nrow(rerun_combos)))

# ---- Delete the corrupted files first --------------------------------------
cat("Removing corrupted files...\n")
for (i in seq_len(nrow(rerun_combos))) {
  fp <- file.path(MC_DIR, sprintf("MC_%s_%s.rds",
                                   rerun_combos$input_name[i],
                                   rerun_combos$rule_name[i]))
  if (file.exists(fp)) {
    file.remove(fp)
    cat(sprintf("  removed %s\n", basename(fp)))
  }
}
cat("\n")

# ---- Chao1 reference + load only needed inputs ----------------------------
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

# ---- Run each combo serially, calling the master's process_combo() -------
overall_t0 <- Sys.time()
for (i in seq_len(nrow(rerun_combos))) {
  input_name <- rerun_combos$input_name[i]
  rule_name  <- rerun_combos$rule_name[i]
  cat(sprintf("\n=== [%d/%d] %s | %s ===\n",
              i, nrow(rerun_combos), input_name, rule_name))
  t0 <- Sys.time()
  res <- tryCatch(
    process_combo(input_name, rule_name, inputs_data),
    error = function(e) {
      cat(sprintf("  ERROR: %s\n", conditionMessage(e)))
      list(status = "error")
    })
  cat(sprintf("  %s in %.1f min\n",
              if (isTRUE(res$status == "done")) "done" else res$status,
              as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  gc(verbose = FALSE)
}
cat(sprintf("\n=== All done.  Total wall: %.1f min ===\n",
            as.numeric(difftime(Sys.time(), overall_t0, units = "mins"))))

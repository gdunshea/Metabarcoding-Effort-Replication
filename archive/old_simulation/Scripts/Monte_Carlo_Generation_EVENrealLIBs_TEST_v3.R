# =============================================================================
# Monte_Carlo_Generation_EVENrealLIBs_TEST_v3.R
#
# Sanity-check for v3: per-library Chao1 extrapolation.
# Same scope as v2 test: 1 input x 3 rules x n_plants=5 x 5 iterations.
#
# Expected vs v2:
#   - Realized reads/plant should be roughly equal across rules (same as v2,
#     since this is set by per-library targets and the rarefaction logic).
#   - Total new OTUs added during extrapolation should be MUCH SMALLER than
#     v2, because per-library Chao1 says median ~18 OTUs per PCR, not the
#     ~150 the v2 canonical curve was demanding.
#   - Per-plant richness for rule `a` should drop substantially from v2's
#     152 median to something closer to the original PCR's richness + ~20.
#
# USAGE (from repo root):
#   Rscript Scripts/Monte_Carlo_Generation_EVENrealLIBs_TEST_v3.R
# =============================================================================

ITERATIONS              <- 5
N_PLANTS_RANGE          <- 5
BOOTSTRAP_AT_FULL       <- TRUE
INPUT_DIR               <- "Processed_data"
OUTPUT_DIR              <- "Processed_data/MonteCarlo_evenLibs_TEST_v3"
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
if (!file.exists(main_path)) stop("Could not find ", main_path)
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

cat("=== SANITY-CHECK RUN (v3: per-library Chao1) ===\n")
cat(sprintf("  ITERATIONS    = %d\n", ITERATIONS))
cat(sprintf("  TEST_INPUTS   = %s\n", paste(TEST_INPUTS, collapse = ", ")))
cat(sprintf("  TEST_RULES    = %s\n", paste(TEST_RULES, collapse = ", ")))
cat(sprintf("  OUTPUT_DIR    = %s\n\n", OUTPUT_DIR))

cat("Building Chao1 reference from fullps_pool...\n")
ref_path <- file.path(INPUT_DIR, CHAO1_REFERENCE_INPUT)
ref_ps   <- readRDS(ref_path)
ref_sd   <- as(sample_data(ref_ps), "data.frame")
ref_is_root <- !is.na(ref_sd$root_rep_num)
ref_otu <- as(otu_table(ref_ps), "matrix")
if (taxa_are_rows(ref_ps)) ref_otu <- t(ref_otu)
ref_otu <- ref_otu[ref_is_root, , drop = FALSE]
chao1_ref_global <- build_chao1_reference(ref_otu)

cat("\nLoading input + chao1 lookups...\n")
inputs_data <- lapply(setNames(TEST_INPUTS, TEST_INPUTS), function(n) {
  cat(sprintf("  %s:\n", n))
  d <- load_input(n, chao1_ref_global)
  ed <- d$empirical_plant_depths
  cat(sprintf("    empirical per-plant depth: median=%d\n",
              as.integer(median(ed))))
  cat(sprintf("    chao1 ref subset: median gap=%.1f, IQR=[%.1f, %.1f]\n",
              median(d$chao1_ref$gap),
              quantile(d$chao1_ref$gap, 0.25),
              quantile(d$chao1_ref$gap, 0.75)))
  d
})

cat("\nRunning test combos serially...\n")
t0 <- Sys.time()
for (rn in TEST_RULES) for (inp in TEST_INPUTS) {
  cat(sprintf("  -> %s | %s ...", inp, rn))
  r <- process_combo(inp, rn, inputs_data)
  cat(sprintf("  [%s]\n", r$status))
}
cat(sprintf("Walltime: %.1f s\n\n",
            as.numeric(difftime(Sys.time(), t0, units = "secs"))))

cat("=== POST-RUN INSPECTION ===\n\n")
for (rn in TEST_RULES) {
  rule <- rules[[rn]]
  out_path <- file.path(OUTPUT_DIR,
                        sprintf("MC_%s_%s.rds", TEST_INPUTS[1], rn))
  if (!file.exists(out_path)) { cat(sprintf("[%s] NOT FOUND\n", rn)); next }
  ex <- readRDS(out_path)
  cat(sprintf("--- Rule: %s (libs/plant=%d) ---\n", rn,
              libs_per_plant(rule, if (rule$roots == "all") 2L else 1L)))

  meta_all <- do.call(rbind, lapply(ex[["n_plants_5"]], function(p) {
    sd <- as(sample_data(p$collapsed), "data.frame")
    sd[!is.na(sd$B_plant),
       c("plant_key", "B_plant", "n_libs", "per_lib_D"), drop = FALSE]
  }))
  reads_per_plant <- do.call(c, lapply(ex[["n_plants_5"]], function(p) {
    rowSums(as(otu_table(p$collapsed), "matrix"))
  }))
  rich_per_plant <- do.call(c, lapply(ex[["n_plants_5"]], function(p) {
    M <- as(otu_table(p$collapsed), "matrix")
    if (taxa_are_rows(p$collapsed)) M <- t(M)
    rowSums(M > 0)
  }))

  cat(sprintf("  B_plant median=%d, per_lib_D median=%d\n",
              as.integer(median(meta_all$B_plant)),
              as.integer(median(meta_all$per_lib_D))))
  cat(sprintf("  realized reads/plant: median=%d, IQR=[%d, %d]\n",
              as.integer(median(reads_per_plant)),
              as.integer(quantile(reads_per_plant, 0.25)),
              as.integer(quantile(reads_per_plant, 0.75))))
  cat(sprintf("    -> realized/target ratio: %.2f\n",
              median(reads_per_plant) / median(meta_all$B_plant)))
  cat(sprintf("  per-plant richness (q=0): median=%d, IQR=[%d, %d]\n",
              as.integer(median(rich_per_plant)),
              as.integer(quantile(rich_per_plant, 0.25)),
              as.integer(quantile(rich_per_plant, 0.75))))
  cat("\n")
}

cat("=== test complete ===\n")
cat("Compare to v2 result:\n")
cat("  - Realized reads/plant should be similar to v2 (~165-180k median per rule).\n")
cat("  - Rule `a` richness should DROP from v2's ~152 to something closer to\n")
cat("    a typical PCR's S_obs (median ~77) + Chao1 gap (~18) = ~95 OTUs.\n")
cat("  - Rule `d` richness should be similar (full indexing, ~460).\n")
cat("  - Rule `lpr_2r_4p` should sit between, near v2 (~411).\n")

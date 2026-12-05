# =============================================================================
# Monte_Carlo_Generation_EVENrealLIBs_TEST_v2.R
#
# Sanity-check for the v2 Generation script (with hierarchical-tier
# extrapolation).  Same scope as the v1 test:
#   - 1 input  (fullps_nopool)
#   - 3 rules  (a, lpr_2r_4p, d)
#   - n_plants = 5 only
#   - 5 iterations
# Writes to Processed_data/MonteCarlo_evenLibs_TEST_v2/.
#
# Inspection focus:
#   - The accumulation curve was built sensibly (mean/SD across top-N PCRs)
#   - For rule `a`, realized reads/plant now lands close to the empirical
#     per-plant median (~165k) -- the cap-at-native failure of v1 should
#     be gone, replaced by extrapolation-based filling.
#   - For all 3 rules, realized reads/plant should be roughly equal,
#     proving the simulation is now "same per-plant effort across rules".
#   - Diversity (per-sample richness) for `a` should increase relative to
#     v1 because extrapolation adds new OTUs.
#
# Expected runtime: ~1-3 minutes (extrapolation is more expensive than
# straight rarefy because of the tier sampling).
#
# USAGE (from repo root):
#   Rscript Scripts/Monte_Carlo_Generation_EVENrealLIBs_TEST_v2.R
# =============================================================================

# ---- Override parameters of the main v2 script ------------------------------
ITERATIONS              <- 5
N_PLANTS_RANGE          <- 5
BOOTSTRAP_AT_FULL       <- TRUE
INPUT_DIR               <- "Processed_data"
OUTPUT_DIR              <- "Processed_data/MonteCarlo_evenLibs_TEST_v2"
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

main_path <- "Scripts/Monte_Carlo_Generation_EVENrealLIBs_v2.R"
if (!file.exists(main_path)) {
  stop("Could not find ", main_path, " -- run from the repo root.")
}

src <- readLines(main_path)
main_start <- grep("^# ---- Main run", src)[1]
param_start <- grep("^# ---- USER PARAMETERS", src)[1]
param_end   <- grep("^# ----------------+ *$", src)
param_end   <- param_end[param_end > param_start][1]
if (is.na(param_start) || is.na(param_end) || is.na(main_start))
  stop("Could not locate param/main blocks in v2 script")
src_defs <- src[c(seq(1, param_start - 1L),
                  seq(param_end + 1L, main_start - 1L))]
con <- textConnection(src_defs)
src_text <- paste(readLines(con), collapse = "\n"); close(con)
eval(parse(text = src_text), envir = globalenv())

cat("=== SANITY-CHECK RUN (v2: with extrapolation) ===\n")
cat(sprintf("  ITERATIONS    = %d\n", ITERATIONS))
cat(sprintf("  N_PLANTS_RANGE= %s\n", paste(N_PLANTS_RANGE, collapse = ",")))
cat(sprintf("  TEST_INPUTS   = %s\n", paste(TEST_INPUTS, collapse = ", ")))
cat(sprintf("  TEST_RULES    = %s\n", paste(TEST_RULES, collapse = ", ")))
cat(sprintf("  OUTPUT_DIR    = %s\n\n", OUTPUT_DIR))

cat("Loading input(s) and building accumulation curve...\n")
inputs_data <- lapply(setNames(TEST_INPUTS, TEST_INPUTS), function(n) {
  d <- load_input(n)
  ed <- d$empirical_plant_depths
  cat(sprintf("  empirical per-plant depth: median=%d, IQR=[%d, %d]\n",
              as.integer(median(ed)),
              as.integer(quantile(ed, 0.25)),
              as.integer(quantile(ed, 0.75))))
  cat("  accumulation curve summary:\n")
  ac <- d$accum_curve
  show_idx <- c(2, 6, 12, 18, 24)
  show_idx <- show_idx[show_idx <= length(ac$grid)]
  for (j in show_idx) {
    cat(sprintf("    depth=%6d : mean richness=%6.1f, SD=%5.1f\n",
                ac$grid[j], ac$mean_R[j], ac$sd_R[j]))
  }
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

# =============================================================================
cat("=== POST-RUN INSPECTION ===\n\n")
data <- inputs_data[[TEST_INPUTS[1]]]

for (rn in TEST_RULES) {
  rule <- rules[[rn]]
  out_path <- file.path(OUTPUT_DIR,
                        sprintf("MC_%s_%s.rds", TEST_INPUTS[1], rn))
  if (!file.exists(out_path)) {
    cat(sprintf("[%s] NOT FOUND\n", rn)); next
  }
  ex <- readRDS(out_path)

  cat(sprintf("--- Rule: %s (libs/plant=%d) ---\n", rn,
              libs_per_plant(rule, if (rule$roots == "all") 2L else 1L)))

  meta_all <- do.call(rbind, lapply(ex[["n_plants_5"]], function(p) {
    sd <- as(sample_data(p$collapsed), "data.frame")
    sd[!is.na(sd$B_plant),
       c("plant_key", "B_plant", "n_libs", "per_lib_D"), drop = FALSE]
  }))
  reads_per_plant <- do.call(c, lapply(ex[["n_plants_5"]], function(p) {
    rowSums(as(otu_table(p$collapsed), "matrix"))[
      as(sample_data(p$collapsed), "data.frame")$sampletype == "S" |
      is.na(as(sample_data(p$collapsed), "data.frame")$sampletype)
    ]
  }))

  # Richness per plant (per-sample alpha q=0)
  rich_per_plant <- do.call(c, lapply(ex[["n_plants_5"]], function(p) {
    M <- as(otu_table(p$collapsed), "matrix")
    if (taxa_are_rows(p$collapsed)) M <- t(M)
    rowSums(M > 0)
  }))

  cat(sprintf("  B_plant range: [%d, %d] median=%d  (target)\n",
              min(meta_all$B_plant), max(meta_all$B_plant),
              as.integer(median(meta_all$B_plant))))
  cat(sprintf("  per_lib_D range: [%d, %d] median=%d\n",
              min(meta_all$per_lib_D), max(meta_all$per_lib_D),
              as.integer(median(meta_all$per_lib_D))))
  cat(sprintf("  realized total reads/plant: median=%d, IQR=[%d, %d]\n",
              as.integer(median(reads_per_plant)),
              as.integer(quantile(reads_per_plant, 0.25)),
              as.integer(quantile(reads_per_plant, 0.75))))
  cat(sprintf("    -> realized/target ratio (median): %.2f\n",
              median(reads_per_plant) / median(meta_all$B_plant)))
  cat(sprintf("  per-plant richness (q=0): median=%d, IQR=[%d, %d]\n",
              as.integer(median(rich_per_plant)),
              as.integer(quantile(rich_per_plant, 0.25)),
              as.integer(quantile(rich_per_plant, 0.75))))
  cat("\n")
}

cat("=== test complete ===\n")
cat("\nKey signal of success: realized reads/plant should be close to ")
cat("B_plant\nfor every rule, including `a`.  Per-plant richness for `a` ")
cat("should be\nmuch higher than the v1 ~17k-reads median because ")
cat("extrapolation adds new OTUs.\n")

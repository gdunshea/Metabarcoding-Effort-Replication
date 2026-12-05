# =============================================================================
# Monte_Carlo_Generation_EVENrealLIBs_TEST.R
#
# Sanity-check / dry-run version of Monte_Carlo_Generation_EVENrealLIBs.R.
# Runs only:
#   - 1 input  (fullps_nopool)
#   - 3 rules  (a, lpr_2r_4p, d) chosen because they span the libs_per_plant
#              range (1, 2, 8) so we can see whether per-library rarefaction
#              and cap-at-native behave correctly across the spectrum
#   - 1 n_plants level (n_plants = 5)
#   - 5 iterations
# Writes to Processed_data/MonteCarlo_evenLibs_TEST/.
#
# After the run, inspects one output file and prints:
#   - sample_data columns (verify B_plant, n_libs, per_lib_D were carried)
#   - per-rule realized B_plant range
#   - cap-at-native frequency (how often per_lib_D > native PCR depth)
#   - sanity: does each iteration have a different B_plant for the same plant?
#
# Expected runtime: ~30-90 seconds total.
#
# USAGE (from repo root on astbury):
#   Rscript Scripts/Monte_Carlo_Generation_EVENrealLIBs_TEST.R
# =============================================================================

# ---- Override the user parameters of the main script ------------------------
ITERATIONS         <- 5
N_PLANTS_RANGE     <- 5
BOOTSTRAP_AT_FULL  <- TRUE
INPUT_DIR          <- "Processed_data"
OUTPUT_DIR         <- "Processed_data/MonteCarlo_evenLibs_TEST"
SEED               <- 42
SKIP_EXISTING      <- FALSE  # always overwrite in test mode
N_CORES            <- 1L     # serial; small test, easier debugging
TEST_INPUTS        <- "fullps_nopool"
TEST_RULES         <- c("a", "lpr_2r_4p", "d")
# -----------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(phyloseq)
  library(dplyr)
  library(vegan)
})
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

# Source the main file in a "define-only" sort of way: we cannot use it
# directly because it runs immediately, so we paste-equivalent it here.
# The simplest path is to source it with the test-overrides set above.
# To make that work we modify a temp copy.
main_path <- "Scripts/Monte_Carlo_Generation_EVENrealLIBs.R"
if (!file.exists(main_path)) {
  stop("Could not find ", main_path, " -- run this script from the repo root.")
}

# Read the main script and replace its parameter block + main run with our
# overrides.  We keep all the function definitions, just neuter the run loop
# at the bottom so the test script can call process_combo() selectively.
src <- readLines(main_path)

# Find the line where the "Main run" header starts and chop everything below
main_start <- grep("^# ---- Main run", src, value = FALSE)[1]
if (is.na(main_start)) stop("Could not locate '# ---- Main run' in main script")

# Find the USER PARAMETERS block start and end
param_start <- grep("^# ---- USER PARAMETERS", src, value = FALSE)[1]
param_end   <- grep("^# ----------------+ *$", src, value = FALSE)
param_end   <- param_end[param_end > param_start][1]
if (is.na(param_start) || is.na(param_end))
  stop("Could not locate USER PARAMETERS block")

# Reassemble: drop USER PARAMETERS (we set our own above) and drop the main
# run loop at the bottom (we drive it from this test script).
src_defs <- src[c(seq(1, param_start - 1L),
                  seq(param_end + 1L, main_start - 1L))]

# Evaluate the function-definition + rules + helpers portion of the main
# script in the GLOBAL environment so our test driver below can see them.
# Our overrides at the top of this script were assigned before this eval,
# so they take precedence over what the sourced file would have set.
con <- textConnection(src_defs)
src_text <- paste(readLines(con), collapse = "\n")
close(con)
eval(parse(text = src_text), envir = globalenv())

cat("=== SANITY-CHECK RUN ===\n")
cat(sprintf("  ITERATIONS    = %d\n", ITERATIONS))
cat(sprintf("  N_PLANTS_RANGE= %s\n", paste(N_PLANTS_RANGE, collapse = ",")))
cat(sprintf("  TEST_INPUTS   = %s\n", paste(TEST_INPUTS, collapse = ", ")))
cat(sprintf("  TEST_RULES    = %s\n", paste(TEST_RULES, collapse = ", ")))
cat(sprintf("  OUTPUT_DIR    = %s\n\n", OUTPUT_DIR))

cat("Loading input(s)...\n")
inputs_data <- lapply(setNames(TEST_INPUTS, TEST_INPUTS), function(n) {
  d <- load_input(n)
  ed <- d$empirical_plant_depths
  cat(sprintf("  %s:\n", n))
  cat(sprintf("    empirical per-plant depth median=%d, mean=%d, n=%d\n",
              as.integer(median(ed)), as.integer(mean(ed)), length(ed)))
  cat(sprintf("    range [%d, %d], IQR [%d, %d]\n",
              min(ed), max(ed),
              as.integer(quantile(ed, 0.25)),
              as.integer(quantile(ed, 0.75))))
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
# Inspector: verify the new logic is doing what we expect
# =============================================================================
cat("=== POST-RUN INSPECTION ===\n\n")

# Native per-PCR depth distribution (so we can compute cap-at-native frequency)
data <- inputs_data[[TEST_INPUTS[1]]]
native_pcr_depths <- rowSums(data$otu_full)

for (rn in TEST_RULES) {
  rule <- rules[[rn]]
  out_path <- file.path(OUTPUT_DIR,
                        sprintf("MC_%s_%s.rds", TEST_INPUTS[1], rn))
  if (!file.exists(out_path)) {
    cat(sprintf("[%s] NOT FOUND at %s\n", rn, out_path)); next
  }
  ex <- readRDS(out_path)

  cat(sprintf("--- Rule: %s (lab_pool=%s, unit=%s, roots=%s, pcrs/root=%s) ---\n",
              rn, rule$lab_pool, rule$lab_pool_unit, rule$roots,
              rule$pcrs_per_root))

  # Aggregate metadata across all iterations for n_plants_5
  meta_all <- do.call(rbind, lapply(ex[["n_plants_5"]], function(p) {
    as(sample_data(p$collapsed), "data.frame")[, c("plant_key", "B_plant",
                                                   "n_libs", "per_lib_D")]
  }))

  cat(sprintf("  rows of collapsed metadata: %d\n", nrow(meta_all)))
  cat(sprintf("  libs_per_plant (n_libs): %s\n",
              paste(sort(unique(meta_all$n_libs)), collapse = ", ")))
  cat(sprintf("  B_plant range: [%d, %d] median=%d\n",
              min(meta_all$B_plant), max(meta_all$B_plant),
              as.integer(median(meta_all$B_plant))))
  cat(sprintf("  per_lib_D range: [%d, %d] median=%d\n",
              min(meta_all$per_lib_D), max(meta_all$per_lib_D),
              as.integer(median(meta_all$per_lib_D))))

  # How often per_lib_D exceeds the native source PCR depth?
  # For an honest estimate we sample expected native depth from the empirical
  # PCR distribution (since each library samples from a different PCR).
  if (!rule$lab_pool) {
    # Each library = one PCR.  Cap-at-native fires when per_lib_D > that PCR's
    # depth.  Use the median native depth as a rough proxy.
    native_pool <- native_pcr_depths
  } else if (rule$lab_pool_unit == "root") {
    # Each library = sum of (pcrs_per_root) PCRs from one root.
    native_pool <- native_pcr_depths * rule$pcrs_per_root
  } else {
    # pool_*: each library = sum of (roots * pcrs_per_root) PCRs.
    native_pool <- native_pcr_depths *
                   (if (rule$roots == "all") 2L else 1L) * rule$pcrs_per_root
  }
  expected_cap_rate <- mean(meta_all$per_lib_D[1] > sample(native_pool, 1000,
                                                            replace = TRUE))
  cat(sprintf("  approx cap-at-native rate (per_lib_D > sampled native): %.0f%%\n",
              100 * expected_cap_rate))

  # Realized reads per plant after rarefaction (sum of all libraries)
  reads_per_plant <- do.call(c, lapply(ex[["n_plants_5"]], function(p) {
    rowSums(as(otu_table(p$collapsed), "matrix"))
  }))
  cat(sprintf("  realized total reads/plant: median=%d, IQR=[%d, %d]\n",
              as.integer(median(reads_per_plant)),
              as.integer(quantile(reads_per_plant, 0.25)),
              as.integer(quantile(reads_per_plant, 0.75))))

  # Sanity: does same plant get DIFFERENT B_plant across iterations?
  if ("plant_key" %in% names(meta_all)) {
    per_plant_bvar <- tapply(meta_all$B_plant, meta_all$plant_key,
                              function(x) length(unique(x)))
    cat(sprintf("  unique B_plant draws per plant (across %d iters): median=%d range=[%d,%d]\n",
                ITERATIONS,
                as.integer(median(per_plant_bvar)),
                min(per_plant_bvar), max(per_plant_bvar)))
  }

  cat("\n")
}

cat("=== test complete ===\n")

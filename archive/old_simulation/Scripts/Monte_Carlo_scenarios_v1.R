# =============================================================================
# Monte_Carlo_scenarios.R
# ---------------------------------------------------------------------------
# Extension of the main diagnostics that addresses two questions the reviewers
# will press on:
#
# 1. DELICATE TEST — does the ranking of designs change when the ecological
#    question is more sensitive to per-sample count fidelity?  Concretely:
#    genus-level differential abundance across groups with FDR correction.
#    Compositional Kruskal-Wallis on rclr-transformed genus abundances
#    (Gloor et al. 2017), BH-FDR across genera.
#
# 2. REDUCED-CONTRAST GENERALISATION — do the design priorities from the main
#    report (based on the paper's strong habitat × elevation × site
#    contrast) hold when the ecological signal is weaker?  Concretely:
#    replay the same tests on biologically-restricted subsets of the same
#    MC data.
#
# APPROACH — subsetting, not re-simulating
# ----------------------------------------
# The existing MC output files already contain full sample_data for every
# iteration.  Each scenario is defined by a filter on sample_data (e.g.
# habitat == "forest").  For each MC iteration, we subset the collapsed
# phyloseq to matching samples, then run the applicable tests.  No new MC
# simulation is required.
#
# SCENARIOS
# ---------
#   full            (no subset)  60 plants -- baseline
#   forest_only     habitat == "forest"        ~35 plants across 4 sites
#   subparamo_only  habitat == "subparamo"     ~15 plants across 3 sites
#   dom_only        site == "DOM"               15 plants across 3 habitats
#   nv_only         site == "NV"                15 plants across 3 habitats
#
# APPLICABLE TESTS PER SCENARIO
# -----------------------------
# Tests where the grouping factor collapses to a single level are skipped.
# Only tests with genuine variation on the relevant factor are run.
#
#   full           : habitat, site, elevation PERMANOVA; dbRDA (habitat|site,
#                    elev|site); habitat & site dispersion; Mantel elev;
#                    genus DA (habitat), genus DA (site)
#
#   forest_only    : site, elevation PERMANOVA; dbRDA (elev|site);
#                    site dispersion; Mantel elev; genus DA (site)
#
#   subparamo_only : site, elevation PERMANOVA; dbRDA (elev|site);
#                    site dispersion; Mantel elev; genus DA (site)
#
#   dom_only       : habitat, elevation PERMANOVA; dbRDA (elev|habitat);
#                    habitat dispersion; Mantel elev; genus DA (habitat)
#
#   nv_only        : habitat, elevation PERMANOVA; dbRDA (elev|habitat);
#                    habitat dispersion; Mantel elev; genus DA (habitat)
#
# EXECUTION SCOPE
# ---------------
# Runs at n_plants = 5 only (stochastic 200 iters + 1 point estimate).
# All other n_plants slots are skipped -- the scenario question is about
# rule × scenario interaction at full sampling effort, not about power
# curves within scenarios.
#
# OUTPUT
# ------
# Processed_data/MonteCarlo_evenLibs_v3/scenarios/<slot>.rds files, each a
# data.frame with columns:
#   input, rule, scenario, test, term, n_plants (=5), iter, is_point_estimate,
#   family, singletons_removed, statistic, p (or FDR for genus DA),
#   n_sig_genera, sig_genera_ids (compact -- for Jaccard analysis later)
# =============================================================================

# ---- USER PARAMETERS -------------------------------------------------------
MC_DIR       <- "Processed_data/MonteCarlo_evenLibs_v3"
OUTPUT_DIR   <- "Processed_data/MonteCarlo_evenLibs_v3/scenarios"
CHUNKS_DIR   <- file.path(OUTPUT_DIR, "chunks")
DIAG_SCRIPT  <- "Scripts/Monte_Carlo_diagnostics.R"  # to source helper fns
N_CORES      <- 20L
PERMUTATIONS <- 199L
ALPHA        <- 0.05
FDR_ALPHA    <- 0.05
GENUS_MIN_PREV <- 3L    # a genus must appear in >= this many samples to test
FAMILIES         <- c("rclr")                # main family (Gloor et al. 2017)
SINGLETON_SETTINGS <- c(FALSE)               # keep singletons (no filter noise)
OVERWRITE      <- FALSE                       # skip already-computed chunks
# -----------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(phyloseq)
  library(vegan)
  library(dplyr)
})

dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(CHUNKS_DIR, showWarnings = FALSE, recursive = TRUE)

# ---- Source helpers from diagnostics (bundle_prep, rclr transform, etc.) ---
# The main diagnostics script has a body of code that runs the full MC
# battery.  We only need its helper functions (prep_bundle, family transform
# fns, betadisper fn).  Load them without triggering the main run.
tmp_env <- new.env()
tmp_env$DEFINE_ONLY <- TRUE
tryCatch({
  source(DIAG_SCRIPT, local = tmp_env)
}, error = function(e) {
  cat(sprintf("[warn] could not source %s cleanly: %s\n",
              DIAG_SCRIPT, conditionMessage(e)))
})

# Bring the helpers we need into the main env if they were defined.
for (nm in c("prep_bundle", ".dist_aitchison", ".dist_rarefied_bray",
             ".remove_singletons", "fn_permanova_marg", "fn_dbrda_habitat_site",
             "fn_dbrda_elev_site", "fn_betadisper_habitat", "fn_betadisper_site",
             "fn_mantel_elev")) {
  if (exists(nm, envir = tmp_env)) assign(nm, get(nm, envir = tmp_env))
}

# ---- Scenario definitions --------------------------------------------------
# Each scenario is (subset_fn, tests, label).  subset_fn takes a sample_data
# data.frame and returns a logical vector of samples to keep.  tests is a
# vector of test-name tokens indicating which tests apply.
SCENARIOS <- list(
  full = list(
    subset = function(sd) rep(TRUE, nrow(sd)),
    tests  = c("permanova_habitat", "permanova_site", "permanova_elev",
               "dbrda_habitat_site", "dbrda_elev_site",
               "betadisper_habitat", "betadisper_site", "mantel_elev",
               "genus_da_habitat", "genus_da_site"),
    label  = "Full contrast (baseline)"
  ),
  forest_only = list(
    subset = function(sd) !is.na(sd$habitat) & sd$habitat == "forest",
    tests  = c("permanova_site", "permanova_elev", "dbrda_elev_site",
               "betadisper_site", "mantel_elev", "genus_da_site"),
    label  = "Forest-only (habitat held constant)"
  ),
  subparamo_only = list(
    subset = function(sd) !is.na(sd$habitat) & sd$habitat == "subparamo",
    tests  = c("permanova_site", "permanova_elev", "dbrda_elev_site",
               "betadisper_site", "mantel_elev", "genus_da_site"),
    label  = "Subparamo-only (habitat held constant, low power)"
  ),
  dom_only = list(
    subset = function(sd) !is.na(sd$site) & sd$site == "DOM",
    tests  = c("permanova_habitat", "permanova_elev", "dbrda_elev_habitat",
               "betadisper_habitat", "mantel_elev", "genus_da_habitat"),
    label  = "DOM-only (site held constant, 3 habitats)"
  ),
  nv_only = list(
    subset = function(sd) !is.na(sd$site) & sd$site == "NV",
    tests  = c("permanova_habitat", "permanova_elev", "dbrda_elev_habitat",
               "betadisper_habitat", "mantel_elev", "genus_da_habitat"),
    label  = "NV-only (site held constant, 3 habitats)"
  )
)

# ---- Genus DA test (rclr-transformed Kruskal-Wallis + BH-FDR) --------------
fn_genus_da <- function(ps, group_var, min_prev = GENUS_MIN_PREV,
                        alpha = FDR_ALPHA) {
  sd <- as(sample_data(ps), "data.frame")
  if (!(group_var %in% names(sd))) return(NULL)
  grp <- sd[[group_var]]
  keep_rows <- !is.na(grp)
  if (sum(keep_rows) < 4L) return(NULL)
  grp <- grp[keep_rows]
  if (length(unique(grp)) < 2L) return(NULL)

  otu <- as(otu_table(ps), "matrix")
  if (taxa_are_rows(ps)) otu <- t(otu)
  otu <- otu[keep_rows, , drop = FALSE]
  tt  <- as(tax_table(ps), "matrix")
  if (!("Genus" %in% colnames(tt))) return(NULL)

  # Aggregate to genus
  genus_col <- tt[colnames(otu), "Genus"]
  valid <- !is.na(genus_col) & nzchar(genus_col) & genus_col != "unidentified"
  if (sum(valid) < 2L) return(NULL)
  otu_v <- otu[, valid, drop = FALSE]
  gen_v <- genus_col[valid]
  levs  <- unique(gen_v)
  if (length(levs) < 2L) return(NULL)

  # Aggregate counts by genus label
  genus_mat <- vapply(levs, function(g)
    rowSums(otu_v[, gen_v == g, drop = FALSE]),
    numeric(nrow(otu_v)))
  if (is.null(dim(genus_mat)))
    genus_mat <- matrix(genus_mat, ncol = 1L,
                        dimnames = list(rownames(otu_v), levs))
  colnames(genus_mat) <- levs

  # Prevalence filter
  prev <- colSums(genus_mat > 0)
  keep_g <- prev >= min_prev
  genus_mat <- genus_mat[, keep_g, drop = FALSE]
  if (ncol(genus_mat) < 2L) return(NULL)

  # rclr transform (Gloor et al. 2017)
  gen_rclr <- tryCatch(vegan::decostand(genus_mat, method = "rclr"),
                       error = function(e) NULL)
  if (is.null(gen_rclr)) return(NULL)

  # Kruskal-Wallis per genus
  p_raw <- vapply(seq_len(ncol(gen_rclr)), function(j) {
    x <- gen_rclr[, j]
    tryCatch(kruskal.test(x ~ grp)$p.value, error = function(e) NA_real_)
  }, numeric(1))
  p_fdr <- p.adjust(p_raw, method = "BH")
  sig <- !is.na(p_fdr) & p_fdr < alpha

  # Compact output: significant genera as a semicolon-joined string
  sig_ids <- paste(colnames(gen_rclr)[sig], collapse = ";")

  data.frame(
    test           = paste0("genus_da_", group_var),
    term           = group_var,
    n_genera_tested = ncol(gen_rclr),
    n_sig_genera   = as.integer(sum(sig)),
    sig_genera_ids = sig_ids,
    stringsAsFactors = FALSE
  )
}

# ---- Fallback community-level test functions -------------------------------
# Guarded so the script runs even if the sourced diagnostics helpers aren't
# available (defensive).  These are simplified versions of the diagnostics
# tests using the same distance families.
.dist_aitchison_local <- function(ps) {
  otu <- as(otu_table(ps), "matrix"); if (taxa_are_rows(ps)) otu <- t(otu)
  otu[otu < 0] <- 0
  keep <- rowSums(otu) > 0
  otu <- otu[keep, , drop = FALSE]
  if (nrow(otu) < 3L) return(NULL)
  suppressWarnings(list(
    d  = vegan::vegdist(vegan::decostand(otu, method = "rclr"),
                        method = "euclidean"),
    sd = as(sample_data(ps), "data.frame")[keep, , drop = FALSE]
  ))
}

fn_permanova_local <- function(bundle, formula_str, term) {
  sd <- bundle$sd
  f  <- as.formula(paste("bundle$d ~", formula_str))
  fit <- tryCatch(vegan::adonis2(f, data = sd,
                                  permutations = PERMUTATIONS,
                                  by = "margin"),
                  error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  row <- rownames(fit) == term
  if (!any(row)) return(NULL)
  data.frame(term = term,
             F = fit$F[row], R2 = fit$R2[row], p = fit[["Pr(>F)"]][row],
             stringsAsFactors = FALSE)
}

fn_dbrda_local <- function(bundle, formula_str, term) {
  sd <- bundle$sd
  f  <- as.formula(paste("bundle$d ~", formula_str))
  fit <- tryCatch(vegan::dbrda(f, data = sd), error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  anv <- tryCatch(anova(fit, by = "margin", permutations = PERMUTATIONS),
                  error = function(e) NULL)
  if (is.null(anv)) return(NULL)
  row <- rownames(anv) == term
  if (!any(row)) return(NULL)
  data.frame(term = term,
             F = anv$F[row], p = anv[["Pr(>F)"]][row],
             stringsAsFactors = FALSE)
}

fn_betadisper_local <- function(bundle, group_var) {
  sd <- bundle$sd
  if (!(group_var %in% names(sd))) return(NULL)
  grp <- factor(sd[[group_var]])
  if (nlevels(grp) < 2L) return(NULL)
  bd <- tryCatch(vegan::betadisper(bundle$d, grp), error = function(e) NULL)
  if (is.null(bd)) return(NULL)
  pa <- tryCatch(vegan::permutest(bd, permutations = PERMUTATIONS),
                 error = function(e) NULL)
  if (is.null(pa)) return(NULL)
  data.frame(term = group_var,
             F = pa$tab$F[1L], p = pa$tab$`Pr(>F)`[1L],
             stringsAsFactors = FALSE)
}

fn_mantel_local <- function(bundle) {
  sd <- bundle$sd
  if (!("elevation" %in% names(sd))) return(NULL)
  e <- sd$elevation
  if (any(is.na(e)) || length(unique(e)) < 3L) return(NULL)
  d_env <- dist(e)
  m <- tryCatch(vegan::mantel(bundle$d, d_env,
                               permutations = PERMUTATIONS),
                error = function(e) NULL)
  if (is.null(m)) return(NULL)
  data.frame(term = "elevation",
             statistic = m$statistic, p = m$signif,
             stringsAsFactors = FALSE)
}

# ---- Per-scenario runner ---------------------------------------------------
run_scenario_tests <- function(ps_full, scenario, family, sing) {
  # Subset by scenario filter
  sd_full <- as(sample_data(ps_full), "data.frame")
  keep <- scenario$subset(sd_full)
  if (sum(keep) < 6L) return(NULL)  # too few samples for any test

  ps_sub <- prune_samples(rownames(sd_full)[keep], ps_full)
  if (sing) {
    otu <- as(otu_table(ps_sub), "matrix")
    if (taxa_are_rows(ps_sub)) otu <- t(otu)
    tot <- colSums(otu)
    keep_taxa <- names(tot)[tot >= 2L]
    ps_sub <- prune_taxa(keep_taxa, ps_sub)
  }
  if (nsamples(ps_sub) < 6L) return(NULL)

  # Build a rclr distance bundle for community tests
  bundle <- .dist_aitchison_local(ps_sub)
  if (is.null(bundle)) return(NULL)

  out <- list()
  for (tst in scenario$tests) {
    row <- switch(tst,
      permanova_habitat   = fn_permanova_local(bundle, "habitat", "habitat"),
      permanova_site      = fn_permanova_local(bundle, "site", "site"),
      permanova_elev      = fn_permanova_local(bundle, "elevation", "elevation"),
      dbrda_habitat_site  = fn_dbrda_local(bundle, "habitat + site + Condition(site)",
                                            "habitat"),
      dbrda_elev_site     = fn_dbrda_local(bundle, "elevation + site + Condition(site)",
                                            "elevation"),
      dbrda_elev_habitat  = fn_dbrda_local(bundle, "elevation + habitat + Condition(habitat)",
                                            "elevation"),
      betadisper_habitat  = fn_betadisper_local(bundle, "habitat"),
      betadisper_site     = fn_betadisper_local(bundle, "site"),
      mantel_elev         = fn_mantel_local(bundle),
      genus_da_habitat    = fn_genus_da(ps_sub, "habitat"),
      genus_da_site       = fn_genus_da(ps_sub, "site"),
      NULL
    )
    if (!is.null(row) && nrow(row) > 0L) {
      row$test <- tst
      out[[length(out) + 1L]] <- row
    }
  }
  if (length(out) == 0L) return(NULL)
  # Bind rows (may have different columns per test -- use bind_rows)
  dplyr::bind_rows(out)
}

# ---- Chunk processor -------------------------------------------------------
process_scenario_chunk <- function(input_name, rule_name) {
  in_file  <- file.path(MC_DIR, sprintf("MC_%s_%s.rds", input_name, rule_name))
  out_file <- file.path(CHUNKS_DIR,
                        sprintf("scen_%s_%s.rds", input_name, rule_name))
  if (!OVERWRITE && file.exists(out_file)) {
    return(list(input = input_name, rule = rule_name, status = "skipped"))
  }
  if (!file.exists(in_file)) {
    return(list(input = input_name, rule = rule_name, status = "missing"))
  }

  t0 <- Sys.time()
  res <- tryCatch(readRDS(in_file), error = function(e) NULL)
  if (is.null(res)) {
    return(list(input = input_name, rule = rule_name, status = "corrupt"))
  }

  # Only process n_plants_5 (stochastic) + point_estimate slots
  slots_to_run <- intersect(c("n_plants_5", "point_estimate"), names(res))
  if (length(slots_to_run) == 0L) {
    return(list(input = input_name, rule = rule_name, status = "no_slots"))
  }

  collect <- list()
  for (np in slots_to_run) {
    is_pt <- (np == "point_estimate")
    for (it in names(res[[np]])) {
      pair <- res[[np]][[it]]
      if (is.null(pair) || is.null(pair$collapsed)) next
      ps <- pair$collapsed
      for (family in FAMILIES) for (sing in SINGLETON_SETTINGS) {
        for (scen_name in names(SCENARIOS)) {
          scen <- SCENARIOS[[scen_name]]
          df <- run_scenario_tests(ps, scen, family, sing)
          if (is.null(df) || nrow(df) == 0L) next
          df$input              <- input_name
          df$rule               <- rule_name
          df$scenario           <- scen_name
          df$n_plants           <- 5L
          df$iter               <- as.integer(sub("iter_", "", it))
          df$is_point_estimate  <- is_pt
          df$family             <- family
          df$singletons_removed <- sing
          collect[[length(collect) + 1L]] <- df
        }
      }
    }
  }

  if (length(collect) == 0L) {
    return(list(input = input_name, rule = rule_name, status = "no_rows"))
  }
  saveRDS(dplyr::bind_rows(collect), out_file)
  list(input = input_name, rule = rule_name, status = "done",
       elapsed = as.numeric(difftime(Sys.time(), t0, units = "mins")))
}

# ---- Discovery -------------------------------------------------------------
mc_files <- list.files(MC_DIR, pattern = "^MC_.*\\.rds$", full.names = FALSE)
if (length(mc_files) == 0L) {
  stop("No MC files found in ", MC_DIR)
}
parts <- do.call(rbind, lapply(mc_files, function(f) {
  bn <- sub("^MC_", "", sub("\\.rds$", "", f))
  # Split into input_rule -- input names contain underscores, rule too.
  # Match against known inputs to disambiguate.
  known_inputs <- c("fullps_nopool_withsoil", "fullps_pool_withsoil",
                    "fullps_pspool_withsoil", "fullps_nopool",
                    "fullps_pool", "fullps_pspool")
  for (inp in known_inputs) {
    if (startsWith(bn, paste0(inp, "_"))) {
      return(data.frame(input = inp,
                         rule  = sub(paste0("^", inp, "_"), "", bn),
                         stringsAsFactors = FALSE))
    }
  }
  data.frame(input = NA_character_, rule = NA_character_)
}))
parts <- parts[complete.cases(parts), , drop = FALSE]

cat(sprintf("Monte_Carlo_scenarios: %d MC files, %d scenarios, %d cores\n",
            nrow(parts), length(SCENARIOS), N_CORES))
cat(sprintf("  MC_DIR       = %s\n",  MC_DIR))
cat(sprintf("  OUTPUT_DIR   = %s\n",  OUTPUT_DIR))
cat(sprintf("  Scenarios    = %s\n",
            paste(names(SCENARIOS), collapse = ", ")))
cat(sprintf("  Families     = %s\n",  paste(FAMILIES, collapse = ", ")))
cat(sprintf("  Singleton    = %s\n\n", paste(SINGLETON_SETTINGS, collapse = ", ")))

# ---- Run in parallel -------------------------------------------------------
overall_t0 <- Sys.time()
run_one <- function(i) {
  out <- tryCatch(process_scenario_chunk(parts$input[i], parts$rule[i]),
                  error = function(e) list(input = parts$input[i],
                                            rule  = parts$rule[i],
                                            status = "error",
                                            msg    = conditionMessage(e)))
  el <- if (!is.null(out$elapsed)) sprintf("%.1f min", out$elapsed) else "-"
  cat(sprintf("  [%s] %-26s | %-14s  %s%s\n",
              out$status, out$input, out$rule, el,
              if (!is.null(out$msg)) paste0("  -- ", out$msg) else ""))
  out
}

results <- if (N_CORES > 1L) {
  parallel::mclapply(seq_len(nrow(parts)), run_one,
                     mc.cores = N_CORES, mc.preschedule = FALSE)
} else {
  lapply(seq_len(nrow(parts)), run_one)
}

n_done    <- sum(vapply(results, function(r) isTRUE(r$status == "done"), logical(1)))
n_skipped <- sum(vapply(results, function(r) isTRUE(r$status == "skipped"), logical(1)))
n_err     <- sum(vapply(results, function(r) isTRUE(r$status == "error"), logical(1)))
cat(sprintf("\nDone: %d   skipped: %d   errors: %d\n", n_done, n_skipped, n_err))

# ---- Merge chunks into a single scenarios.rds ------------------------------
cat("\nMerging chunk files...\n")
chunk_files <- list.files(CHUNKS_DIR, pattern = "^scen_.*\\.rds$",
                          full.names = TRUE)
if (length(chunk_files) > 0L) {
  all_rows <- dplyr::bind_rows(lapply(chunk_files, readRDS))
  out_path <- file.path(OUTPUT_DIR, "scenarios_all.rds")
  saveRDS(all_rows, out_path)
  cat(sprintf("  %d rows -> %s\n", nrow(all_rows), out_path))
} else {
  cat("  (no chunks to merge)\n")
}

cat(sprintf("\n=== Scenarios diagnostics done.  Wall time: %.1f min ===\n",
            as.numeric(difftime(Sys.time(), overall_t0, units = "mins"))))

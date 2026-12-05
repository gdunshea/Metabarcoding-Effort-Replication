# =============================================================================
# Monte_Carlo_scenarios_realreads_v1.R
#
# Real-reads version of Monte_Carlo_scenarios_v1.R.  Same two questions:
#
#   1. Genus-level differential abundance (Kruskal-Wallis on rclr-transformed
#      genus abundances, one row per plant, Benjamini-Hochberg across genera).
#   2. Reduced-contrast scenarios: the same community tests replayed on subsets
#      of the simulated datasets in which habitat or site is held constant.
#
# WHAT CHANGED FROM Monte_Carlo_scenarios_v1.R
#   - reads the real-reads output: <ROOT>/<depth folder>/MC_<input>_<design>.rds,
#     one depth folder at a time, and writes <ROOT>/<depth folder>/scenarios/
#   - two distance families, built exactly as in Monte_Carlo_diagnostics.R:
#       rclr      robust Aitchison (vegan::vegdist "robust.aitchison")
#       rarefied  Bray-Curtis after rarefying to the shallowest sample of the
#                 subset (no result if that is below RAREFY_MIN_DEPTH reads)
#   - soil samples are removed before any test.  The earlier script kept them in
#     the "_withsoil" inputs, so soil rows were mixed with roots there.
#   - genus tests do not depend on the distance family: they are run once per
#     dataset and scenario and stored with family = "any"
#   - the three conditioned ordination tests (habitat given site, elevation given
#     site, elevation given habitat) are written as  d ~ x + Condition(z), as in
#     Monte_Carlo_diagnostics.R.  The earlier formulas (d ~ x + z + Condition(z))
#     fail in the marginal test with vegan 2.6-4 and returned nothing, so check
#     whether those tests were present in the earlier scenario tables.
#
# SCENARIOS (unchanged)
#   full            all plants
#   forest_only     habitat == "forest"
#   subparamo_only  habitat == "subparamo"
#   dom_only        site == "DOM"
#   nv_only         site == "NV"
#
# SCOPE (unchanged): the full plant set only (n_plants_5: all iterations, plus
# the point estimate), singletons kept.
#
# OUTPUT  <ROOT>/<depth folder>/scenarios/scenarios_all.rds  with columns
#   input, rule, scenario, test, term, n_plants, iter, is_point_estimate,
#   family, singletons_removed, n_samples, F, R2, statistic, p,
#   n_genera_tested, n_sig_genera, sig_genera_ids, depth_label
#
# USAGE (from the repo root)
#   Rscript Scripts/Monte_Carlo_scenarios_realreads_v1.R smoke
#   Rscript Scripts/Monte_Carlo_scenarios_realreads_v1.R run
#     smoke : reads <ROOT>_smoke and prints a time projection for the full run
#     run   : resumes; finished design-by-input chunks are skipped
# =============================================================================

Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1")

# ---- USER PARAMETERS --------------------------------------------------------
ROOT             <- "Processed_data/MonteCarlo_realreads_v1"
DEPTHS           <- NULL            # NULL = every depth_* folder under ROOT
N_CORES          <- 20L
PERMUTATIONS     <- 199L
FDR_ALPHA        <- 0.05
GENUS_MIN_PREV   <- 3L              # a genus must occur in this many plants to be tested
FAMILIES         <- c("rclr", "rarefied")
RAREFY_MIN_DEPTH <- 100             # as in Monte_Carlo_diagnostics.R
OVERWRITE        <- FALSE
SEED             <- 42L
FULL_ITERS       <- 200             # only used for the smoke-mode time projection
# -----------------------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)
MODE <- if (length(args)) tolower(args[1]) else ""
if (!MODE %in% c("smoke", "run")) stop("usage: Rscript <this script> smoke|run")
if (nzchar(Sys.getenv("RR_OUTPUT_ROOT"))) ROOT    <- Sys.getenv("RR_OUTPUT_ROOT")
if (nzchar(Sys.getenv("RR_N_CORES")))     N_CORES <- as.integer(Sys.getenv("RR_N_CORES"))
if (MODE == "smoke") { ROOT <- paste0(ROOT, "_smoke"); OVERWRITE <- TRUE }

suppressPackageStartupMessages({ library(phyloseq); library(vegan); library(dplyr) })

KNOWN_INPUTS <- c("fullps_nopool_withsoil", "fullps_pool_withsoil", "fullps_pspool_withsoil",
                  "fullps_nopool", "fullps_pool", "fullps_pspool")
if (!dir.exists(ROOT)) stop("not found: ", ROOT)
depth_dirs <- if (is.null(DEPTHS)) list.files(ROOT, pattern = "^depth_") else DEPTHS
depth_dirs <- depth_dirs[dir.exists(file.path(ROOT, depth_dirs))]
if (!length(depth_dirs)) stop("no depth_* folders under ", ROOT)

# ---- Scenario definitions (unchanged) ----------------------------------------
SCENARIOS <- list(
  full = list(subset = function(sd) rep(TRUE, nrow(sd)),
              tests = c("permanova_habitat", "permanova_site", "permanova_elev", "dbrda_habitat_site", "dbrda_elev_site",
                        "betadisper_habitat", "betadisper_site", "mantel_elev"),
              genus = c("habitat", "site")),
  forest_only = list(subset = function(sd) !is.na(sd$habitat) & sd$habitat == "forest",
              tests = c("permanova_site", "permanova_elev", "dbrda_elev_site", "betadisper_site", "mantel_elev"),
              genus = "site"),
  subparamo_only = list(subset = function(sd) !is.na(sd$habitat) & sd$habitat == "subparamo",
              tests = c("permanova_site", "permanova_elev", "dbrda_elev_site", "betadisper_site", "mantel_elev"),
              genus = "site"),
  dom_only = list(subset = function(sd) !is.na(sd$site) & sd$site == "DOM",
              tests = c("permanova_habitat", "permanova_elev", "dbrda_elev_habitat", "betadisper_habitat", "mantel_elev"),
              genus = "habitat"),
  nv_only = list(subset = function(sd) !is.na(sd$site) & sd$site == "NV",
              tests = c("permanova_habitat", "permanova_elev", "dbrda_elev_habitat", "betadisper_habitat", "mantel_elev"),
              genus = "habitat")
)

# ---- Genus test (unchanged method) --------------------------------------------
fn_genus_da <- function(X, tt, sd, group_var) {
  grp <- sd[[group_var]]
  keep <- !is.na(grp); if (sum(keep) < 4L) return(NULL)
  grp <- as.character(grp[keep]); if (length(unique(grp)) < 2L) return(NULL)
  X <- X[keep, , drop = FALSE]
  if (!("Genus" %in% colnames(tt))) return(NULL)
  g <- tt[colnames(X), "Genus"]
  ok <- !is.na(g) & nzchar(g) & g != "unidentified"
  if (sum(ok) < 2L) return(NULL)
  G <- t(rowsum(t(X[, ok, drop = FALSE]), g[ok]))
  G <- G[, colSums(G > 0) >= GENUS_MIN_PREV, drop = FALSE]
  if (ncol(G) < 2L) return(NULL)
  R <- tryCatch(vegan::decostand(G, method = "rclr"), error = function(e) NULL)
  if (is.null(R)) return(NULL)
  p_raw <- vapply(seq_len(ncol(R)), function(j) tryCatch(kruskal.test(R[, j] ~ factor(grp))$p.value, error = function(e) NA_real_), 0)
  sig <- !is.na(p_raw) & p.adjust(p_raw, "BH") < FDR_ALPHA
  data.frame(test = paste0("genus_da_", group_var), term = group_var, n_genera_tested = ncol(R),
             n_sig_genera = as.integer(sum(sig)), sig_genera_ids = paste(colnames(R)[sig], collapse = ";"),
             stringsAsFactors = FALSE)
}

# ---- Community tests on a distance matrix --------------------------------------
dist_for <- function(X, family) {
  if (family == "rclr") return(tryCatch(vegan::vegdist(X, method = "robust.aitchison"), error = function(e) NULL))
  d_min <- min(rowSums(X)); if (d_min < RAREFY_MIN_DEPTH) return(NULL)
  tryCatch(vegan::vegdist(vegan::rrarefy(X, sample = d_min), method = "bray"), error = function(e) NULL)
}
permanova1 <- function(d, sd, rhs, term) {
  fit <- tryCatch(vegan::adonis2(as.formula(paste("d ~", rhs)), data = sd, permutations = PERMUTATIONS, by = "margin"), error = function(e) NULL)
  if (is.null(fit) || !any(rownames(fit) == term)) return(NULL)
  r <- rownames(fit) == term
  data.frame(term = term, F = fit$F[r], R2 = fit$R2[r], p = fit[["Pr(>F)"]][r])
}
dbrda1 <- function(d, sd, rhs, term) {
  fit <- tryCatch(vegan::dbrda(as.formula(paste("d ~", rhs)), data = sd), error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  a <- tryCatch(anova(fit, by = "margin", permutations = PERMUTATIONS), error = function(e) NULL)
  if (is.null(a) || !any(rownames(a) == term)) return(NULL)
  r <- rownames(a) == term
  data.frame(term = term, F = a$F[r], p = a[["Pr(>F)"]][r])
}
betadisper1 <- function(d, sd, v) {
  grp <- factor(sd[[v]]); if (nlevels(grp) < 2L) return(NULL)
  bd <- tryCatch(vegan::betadisper(d, grp), error = function(e) NULL); if (is.null(bd)) return(NULL)
  pa <- tryCatch(vegan::permutest(bd, permutations = PERMUTATIONS), error = function(e) NULL); if (is.null(pa)) return(NULL)
  data.frame(term = v, F = pa$tab$F[1L], p = pa$tab$`Pr(>F)`[1L])
}
mantel1 <- function(d, sd) {
  e <- sd$elevation; if (is.null(e) || any(is.na(e)) || length(unique(e)) < 3L) return(NULL)
  m <- tryCatch(vegan::mantel(d, dist(e), permutations = PERMUTATIONS), error = function(e) NULL); if (is.null(m)) return(NULL)
  data.frame(term = "elevation", statistic = m$statistic, p = m$signif)
}

# ---- One simulated dataset: all scenarios, both families -----------------------
run_dataset <- function(ps) {
  sd <- as(sample_data(ps), "data.frame")
  if ("root_rep_num" %in% names(sd)) {                      # soil rows out
    keep <- !is.na(sd$root_rep_num)
    if (!all(keep)) { ps <- prune_samples(rownames(sd)[keep], ps); sd <- sd[keep, , drop = FALSE] }
  }
  X <- as(otu_table(ps), "matrix"); if (taxa_are_rows(ps)) X <- t(X)
  X <- X[rownames(sd), , drop = FALSE]
  tt <- as(tax_table(ps), "matrix")
  out <- list()
  for (sn in names(SCENARIOS)) {
    sc <- SCENARIOS[[sn]]
    k <- sc$subset(sd) & rowSums(X) > 0
    if (sum(k) < 6L) next
    Xs <- X[k, , drop = FALSE]; Xs <- Xs[, colSums(Xs) > 0, drop = FALSE]; sds <- sd[k, , drop = FALSE]
    if (ncol(Xs) < 2L) next
    for (gv in sc$genus) {
      r <- fn_genus_da(Xs, tt, sds, gv)
      if (!is.null(r)) out[[length(out) + 1L]] <- cbind(scenario = sn, family = "any", n_samples = nrow(Xs), r)
    }
    for (fam in FAMILIES) {
      d <- dist_for(Xs, fam); if (is.null(d)) next
      for (tst in sc$tests) {
        r <- switch(tst,
          permanova_habitat  = permanova1(d, sds, "habitat", "habitat"),
          permanova_site     = permanova1(d, sds, "site", "site"),
          permanova_elev     = permanova1(d, sds, "elevation", "elevation"),
          dbrda_habitat_site = dbrda1(d, sds, "habitat + Condition(site)", "habitat"),
          dbrda_elev_site    = dbrda1(d, sds, "elevation + Condition(site)", "elevation"),
          dbrda_elev_habitat = dbrda1(d, sds, "elevation + Condition(habitat)", "elevation"),
          betadisper_habitat = betadisper1(d, sds, "habitat"),
          betadisper_site    = betadisper1(d, sds, "site"),
          mantel_elev        = mantel1(d, sds), NULL)
        if (!is.null(r) && nrow(r)) out[[length(out) + 1L]] <- cbind(scenario = sn, family = fam, n_samples = nrow(Xs), test = tst, r)
      }
    }
  }
  if (!length(out)) return(NULL)
  dplyr::bind_rows(out)
}

# ---- Chunk = one MC file --------------------------------------------------------
process_chunk <- function(depth_label, input_name, rule_name) {
  mc_dir   <- file.path(ROOT, depth_label)
  out_dir  <- file.path(mc_dir, "scenarios", "chunks")
  in_file  <- file.path(mc_dir, sprintf("MC_%s_%s.rds", input_name, rule_name))
  out_file <- file.path(out_dir, sprintf("scen_%s_%s.rds", input_name, rule_name))
  if (!OVERWRITE && file.exists(out_file)) return(list(status = "skipped", n = 0L, minutes = 0))
  t0 <- Sys.time()
  res <- tryCatch(readRDS(in_file), error = function(e) NULL)
  if (is.null(res)) return(list(status = "unreadable", n = 0L, minutes = 0))
  np_all <- grep("^n_plants_", names(res), value = TRUE)
  np_max <- if (length(np_all)) np_all[which.max(as.integer(sub("n_plants_", "", np_all)))] else character(0)
  collect <- list(); n_ds <- 0L
  for (slot in c(np_max, intersect("point_estimate", names(res)))) {
    is_pt <- slot == "point_estimate"
    for (it in names(res[[slot]])) {
      ps <- res[[slot]][[it]]$collapsed
      if (is.null(ps)) next
      k <- as.integer(sub("iter_", "", it))
      set.seed(SEED + 1000003L * match(input_name, KNOWN_INPUTS) + 7919L * k + 101L * is_pt)
      df <- tryCatch(run_dataset(ps), error = function(e) NULL)
      n_ds <- n_ds + 1L
      if (is.null(df)) next
      df$input <- input_name; df$rule <- rule_name
      df$n_plants <- if (is_pt) as.integer(sub("n_plants_", "", np_max)) else as.integer(sub("n_plants_", "", slot))
      df$iter <- k; df$is_point_estimate <- is_pt; df$singletons_removed <- FALSE; df$depth_label <- depth_label
      collect[[length(collect) + 1L]] <- df
    }
  }
  if (!length(collect)) return(list(status = "no rows", n = n_ds, minutes = 0))
  saveRDS(dplyr::bind_rows(collect), paste0(out_file, ".tmp")); file.rename(paste0(out_file, ".tmp"), out_file)
  list(status = "done", n = n_ds, minutes = as.numeric(difftime(Sys.time(), t0, units = "mins")))
}

# ---- Run -------------------------------------------------------------------------
jobs <- do.call(rbind, lapply(depth_dirs, function(dl) {
  f <- list.files(file.path(ROOT, dl), pattern = "^MC_.*\\.rds$")
  if (!length(f)) return(NULL)
  bn <- sub("^MC_", "", sub("\\.rds$", "", f))
  inp <- vapply(bn, function(b) { h <- KNOWN_INPUTS[startsWith(b, paste0(KNOWN_INPUTS, "_"))]; if (length(h)) h[1] else NA_character_ }, "")
  ok <- !is.na(inp)
  dir.create(file.path(ROOT, dl, "scenarios", "chunks"), recursive = TRUE, showWarnings = FALSE)
  data.frame(depth_label = dl, input = inp[ok], rule = substring(bn[ok], nchar(inp[ok]) + 2L), size = file.size(file.path(ROOT, dl, f[ok])),
             stringsAsFactors = FALSE, row.names = NULL)
}))
if (is.null(jobs) || !nrow(jobs)) stop("no MC files found under ", ROOT)
jobs <- jobs[order(-jobs$size), ]
cat(sprintf("Scenarios on real-read designs (v1)   mode = %s\n  root = %s\n  depth folders: %s\n  %d design-by-input files, %d scenarios, families: %s, %d cores\n\n",
            MODE, ROOT, paste(depth_dirs, collapse = ", "), nrow(jobs), length(SCENARIOS), paste(FAMILIES, collapse = ", "), N_CORES))
overall_t0 <- Sys.time()
run_one <- function(i) {
  o <- tryCatch(process_chunk(jobs$depth_label[i], jobs$input[i], jobs$rule[i]),
                error = function(e) list(status = paste("error:", conditionMessage(e)), n = 0L, minutes = 0))
  cat(sprintf("  [%s] %-13s %-24s %-11s datasets=%d  %.1f min\n", o$status, jobs$depth_label[i], jobs$input[i], jobs$rule[i], o$n, o$minutes))
  o
}
results <- if (N_CORES > 1L) parallel::mclapply(seq_len(nrow(jobs)), run_one, mc.cores = N_CORES, mc.preschedule = FALSE) else lapply(seq_len(nrow(jobs)), run_one)
# a lost worker returns no list: redo those one at a time
bad <- which(!vapply(results, function(r) is.list(r) && !is.null(r$status), TRUE))
if (length(bad)) { cat(sprintf("\n%d chunk(s) returned nothing; redoing one at a time\n", length(bad))); for (i in bad) results[[i]] <- run_one(i) }
st <- vapply(results, function(r) r$status, "")
cat("\nchunks by status:\n"); print(table(st))

for (dl in depth_dirs) {
  cf <- list.files(file.path(ROOT, dl, "scenarios", "chunks"), pattern = "^scen_.*\\.rds$", full.names = TRUE)
  if (!length(cf)) next
  all_rows <- dplyr::bind_rows(lapply(cf, readRDS))
  saveRDS(all_rows, file.path(ROOT, dl, "scenarios", "scenarios_all.rds"))
  cat(sprintf("%s: %d chunk files, %d rows -> %s\n", dl, length(cf), nrow(all_rows), file.path(ROOT, dl, "scenarios", "scenarios_all.rds")))
  print(as.data.frame(all_rows %>% filter(!is_point_estimate) %>% group_by(scenario, family) %>%
                        summarise(datasets = n_distinct(paste(input, rule, iter)), tests = n(), .groups = "drop")), row.names = FALSE)
}

if (MODE == "smoke") {
  done <- vapply(results, function(r) r$status == "done", TRUE)
  per_ds <- sum(vapply(results[done], function(r) r$minutes, 0)) / max(1, sum(vapply(results[done], function(r) r$n, 0L)))
  n_full <- length(depth_dirs) * length(KNOWN_INPUTS) * 12 * (FULL_ITERS + 1)
  cat(sprintf("\n%.2f min per simulated dataset here.  Rough projection for the full run (%d datasets) on %d cores: about %.1f hours\n",
              per_ds, n_full, N_CORES, per_ds * n_full / 60 / N_CORES))
}
cat(sprintf("\nAll done.  Wall time %.1f min\n", as.numeric(difftime(Sys.time(), overall_t0, units = "mins"))))

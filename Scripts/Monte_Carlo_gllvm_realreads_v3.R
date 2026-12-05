# =============================================================================
# Monte_Carlo_gllvm_realreads_v3.R
#
# Habitat effects on genera, modelled on the PCR-level rows written by
# Monte_Carlo_Generation_realreads_v2.R, to show what fewer roots, fewer PCRs
# and PCR tags do to a model-based analysis.
#
# For every design that has PCR-level rows, at native depth and the full plant
# set, the same libraries are analysed two ways:
#
#   PCR tags used      one row per PCR
#   PCR tags not used  one row per root library (PCR rows summed within root)
#
# and each of those with TWO MODELS (same genera, same counts, same offset):
#
#   joint       the GLLVM as commonly specified (fn_gllvm_habitat of
#               Monte_Carlo_diagnostics.R): all genera in one model, negative
#               binomial, ~ habitat, one latent variable, offset log(row total),
#               row.eff = ~ (1 | plant_id/root_id).  In gllvm these plant and
#               root effects are ONE value per plant / root shared by all
#               genera (community level).
#
#   per_genus   the same negative binomial model fitted to one genus at a time
#               (no latent variable, still with gllvm), so that the plant and root-within-plant
#               effects are estimated separately for every genus.  This is the
#               analysis in which PCR is nested in root within plant for each
#               genus's habitat test.
#
# Random effects follow what the rows can support:
#   >= 2 rows per root and 2 roots per plant  ->  plant + root within plant
#   >= 2 rows per plant otherwise             ->  plant
#   1 row per plant                           ->  none
# If a structure cannot be fitted, or gives no standard errors (a variance
# estimated at zero), the next simpler one is used and recorded.
# per_genus fits use the Laplace approximation and three starts per genus.
#
# WHICH TESTS COUNT  (new in v3; v2 counted every coefficient)
#   A genus x habitat contrast is tested only if the genus occurs in at least
#   MIN_PLANTS_PER_HABITAT plants (default 3) in EACH of the two habitats being
#   compared (the contrast habitat and the baseline habitat).  Of the 100 most
#   abundant genera in the real data, half occur in 16 or fewer of the 60 plants and
#   22 are missing from at least one habitat.  A genus absent from a habitat has no
#   finite estimate: in v2 every near-zero standard error was such a case and all were
#   counted as significant.  On the v2 shuffled-label fits (one input, 10 shuffles) this
#   rule brought the per-genus model with PCR tags used from 11% to 4.7% false
#   positives.  Coefficients with a standard error below MIN_SE are also set aside.
#   Untested coefficients stay in the output with testable = FALSE and p = NA;
#   Benjamini-Hochberg runs over the tested ones only.  Same rule for both models.
#
# COMPARISONS
#   each fit vs the REFERENCE of the same model and input: 2 roots x 4 PCRs,
#   PCR tags used, all plants (the point estimate of design d);
#   joint vs per_genus on identical data;
#   NULL CHECK (new in v3: for EVERY design, not only the reference): the design's
#   point-estimate data with habitat labels shuffled among plants (every plant keeps
#   all its rows).  No habitat effect exists in those data, so about 5% of tests
#   should have p < 0.05, and the number of genera called significant there is the
#   number that design x model x tags combination produces by chance.
#
# OUTPUT  (<ROOT>/gllvm_v3/)
#   fits/<job>.rds               one file per dataset x tags (re-running skips finished ones)
#   gllvm_coefficients.rds       every genus x habitat coefficient, both models
#   gllvm_fit_log.csv            one row per dataset x tags x model
#   gllvm_vs_reference.csv       one row per fit x model x habitat term
#   gllvm_summary.csv            medians by model x design x tags x habitat term
#   gllvm_joint_vs_per_genus.csv the two models on identical data
#   gllvm_null_check.csv         false-positive rates with shuffled habitat labels, by design
#   gllvm_real_vs_shuffled.csv   genera called significant: real labels next to shuffled labels
#
# USAGE (from the repo root)
#   OMP_NUM_THREADS=1 Rscript Scripts/Monte_Carlo_gllvm_realreads_v3.R smoke
#   OMP_NUM_THREADS=1 Rscript Scripts/Monte_Carlo_gllvm_realreads_v3.R run
#     smoke : reads <ROOT>_smoke, one input, point estimate + 1 iteration,
#             2 shuffles; prints minutes per fit and a projection for the full run
# =============================================================================

Sys.setenv(VECLIB_MAXIMUM_THREADS = "1", OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1")

# ---- USER PARAMETERS --------------------------------------------------------
ROOT            <- "Processed_data/MonteCarlo_realreads_v1"
DEPTH_LABEL     <- "depth_native"
GLLVM_ITERS     <- 20            # iterations per design (plus the point estimate)
N_SHUFFLES      <- 10            # null check: habitat shuffled among plants, per design and input
MIN_PLANTS_PER_HABITAT <- 3L     # genus must occur in this many plants in each habitat of a contrast
MIN_SE          <- 1e-4          # a smaller standard error is a broken fit, not a precise one
TOP_N_GENERA    <- 100L          # most abundant genera modelled
MIN_PREVALENCE  <- 5L            # genus must occur in at least this many rows
MIN_TOTAL_COUNT <- 10L
TAXON_RANK      <- "Genus"
INPUTS_TO_RUN   <- NULL          # NULL = every input found
RULES_TO_RUN    <- c("a1", "d", "pool_1r_2p", "pool_1r_3p", "pool_1r_4p", "lpr_2r_2p", "lpr_2r_3p")
REFERENCE_RULE  <- "d"
NO_RANDOMNESS   <- c("d")        # designs with identical data in every full-plant iteration at native depth
MODELS_TO_RUN   <- c("joint", "per_genus")
PER_GENUS_METHOD <- "LA"         # Laplace approximation for the per-genus mixed models
ALPHA           <- 0.05          # after Benjamini-Hochberg within a fit and habitat term
FIT_TIMEOUT_MIN <- 120           # joint model only
SEED            <- 42L
N_CORES         <- 20L
# -----------------------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)
MODE <- if (length(args)) tolower(args[1]) else ""
if (!MODE %in% c("smoke", "run")) stop("usage: Rscript <this script> smoke|run")
if (nzchar(Sys.getenv("RR_OUTPUT_ROOT"))) ROOT         <- Sys.getenv("RR_OUTPUT_ROOT")
if (nzchar(Sys.getenv("RR_N_CORES")))     N_CORES      <- as.integer(Sys.getenv("RR_N_CORES"))
if (nzchar(Sys.getenv("RR_TOP_N")))       TOP_N_GENERA <- as.integer(Sys.getenv("RR_TOP_N"))
FULL_ITERS <- GLLVM_ITERS; FULL_SHUFFLES <- N_SHUFFLES
if (MODE == "smoke") { ROOT <- paste0(ROOT, "_smoke"); GLLVM_ITERS <- 1; N_SHUFFLES <- 2; INPUTS_TO_RUN <- "fullps_nopool" }

suppressPackageStartupMessages({ library(phyloseq); library(dplyr) })
if (!requireNamespace("gllvm", quietly = TRUE)) stop("package gllvm is not installed: install.packages(\"gllvm\")")
suppressPackageStartupMessages(library(gllvm))
invisible(tryCatch(TMB::openmp(1, DLL = "gllvm"), error = function(e) NULL))   # one thread per fit
options(stringsAsFactors = FALSE, width = 250)

ALL_INPUTS <- c("fullps_nopool", "fullps_pool", "fullps_pspool",
                "fullps_nopool_withsoil", "fullps_pool_withsoil", "fullps_pspool_withsoil")
DESIGN <- c(a1 = "2 roots x 1 PCR each", d = "2 roots x 4 PCRs each",
            pool_1r_2p = "1 root x 2 PCRs", pool_1r_3p = "1 root x 3 PCRs", pool_1r_4p = "1 root x 4 PCRs",
            lpr_2r_2p = "2 roots x 2 PCRs each", lpr_2r_3p = "2 roots x 3 PCRs each")
MODEL_LABEL <- c(joint = "joint (plant/root effects shared by all genera)",
                 per_genus = "per genus (plant/root effects for each genus)")

MC_DIR  <- file.path(ROOT, DEPTH_LABEL)
OUT_DIR <- file.path(ROOT, "gllvm_v3"); FIT_DIR <- file.path(OUT_DIR, "fits")
if (!dir.exists(MC_DIR)) stop("not found: ", MC_DIR)
dir.create(FIT_DIR, recursive = TRUE, showWarnings = FALSE)
if (MODE == "smoke") unlink(list.files(FIT_DIR, full.names = TRUE))

inputs <- if (is.null(INPUTS_TO_RUN)) ALL_INPUTS else INPUTS_TO_RUN
cat(sprintf("Habitat models on real-read designs (v3)   mode = %s   gllvm %s\n  source = %s\n  models: %s\n  top %d genera, %d iteration(s) per design + point estimate, %d habitat shuffle(s), %d cores\n\n",
            MODE, as.character(packageVersion("gllvm")), MC_DIR, paste(MODELS_TO_RUN, collapse = ", "),
            TOP_N_GENERA, GLLVM_ITERS, N_SHUFFLES, N_CORES))
overall_t0 <- Sys.time()

# ---- 1. pull the PCR-level rows out of the MC files as genus tables ----------
genus_table <- function(ps) {
  X  <- as(otu_table(ps), "matrix"); if (taxa_are_rows(ps)) X <- t(X)
  sd <- as(sample_data(ps), "data.frame")
  tt <- as(tax_table(ps), "matrix")
  if (!(TAXON_RANK %in% colnames(tt))) stop("rank ", TAXON_RANK, " not in tax_table")
  g  <- tt[colnames(X), TAXON_RANK]
  ok <- !is.na(g) & nzchar(g) & g != "unidentified"
  Y  <- t(rowsum(t(X[, ok, drop = FALSE]), g[ok]))
  storage.mode(Y) <- "numeric"
  list(Y = Y, meta = data.frame(plant_id = as.character(sd$Individual_ID), root_id = as.character(sd$root_id),
                                habitat = as.character(sd$habitat), row.names = rownames(X)))
}
shuffle_habitat <- function(meta, k, input) {          # whole plants swap habitat labels
  pl  <- sort(unique(meta$plant_id))
  hab <- meta$habitat[match(pl, meta$plant_id)]
  set.seed(SEED + 7919L * k + 104729L * match(input, ALL_INPUTS))
  meta$habitat <- sample(hab)[match(meta$plant_id, pl)]
  meta
}

jobs <- list()
cat("Reading PCR-level rows...\n")
for (inp in inputs) for (rl in RULES_TO_RUN) {
  f <- file.path(MC_DIR, sprintf("MC_%s_%s.rds", inp, rl))
  if (!file.exists(f)) next
  x  <- readRDS(f)
  np <- grep("^n_plants_", names(x), value = TRUE)
  np <- np[which.max(as.integer(sub("n_plants_", "", np)))]
  slots <- list()
  if (!is.null(x$point_estimate$iter_1$long)) slots[["point"]] <- x$point_estimate$iter_1$long
  if (!(rl %in% NO_RANDOMNESS) && length(np)) for (k in seq_len(GLLVM_ITERS)) {
    pl <- x[[np]][[sprintf("iter_%d", k)]]$long
    if (!is.null(pl)) slots[[sprintf("iter_%d", k)]] <- pl
  }
  n_shuf <- 0L
  for (sn in names(slots)) {
    gt <- genus_table(slots[[sn]])
    rows_per_root <- max(table(gt$meta$root_id))
    forms <- if (rows_per_root >= 2) c("used", "not used") else "used"   # 1 PCR per root: tags change nothing
    variants <- list(list(slot = sn, meta = gt$meta))
    if (sn == "point") for (k in seq_len(N_SHUFFLES)) {
      variants[[length(variants) + 1L]] <- list(slot = sprintf("shuffle_%d", k), meta = shuffle_habitat(gt$meta, k, inp))
      n_shuf <- n_shuf + 1L
    }
    for (v in variants) for (fm in forms) jobs[[length(jobs) + 1L]] <- list(
      id = sprintf("%s__%s__%s__%s", inp, rl, v$slot, sub(" ", "", fm)),
      input = inp, rule = rl, slot = v$slot, pcr_tags = fm, Y = gt$Y, meta = v$meta)
  }
  cat(sprintf("  %-24s %-11s %d dataset(s) with PCR-level rows%s\n", inp, rl, length(slots),
              if (n_shuf) sprintf(" + %d with shuffled habitat", n_shuf) else ""))
  rm(x, slots); invisible(gc())
}
if (!length(jobs)) stop("no PCR-level rows found under ", MC_DIR, " (was it generated with realreads_v2?)")
cat(sprintf("\n%d dataset x tags combinations, each fitted with: %s\n", length(jobs), paste(MODELS_TO_RUN, collapse = ", ")))

# ---- 2. the two models -------------------------------------------------------
quiet <- function(expr) { r <- NULL; invisible(capture.output(r <- suppressWarnings(suppressMessages(expr)))); r }

gllvm_args <- function(y, meta, off, structure, num.lv, method = "VA") {
  a <- list(y = y, X = data.frame(habitat = meta$habitat), formula = ~ habitat,
            family = "negative.binomial", num.lv = num.lv, offset = off, seed = 12345L, method = method)
  if (structure == "plant + root") { a$studyDesign <- data.frame(plant_id = meta$plant_id, root_id = meta$root_id)
                                     a$row.eff <- ~ (1 | plant_id/root_id) }
  if (structure == "plant")        { a$studyDesign <- data.frame(plant_id = meta$plant_id); a$row.eff <- ~ (1 | plant_id) }
  if (structure == "root")         { a$studyDesign <- data.frame(root_id = meta$root_id);   a$row.eff <- ~ (1 | root_id) }
  a
}
coef_table <- function(mod) {            # NULL unless every term has usable standard errors
  est <- mod$params$Xcoef; se <- if (is.list(mod$sd)) mod$sd$Xcoef else NULL   # sd is FALSE after a singular fit
  if (is.null(est) || is.null(se) || !is.matrix(se)) return(NULL)
  do.call(rbind, lapply(colnames(est), function(tm) {
    s <- se[, tm]; z <- ifelse(is.na(s) | s <= 0, NA_real_, est[, tm] / s)
    data.frame(lineage = rownames(est), term = tm, estimate = est[, tm], se = s, z = z,
               p = 2 * pnorm(-abs(z)), row.names = NULL)
  }))
}

fit_joint <- function(Y, meta, off, structures) {
  for (st in structures) {
    mod <- tryCatch({
      setTimeLimit(elapsed = FIT_TIMEOUT_MIN * 60, transient = TRUE)
      quiet(do.call(gllvm::gllvm, gllvm_args(Y, meta, off, st, 1L)))
    }, error = function(e) NULL)
    setTimeLimit(elapsed = Inf)
    res <- if (is.null(mod)) NULL else coef_table(mod)
    if (!is.null(res) && any(is.finite(res$se))) { res$row_effects <- st; return(res) }
  }
  NULL
}

# One genus at a time, Laplace approximation (the usual method for a mixed model; in testing its
# estimates and standard errors matched mgcv's negative binomial mixed model to 3 decimals, while
# gllvm's default variational method gave standard errors about 15% smaller).
# A single start can stop at a degenerate solution that still reports convergence (seen in testing:
# habitat coefficient 397; log-likelihood +6.7 million), so every genus is fitted from three starts.
# A count likelihood cannot be positive, so fits with logL > 0 are discarded; of the rest the one
# with the highest log-likelihood is used.
PER_GENUS_STARTS <- list(list(control.start = list(starting.val = "zero")), list(control = list(optimizer = "nlminb")), list())
fit_per_genus <- function(Y, meta, off, structures) {
  if (structures[1] == "plant + root") structures <- c("plant + root", "plant", "root", "none")
  out <- lapply(colnames(Y), function(g) {
    for (st in structures) {
      a0 <- gllvm_args(Y[, g, drop = FALSE], meta, off, st, 0L, method = PER_GENUS_METHOD)
      mods <- lapply(PER_GENUS_STARTS, function(extra) tryCatch(quiet(do.call(gllvm::gllvm, c(a0, extra))), error = function(e) NULL))
      ll <- vapply(mods, function(m) { v <- if (is.null(m)) NA_real_ else as.numeric(m$logL)[1]; if (is.finite(v) && v <= 0) v else -Inf }, 0)
      if (!any(is.finite(ll))) next
      res <- coef_table(mods[[which.max(ll)]])
      if (!is.null(res) && all(is.finite(res$se)) && all(res$se > 0)) { res$lineage <- g; res$row_effects <- st; return(res) }
    }
    NULL
  })
  out <- out[!vapply(out, is.null, TRUE)]
  if (!length(out)) return(NULL)
  do.call(rbind, out)
}

fit_one <- function(job) {
  out_file <- file.path(FIT_DIR, paste0(job$id, ".rds"))
  if (file.exists(out_file)) return(invisible("skip"))
  Y <- job$Y; meta <- job$meta
  if (job$pcr_tags == "not used") {                 # sum PCR rows within root
    Y <- rowsum(Y, meta$root_id)
    meta <- meta[match(rownames(Y), meta$root_id), , drop = FALSE]
  }
  keep <- (colSums(Y > 0) >= MIN_PREVALENCE) & (colSums(Y) >= MIN_TOTAL_COUNT)
  Y <- Y[, keep, drop = FALSE]
  if (ncol(Y) > TOP_N_GENERA) Y <- Y[, order(colSums(Y), decreasing = TRUE)[seq_len(TOP_N_GENERA)], drop = FALSE]
  rs <- rowSums(Y) > 0
  Y <- Y[rs, , drop = FALSE]; meta <- meta[rs, , drop = FALSE]
  meta$habitat <- factor(meta$habitat); meta$plant_id <- factor(meta$plant_id); meta$root_id <- factor(meta$root_id)
  off <- log(rowSums(Y))
  plant_has <- rowsum((Y > 0) * 1, as.character(meta$plant_id)) > 0  # plant x genus
  plants_in <- rowsum(plant_has * 1, as.character(meta$habitat[match(rownames(plant_has), meta$plant_id)]))  # habitat x genus: plants with the genus
  base <- data.frame(id = job$id, input = job$input, rule = job$rule, design = unname(DESIGN[job$rule]),
                     pcr_tags = job$pcr_tags, slot = job$slot)
  enough <- ncol(Y) >= 2 && nrow(Y) >= 8 && nlevels(meta$habitat) >= 2
  structures <- "none"
  if (enough) {
    rows_per_plant <- max(table(meta$plant_id)); rows_per_root <- max(table(meta$root_id))
    roots_per_plant <- max(tapply(as.character(meta$root_id), meta$plant_id, function(v) length(unique(v))))
    structures <- c(if (rows_per_root >= 2 && roots_per_plant >= 2) "plant + root",
                    if (rows_per_plant >= 2) "plant", "none")
  }
  logs <- list(); coefs <- list()
  for (m in MODELS_TO_RUN) {
    t0 <- Sys.time()
    res <- if (!enough) NULL else if (m == "joint") fit_joint(Y, meta, off, structures) else fit_per_genus(Y, meta, off, structures)
    lg <- cbind(base, model = m, n_rows = nrow(Y), n_plants = nlevels(meta$plant_id), n_genera = ncol(Y),
                intended_effects = structures[1], genera_fitted = 0L, effects_used = NA_character_,
                status = if (!enough) "too little data" else "failed", minutes = NA_real_)
    if (!is.null(res)) {
      lev <- sub("^habitat", "", res$term)
      n_min <- pmin(plants_in[cbind(match(lev, rownames(plants_in)), match(res$lineage, colnames(plants_in)))],
                    plants_in[levels(meta$habitat)[1], res$lineage])
      res$min_plants_with_genus <- as.integer(n_min)        # the smaller count of the two habitats compared
      res$testable <- !is.na(n_min) & n_min >= MIN_PLANTS_PER_HABITAT & is.finite(res$se) & res$se >= MIN_SE
      res$p[!res$testable] <- NA_real_
      res$p_adj <- ave(res$p, res$term, FUN = function(v) p.adjust(v, "BH"))
      per_g <- res$row_effects[!duplicated(res$lineage)]
      tb <- table(factor(per_g, levels = c("plant + root", "plant", "root", "none")))
      lg$genera_fitted <- length(per_g)
      lg$effects_used  <- paste(sprintf("%s: %d", names(tb)[tb > 0], tb[tb > 0]), collapse = "; ")
      lg$status <- "ok"
      coefs[[m]] <- cbind(base[rep(1, nrow(res)), ], model = m, res, row.names = NULL)
    }
    lg$minutes <- round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 2)
    logs[[m]] <- lg
    cat(sprintf("  [%s] %-56s %-9s rows=%d genera=%d/%d effects=[%s]  %.1f min\n", lg$status, job$id, m,
                lg$n_rows, lg$genera_fitted, lg$n_genera, lg$effects_used, lg$minutes))
  }
  saveRDS(list(log = do.call(rbind, logs), coef = if (length(coefs)) do.call(rbind, coefs) else NULL), paste0(out_file, ".tmp"))
  file.rename(paste0(out_file, ".tmp"), out_file)
  invisible("done")
}

# biggest jobs first
jobs <- jobs[order(-vapply(jobs, function(j) nrow(j$Y) * (j$pcr_tags == "used") + nrow(j$Y) / 4, 0))]
if (N_CORES > 1L) {
  invisible(parallel::mclapply(jobs, fit_one, mc.cores = N_CORES, mc.preschedule = FALSE))
} else invisible(lapply(jobs, fit_one))
# a lost worker leaves no file: redo those here, one at a time
left <- jobs[!file.exists(file.path(FIT_DIR, paste0(vapply(jobs, `[[`, "", "id"), ".rds")))]
if (length(left)) { cat(sprintf("\n%d job(s) left no result; redoing one at a time\n", length(left))); invisible(lapply(left, fit_one)) }

# ---- 3. collect ---------------------------------------------------------------
fits <- lapply(list.files(FIT_DIR, pattern = "\\.rds$", full.names = TRUE), readRDS)
fit_log <- bind_rows(lapply(fits, `[[`, "log"))
coefs   <- bind_rows(lapply(fits, `[[`, "coef"))
write.csv(fit_log[order(fit_log$input, fit_log$rule, fit_log$pcr_tags, fit_log$slot, fit_log$model), ],
          file.path(OUT_DIR, "gllvm_fit_log.csv"), row.names = FALSE)
if (!nrow(coefs)) stop("no fit succeeded; see ", file.path(OUT_DIR, "gllvm_fit_log.csv"))
saveRDS(coefs, file.path(OUT_DIR, "gllvm_coefficients.rds"))
is_shuffle <- grepl("^shuffle_", coefs$slot)
real <- coefs[!is_shuffle, ]; null <- coefs[is_shuffle, ]

# ---- 4. each fit against the reference of the same model ---------------------
ref <- real[real$rule == REFERENCE_RULE & real$pcr_tags == "used" & real$slot == "point", ]
cmp <- bind_rows(lapply(split(real, paste(real$id, real$model)), function(d) {
  bind_rows(lapply(split(d, d$term), function(dt) {
    r <- ref[ref$input == dt$input[1] & ref$term == dt$term[1] & ref$model == dt$model[1], ]
    base <- dt[1, c("id", "input", "rule", "design", "pcr_tags", "slot", "model", "term")]
    base$n_genera <- nrow(dt); base$n_tested <- sum(dt$testable); base$n_significant <- sum(dt$p_adj < ALPHA, na.rm = TRUE)
    if (!nrow(r)) return(base)
    m <- merge(dt[, c("lineage", "estimate", "se", "p_adj")], r[, c("lineage", "estimate", "se", "p_adj")],
               by = "lineage", suffixes = c("", "_ref"))
    s <- !is.na(m$p_adj) & m$p_adj < ALPHA; sr <- !is.na(m$p_adj_ref) & m$p_adj_ref < ALPHA
    base$genera_shared_with_ref  <- nrow(m)
    base$ref_significant         <- sum(sr)
    base$ref_significant_recovered <- sum(s & sr)
    base$significant_not_in_ref  <- sum(s & !sr)
    base$jaccard_significant     <- if (sum(s | sr)) sum(s & sr) / sum(s | sr) else NA_real_
    base$same_sign_among_ref_sig <- if (sum(sr)) mean(sign(m$estimate[sr]) == sign(m$estimate_ref[sr])) else NA_real_
    base$estimate_correlation    <- if (nrow(m) > 2) suppressWarnings(cor(m$estimate, m$estimate_ref)) else NA_real_
    base$se_ratio_to_ref         <- median(m$se / m$se_ref, na.rm = TRUE)
    base
  }))
}))
write.csv(cmp, file.path(OUT_DIR, "gllvm_vs_reference.csv"), row.names = FALSE)
num <- names(cmp)[vapply(cmp, is.numeric, TRUE)]
summ <- cmp %>% group_by(model, design, pcr_tags, term) %>%
  summarise(n_fits = n(), across(all_of(num), ~ round(median(.x, na.rm = TRUE), 3)), .groups = "drop") %>%
  arrange(term, model, desc(design), desc(pcr_tags))
write.csv(summ, file.path(OUT_DIR, "gllvm_summary.csv"), row.names = FALSE)

# ---- 5. the two models on identical data --------------------------------------
jvp <- NULL
if (all(c("joint", "per_genus") %in% real$model)) {
  jvp <- bind_rows(lapply(split(real, paste(real$id, real$term)), function(d) {
    a <- d[d$model == "joint", ]; b <- d[d$model == "per_genus", ]
    if (!nrow(a) || !nrow(b)) return(NULL)
    m <- merge(a[, c("lineage", "estimate", "se", "p_adj")], b[, c("lineage", "estimate", "se", "p_adj")],
               by = "lineage", suffixes = c("_joint", "_per_genus"))
    sj <- !is.na(m$p_adj_joint) & m$p_adj_joint < ALPHA; sp <- !is.na(m$p_adj_per_genus) & m$p_adj_per_genus < ALPHA
    cbind(d[1, c("id", "input", "rule", "design", "pcr_tags", "slot", "term")],
          genera_in_both = nrow(m), significant_joint = sum(sj), significant_per_genus = sum(sp),
          significant_both = sum(sj & sp), joint_only = sum(sj & !sp), per_genus_only = sum(sp & !sj),
          estimate_correlation = if (nrow(m) > 2) suppressWarnings(cor(m$estimate_joint, m$estimate_per_genus)) else NA_real_,
          se_ratio_per_genus_to_joint = median(m$se_per_genus / m$se_joint, na.rm = TRUE))
  }))
  write.csv(jvp, file.path(OUT_DIR, "gllvm_joint_vs_per_genus.csv"), row.names = FALSE)
}

# ---- 6. null check: habitat labels shuffled among plants ----------------------
nullsum <- NULL; rvs <- NULL
if (nrow(null)) {
  per_fit <- null %>% group_by(input, model, rule, design, pcr_tags, slot, term) %>%
    summarise(tests = sum(testable), p_below_0.05 = sum(p < 0.05, na.rm = TRUE),
              significant_after_BH = sum(p_adj < ALPHA, na.rm = TRUE), .groups = "drop")
  nullsum <- per_fit %>% group_by(model, design, pcr_tags) %>%
    summarise(shuffles = n_distinct(paste(input, slot)), tests = sum(tests),
              share_p_below_0.05 = round(sum(p_below_0.05) / sum(tests), 3), expected = 0.05,
              median_significant_after_BH = median(significant_after_BH),
              max_significant_after_BH = max(significant_after_BH), .groups = "drop") %>%
    arrange(model, desc(design), desc(pcr_tags))
  write.csv(nullsum, file.path(OUT_DIR, "gllvm_null_check.csv"), row.names = FALSE)
  rvs <- cmp %>% group_by(model, design, pcr_tags) %>%
    summarise(genera_tested = median(n_tested), significant_real_labels = median(n_significant), .groups = "drop") %>%
    left_join(nullsum[, c("model", "design", "pcr_tags", "median_significant_after_BH", "max_significant_after_BH", "share_p_below_0.05")],
              by = c("model", "design", "pcr_tags")) %>%
    rename(significant_shuffled_labels = median_significant_after_BH, max_shuffled = max_significant_after_BH,
           null_share_p_below_0.05 = share_p_below_0.05) %>%
    arrange(model, desc(design), desc(pcr_tags))
  write.csv(rvs, file.path(OUT_DIR, "gllvm_real_vs_shuffled.csv"), row.names = FALSE)
}

# ---- 7. print -----------------------------------------------------------------
real_log <- fit_log[!grepl("^shuffle_", fit_log$slot), ]
cat("\nFits by model, design and tags (effects_used: joint = one structure per fit; per genus = number of genera per structure, median):\n")
print(as.data.frame(real_log %>% group_by(model, design, pcr_tags, intended_effects, status) %>%
                      summarise(fits = n(), rows = median(n_rows), genera = median(n_genera),
                                genera_fitted = median(genera_fitted), effects_used = effects_used[1],
                                median_minutes = median(minutes), .groups = "drop")), row.names = FALSE)
show <- c("design", "pcr_tags", "term", "n_fits", "n_tested", "n_significant", "ref_significant", "ref_significant_recovered",
          "significant_not_in_ref", "jaccard_significant", "same_sign_among_ref_sig", "estimate_correlation", "se_ratio_to_ref")
for (m in intersect(MODELS_TO_RUN, unique(summ$model))) {
  cat(sprintf("\nMODEL: %s\nmedians by design (reference = %s, PCR tags used, all plants, same model; alpha = %.2f after BH):\n",
              MODEL_LABEL[m], DESIGN[REFERENCE_RULE], ALPHA))
  print(as.data.frame(summ[summ$model == m, intersect(show, names(summ))]), row.names = FALSE)
}
if (!is.null(jvp) && nrow(jvp)) {
  cat("\nThe two models on identical data (medians by design and tags):\n")
  print(as.data.frame(jvp %>% group_by(design, pcr_tags, term) %>%
                        summarise(across(genera_in_both:se_ratio_per_genus_to_joint, ~ round(median(.x, na.rm = TRUE), 3)), .groups = "drop") %>%
                        arrange(term, desc(design), desc(pcr_tags))), row.names = FALSE)
}
if (!is.null(rvs)) {
  cat("\nGENERA CALLED SIGNIFICANT PER HABITAT CONTRAST: real labels next to habitat labels shuffled among plants\n",
      "(medians per fit and contrast; shuffled = what the design x model x tags combination produces with no habitat effect;\n",
      " null_share_p_below_0.05 should be 0.05)\n", sep = "")
  print(as.data.frame(rvs), row.names = FALSE)
}

if (MODE == "smoke") {
  ok <- fit_log[fit_log$status == "ok", ]
  ok$kind <- ifelse(grepl("^shuffle_", ok$slot), "shuffle", "data")
  per <- ok %>% group_by(rule, pcr_tags, kind) %>% summarise(datasets = n_distinct(id), cpu = sum(minutes), .groups = "drop") %>%
    mutate(per_dataset = cpu / datasets)
  n_inputs <- length(ALL_INPUTS)
  full_cpu_min <- sum(ifelse(per$kind == "shuffle", per$per_dataset * n_inputs * FULL_SHUFFLES,
                             per$per_dataset * n_inputs * ifelse(per$rule %in% NO_RANDOMNESS, 1, FULL_ITERS + 1)))
  cat(sprintf("\nRough projection for the full run (%d inputs, %d iterations, %d shuffles) on %d cores: about %.1f hours\n",
              n_inputs, FULL_ITERS, FULL_SHUFFLES, N_CORES, full_cpu_min / 60 / N_CORES))
}
cat(sprintf("\nAll done.  Wall time %.1f min\nresults: %s\n",
            as.numeric(difftime(Sys.time(), overall_t0, units = "mins")), OUT_DIR))

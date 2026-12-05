#!/usr/bin/env Rscript
# =============================================================================
# gllvm_probe.R
#
# Diagnostic to figure out why every gllvm fit returned NULL during the patch.
# Step through:
#   1. Confirm column name fix (plant_id_col = "Individual_ID") works
#   2. Try three gllvm syntaxes:
#      (a) two random row effects, ~(1|site) + (1|plant_id)   [paper-spec]
#      (b) single random row effect, ~(1|plant_id)            [fallback]
#      (c) no row effects                                      [simplest]
#   3. For whichever fit succeeds, dump the structure of mod$params and mod$sd
#      so we can see if the coefficient extraction (mod$params$Xcoef etc.)
#      changed between gllvm 1.x and 2.0.
#
# Runtime: a single fit on the rule-d long form (~480 rows, ~30 genera) at
# n_plants=5 takes 30-90 seconds.  Total probe runtime: ~3-5 minutes.
#
# USAGE (from repo root on astbury):
#   Rscript Scripts/gllvm_probe.R 2>&1 | tee gllvm_probe.log
# =============================================================================

suppressPackageStartupMessages({
  library(phyloseq); library(gllvm); library(dplyr)
})
cat("gllvm version:", as.character(packageVersion("gllvm")), "\n\n")

res  <- readRDS("Processed_data/MonteCarlo/MC_fullps_nopool_d.rds")
pair <- res[["n_plants_5"]][["iter_1"]]
ps   <- pair$long
cat("Input ps_long: nsamples =", nsamples(ps), ", ntaxa =", ntaxa(ps), "\n\n")

# Source helpers from the (now-fixed) diagnostics
DEFINE_ONLY <- TRUE
source("Scripts/Monte_Carlo_diagnostics.R")

ps <- .prep_root_only(ps)
sd <- as(sample_data(ps), "data.frame")

sd$habitat  <- factor(sd$habitat)
sd$site     <- factor(sd$site)
sd$plant_id <- factor(sd$Individual_ID)

cat("Habitat levels:   ", paste(levels(sd$habitat), collapse = ", "), "\n")
cat("Site levels:      ", paste(levels(sd$site),    collapse = ", "), "\n")
cat("Plant_id n levels:", nlevels(sd$plant_id), "\n")
cat("Rows-per-plant distribution:\n")
print(table(table(sd$plant_id)))

# Build Y at genus level
tt <- as(tax_table(ps), "matrix")
X  <- as(otu_table(ps), "matrix"); if (taxa_are_rows(ps)) X <- t(X)
taxa_at_rank <- tt[colnames(X), "Genus"]
valid <- !is.na(taxa_at_rank) & nzchar(taxa_at_rank) &
         taxa_at_rank != "unidentified"
cat(sprintf("\nGenus-level taxa: %d total, %d valid (named & known)\n",
            length(taxa_at_rank), sum(valid)))

taxa_valid <- taxa_at_rank[valid]
X_valid    <- X[, valid, drop = FALSE]
levs <- sort(unique(taxa_valid))
Y <- vapply(levs, function(L)
  rowSums(X_valid[, taxa_valid == L, drop = FALSE]),
  numeric(nrow(X_valid)))
rownames(Y) <- rownames(X_valid)

prev <- colSums(Y > 0)
tot  <- colSums(Y)
keep <- prev >= 5 & tot >= 10
cat(sprintf("Genera passing prevalence (>=5 samples) AND total>=10: %d / %d\n",
            sum(keep), length(keep)))
Y <- Y[, keep, drop = FALSE]

lib_size <- rowSums(Y)
keep_s   <- lib_size > 0
Y        <- Y[keep_s, , drop = FALSE]
sd_m     <- sd[match(rownames(Y), rownames(sd)), , drop = FALSE]
lib_size <- rowSums(Y)

cat(sprintf("\nFinal Y matrix: %d samples x %d genera\n", nrow(Y), ncol(Y)))
cat("median sample depth (kept genera only):",
    as.integer(median(lib_size)), "\n\n")

# --- ATTEMPT 1: paper-spec two random row effects ---------------------------
cat("=== ATTEMPT 1: row.eff = ~(1|site) + (1|plant_id) [paper spec] ===\n")
t1 <- Sys.time()
fit1 <- tryCatch({
  gllvm::gllvm(
    y           = Y,
    X           = data.frame(habitat = sd_m$habitat),
    formula     = ~ habitat,
    studyDesign = data.frame(site = sd_m$site, plant_id = sd_m$plant_id),
    row.eff     = ~ (1 | site) + (1 | plant_id),
    family      = "negative.binomial",
    num.lv      = 1,
    offset      = log(lib_size),
    seed        = 12345L
  )
}, error = function(e) {
  cat("ERROR:", conditionMessage(e), "\n"); NULL
})
cat(sprintf("Attempt 1 elapsed: %.1fs ; result: %s\n\n",
            as.numeric(difftime(Sys.time(), t1, units = "secs")),
            if (is.null(fit1)) "FAILED" else "OK"))

# --- ATTEMPT 2: single random row effect, plant_id only ---------------------
cat("=== ATTEMPT 2: row.eff = ~(1|plant_id) only ===\n")
t2 <- Sys.time()
fit2 <- tryCatch({
  gllvm::gllvm(
    y           = Y,
    X           = data.frame(habitat = sd_m$habitat),
    formula     = ~ habitat,
    studyDesign = data.frame(plant_id = sd_m$plant_id),
    row.eff     = ~ (1 | plant_id),
    family      = "negative.binomial",
    num.lv      = 1,
    offset      = log(lib_size),
    seed        = 12345L
  )
}, error = function(e) {
  cat("ERROR:", conditionMessage(e), "\n"); NULL
})
cat(sprintf("Attempt 2 elapsed: %.1fs ; result: %s\n\n",
            as.numeric(difftime(Sys.time(), t2, units = "secs")),
            if (is.null(fit2)) "FAILED" else "OK"))

# --- ATTEMPT 3: no random row effects (simplest) ----------------------------
cat("=== ATTEMPT 3: no row effects ===\n")
t3 <- Sys.time()
fit3 <- tryCatch({
  gllvm::gllvm(
    y       = Y,
    X       = data.frame(habitat = sd_m$habitat),
    formula = ~ habitat,
    family  = "negative.binomial",
    num.lv  = 1,
    offset  = log(lib_size),
    seed    = 12345L
  )
}, error = function(e) {
  cat("ERROR:", conditionMessage(e), "\n"); NULL
})
cat(sprintf("Attempt 3 elapsed: %.1fs ; result: %s\n\n",
            as.numeric(difftime(Sys.time(), t3, units = "secs")),
            if (is.null(fit3)) "FAILED" else "OK"))

# --- For whichever fit succeeded, dump structure of params and sd -----------
for (n in c("fit1", "fit2", "fit3")) {
  fit <- get(n)
  if (!is.null(fit)) {
    cat(sprintf("\n=== Structure of successful %s ===\n", n))
    cat("class(fit):", paste(class(fit), collapse = " "), "\n")
    cat("\nNames of fit$params:\n"); print(names(fit$params))
    if (!is.null(fit$params$Xcoef)) {
      cat("\nfit$params$Xcoef dim:", paste(dim(fit$params$Xcoef), collapse = " x "),
          "\n")
      cat("fit$params$Xcoef colnames:",
          paste(colnames(fit$params$Xcoef), collapse = ", "), "\n")
      cat("First 3 rows of Xcoef:\n")
      print(head(fit$params$Xcoef, 3))
    } else {
      cat("\nNo fit$params$Xcoef -- checking alternatives:\n")
    }
    cat("\nNames of fit$sd:\n"); print(names(fit$sd))
    if (!is.null(fit$sd$Xcoef)) {
      cat("\nfit$sd$Xcoef dim:", paste(dim(fit$sd$Xcoef), collapse = " x "), "\n")
    }
    # gllvm 2.0 alternative: coef.gllvm() / summary.gllvm()
    cat("\nTrying summary(fit)$Coef.tableX (gllvm summary table):\n")
    sm <- tryCatch(summary(fit), error = function(e) {
      cat("summary() failed:", conditionMessage(e), "\n"); NULL
    })
    if (!is.null(sm)) {
      cat("summary() returned class:", paste(class(sm), collapse = " "), "\n")
      cat("names(sm):\n"); print(names(sm))
      if (!is.null(sm$Coef.tableX)) {
        cat("sm$Coef.tableX dim:", paste(dim(sm$Coef.tableX), collapse = " x "),
            "\n")
        cat("head:\n"); print(head(sm$Coef.tableX, 5))
      }
    }
    cat("\nTrying coef(fit):\n")
    cf <- tryCatch(coef(fit), error = function(e) {
      cat("coef() failed:", conditionMessage(e), "\n"); NULL
    })
    if (!is.null(cf)) {
      cat("class:", paste(class(cf), collapse = " "), "\n")
      cat("names/structure:\n"); print(str(cf, max.level = 2))
    }
    break
  }
}

cat("\n=== Probe complete ===\n")

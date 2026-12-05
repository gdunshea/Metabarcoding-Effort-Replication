#!/usr/bin/env Rscript
# =============================================================================
# gamma_extrapolation_audit_v1.R
# -----------------------------------------------------------------------------
# Question: is the "per-root lab pooling beats full indexing on asymptotic
# gamma" result real biology, or an artefact of the Chao1 extrapolation used to
# equalise per-plant sequencing effort?
#
# The suspicion: the fully indexed design splits B_plant across 8 libraries, so
# each library sits at ~20k target vs ~18k native depth -> almost no headroom to
# extrapolate. Per-root pooled designs split across 2 libraries, so each sits at
# ~82k target vs ~18k native -> ~64k reads of headroom, AND their Chao1 gap is
# summed over 3-4 contributing PCRs instead of 1. Every extrapolated OTU enters
# as a singleton, and Chao1 is quadratic in f1. That would hand the pooled
# designs an edge that has nothing to do with biology.
#
# DECISIVE TEST: compare rules on OBSERVED gamma (pre-extrapolation). If full
# indexing leads on observed and trails on asymptotic, the result is artefact.
#
# RUN ON ASTBURY:
#   cd ~/data/glennsdata/Metabarcoding-replication
#   Rscript Scripts/gamma_extrapolation_audit_v1.R 2>&1 | tee gamma_audit_v1.log
#
# Reads one .rds at a time and gc()s between; no bulk loading.
# Phase 0-1 always run and always print, even if Phase 2 finds nothing.
# =============================================================================

options(stringsAsFactors = FALSE, width = 200)
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(purrr); library(tibble)
})

MC_DIR   <- "Processed_data/MonteCarlo_evenLibs_v3"
OUT_DIR  <- file.path(MC_DIR, "summaries", "tables")
MAX_SCAN <- 400          # cap on files scanned in phase 2
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

hr <- function(x) cat("\n", strrep("=", 78), "\n== ", x, "\n", strrep("=", 78), "\n", sep = "")

# -----------------------------------------------------------------------------
# PHASE 0: where do the files actually live?
# -----------------------------------------------------------------------------
hr("PHASE 0: directory layout")

if (!dir.exists(MC_DIR)) stop("MC_DIR not found: ", MC_DIR, " -- run from the repo root.")

all_rds <- list.files(MC_DIR, pattern = "\\.rds$", recursive = TRUE, full.names = TRUE)
cat("total .rds under ", MC_DIR, ": ", length(all_rds), "\n\n", sep = "")

if (length(all_rds) == 0) stop("No .rds files found under ", MC_DIR)

layout <- tibble(path = all_rds) %>%
  mutate(dir  = dirname(path),
         size = file.size(path)) %>%
  group_by(dir) %>%
  summarise(n_files   = n(),
            total_mb  = round(sum(size) / 1e6, 1),
            median_mb = round(median(size) / 1e6, 2),
            example   = basename(path[1]),
            .groups   = "drop") %>%
  arrange(desc(n_files))
print(as.data.frame(layout))

# pick the directory holding the per-(input, rule) MC outputs: most files,
# excluding the scenarios directory
cand <- layout %>% filter(!grepl("scenario", dir, ignore.case = TRUE))
if (nrow(cand) == 0) cand <- layout
DIAG_DIR <- cand$dir[1]
cat("\n--> scanning: ", DIAG_DIR, "\n", sep = "")

files <- list.files(DIAG_DIR, pattern = "\\.rds$", full.names = TRUE)
cat("files here: ", length(files), "\n", sep = "")
cat("\nfirst 10 filenames:\n"); print(basename(head(files, 10)))

# -----------------------------------------------------------------------------
# PHASE 1: what is inside one of these objects?
# -----------------------------------------------------------------------------
hr("PHASE 1: structure of one object")

probe <- readRDS(files[1])
cat("class: ", paste(class(probe), collapse = "/"), "\n")
cat("length: ", length(probe), "\n")
cat("names (top level):\n"); print(names(probe))
cat("\nattributes:\n"); print(setdiff(names(attributes(probe)), "names"))
for (a in setdiff(names(attributes(probe)), c("names", "class"))) {
  v <- attr(probe, a); if (length(v) <= 10) cat("  attr ", a, ": ", paste(v, collapse = ", "), "\n", sep = "")
}

cat("\n--- str() to depth 3 ---\n")
str(probe, max.level = 3, list.len = 40, vec.len = 3)

# Collect every column name appearing in any data.frame anywhere in the object,
# so we can see what is actually available rather than guessing.
collect_cols <- function(x, depth = 0, acc = character()) {
  if (depth > 5) return(acc)
  if (is.data.frame(x)) return(c(acc, names(x)))
  if (is.list(x)) for (el in x) acc <- collect_cols(el, depth + 1, acc)
  acc
}
cols <- unique(collect_cols(probe))
cat("\n--- all data.frame column names found in this object (", length(cols), ") ---\n", sep = "")
print(sort(cols))

# flag the ones we care about
pat <- c(gamma = "gamma", asymp = "asymp|chao|estimat", obs = "s_obs|sobs|observed|richness|q0",
         f1 = "f1|singleton", f2 = "f2|doubleton", extrap = "extrap|n_new|new_otu|added",
         depth = "depth|reads|libsize|lib_size", rule = "^rule", nplants = "n_plants")
cat("\n--- columns matching the fields this audit needs ---\n")
for (nm in names(pat)) {
  hits <- grep(pat[[nm]], cols, ignore.case = TRUE, value = TRUE)
  cat(sprintf("%-8s : %s\n", nm, if (length(hits)) paste(hits, collapse = ", ") else "*** NONE FOUND ***"))
}

rm(probe); invisible(gc())

# -----------------------------------------------------------------------------
# PHASE 2: extract per-rule gamma quantities across all files
# -----------------------------------------------------------------------------
hr("PHASE 2: per-rule extraction")

# find the first data.frame in the object that contains a column matching `want`
find_df <- function(x, want, depth = 0) {
  if (depth > 5) return(NULL)
  if (is.data.frame(x) && any(grepl(want, names(x), ignore.case = TRUE))) return(x)
  if (is.list(x)) for (el in x) { r <- find_df(el, want, depth + 1); if (!is.null(r)) return(r) }
  NULL
}
getcol <- function(df, pattern) {
  if (is.null(df)) return(NA_real_)
  j <- grep(pattern, names(df), ignore.case = TRUE)
  if (!length(j)) return(NA_real_)
  v <- suppressWarnings(as.numeric(df[[j[1]]]))
  if (all(is.na(v))) NA_real_ else median(v, na.rm = TRUE)
}
rule_of <- function(x, path) {
  for (a in c("rule", "rule_id", "rule_label")) if (!is.null(attr(x, a))) return(as.character(attr(x, a))[1])
  d <- find_df(x, "^rule$")
  if (!is.null(d)) return(as.character(d[["rule"]][1]))
  b <- basename(path)
  m <- regmatches(b, regexpr("(pool_[12]r_[234]p|lpr_2r_[234]p|_(a1|b1|c2|a|b|c|d)_)", b))
  if (length(m)) return(gsub("_", "", m[1]))
  NA_character_
}

scan_files <- head(files, MAX_SCAN)
cat("scanning ", length(scan_files), " files...\n", sep = "")

rows <- vector("list", length(scan_files))
for (i in seq_along(scan_files)) {
  f <- scan_files[i]
  if (file.size(f) < 1000) { next }                       # size check, not full read
  x <- try(readRDS(f), silent = TRUE)
  if (inherits(x, "try-error")) { cat("  unreadable: ", basename(f), "\n"); next }

  pe <- if (!is.null(x$point_estimate)) x$point_estimate else x

  d_gam <- find_df(pe, "gamma|asymp|chao")
  d_ext <- find_df(pe, "extrap|n_new|new_otu")
  d_dep <- find_df(pe, "depth|realised_reads|lib_size")

  rows[[i]] <- tibble(
    file        = basename(f),
    rule        = rule_of(x, f),
    gamma_asymp = getcol(d_gam, "asymp|chao"),
    gamma_obs   = getcol(d_gam, "s_obs|sobs|observed|q0"),
    f1          = getcol(d_gam, "f1|singleton"),
    f2          = getcol(d_gam, "f2|doubleton"),
    n_new       = getcol(d_ext, "extrap|n_new|new_otu|added"),
    reads       = getcol(d_dep, "realised_reads|depth|lib_size")
  )
  if (i %% 25 == 0) { cat("  ", i, "/", length(scan_files), "\n", sep = ""); invisible(gc()) }
  rm(x, pe); invisible(gc())
}

dat <- bind_rows(rows)
if (nrow(dat) == 0 || all(is.na(dat$rule))) {
  cat("\n*** Could not identify rules or gamma fields automatically.\n")
  cat("*** Send me the PHASE 1 output above (the column-name list) and I'll\n")
  cat("*** rewrite phase 2 against the real field names.\n")
  quit(save = "no", status = 0)
}

summ <- dat %>%
  filter(!is.na(rule)) %>%
  group_by(rule) %>%
  summarise(across(c(gamma_asymp, gamma_obs, f1, f2, n_new, reads),
                   ~ median(.x, na.rm = TRUE)), n = n(), .groups = "drop") %>%
  mutate(
    inflation  = round(gamma_asymp / gamma_obs, 3),
    pct_extrap = round(100 * n_new / gamma_asymp, 1),
    chao_check = round(gamma_obs + f1^2 / (2 * pmax(f2, 1)), 0)
  ) %>%
  arrange(desc(gamma_asymp))

hr("RESULT")
print(as.data.frame(summ), digits = 5)

write.csv(summ, file.path(OUT_DIR, "06b_gamma_extrapolation_audit.csv"), row.names = FALSE)
cat("\n-> ", file.path(OUT_DIR, "06b_gamma_extrapolation_audit.csv"), "\n", sep = "")

hr("VERDICT")
o <- summ %>% filter(!is.na(gamma_obs))
if (nrow(o) >= 2) {
  top_a <- summ$rule[which.max(summ$gamma_asymp)]
  top_o <- o$rule[which.max(o$gamma_obs)]
  cat("best on ASYMPTOTIC gamma : ", top_a, "\n", sep = "")
  cat("best on OBSERVED   gamma : ", top_o, "\n\n", sep = "")
  if (!identical(top_a, top_o)) {
    cat("*** The ordering FLIPS between observed and asymptotic gamma.\n")
    cat("*** The reported result is an extrapolation artefact, not biology.\n")
    cat("*** Section 6 needs rewriting; report observed gamma as the headline.\n")
  } else {
    cat("Ordering is consistent between observed and asymptotic gamma.\n")
    cat("The result survives; the read-efficiency explanation stands.\n")
  }
  cat("\nInflation factor (asymptotic / observed) by rule -- if this is much\n")
  cat("larger for the pooled designs than for full indexing, extrapolation is\n")
  cat("doing the work regardless of which rule ends up on top:\n\n")
  print(as.data.frame(summ %>% select(rule, gamma_obs, gamma_asymp, inflation, pct_extrap, n_new, f1)), digits = 5)
} else {
  cat("Observed gamma not recoverable from these objects.\n")
  cat("Fallback: rerun Section 6 with extrapolation disabled and compare.\n")
}

cat("\nDone.\n")

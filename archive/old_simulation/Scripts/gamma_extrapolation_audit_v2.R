#!/usr/bin/env Rscript
# =============================================================================
# gamma_extrapolation_audit_v2.R
# -----------------------------------------------------------------------------
# v1 looked for stored gamma fields. There are none -- the MC files hold
# per-iteration phyloseq objects. So compute everything from the count matrices
# instead, which is the better test anyway.
#
# THE FINGERPRINT
# Extrapolated OTUs are inserted with exactly 1 read each (Chao1 singletons);
# leftover reads go multinomially to OTUs that were already detected. So an OTU
# whose count is 1 in every sample it appears in is almost certainly
# extrapolated, never natively sequenced. That gives a direct handle:
#
#   S_obs_all     richness including everything
#   S_obs_real    richness after dropping OTUs that never exceed 1 read anywhere
#   sing_frac     (S_obs_all - S_obs_real) / S_obs_all   <- extrapolation load
#   chao_all      Chao1 on the full matrix (what the report currently uses)
#   chao_real     Chao1 after dropping the never-above-1 OTUs
#   S_rare        richness after rarefying every plant to a common depth
#
# If the fully indexed design leads on S_obs_real / chao_real / S_rare but
# trails on chao_all, the published ordering is an extrapolation artefact.
#
# RUN ON ASTBURY:
#   cd ~/data/glennsdata/Metabarcoding-replication
#   Rscript Scripts/gamma_extrapolation_audit_v2.R 2>&1 | tee gamma_audit_v2.log
#
# Uses only the deterministic point_estimate iteration -- one matrix per file,
# no averaging over 200 iterations, fast, and it is the paper analogue.
# Serial, one file at a time, gc() between. No mclapply.
# =============================================================================

options(stringsAsFactors = FALSE, width = 220)
suppressPackageStartupMessages({
  library(phyloseq); library(vegan); library(dplyr); library(tibble); library(tidyr)
})

MC_DIR  <- "Processed_data/MonteCarlo_evenLibs_v3"
OUT_DIR <- file.path(MC_DIR, "summaries", "tables")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

hr <- function(x) cat("\n", strrep("=", 84), "\n== ", x, "\n", strrep("=", 84), "\n", sep = "")

# -----------------------------------------------------------------------------
# locate the MC matrix files
# -----------------------------------------------------------------------------
hr("PHASE 0: files")

all_rds <- list.files(MC_DIR, pattern = "\\.rds$", recursive = TRUE, full.names = TRUE)
all_rds <- all_rds[!grepl("scenario|summar", all_rds, ignore.case = TRUE)]
if (!length(all_rds)) stop("no MC .rds found under ", MC_DIR)

info <- tibble(path = all_rds, base = basename(all_rds), mb = round(file.size(all_rds)/1e6, 1))
cat("candidate files: ", nrow(info), "   total ", round(sum(info$mb)/1024, 1), " GB\n\n", sep = "")
cat("--- filename sample (so we can see how rule / input / n_plants are encoded) ---\n")
print(as.data.frame(head(info[, c("base", "mb")], 20)))

RULES <- c("pool_1r_2p","pool_1r_3p","pool_1r_4p","pool_2r_2p","pool_2r_3p",
           "lpr_2r_2p","lpr_2r_3p","lpr_2r_4p","a1","b1","c2","a","b","c","d")

parse_rule <- function(b) {
  for (r in RULES) {
    if (grepl(paste0("(^|[^A-Za-z0-9])", r, "([^A-Za-z0-9]|$)"), b)) return(r)
  }
  NA_character_
}
parse_np <- function(b) {
  m <- regmatches(b, regexpr("(?<=n?_?plants?_?)[0-9]+", b, perl = TRUE))
  if (length(m)) as.integer(m[1]) else NA_integer_
}

info <- info %>% mutate(rule = vapply(base, parse_rule, ""), n_plants = vapply(base, parse_np, 0L))
cat("\nrules parsed from filenames:\n"); print(table(info$rule, useNA = "ifany"))
cat("\nn_plants parsed from filenames:\n"); print(table(info$n_plants, useNA = "ifany"))

if (all(is.na(info$rule))) {
  cat("\n*** Could not parse rule from filenames. Paste the filename sample above\n")
  cat("*** and I will fix the parser.\n"); quit(save = "no", status = 0)
}

# keep full-effort files only, if n_plants is encoded
work <- info %>% filter(!is.na(rule))
if (any(!is.na(work$n_plants) & work$n_plants == 5)) {
  work <- work %>% filter(n_plants == 5)
  cat("\nfiltered to n_plants = 5: ", nrow(work), " files\n", sep = "")
} else {
  cat("\nn_plants not in filenames; using all ", nrow(work), " files\n", sep = "")
}

# -----------------------------------------------------------------------------
# metrics from one count matrix
# -----------------------------------------------------------------------------
otu_mat <- function(ps) {
  m <- as(otu_table(ps), "matrix")
  if (taxa_are_rows(ps)) m <- t(m)          # rows = samples
  storage.mode(m) <- "numeric"
  m[, colSums(m) > 0, drop = FALSE]
}

chao1 <- function(tot) {
  S <- sum(tot > 0); f1 <- sum(tot == 1); f2 <- sum(tot == 2)
  if (f2 > 0) S + f1^2 / (2 * f2) else S + f1 * (f1 - 1) / 2
}

metrics <- function(m, rare_depth) {
  tot     <- colSums(m)
  maxper  <- apply(m, 2, max)               # max count in any single sample
  keep    <- maxper >= 2                    # never-above-1 OTUs are the extrapolation signature
  m_real  <- m[, keep, drop = FALSE]
  tot_r   <- colSums(m_real)

  # common-depth richness
  d <- min(rowSums(m))
  S_rare <- NA_real_
  if (!is.na(rare_depth) && rare_depth >= 1 && d >= rare_depth) {
    mr <- suppressWarnings(rrarefy(round(m), rare_depth))
    S_rare <- sum(colSums(mr) > 0)
  }

  tibble(
    n_samples   = nrow(m),
    reads_tot   = sum(m),
    reads_med   = median(rowSums(m)),
    S_obs_all   = sum(tot > 0),
    S_obs_real  = sum(tot_r > 0),
    n_neverGT1  = sum(!keep),
    sing_frac   = round(sum(!keep) / sum(tot > 0), 4),
    f1_all      = sum(tot == 1),
    f2_all      = sum(tot == 2),
    chao_all    = chao1(tot),
    chao_real   = chao1(tot_r),
    S_rare      = S_rare
  )
}

# -----------------------------------------------------------------------------
# pass 1: find a common rarefaction depth
# -----------------------------------------------------------------------------
hr("PHASE 1: common rarefaction depth")

probe_files <- work$path[!duplicated(work$rule)]          # one file per rule
mins <- c()
for (f in probe_files) {
  x <- try(readRDS(f), silent = TRUE); if (inherits(x, "try-error")) next
  ps <- x$point_estimate[[1]]$collapsed
  if (is.null(ps)) { rm(x); gc(); next }
  mins <- c(mins, min(rowSums(otu_mat(ps))))
  rm(x, ps); invisible(gc())
}
RARE <- if (length(mins)) floor(min(mins) * 0.95) else NA_real_
cat("min per-plant depth across rules: ", if (length(mins)) min(mins) else NA,
    "\nrarefying all rules to: ", RARE, "\n", sep = "")

# -----------------------------------------------------------------------------
# pass 2: all files
# -----------------------------------------------------------------------------
hr("PHASE 2: computing")

res <- vector("list", nrow(work)); t0 <- Sys.time()
for (i in seq_len(nrow(work))) {
  f <- work$path[i]
  if (file.size(f) < 1000) next
  x <- try(readRDS(f), silent = TRUE)
  if (inherits(x, "try-error")) { cat("  unreadable: ", work$base[i], "\n"); next }
  ps <- try(x$point_estimate[[1]]$collapsed, silent = TRUE)
  if (inherits(ps, "try-error") || is.null(ps)) { rm(x); invisible(gc()); next }

  m <- otu_mat(ps)
  res[[i]] <- bind_cols(tibble(file = work$base[i], rule = work$rule[i]), metrics(m, RARE))

  rm(x, ps, m); invisible(gc())
  if (i %% 10 == 0) cat("  ", i, "/", nrow(work), "  (",
                        round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min)\n", sep = "")
}

dat <- bind_rows(res)
if (!nrow(dat)) stop("no matrices extracted")

summ <- dat %>%
  group_by(rule) %>%
  summarise(n_files = n(), across(-file, ~ median(.x, na.rm = TRUE)), .groups = "drop") %>%
  mutate(inflation = round(chao_all / S_obs_all, 3)) %>%
  arrange(desc(chao_all))

hr("RESULT: gamma by design, with and without the extrapolation signature")
print(as.data.frame(summ %>% select(rule, n_files, reads_med, S_obs_all, S_obs_real,
                                    sing_frac, S_rare, chao_all, chao_real, inflation)), digits = 6)

write.csv(summ, file.path(OUT_DIR, "06b_gamma_extrapolation_audit.csv"), row.names = FALSE)
cat("\n-> ", file.path(OUT_DIR, "06b_gamma_extrapolation_audit.csv"), "\n", sep = "")

# -----------------------------------------------------------------------------
hr("VERDICT")

rk <- function(col) summ$rule[order(summ[[col]], decreasing = TRUE)]
cat("Top 5 by each measure\n\n")
for (cl in c("chao_all", "chao_real", "S_obs_all", "S_obs_real", "S_rare")) {
  if (all(is.na(summ[[cl]]))) next
  cat(sprintf("%-11s : %s\n", cl, paste(head(rk(cl), 5), collapse="  >  ")))
}

d_rank_all  <- which(rk("chao_all")  == "d")
d_rank_real <- which(rk("chao_real") == "d")
cat("\nFully indexed design rank: ", d_rank_all, " on chao_all, ",
    d_rank_real, " on chao_real\n", sep = "")

cat("\nExtrapolation load (fraction of OTUs never exceeding 1 read in any sample):\n\n")
print(as.data.frame(summ %>% select(rule, sing_frac, n_neverGT1, S_obs_all) %>%
                      arrange(desc(sing_frac))), digits = 4)

cat("\nRead this as follows.\n")
cat(" * If sing_frac is much higher for the pooled designs than for the fully\n")
cat("   indexed design, extrapolation is inserting the extra richness.\n")
cat(" * If full indexing outranks the pooled designs on S_obs_real / chao_real /\n")
cat("   S_rare while trailing on chao_all, Section 6 is reporting an artefact.\n")
cat(" * If the ordering holds on every column, the read-efficiency explanation\n")
cat("   survives and the result stands.\n")
cat("\nDone.\n")

#!/usr/bin/env Rscript
# PCR_level_variation_v1.R
#
# Where does PCR-to-PCR variation sit in the full design (60 plants x 2 roots x 4 PCRs)?
# Works on the PCR rows themselves (one row per PCR), not on plant-level datasets.
#
# Usage:  Rscript PCR_level_variation_v1.R <phyloseq_of_PCR_rows.rds> [output_dir]
#
# Needs sample_data columns: sample (= root library), Individual_ID (= plant),
# site_elevation (= location), habitat.
#
# Writes to output_dir:
#   otu_occurrence_by_pcr_count.csv   OTUs and reads by number of PCRs (1-4) an OTU occurs in, per root
#   single_pcr_otu_read_counts.csv    how many reads the single-PCR OTUs have
#   dissimilarity_by_level.csv        pairwise dissimilarity between PCRs, by how the two PCRs are related
#   variance_shares.csv               share of total variation at each level of the design

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("Usage: Rscript PCR_level_variation_v1.R <phyloseq_of_PCR_rows.rds> [output_dir]")
in_rds  <- args[1]
out_dir <- if (length(args) >= 2) args[2] else "pcr_level_variation_v1"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

RAREFY_DEPTH <- 2000L   # reads per PCR for the equal-depth analyses; PCRs below this are left out
N_RAREFY     <- 20L     # dissimilarities are averaged over this many random rarefactions
SEED         <- 1L

suppressPackageStartupMessages({ library(phyloseq); library(vegan) })
options(width = 200)

ps  <- readRDS(in_rds)
otu <- as(otu_table(ps), "matrix"); if (taxa_are_rows(ps)) otu <- t(otu)
sdf <- as(sample_data(ps), "data.frame")
need <- c("sample", "Individual_ID", "site_elevation", "habitat")
if (!all(need %in% names(sdf))) stop("sample_data lacks: ", paste(setdiff(need, names(sdf)), collapse = ", "))
meta <- data.frame(pcr = rownames(sdf), root = as.character(sdf$sample), plant = as.character(sdf$Individual_ID),
                   location = as.character(sdf$site_elevation), habitat = as.character(sdf$habitat), stringsAsFactors = FALSE)
stopifnot(identical(meta$pcr, rownames(otu)))
otu <- otu[, colSums(otu) > 0, drop = FALSE]
depth <- rowSums(otu)
cat("PCR rows:", nrow(otu), "| roots:", length(unique(meta$root)), "| plants:", length(unique(meta$plant)),
    "| OTUs:", ncol(otu), "| reads:", sum(otu), "\n")
cat("PCR depth: median", median(depth), "| below", RAREFY_DEPTH, "reads:", sum(depth < RAREFY_DEPTH), "\n\n")

# ---------------------------------------------------------------------------------------------------
# A. OTUs and reads by the number of a root's four PCRs in which the OTU occurs
# ---------------------------------------------------------------------------------------------------
occurrence_table <- function(M, meta, label) {
  roots <- unique(meta$root)
  per_root <- do.call(rbind, lapply(roots, function(r) {
    idx <- which(meta$root == r); if (length(idx) != 4) return(NULL)
    k <- colSums(M[idx, , drop = FALSE] > 0); reads <- colSums(M[idx, , drop = FALSE]); keep <- k > 0
    data.frame(root = r, n_pcrs = 1:4,
               n_otus = as.vector(table(factor(k[keep], levels = 1:4))),
               reads  = as.vector(tapply(reads[keep], factor(k[keep], levels = 1:4), sum)))
  }))
  per_root$reads[is.na(per_root$reads)] <- 0
  tot <- aggregate(cbind(n_otus, reads) ~ root, per_root, sum); names(tot)[2:3] <- c("otus_root", "reads_root")
  per_root <- merge(per_root, tot)
  per_root$pct_otus <- 100 * per_root$n_otus / per_root$otus_root
  per_root$pct_reads <- 100 * per_root$reads / per_root$reads_root
  out <- do.call(rbind, lapply(1:4, function(k) { d <- per_root[per_root$n_pcrs == k, ]
    data.frame(data = label, n_roots = nrow(d), otu_occurs_in_n_of_4_pcrs = k,
               pct_of_root_otus_mean = mean(d$pct_otus), pct_of_root_otus_median = median(d$pct_otus),
               pct_of_root_reads_mean = mean(d$pct_reads), pct_of_root_reads_median = median(d$pct_reads),
               pct_of_root_reads_q25 = unname(quantile(d$pct_reads, .25)), pct_of_root_reads_q75 = unname(quantile(d$pct_reads, .75))) }))
  out
}
set.seed(SEED)
ok_pcr  <- depth >= RAREFY_DEPTH
full_roots <- names(which(tapply(ok_pcr, meta$root, all)))          # roots whose four PCRs all reach the depth
sel <- meta$root %in% full_roots
rar1 <- rrarefy(otu[sel, , drop = FALSE], RAREFY_DEPTH)
occ <- rbind(occurrence_table(otu, meta, "native depth, all roots"),
             occurrence_table(otu[sel, ], meta[sel, ], sprintf("native depth, roots with 4 PCRs >= %d reads", RAREFY_DEPTH)),
             occurrence_table(rar1, meta[sel, ], sprintf("every PCR rarefied to %d reads", RAREFY_DEPTH)))
write.csv(occ, file.path(out_dir, "otu_occurrence_by_pcr_count.csv"), row.names = FALSE)
cat("A. OTUs and reads by number of the root's 4 PCRs the OTU occurs in\n")
print(cbind(occ[, 1:3], round(occ[, -(1:3)], 1)), row.names = FALSE)

# how many reads do single-PCR OTUs have (in the one PCR where they occur)?
single_reads <- unlist(lapply(unique(meta$root), function(r) { idx <- which(meta$root == r)
  k <- colSums(otu[idx, , drop = FALSE] > 0); colSums(otu[idx, k == 1, drop = FALSE]) }))
multi_reads <- unlist(lapply(unique(meta$root), function(r) { idx <- which(meta$root == r)
  k <- colSums(otu[idx, , drop = FALSE] > 0); colSums(otu[idx, k == 4, drop = FALSE]) }))
rc <- data.frame(otu_class = c("occurs in 1 of 4 PCRs", "occurs in all 4 PCRs"),
                 n_otu_by_root = c(length(single_reads), length(multi_reads)),
                 median_reads = c(median(single_reads), median(multi_reads)),
                 pct_with_1_read = 100 * c(mean(single_reads == 1), mean(multi_reads == 1)),
                 pct_with_2_or_fewer = 100 * c(mean(single_reads <= 2), mean(multi_reads <= 2)),
                 pct_with_10_or_fewer = 100 * c(mean(single_reads <= 10), mean(multi_reads <= 10)),
                 pct_with_over_100 = 100 * c(mean(single_reads > 100), mean(multi_reads > 100)))
write.csv(rc, file.path(out_dir, "single_pcr_otu_read_counts.csv"), row.names = FALSE)
cat("\nReads per OTU within a root (native depth)\n"); print(cbind(rc[, 1:3], round(rc[, -(1:3)], 1)), row.names = FALSE)

# ---------------------------------------------------------------------------------------------------
# B. Pairwise dissimilarity between PCRs, by how the two PCRs are related
#    Bray-Curtis (abundance-weighted) and Sorensen (presence/absence), every PCR rarefied to the same depth
# ---------------------------------------------------------------------------------------------------
M <- otu[ok_pcr, , drop = FALSE]; mm <- meta[ok_pcr, ]
n <- nrow(M); d_bray <- matrix(0, n, n); d_sor <- matrix(0, n, n)
set.seed(SEED)
for (i in seq_len(N_RAREFY)) {
  R <- rrarefy(M, RAREFY_DEPTH); R <- R[, colSums(R) > 0, drop = FALSE]
  d_bray <- d_bray + as.matrix(vegdist(R, "bray"))
  d_sor  <- d_sor  + as.matrix(vegdist(R, "bray", binary = TRUE))
}
d_bray <- d_bray / N_RAREFY; d_sor <- d_sor / N_RAREFY
ut <- which(upper.tri(d_bray), arr.ind = TRUE); a <- ut[, 1]; b <- ut[, 2]
level <- ifelse(mm$root[a] == mm$root[b], "1 same root, different PCR",
         ifelse(mm$plant[a] == mm$plant[b], "2 same plant, other root",
         ifelse(mm$location[a] == mm$location[b], "3 same location, other plant",
         ifelse(mm$habitat[a] == mm$habitat[b], "4 same habitat, other location", "5 different habitat"))))
summ <- function(x) c(median = median(x), q25 = unname(quantile(x, .25)), q75 = unname(quantile(x, .75)))
dl <- do.call(rbind, lapply(sort(unique(level)), function(l) { s <- level == l
  data.frame(pair = substring(l, 3), n_pairs = sum(s),
             bray_median = median(d_bray[ut][s]), bray_q25 = unname(quantile(d_bray[ut][s], .25)), bray_q75 = unname(quantile(d_bray[ut][s], .75)),
             sorensen_median = median(d_sor[ut][s]), sorensen_q25 = unname(quantile(d_sor[ut][s], .25)), sorensen_q75 = unname(quantile(d_sor[ut][s], .75))) }))
write.csv(dl, file.path(out_dir, "dissimilarity_by_level.csv"), row.names = FALSE)
cat(sprintf("\nB. Dissimilarity between PCRs (%d PCRs with >= %d reads, rarefied to %d, mean of %d rarefactions)\n", n, RAREFY_DEPTH, RAREFY_DEPTH, N_RAREFY))
print(cbind(dl[, 1:2], round(dl[, -(1:2)], 3)), row.names = FALSE)

# ---------------------------------------------------------------------------------------------------
# C. Share of total variation at each level (sequential sums of squares; residual = among PCRs of a root)
# ---------------------------------------------------------------------------------------------------
shares <- function(D, mm, label) {
  mm$habitat <- factor(mm$habitat); mm$location <- factor(mm$location); mm$plant <- factor(mm$plant); mm$root <- factor(mm$root)
  fit <- adonis2(as.dist(D) ~ habitat + location + plant + root, data = mm, permutations = 0, by = "terms")
  data.frame(metric = label,
             level = c("habitat", "location within habitat", "plant within location", "root within plant", "PCR within root", "total"),
             df = fit$Df, pct_of_variation = 100 * fit$R2)
}
vs <- rbind(shares(d_bray, mm, "Bray-Curtis (abundance-weighted)"), shares(d_sor, mm, "Sorensen (presence/absence)"))
write.csv(vs, file.path(out_dir, "variance_shares.csv"), row.names = FALSE)
cat("\nC. Share of total variation by level\n"); vs$pct_of_variation <- round(vs$pct_of_variation, 1); print(vs, row.names = FALSE)
cat("\nDone. Tables in", out_dir, "\n")

# =============================================================================
# realreads_checks_v1.R
#
# Independent checks on the smoke output of Monte_Carlo_Generation_realreads_v2.R
# (and, if present, of the diagnostics smoke run).  Read-only.
#
#   1. Recomputes three designs straight from the input, with its own code, and
#      compares with what the generator wrote at native depth (all 60 plants):
#        2 roots x 4 PCRs, no filter          = plain sum of the plant's 8 PCRs
#        ... taxon in >= 2 of 4 PCRs within a root, applied root by root
#        ... taxon in >= 2 of the plant's 8 PCRs
#   2. Shows what each filter removes, design by design.
#   3. Habitat PERMANOVA for the unfiltered 2 roots x 4 PCRs design by depth.
#
# USAGE (from the repo root):  Rscript Scripts/realreads_checks_v1.R
# =============================================================================
suppressPackageStartupMessages(library(phyloseq))
options(width = 200)
ROOT  <- "Processed_data/MonteCarlo_realreads_v1_smoke"
INPUT <- "fullps_nopool"
if (nzchar(Sys.getenv("RR_OUTPUT_ROOT"))) ROOT <- paste0(Sys.getenv("RR_OUTPUT_ROOT"), "_smoke")

ps <- readRDS(file.path("Processed_data", paste0(INPUT, ".rds")))
X  <- as(otu_table(ps), "matrix"); if (taxa_are_rows(ps)) X <- t(X)
sd <- as(sample_data(ps), "data.frame")
sd <- sd[!is.na(sd$root_rep_num), ]; X <- X[rownames(sd), ]
plants <- unique(as.character(sd$Individual_ID))

direct <- function(kind) t(sapply(plants, function(p) {
  ix <- which(sd$Individual_ID == p); m <- X[ix, , drop = FALSE]
  if (kind == "within_root") for (r in unique(sd$root_id[ix])) {
    rr <- which(sd$root_id[ix] == r); m[rr, colSums(m[rr, , drop = FALSE] > 0) < 2] <- 0 }
  if (kind == "across_plant") m[, colSums(m > 0) < 2] <- 0
  colSums(m)
}))
cat("1. Generator output at native depth against a direct calculation from", INPUT, "\n")
for (k in list(c("d", "none", "2 roots x 4 PCRs, no filter"),
               c("c", "within_root", "taxon in >= 2 of 4 PCRs within a root"),
               c("c2", "across_plant", "taxon in >= 2 of the plant's 8 PCRs"))) {
  f <- file.path(ROOT, "depth_native", sprintf("MC_%s_%s.rds", INPUT, k[1]))
  if (!file.exists(f)) { cat("   missing:", f, "\n"); next }
  g <- readRDS(f)$point_estimate$iter_1$collapsed
  G <- as(otu_table(g), "matrix"); if (taxa_are_rows(g)) G <- t(G)
  E <- direct(k[2]); lost <- sum(colSums(E) > 0) - ncol(G)
  same <- isTRUE(all.equal(unname(G[plants, ]), unname(E[plants, colnames(G)])))
  cat(sprintf("   %-40s plants %d  OTUs %5d  reads %9.0f  identical: %s  OTUs wrongly dropped: %d\n",
              k[3], nrow(G), ncol(G), sum(G), same, lost))
}

cat("\n2. What the filters remove at native depth (point estimate, all plants; medians per plant)\n")
show <- function(rule, label, base = NULL) {
  f <- file.path(ROOT, "depth_native", sprintf("MC_%s_%s.rds", INPUT, rule)); if (!file.exists(f)) return(invisible())
  g <- readRDS(f)$point_estimate$iter_1$collapsed; s <- as(sample_data(g), "data.frame")
  G <- as(otu_table(g), "matrix"); if (taxa_are_rows(g)) G <- t(G)
  cat(sprintf("   %-52s OTUs %6.1f   reads kept %9.0f of %9.0f (%5.1f%%)\n", label, median(rowSums(G > 0)),
              median(rowSums(G)), median(s$reads_before_filter), 100 * sum(G) / sum(s$reads_before_filter)))
}
show("pool_1r_2p", "1 root x 2 PCRs, no filter")
show("b",          "1 root x 2 PCRs, taxon must be in both PCRs")
show("a1",         "2 roots x 1 PCR each, no filter")
show("b1",         "2 roots x 1 PCR each, taxon must be in both roots")
show("d",          "2 roots x 4 PCRs, no filter")
show("c",          "2 roots x 4 PCRs, >= 2 of 4 PCRs within a root")
show("c2",         "2 roots x 4 PCRs, >= 2 of 8 PCRs")

f <- file.path(ROOT, "diagnostics_all", "permanova_marg_habitat.rds")
if (file.exists(f)) {
  x <- readRDS(f)
  x <- x[x$rule == "d" & x$term == "habitat" & x$n_plants == max(x$n_plants) & !x$singletons_removed & !x$is_point_estimate, ]
  out <- aggregate(cbind(R2, p) ~ depth_label + family, data = x, FUN = function(v) paste(signif(v, 3), collapse = " / "))
  cat("\n3. Habitat PERMANOVA, 2 roots x 4 PCRs, all plants, one value per smoke iteration\n")
  print(out[order(out$family, out$depth_label), ], row.names = FALSE)
  a <- readRDS(file.path(ROOT, "diagnostics_all", "alpha.rds"))
  a <- a[a$rule == "d" & a$depth_label == "depth_native" & a$n_plants == max(a$n_plants) & a$iter == 1 &
         !a$singletons_removed & !a$is_point_estimate, ]
  cat("   reads per plant at native depth: min", min(a$read_depth), " median", median(a$read_depth), " max", max(a$read_depth), "\n")
} else cat("\n3. (diagnostics smoke output not found; run the diagnostics smoke first)\n")

#!/usr/bin/env Rscript
# =============================================================================
# extrapolation_validation_v1.R
# -----------------------------------------------------------------------------
# QUESTION
#   Can a thin library be extrapolated to a greater sequencing depth and give
#   the same answers as really sequencing it to that depth?
#
# HOW IT IS TESTED
#   Take PCRs that really are deep. Thin each one to a fraction of a target
#   depth ("start"), extrapolate it back up to the target ("extrap"), and
#   compare with the same PCR's real reads at the target ("truth").
#   A second, independent real thinning to the target ("truth2") gives the
#   noise floor: how much two real samples of the same depth differ.
#
#   LEVEL A  per library  : richness, Hill numbers, composition, and how many
#                           of the added taxa really belong to that PCR.
#   LEVEL B  community    : one deep PCR per plant, all plants together;
#                           habitat / site R2, elevation Mantel r, and the
#                           correlation of the distance matrix with truth.
#
# THE EXTRAPOLATION METHOD BEING TESTED (not the one in the v3 simulation)
#   1. Estimate the library's true assemblage from its own counts
#      (Chao & Jost sample coverage; Chao1 number of undetected taxa;
#      detected taxa get coverage-adjusted probabilities, the remaining
#      probability is split evenly over the undetected taxa).
#   2. Draw the extra reads from that assemblage (multinomial).
#   3. Undetected taxa that receive reads get identities from the OTHER PCRs
#      OF THE SAME ROOT only. If there are more undetected taxa than such
#      candidates, the rest are unnamed taxa unique to that library.
#      Nothing is borrowed from the other root or from other plants.
#
# INPUT STRUCTURE (confirmed from input_structure_probe.txt)
#   Processed_data/fullps_pool.rds, fullps_nopool.rds : phyloseq, 480 samples
#   sample_data columns used: root_id, Individual_ID, habitat, site, elevation
#
# RUN ON ASTBURY
#   cd ~/data/glennsdata/Metabarcoding-replication
#   Rscript Scripts/extrapolation_validation_v1.R > extrapolation_validation_v1.log 2>&1
#   tail -5 extrapolation_validation_v1.log
#
# Base R only apart from phyloseq for loading. Serial. No mclapply.
# =============================================================================

suppressPackageStartupMessages(library(methods))
options(stringsAsFactors = FALSE, width = 220, scipen = 8)

SELFTEST  <- identical(Sys.getenv("EXTRAP_SELFTEST"), "1")   # synthetic data, for testing the script itself
IN_DIR    <- "Processed_data"
INPUTS    <- c("fullps_pool", "fullps_nopool")
OUT_DIR   <- file.path("Processed_data", "extrapolation_validation_v1")
SEED      <- 20261124

A_TARGETS <- c(10000, 20000, 40000)      # target depth per library
A_FACTORS <- c(2, 4, 8)                  # start depth = target / factor
A_REPS    <- 5                           # repeat thinnings per PCR

B_SETS    <- list(c(10000, 2), c(10000, 4), c(20000, 4))   # (target, factor)
B_REPS    <- 30
B_MIN_PLANTS <- 24

hr <- function(x) cat("\n", strrep("=", 100), "\n== ", x, "\n", strrep("=", 100), "\n", sep = "")

# -----------------------------------------------------------------------------
# data loading
# -----------------------------------------------------------------------------
load_input <- function(name) {
  if (SELFTEST) return(make_synthetic())
  suppressPackageStartupMessages(library(phyloseq))
  path <- file.path(IN_DIR, paste0(name, ".rds"))
  if (!file.exists(path)) stop("input not found: ", path)
  ps <- readRDS(path)
  m  <- as(otu_table(ps), "matrix")
  if (taxa_are_rows(ps)) m <- t(m)
  sd <- as(sample_data(ps), "data.frame")
  need <- c("root_id", "Individual_ID", "habitat", "site", "elevation")
  miss <- setdiff(need, colnames(sd))
  if (length(miss)) stop("sample_data is missing: ", paste(miss, collapse = ", "))
  m <- m[rownames(sd), , drop = FALSE]
  storage.mode(m) <- "numeric"
  m <- m[, colSums(m) > 0, drop = FALSE]
  list(m = m,
       sd = data.frame(root_id = as.character(sd$root_id),
                       Individual_ID = as.character(sd$Individual_ID),
                       habitat = as.character(sd$habitat),
                       site = as.character(sd$site),
                       elevation = as.numeric(as.character(sd$elevation)),
                       row.names = rownames(sd)))
}

make_synthetic <- function() {
  nloc <- 12; S <- 3000
  loc  <- data.frame(site = rep(c("A", "B", "C", "D"), each = 3),
                     habitat = rep(c("forest", "subparamo", "paramo"), 4),
                     elevation = rep(c(2700, 3200, 3600), 4) + rep(c(0, 50, 100, 150), each = 3))
  base <- rnorm(S, 0, 2.5)
  hab_eff <- sapply(c("forest", "subparamo", "paramo"), function(h) rnorm(S, 0, 1.2))
  rows <- list(); mats <- list(); k <- 0
  for (l in seq_len(nloc)) {
    lmean <- base + hab_eff[, loc$habitat[l]] + rnorm(S, 0, 0.6)
    for (p in 1:5) {
      pmean <- lmean + rnorm(S, 0, 1.0)
      for (r in 1:2) {
        rmean <- pmean + rnorm(S, 0, 1.2)
        for (q in 1:4) {
          pr <- exp(rmean + rnorm(S, 0, 0.5)); pr <- pr / sum(pr)
          depth <- max(0, round(rlnorm(1, log(18000), 1.0)))
          k <- k + 1
          mats[[k]] <- if (depth > 0) as.vector(rmultinom(1, depth, pr)) else numeric(S)
          rows[[k]] <- data.frame(root_id = paste0("L", l, "P", p, "R", r),
                                  Individual_ID = paste0("L", l, "P", p),
                                  habitat = loc$habitat[l], site = loc$site[l],
                                  elevation = loc$elevation[l])
        }
      }
    }
  }
  m <- do.call(rbind, mats); sd <- do.call(rbind, rows)
  rownames(m) <- rownames(sd) <- paste0("pcr", seq_len(nrow(m)))
  colnames(m) <- paste0("OTU", seq_len(S))
  list(m = m[, colSums(m) > 0, drop = FALSE], sd = sd)
}

# -----------------------------------------------------------------------------
# core functions
# -----------------------------------------------------------------------------
# random subsample of `size` reads without replacement
thin <- function(x, size) {
  nz <- which(x > 0); cnt <- x[nz]; N <- sum(cnt)
  if (size >= N) return(x)
  out <- numeric(length(x))
  idx <- sample.int(N, size)
  bin <- findInterval(idx, cumsum(cnt), left.open = TRUE) + 1L
  out[nz] <- tabulate(bin, nbins = length(nz))
  out
}

hill <- function(x) {
  x <- x[x > 0]; p <- x / sum(x)
  c(q0 = length(x), q1 = exp(-sum(p * log(p))), q2 = 1 / sum(p^2))
}

# Chao1 undetected taxa and Chao-Jost sample coverage
chao_cov <- function(x) {
  n <- sum(x); f1 <- sum(x == 1); f2 <- sum(x == 2)
  if (f1 == 0) return(list(f0hat = 0, C = 1, f1 = f1, f2 = f2, n = n))
  if (f2 > 0) {
    f0hat <- (n - 1) / n * f1^2 / (2 * f2)
    C <- 1 - (f1 / n) * ((n - 1) * f1 / ((n - 1) * f1 + 2 * f2))
  } else {
    f0hat <- (n - 1) / n * f1 * (f1 - 1) / 2
    C <- 1 - (f1 / n) * ((n - 1) * (f1 - 1) / ((n - 1) * (f1 - 1) + 2))
  }
  list(f0hat = f0hat, C = C, f1 = f1, f2 = f2, n = n)
}

# expected richness at depth n + m (Chao et al. 2014), no matrix involved
richness_formula <- function(x, target) {
  a <- chao_cov(x); m <- target - a$n; S <- sum(x > 0)
  if (m <= 0 || a$f0hat <= 0) return(S)
  S + a$f0hat * (1 - (1 - a$f1 / (a$n * a$f0hat + a$f1))^m)
}

# extrapolate one library to `target` reads.
# donor_w: abundance of every OTU in the other PCRs of the same root.
extrapolate <- function(x, target, donor_w) {
  n <- sum(x); m <- target - n
  if (m <= 0) return(list(x = x, ph = numeric(0)))
  a  <- chao_cov(x)
  nz <- which(x > 0); pn <- x[nz] / n
  f0 <- ceiling(a$f0hat)
  if (f0 > 0 && a$C < 1) {
    lam  <- (1 - a$C) / sum(pn * (1 - pn)^n)
    pdet <- pmax(pn * (1 - lam * (1 - pn)^n), 0)
    pund <- rep((1 - a$C) / f0, f0)
  } else {
    pdet <- pn; pund <- numeric(0); f0 <- 0
  }
  draw <- as.vector(rmultinom(1, m, c(pdet, pund)))
  out  <- x
  out[nz] <- out[nz] + draw[seq_along(nz)]
  ph <- numeric(0)
  if (f0 > 0) {
    und  <- draw[length(nz) + seq_len(f0)]
    cand <- which(donor_w > 0 & x == 0)
    lab  <- rep(NA_integer_, f0)
    K    <- min(f0, length(cand))
    if (K > 0) {
      slots <- sample.int(f0, K)
      lab[slots] <- cand[sample.int(length(cand), K, prob = donor_w[cand])]
    }
    hit   <- which(und > 0)
    named <- hit[!is.na(lab[hit])]
    if (length(named)) out[lab[named]] <- out[lab[named]] + und[named]
    ph <- und[hit[is.na(lab[hit])]]
  }
  list(x = out, ph = ph)
}

bray_prop <- function(a, b) 0.5 * sum(abs(a / sum(a) - b / sum(b)))

rclr <- function(M) {
  L <- M; L[M > 0] <- log(M[M > 0])
  mu <- rowSums(L) / pmax(rowSums(M > 0), 1)
  L <- L - mu; L[M == 0] <- 0
  L
}

r2_oneway <- function(d, g) {
  D2 <- as.matrix(d)^2; N <- nrow(D2)
  sst <- sum(D2) / (2 * N)
  ssw <- sum(vapply(split(seq_len(N), g), function(ix) sum(D2[ix, ix, drop = FALSE]) / (2 * length(ix)), 0))
  1 - ssw / sst
}

community_metrics <- function(M, hab, site, d_elev) {
  M <- M[, colSums(M) > 0, drop = FALSE]
  d_r <- dist(rclr(M))
  d_b <- dist(M / rowSums(M), method = "manhattan") / 2
  d_j <- dist((M > 0) * 1, method = "binary")
  list(vals = c(alpha_median   = median(rowSums(M > 0)),
                gamma          = ncol(M),
                R2_habitat_rclr = r2_oneway(d_r, hab),
                R2_habitat_bray = r2_oneway(d_b, hab),
                R2_habitat_jacc = r2_oneway(d_j, hab),
                R2_site_rclr    = r2_oneway(d_r, site),
                R2_site_bray    = r2_oneway(d_b, site),
                mantel_elev_rclr = cor(as.vector(d_r), as.vector(d_elev)),
                mantel_elev_bray = cor(as.vector(d_b), as.vector(d_elev)),
                mantel_elev_jacc = cor(as.vector(d_j), as.vector(d_elev))),
       d = list(rclr = d_r, bray = d_b, jacc = d_j))
}

# -----------------------------------------------------------------------------
set.seed(SEED)
if (!SELFTEST) dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
if (SELFTEST) { INPUTS <- "synthetic"; A_REPS <- 2; B_REPS <- 6 }
t_start <- Sys.time()
allA <- list(); allB <- list(); allBc <- list()

for (inp in INPUTS) {

  hr(paste0("INPUT: ", inp))
  dat <- load_input(inp); m <- dat$m; sd <- dat$sd
  n   <- rowSums(m)
  cat("PCRs:", nrow(m), "  roots:", length(unique(sd$root_id)),
      "  plants:", length(unique(sd$Individual_ID)), "  OTUs:", ncol(m), "\n")
  rootsum <- rowsum(m, sd$root_id)                       # root x OTU

  # ---- native singletons: can a library be extrapolated from its raw counts? ----
  f1 <- rowSums(m == 1); f2 <- rowSums(m == 2)
  cat("\nSingletons and doubletons per PCR at native depth (PCRs with reads only):\n")
  ok <- n > 0
  print(rbind(singletons = quantile(f1[ok], c(0, .1, .25, .5, .75, .9, 1)),
              doubletons = quantile(f2[ok], c(0, .1, .25, .5, .75, .9, 1))))
  cat("PCRs with no singletons at native depth: ", sum(f1[ok] == 0), " of ", sum(ok),
      "  (the method needs singletons to estimate undetected taxa)\n", sep = "")

  # ===========================================================================
  # LEVEL A
  # ===========================================================================
  hr(paste0("LEVEL A (per library)  input: ", inp))
  for (T in A_TARGETS) for (f in A_FACTORS) {
    start_depth <- round(T / f)
    ids <- which(n >= T)
    if (length(ids) < 10) next
    rec <- matrix(NA_real_, nrow = length(ids) * A_REPS, ncol = 19)
    k <- 0
    for (i in ids) {
      x <- m[i, ]; donor_w <- rootsum[sd$root_id[i], ] - x
      for (r in seq_len(A_REPS)) {
        tr  <- thin(x, T); tr2 <- thin(x, T); st <- thin(tr, start_depth)
        ex  <- extrapolate(st, T, donor_w)
        h_tr <- hill(tr); h_ex <- hill(c(ex$x, ex$ph)); h_t2 <- hill(tr2)
        added_named <- ex$x > 0 & st == 0
        n_added <- sum(added_named) + length(ex$ph)
        need    <- sum(tr > 0 & st == 0)
        k <- k + 1
        rec[k, ] <- c(
          sum(st > 0), h_tr["q0"], h_ex["q0"], richness_formula(st, T), h_t2["q0"],
          h_tr["q1"], h_ex["q1"], h_tr["q2"], h_ex["q2"],
          bray_prop(tr2, tr), bray_prop(st, tr),
          0.5 * (sum(abs(ex$x / T - tr / T)) + sum(ex$ph) / T),
          need, n_added,
          sum(added_named & tr > 0),                 # added and really found at target depth
          sum(added_named & x > 0),                  # added and present in this PCR at any depth
          sum(added_named & x == 0),                 # added but never seen in this PCR
          length(ex$ph),                             # unnamed
          sum(tr > 0 & st == 0 & ex$x > 0))          # taxa truth gained that extrap also gained
      }
    }
    rec <- rec[seq_len(k), , drop = FALSE]
    md  <- function(v) median(v, na.rm = TRUE)
    pct <- function(a, b) 100 * sum(a, na.rm = TRUE) / max(sum(b, na.rm = TRUE), 1)
    allA[[length(allA) + 1]] <- data.frame(
      input = inp, target = T, factor = f, start = start_depth, n_PCRs = length(ids),
      S_start = md(rec[, 1]), S_truth = md(rec[, 2]), S_extrap = md(rec[, 3]), S_formula = md(rec[, 4]),
      S_extrap_err_pct  = md(100 * (rec[, 3] - rec[, 2]) / rec[, 2]),
      S_formula_err_pct = md(100 * (rec[, 4] - rec[, 2]) / rec[, 2]),
      S_noise_pct       = md(100 * abs(rec[, 5] - rec[, 2]) / rec[, 2]),
      q1_err_pct        = md(100 * (rec[, 7] - rec[, 6]) / rec[, 6]),
      q2_err_pct        = md(100 * (rec[, 9] - rec[, 8]) / rec[, 8]),
      BC_noise = md(rec[, 10]), BC_start = md(rec[, 11]), BC_extrap = md(rec[, 12]),
      taxa_truth_gained = md(rec[, 13]), taxa_extrap_added = md(rec[, 14]),
      pct_added_correct      = pct(rec[, 15], rec[, 14]),
      pct_added_in_this_PCR  = pct(rec[, 16], rec[, 14]),
      pct_added_never_in_PCR = pct(rec[, 17], rec[, 14]),
      pct_added_unnamed      = pct(rec[, 18], rec[, 14]),
      pct_truth_gain_recovered = pct(rec[, 19], rec[, 13]))
    cat(sprintf("  target %6d  start %6d  PCRs %3d  done\n", T, start_depth, length(ids)))
  }

  # ===========================================================================
  # LEVEL B
  # ===========================================================================
  hr(paste0("LEVEL B (community, one deep PCR per plant)  input: ", inp))
  plants <- unique(sd$Individual_ID)
  pinfo  <- sd[match(plants, sd$Individual_ID), c("habitat", "site", "elevation")]
  rownames(pinfo) <- plants

  for (bs in B_SETS) {
    T <- bs[1]; f <- bs[2]; start_depth <- round(T / f)
    elig <- split(which(n >= T), sd$Individual_ID[n >= T])
    use  <- names(elig)
    cat(sprintf("\n  target %d, start %d: %d of %d plants have a PCR with >= %d reads\n",
                T, start_depth, length(use), length(plants), T))
    if (length(use) < B_MIN_PLANTS) { cat("  too few plants; skipped\n"); next }
    hab <- pinfo[use, "habitat"]; site <- pinfo[use, "site"]
    cat("  plants per habitat: "); print(table(hab))
    d_elev <- dist(pinfo[use, "elevation"])
    vals <- list(); cors <- list()
    for (r in seq_len(B_REPS)) {
      pick <- vapply(elig, function(ix) ix[sample.int(length(ix), 1)], 0L)
      TR <- T2 <- ST <- EX <- matrix(0, length(use), ncol(m))
      PH <- vector("list", length(use))
      for (j in seq_along(pick)) {
        i <- pick[j]; x <- m[i, ]
        TR[j, ] <- thin(x, T); T2[j, ] <- thin(x, T); ST[j, ] <- thin(TR[j, ], start_depth)
        ex <- extrapolate(ST[j, ], T, rootsum[sd$root_id[i], ] - x)
        EX[j, ] <- ex$x; PH[[j]] <- ex$ph
      }
      nph <- sum(lengths(PH))
      if (nph > 0) {
        blk <- matrix(0, length(use), nph); pos <- 0
        for (j in seq_along(PH)) if (length(PH[[j]])) {
          blk[j, pos + seq_along(PH[[j]])] <- PH[[j]]; pos <- pos + length(PH[[j]])
        }
        EX <- cbind(EX, blk)
      }
      c_tr <- community_metrics(TR, hab, site, d_elev)
      c_t2 <- community_metrics(T2, hab, site, d_elev)
      c_st <- community_metrics(ST, hab, site, d_elev)
      c_ex <- community_metrics(EX, hab, site, d_elev)
      vals[[r]] <- rbind(truth = c_tr$vals, truth2 = c_t2$vals, start = c_st$vals, extrap = c_ex$vals)
      cors[[r]] <- sapply(c("rclr", "bray", "jacc"), function(k)
        c(truth2 = cor(as.vector(c_t2$d[[k]]), as.vector(c_tr$d[[k]])),
          start  = cor(as.vector(c_st$d[[k]]), as.vector(c_tr$d[[k]])),
          extrap = cor(as.vector(c_ex$d[[k]]), as.vector(c_tr$d[[k]]))))
    }
    V <- simplify2array(vals)                       # 4 x metric x rep
    for (mt in dimnames(V)[[2]]) {
      tr <- V["truth", mt, ]; nz <- sd(V["truth2", mt, ] - tr)
      allB[[length(allB) + 1]] <- data.frame(
        input = inp, target = T, start = start_depth, n_plants = length(use), metric = mt,
        truth = mean(tr),
        start_minus_truth  = mean(V["start", mt, ] - tr),
        extrap_minus_truth = mean(V["extrap", mt, ] - tr),
        noise_sd = nz,
        extrap_in_noise_units = if (nz > 0) mean(V["extrap", mt, ] - tr) / nz else NA_real_)
    }
    Cm <- apply(simplify2array(cors), c(1, 2), mean)
    allBc[[length(allBc) + 1]] <- data.frame(
      input = inp, target = T, start = start_depth, distance = colnames(Cm),
      truth2_vs_truth = Cm["truth2", ], start_vs_truth = Cm["start", ], extrap_vs_truth = Cm["extrap", ],
      row.names = NULL)
  }
  rm(m, rootsum); invisible(gc())
}

# -----------------------------------------------------------------------------
# results
# -----------------------------------------------------------------------------
A <- do.call(rbind, allA); B <- do.call(rbind, allB); Bc <- do.call(rbind, allBc)
rnd <- function(df, k) { num <- vapply(df, is.numeric, TRUE); df[num] <- lapply(df[num], function(v) signif(v, k)); df }

hr("RESULT A1: richness per library  (S = number of OTUs; err = extrapolated minus real, % of real)")
print(rnd(A[, c("input", "target", "factor", "start", "n_PCRs", "S_start", "S_truth", "S_extrap", "S_formula",
                "S_extrap_err_pct", "S_formula_err_pct", "S_noise_pct", "q1_err_pct", "q2_err_pct")], 3), row.names = FALSE)

hr("RESULT A2: composition per library  (BC = Bray-Curtis distance to the real library at target depth)")
print(rnd(A[, c("input", "target", "factor", "BC_noise", "BC_start", "BC_extrap",
                "taxa_truth_gained", "taxa_extrap_added", "pct_added_correct", "pct_added_in_this_PCR",
                "pct_added_never_in_PCR", "pct_added_unnamed", "pct_truth_gain_recovered")], 3), row.names = FALSE)

hr("RESULT B1: community statistics  (differences from the real data at target depth)")
print(rnd(B, 3), row.names = FALSE)

hr("RESULT B2: correlation of the between-plant distance matrix with the real one at target depth")
print(rnd(Bc, 4), row.names = FALSE)

if (!SELFTEST) {
  write.csv(A,  file.path(OUT_DIR, "levelA_per_library.csv"), row.names = FALSE)
  write.csv(B,  file.path(OUT_DIR, "levelB_community_stats.csv"), row.names = FALSE)
  write.csv(Bc, file.path(OUT_DIR, "levelB_distance_correlation.csv"), row.names = FALSE)
  cat("\ntables written to ", OUT_DIR, "\n", sep = "")
}

hr("COLUMN KEY")
cat("
A1  S_noise_pct           : difference in richness between two real samples of the same depth
    S_extrap_err_pct      : richness of the extrapolated library minus real, as % of real
    S_formula_err_pct     : same for the estimator formula alone (no matrix built)
A2  BC_noise              : distance between two real samples at target depth
    BC_start              : distance of the thin starting library from the real one
    BC_extrap             : distance of the extrapolated library from the real one
    pct_added_correct     : added taxa that the real deeper library also contains
    pct_added_in_this_PCR : added taxa present in this PCR's full real data at any depth
    pct_added_never_in_PCR: added taxa never seen in this PCR (they came from sibling PCRs only)
    pct_added_unnamed     : added taxa with no identity (more undetected taxa than candidates)
    pct_truth_gain_recovered : of the taxa real deeper sequencing gained, the share extrapolation also gained
B1  noise_sd              : sd of the difference between two real samples at target depth
    extrap_in_noise_units : (extrap minus truth) divided by noise_sd
B2  truth2_vs_truth       : the ceiling; what two real samples at target depth achieve
")
cat(sprintf("\nDone. Wall time %.1f min\n", as.numeric(difftime(Sys.time(), t_start, units = "mins"))))

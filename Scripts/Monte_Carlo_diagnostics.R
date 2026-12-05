# =============================================================================
# Monte_Carlo_diagnostics.R
#
# Comprehensive diagnostics across MC outputs.  For every (input, rule,
# n_plants, iter) cell, computes a wide battery of metrics covering all the
# standard analyses that fungal ITS metabarcoding methods papers test.
#
# *** Family x singleton expansion (post-2026-05 refactor) ***
# Every community-level analysis runs FOUR times per cell:
#   - rclr-Aitchison family, singletons retained
#   - rclr-Aitchison family, singletons removed
#   - rarefied-to-common-min Bray-Curtis family, singletons retained
#   - rarefied-to-common-min Bray-Curtis family, singletons removed
# Every diversity / indicator analysis runs TWICE per cell (singleton axis
# only -- iNEXT/indicspecies handle depth themselves).
# Output frames carry `family` and `singletons_removed` columns; tree-based
# and rule-d-long-form analyses run once (NA on both axes).
#
# Beta-diversity / ordination:
#   permanova_full         site * habitat full model with all terms
#   permanova_marg_habitat habitat alone
#   permanova_marg_site    site alone (site-level beta-diversity)
#   permanova_marg_elev    elevation as continuous predictor
#   permanova_pairwise     pairwise habitat comparisons
#   dbrda_habitat_site     habitat | site partial
#   dbrda_elev_site        elevation | site partial
#   betadisper_habitat     dispersion homogeneity by habitat
#   betadisper_site        dispersion homogeneity by site
#   mantel_elev            community ~ elevation distance
#   nmds_stress            k=2 NMDS stress (ordination quality)
#   centroid_lm            distance-to-site-centroid ~ elev * site (rclr only)
#   centroid_turnover      Sangulo 4.3: habitat-centroid distances vs elev
#                          with parallelism test (family-varying)
#
# Presence/absence beta (singleton-only):
#   betadiv_baselga        Sorensen-based turnover/nestedness decomposition
#
# Alpha-diversity / parallelism (singleton-only):
#   alpha                  Hill q=0,1,2 + read_depth per sample (taxonomic)
#   alpha_phylo            Faith's PD, MPD, MNTD per sample (when tree present)
#   gamma                  Hill q=0,1,2 per habitat (pooled, taxonomic)
#   gamma_phylo            PD per habitat (pooled, when tree present)
#   gamma_asymp            iNEXT3D-style asymptotic Hill estimators
#   gamma_phylo_asymp      asymptotic phylogenetic diversity (when tree)
#   hill_parallelism       Sangulo 5.3: Hill_q ~ elev * site, ANOVA terms
#                          including elev:site parallelism test
#
# Lineage composition (singleton-only):
#   lineage_beta_reg       Sangulo 6.1: per-(habitat, lineage) logit-LM of
#                          lineage relative abundance vs elevation
#
# Indicator species (singleton-only):
#   indicator              top-N indicator OTUs per habitat (taxa-level)
#   indicator_summary      counts and stats per habitat
#
# Phylogenetic beta (no family/singleton expansion -- tree-conditional):
#   unifrac_unweighted     PERMANOVA on unweighted UniFrac (when tree present)
#   unifrac_weighted       PERMANOVA on weighted   UniFrac (when tree present)
#   nri_nti                ses.mpd / ses.mntd per sample (when INCLUDE_NRI_NTI)
#   beta_nti               pairwise beta-NTI summary (when INCLUDE_BETA_NTI)
#   unifrac_betadisper_uw  dispersion test on unweighted UniFrac
#   unifrac_betadisper_w   dispersion test on weighted UniFrac
#
# Soil contrast (singleton-only, withsoil inputs only):
#   soil_root_permanova    sample_type (soil vs root) effect
#   soil_alpha             alpha diversity of soil samples specifically
#
# Detection consistency (rule d only, from long form, no expansion):
#   cwr                    within-root consistency
#   ccr                    cross-root consistency
#
# Bookkeeping:
#   dropped                samples dropped during prep (zero-read pruning;
#                          also reflects singleton-driven sample loss)
# =============================================================================

Sys.setenv(VECLIB_MAXIMUM_THREADS = "1",
           OMP_NUM_THREADS        = "1",
           OPENBLAS_NUM_THREADS   = "1")

# ---- USER PARAMETERS --------------------------------------------------------
MC_DIR          <- "Processed_data/MonteCarlo_evenLibs_v3"
OUTPUT_DIR      <- "Processed_data/MonteCarlo_evenLibs_v3/diagnostics"
CHUNKS_DIR      <- file.path(OUTPUT_DIR, "chunks")
PERMUTATIONS    <- 199
N_INDICATOR_TOP <- 20
INPUTS_SUBSET   <- NULL
RULES_SUBSET    <- NULL
OVERWRITE       <- TRUE
N_CORES         <- 20L           # parallel workers for the chunk loop;
                                 # 1 = serial; >1 uses parallel::mclapply

# Family x singleton expansion (post-2026-05 refactor).
# Each community-level analysis is run on TWO distance families (depth-
# invariant rclr-Aitchison and rarefaction-style Bray-Curtis on a rarefied
# matrix) and TWO singleton-removal settings (retained / removed read-level
# singletons after the rule's own filter/pool steps).  Diversity/indicator
# analyses skip the family axis since iNEXT and indicspecies handle depth
# themselves -- they run only with/without singletons.
FAMILIES                  <- c("rclr", "rarefied")
SINGLETON_SETTINGS        <- c(FALSE, TRUE)
RAREFY_MIN_DEPTH          <- 100   # below this, rarefied family aborts

# GLLVM (Sangulo Fig 4C) is expensive: 15-30 min per fit on ~380 genera.
# DEFERRED FOR MAIN RUN: set RUN_GLLVM=FALSE so we get a fast first pass on
# every other analysis.  Then run a targeted gllvm_only_patch.R separately
# to fill in the gllvm_habitat slot once we're happy with the rest of the
# results.  Set to TRUE to run inline (expect +2-5 hours wall time).
GLLVM_NPLANTS_MIN <- 5L
GLLVM_TOP_N_GENERA <- 100L         # cap genera to top-N by total count for speed
RUN_GLLVM         <- FALSE         # deferred; run gllvm_only_patch.R afterwards

# Phylogenetic structure analyses (off by default -- expensive).  Turn on only
# when a phylogeny is attached to the inputs AND you accept the runtime hit.
INCLUDE_NRI_NTI  <- FALSE         # ses.mpd / ses.mntd per sample
NRI_NTI_PERMS    <- 49            # permutations for ses.mpd/mntd null
INCLUDE_BETA_NTI <- FALSE         # pairwise beta-NTI summary stats
BETA_NTI_PERMS   <- 49            # permutations for beta-NTI null

# iNEXT3D-style asymptotic estimators per habitat (cheap once nboot is small).
ASYMP_NBOOT      <- 0             # 0 = point estimates only; raise for SEs

suppressPackageStartupMessages({
  library(phyloseq)
  library(vegan)
  library(dplyr)
})

dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(CHUNKS_DIR, recursive = TRUE, showWarnings = FALSE)

ALL_INPUTS <- c("fullps_nopool", "fullps_pool", "fullps_pspool",
                "fullps_nopool_withsoil", "fullps_pool_withsoil",
                "fullps_pspool_withsoil")
ALL_RULES  <- c("a","a1","b","b1","c","c2","d",
                "pool_1r_2p","pool_1r_3p","pool_1r_4p","pool_2r_2p","pool_2r_3p",
                "lpr_2r_2p","lpr_2r_3p","lpr_2r_4p")

.has_pkg <- function(p) requireNamespace(p, quietly = TRUE)

cat("Optional package availability:\n")
for (p in c("picante", "betapart", "indicspecies", "ape", "permute", "iNEXT.3D")) {
  cat(sprintf("  %-13s : %s\n", p,
              if (.has_pkg(p)) "available" else "NOT installed (skipped)"))
}
cat("\n")

# =============================================================================
# Prep helpers
# =============================================================================

.prep_root_only <- function(ps, include_soil = FALSE) {
  if (!include_soil) {
    sd <- as(sample_data(ps), "data.frame")
    if ("root_rep_num" %in% names(sd)) {
      keep <- !is.na(sd$root_rep_num)
      if (any(!keep)) ps <- prune_samples(rownames(sd)[keep], ps)
    }
  }
  ps <- prune_taxa(taxa_sums(ps) > 0, ps)
  prune_samples(sample_sums(ps) > 0, ps)
}

.dist_aitchison <- function(ps) {
  X <- as(otu_table(ps), "matrix"); if (taxa_are_rows(ps)) X <- t(X)
  vegan::vegdist(X, method = "robust.aitchison")
}

.dist_rarefied_bray <- function(ps, min_depth = RAREFY_MIN_DEPTH) {
  X <- as(otu_table(ps), "matrix"); if (taxa_are_rows(ps)) X <- t(X)
  depths <- rowSums(X)
  d_min <- min(depths)
  if (d_min < min_depth) return(NULL)   # too shallow to be meaningful
  Xr <- vegan::rrarefy(X, sample = d_min)
  vegan::vegdist(Xr, method = "bray")
}

.remove_singletons <- function(ps) {
  # Read-level singletons: drop OTUs with <=1 total read across the matrix.
  # Applied AFTER the rule's own filter and pooling steps.
  keep <- taxa_sums(ps) > 1L
  if (sum(keep) == 0L) return(prune_taxa(keep, ps))
  ps2 <- prune_taxa(keep, ps)
  prune_samples(sample_sums(ps2) > 0, ps2)
}

.hill_q012 <- function(x) {
  x <- x[x > 0]
  if (length(x) == 0) return(c(q0 = 0, q1 = 0, q2 = 0))
  p <- x / sum(x)
  c(q0 = length(p),
    q1 = exp(-sum(p * log(p))),
    q2 = 1 / sum(p^2))
}

prep_bundle <- function(ps, family = "rclr", singletons_removed = FALSE) {
  sd_in <- as(sample_data(ps), "data.frame")
  if ("root_rep_num" %in% names(sd_in)) {
    n_root_input <- sum(!is.na(sd_in$root_rep_num))
  } else {
    n_root_input <- nrow(sd_in)
  }
  ps2 <- .prep_root_only(ps)
  if (singletons_removed) ps2 <- .remove_singletons(ps2)

  n_kept    <- nsamples(ps2)
  n_dropped <- n_root_input - n_kept

  if (n_kept < 4 || ntaxa(ps2) < 2) {
    return(list(ps = ps2, sd = NULL, d = NULL, ok = FALSE,
                family = family, singletons_removed = singletons_removed,
                has_tree = FALSE,
                n_root_input = n_root_input, n_kept = n_kept, n_dropped = n_dropped))
  }
  sd <- as(sample_data(ps2), "data.frame")
  if ("habitat" %in% names(sd)) sd$habitat <- factor(sd$habitat)
  if ("site"    %in% names(sd)) sd$site    <- factor(sd$site)

  d <- if (family == "rclr") {
    tryCatch(.dist_aitchison(ps2), error = function(e) NULL)
  } else if (family == "rarefied") {
    tryCatch(.dist_rarefied_bray(ps2), error = function(e) NULL)
  } else {
    NULL
  }

  list(ps = ps2, sd = sd, d = d, ok = !is.null(d),
       family = family, singletons_removed = singletons_removed,
       has_tree = !is.null(phy_tree(ps2, errorIfNULL = FALSE)),
       n_root_input = n_root_input, n_kept = n_kept, n_dropped = n_dropped)
}

# =============================================================================
# Beta-diversity / ordination (Aitchison)
# =============================================================================

fn_permanova_full <- function(bundle, perm = PERMUTATIONS) {
  if (!bundle$ok) return(NULL)
  sd <- bundle$sd
  if (nlevels(sd$habitat) < 2 || nlevels(sd$site) < 2 || nrow(sd) < 6) return(NULL)
  tryCatch({
    res <- vegan::adonis2(bundle$d ~ site * habitat, data = sd,
                          by = "terms", permutations = perm)
    data.frame(model="site_x_habitat", term=rownames(res),
               Df=res$Df, R2=res$R2, F_stat=res$`F`, p=res$`Pr(>F)`,
               stringsAsFactors = FALSE)
  }, error = function(e) NULL)
}

fn_permanova_marg_habitat <- function(bundle, perm = PERMUTATIONS) {
  if (!bundle$ok) return(NULL)
  sd <- bundle$sd
  if (nlevels(sd$habitat) < 2 || nrow(sd) < 6) return(NULL)
  tryCatch({
    res <- vegan::adonis2(bundle$d ~ habitat, data = sd,
                          by = "terms", permutations = perm)
    data.frame(model="habitat_only", term=rownames(res),
               Df=res$Df, R2=res$R2, F_stat=res$`F`, p=res$`Pr(>F)`,
               stringsAsFactors = FALSE)
  }, error = function(e) NULL)
}

fn_permanova_marg_site <- function(bundle, perm = PERMUTATIONS) {
  if (!bundle$ok) return(NULL)
  sd <- bundle$sd
  if (nlevels(sd$site) < 2 || nrow(sd) < 6) return(NULL)
  tryCatch({
    res <- vegan::adonis2(bundle$d ~ site, data = sd,
                          by = "terms", permutations = perm)
    data.frame(model="site_only", term=rownames(res),
               Df=res$Df, R2=res$R2, F_stat=res$`F`, p=res$`Pr(>F)`,
               stringsAsFactors = FALSE)
  }, error = function(e) NULL)
}

fn_permanova_marg_elev <- function(bundle, perm = PERMUTATIONS) {
  if (!bundle$ok) return(NULL)
  sd <- bundle$sd
  if (!"elevation" %in% names(sd)) return(NULL)
  if (length(unique(sd$elevation)) < 2 || nrow(sd) < 6) return(NULL)
  sd$elevation_num <- as.numeric(sd$elevation)
  tryCatch({
    res <- vegan::adonis2(bundle$d ~ elevation_num, data = sd,
                          by = "terms", permutations = perm)
    data.frame(model="elevation_only", term=rownames(res),
               Df=res$Df, R2=res$R2, F_stat=res$`F`, p=res$`Pr(>F)`,
               stringsAsFactors = FALSE)
  }, error = function(e) NULL)
}

fn_permanova_pairwise_habitat <- function(bundle, perm = PERMUTATIONS) {
  if (!bundle$ok) return(NULL)
  sd <- bundle$sd
  if (nlevels(sd$habitat) < 2) return(NULL)
  habs <- levels(sd$habitat)
  pairs <- combn(habs, 2, simplify = FALSE)
  d_mat <- as.matrix(bundle$d)

  rows <- list()
  for (pr in pairs) {
    keep <- sd$habitat %in% pr
    if (sum(keep) < 4) next
    sd_sub <- sd[keep, , drop = FALSE]
    sd_sub$habitat <- droplevels(sd_sub$habitat)
    d_sub <- as.dist(d_mat[keep, keep])
    res <- tryCatch(vegan::adonis2(d_sub ~ habitat, data = sd_sub,
                                   permutations = perm, by = "terms"),
                    error = function(e) NULL)
    if (is.null(res)) next
    rows[[paste(pr, collapse = "_vs_")]] <- data.frame(
      pair_a = pr[1], pair_b = pr[2],
      Df = res$Df[1], R2 = res$R2[1],
      F_stat = res$`F`[1], p = res$`Pr(>F)`[1],
      stringsAsFactors = FALSE)
  }
  if (length(rows) == 0) return(NULL)
  do.call(rbind, rows)
}

fn_dbrda_habitat_site <- function(bundle, perm = PERMUTATIONS) {
  if (!bundle$ok) return(NULL)
  sd <- bundle$sd
  if (nlevels(sd$habitat) < 2 || nlevels(sd$site) < 2 || nrow(sd) < 8) return(NULL)
  tryCatch({
    mod <- vegan::capscale(bundle$d ~ habitat + Condition(site), data = sd)
    ano <- vegan::anova.cca(mod, permutations = perm)
    eig <- mod$CCA$eig
    data.frame(
      F_stat          = ano$`F`[1],
      p               = ano$`Pr(>F)`[1],
      pct_constrained = 100 * mod$CCA$tot.chi / mod$tot.chi,
      cap1_pct        = if (length(eig) >= 1) 100 * eig[1] / sum(eig) else NA_real_,
      cap2_pct        = if (length(eig) >= 2) 100 * eig[2] / sum(eig) else NA_real_,
      stringsAsFactors = FALSE)
  }, error = function(e) NULL)
}

fn_dbrda_elev_site <- function(bundle, perm = PERMUTATIONS) {
  if (!bundle$ok) return(NULL)
  sd <- bundle$sd
  if (!"elevation" %in% names(sd)) return(NULL)
  if (nlevels(sd$site) < 2 || nrow(sd) < 8) return(NULL)
  sd$elevation_num <- as.numeric(sd$elevation)
  if (length(unique(sd$elevation_num)) < 2) return(NULL)
  tryCatch({
    mod <- vegan::capscale(bundle$d ~ elevation_num + Condition(site), data = sd)
    ano <- vegan::anova.cca(mod, permutations = perm)
    data.frame(
      F_stat          = ano$`F`[1],
      p               = ano$`Pr(>F)`[1],
      pct_constrained = 100 * mod$CCA$tot.chi / mod$tot.chi,
      stringsAsFactors = FALSE)
  }, error = function(e) NULL)
}

fn_betadisper_habitat <- function(bundle, perm = PERMUTATIONS) {
  if (!bundle$ok) return(NULL)
  sd <- bundle$sd
  if (nlevels(sd$habitat) < 2 || nrow(sd) < 6) return(NULL)
  tryCatch({
    bd  <- vegan::betadisper(bundle$d, sd$habitat)
    pt  <- vegan::permutest(bd, permutations = perm)
    data.frame(group="habitat",
               F_stat = pt$tab$`F`[1], p = pt$tab$`Pr(>F)`[1],
               stringsAsFactors = FALSE)
  }, error = function(e) NULL)
}

fn_betadisper_site <- function(bundle, perm = PERMUTATIONS) {
  if (!bundle$ok) return(NULL)
  sd <- bundle$sd
  if (nlevels(sd$site) < 2 || nrow(sd) < 6) return(NULL)
  tryCatch({
    bd  <- vegan::betadisper(bundle$d, sd$site)
    pt  <- vegan::permutest(bd, permutations = perm)
    data.frame(group="site",
               F_stat = pt$tab$`F`[1], p = pt$tab$`Pr(>F)`[1],
               stringsAsFactors = FALSE)
  }, error = function(e) NULL)
}

fn_mantel_elev <- function(bundle, perm = PERMUTATIONS) {
  if (!bundle$ok) return(NULL)
  sd <- bundle$sd
  if (!"elevation" %in% names(sd)) return(NULL)
  elev <- as.numeric(sd$elevation)
  if (length(unique(elev)) < 2) return(NULL)
  tryCatch({
    m <- vegan::mantel(bundle$d, dist(elev), permutations = perm)
    data.frame(r = m$statistic, p = m$signif, stringsAsFactors = FALSE)
  }, error = function(e) NULL)
}

fn_nmds_stress <- function(bundle, k = 2) {
  if (!bundle$ok) return(NULL)
  if (attr(bundle$d, "Size") < (k + 2)) return(NULL)
  tryCatch({
    nm <- vegan::metaMDS(bundle$d, k = k, trymax = 20, trace = 0,
                         autotransform = FALSE)
    data.frame(k = k, stress = nm$stress,
               converged = isTRUE(nm$converged),
               tries = nm$tries, stringsAsFactors = FALSE)
  }, error = function(e) NULL)
}

fn_betadiv_baselga <- function(ps) {
  if (!.has_pkg("betapart")) return(NULL)
  tryCatch({
    ps <- .prep_root_only(ps)
    if (nsamples(ps) < 4) return(NULL)
    sd <- as(sample_data(ps), "data.frame")
    X <- as(otu_table(ps), "matrix"); if (taxa_are_rows(ps)) X <- t(X)
    P <- (X > 0) * 1L

    rows <- list()
    bm_all <- tryCatch(betapart::beta.multi(P, index.family = "sorensen"),
                       error = function(e) NULL)
    if (!is.null(bm_all)) {
      rows$overall <- data.frame(
        scope = "overall", habitat = NA_character_,
        n_samples = nrow(P),
        beta_SIM = bm_all$beta.SIM,
        beta_SNE = bm_all$beta.SNE,
        beta_SOR = bm_all$beta.SOR,
        stringsAsFactors = FALSE)
    }
    for (hab in unique(sd$habitat)) {
      idx <- which(sd$habitat == hab)
      if (length(idx) < 3) next
      P_hab <- P[idx, , drop = FALSE]
      P_hab <- P_hab[, colSums(P_hab) > 0, drop = FALSE]
      bm <- tryCatch(betapart::beta.multi(P_hab, index.family = "sorensen"),
                     error = function(e) NULL)
      if (is.null(bm)) next
      rows[[hab]] <- data.frame(
        scope = "within_habitat", habitat = hab,
        n_samples = length(idx),
        beta_SIM = bm$beta.SIM, beta_SNE = bm$beta.SNE, beta_SOR = bm$beta.SOR,
        stringsAsFactors = FALSE)
    }
    if (length(rows) == 0) return(NULL)
    do.call(rbind, rows)
  }, error = function(e) NULL)
}

fn_centroid_lm <- function(ps) {
  tryCatch({
    ps <- .prep_root_only(ps)
    sd <- as(sample_data(ps), "data.frame")
    sd$site <- factor(sd$site)
    if (nlevels(sd$site) < 2 || nsamples(ps) < 8) return(NULL)
    X <- as(otu_table(ps), "matrix"); if (taxa_are_rows(ps)) X <- t(X)
    Xclr  <- vegan::decostand(X, "rclr", MARGIN = 1)
    cents <- rowsum(Xclr, group = sd$site) / as.vector(table(sd$site))
    d_to_cent <- vapply(seq_len(nrow(Xclr)), function(k)
      sqrt(sum((Xclr[k, ] - cents[as.character(sd$site)[k], ])^2)),
      numeric(1))
    df  <- data.frame(d = d_to_cent, elev = as.numeric(sd$elevation), site = sd$site)
    mod <- lm(d ~ elev * site, data = df)
    ano <- anova(mod)
    data.frame(term=rownames(ano), F_stat=ano$`F value`, p=ano$`Pr(>F)`,
               stringsAsFactors = FALSE)
  }, error = function(e) NULL)
}

# -----------------------------------------------------------------------------
# -----------------------------------------------------------------------------
# Sangulo et al. 2025 analyses (corrected 2026-05).  Each function reproduces
# the paper's exact statistical formulation.  The MC runs each test inside the
# main loop and the resulting detection rates measure how robustly each design
# rule reaches the same conclusion the paper reached.
# -----------------------------------------------------------------------------

# Sangulo 4.3 -- Centroid-based turnover model (Table S7).
# Paper formulation: distance of each sample to its OWN site's centroid in the
# rclr-Aitchison space, regressed on habitat * site.  Paper found:
#   habitat       F2,50 = 14.7,  p < 0.001  (strong gradient)
#   site          F3,50 =  3.6,  p = 0.020  (baseline differences)
#   habitat:site  F4,50 =  1.28, p = 0.29   (the parallelism finding)
# Under family = rclr the distance is Aitchison.  Under family = rarefied the
# analogous family-faithful metric is Bray-Curtis distance from each rarefied
# count vector to the site's mean rarefied profile.
fn_centroid_turnover <- function(bundle) {
  if (!bundle$ok) return(NULL)
  sd <- bundle$sd
  if (nlevels(sd$habitat) < 2 || nlevels(sd$site) < 2 || nrow(sd) < 8) return(NULL)

  tryCatch({
    X <- as(otu_table(bundle$ps), "matrix")
    if (taxa_are_rows(bundle$ps)) X <- t(X)

    if (bundle$family == "rclr") {
      Xt <- vegan::decostand(X, "rclr", MARGIN = 1)
      cents <- rowsum(Xt, group = sd$site) / as.vector(table(sd$site))
      d_to_cent <- vapply(seq_len(nrow(Xt)), function(k) {
        sqrt(sum((Xt[k, ] - cents[as.character(sd$site)[k], ])^2))
      }, numeric(1))
    } else {
      depths <- rowSums(X)
      if (min(depths) < RAREFY_MIN_DEPTH) return(NULL)
      Xr <- vegan::rrarefy(X, sample = min(depths))
      cents <- rowsum(Xr, group = sd$site) / as.vector(table(sd$site))
      d_to_cent <- vapply(seq_len(nrow(Xr)), function(k) {
        a <- Xr[k, ]; b <- cents[as.character(sd$site)[k], ]
        sum(abs(a - b)) / (sum(a) + sum(b))
      }, numeric(1))
    }

    df <- data.frame(
      d = d_to_cent,
      habitat = factor(sd$habitat),
      site    = factor(sd$site)
    )
    if (nlevels(df$habitat) < 2 || nlevels(df$site) < 2) return(NULL)

    mod <- lm(d ~ habitat * site, data = df)
    ano <- anova(mod)
    data.frame(
      term   = rownames(ano),
      Df     = ano$Df,
      F_stat = ano$`F value`,
      p      = ano$`Pr(>F)`,
      stringsAsFactors = FALSE
    )
  }, error = function(e) NULL)
}

# Sangulo 5.3 -- Hill diversity parallelism (Tables S14-S15).
# Paper formulation: per-sample Hill_q ~ habitat * site (Gaussian LM).
# Paper headlines q = 1 (TD: habitat F=4.39 p=0.017, habitat:site p=0.21;
# PD: habitat F=3.03 p=0.057, habitat:site p=0.31).  We keep q in {0,1,2}
# so q = 0 and q = 2 are available in supplementary output.
fn_hill_parallelism <- function(ps) {
  tryCatch({
    ps <- .prep_root_only(ps)
    if (nsamples(ps) < 8) return(NULL)
    sd <- as(sample_data(ps), "data.frame")
    if (!all(c("site", "habitat") %in% names(sd))) return(NULL)
    sd$site    <- factor(sd$site)
    sd$habitat <- factor(sd$habitat)
    if (nlevels(sd$site) < 2 || nlevels(sd$habitat) < 2) return(NULL)

    X <- as(otu_table(ps), "matrix"); if (taxa_are_rows(ps)) X <- t(X)
    hills <- t(apply(X, 1, .hill_q012))
    sd_match <- sd[match(rownames(X), rownames(sd)), , drop = FALSE]
    df <- data.frame(
      habitat = factor(sd_match$habitat),
      site    = factor(sd_match$site),
      q0 = hills[, "q0"], q1 = hills[, "q1"], q2 = hills[, "q2"]
    )
    if (nlevels(df$site) < 2 || nlevels(df$habitat) < 2) return(NULL)

    rows <- list()
    for (qn in c("q0", "q1", "q2")) {
      f <- reformulate("habitat * site", response = qn)
      mod <- tryCatch(lm(f, data = df), error = function(e) NULL)
      if (is.null(mod)) next
      ano <- anova(mod)
      rows[[qn]] <- data.frame(
        q      = qn,
        term   = rownames(ano),
        Df     = ano$Df,
        F_stat = ano$`F value`,
        p      = ano$`Pr(>F)`,
        stringsAsFactors = FALSE
      )
    }
    if (length(rows) == 0L) return(NULL)
    do.call(rbind, rows)
  }, error = function(e) NULL)
}

# Sangulo 6.1 -- Per-order lineage beta regression (Tables S9-S10).
# Paper formulation: per ORDER (not phylum, not stratified by habitat), fit
# logit(rel_abund_order) ~ elevation across all samples in the dataset.
# Paper found Helotiales +10.1%/100m (p=0.016), Sebacinales -10%/100m
# (p=0.033), and 8 other abundant orders with no significant trend.
fn_lineage_beta_regression <- function(ps,
                                       taxon_rank = "Order",
                                       min_samples = 5L,
                                       min_rel_abund = 1e-4) {
  tryCatch({
    ps <- .prep_root_only(ps)
    if (nsamples(ps) < 8) return(NULL)
    sd <- as(sample_data(ps), "data.frame")
    if (!"elevation" %in% names(sd)) return(NULL)

    tt <- as(tax_table(ps), "matrix")
    if (!(taxon_rank %in% colnames(tt))) return(NULL)

    X <- as(otu_table(ps), "matrix"); if (taxa_are_rows(ps)) X <- t(X)
    depths <- rowSums(X)
    if (any(depths == 0)) {
      keep_s <- depths > 0
      X <- X[keep_s, , drop = FALSE]
      sd <- sd[match(rownames(X), rownames(sd)), , drop = FALSE]
    }
    rel <- sweep(X, 1, rowSums(X), "/")

    lineages <- tt[colnames(rel), taxon_rank]
    valid <- !is.na(lineages) & nzchar(lineages) & lineages != "unidentified"
    if (sum(valid) == 0L) return(NULL)
    lineages_v <- lineages[valid]
    rel_v      <- rel[, valid, drop = FALSE]

    levs <- sort(unique(lineages_v))
    if (length(levs) == 0L) return(NULL)
    lin_rel <- vapply(levs, function(L) {
      cols <- which(lineages_v == L)
      rowSums(rel_v[, cols, drop = FALSE])
    }, numeric(nrow(rel_v)))
    if (length(levs) == 1L) {
      lin_rel <- matrix(lin_rel, ncol = 1L,
                        dimnames = list(rownames(rel_v), levs))
    }
    rownames(lin_rel) <- rownames(rel_v)

    elev <- as.numeric(sd$elevation)
    n    <- length(elev)

    out <- list()
    for (L in levs) {
      y <- lin_rel[, L]
      if (sum(y > min_rel_abund) < min_samples) next
      if (sd(y) < 1e-8) next
      # Smithson-Verkuilen transform, then logit-link Gaussian LM as a
      # beta-regression proxy.
      y_t     <- (y * (n - 1) + 0.5) / n
      logit_y <- log(y_t / (1 - y_t))
      mod <- tryCatch(lm(logit_y ~ elev), error = function(e) NULL)
      if (is.null(mod)) next
      s <- summary(mod)
      if (nrow(s$coefficients) < 2L) next
      out[[length(out) + 1L]] <- data.frame(
        lineage    = L,
        n_samples  = n,
        slope      = s$coefficients[2, "Estimate"],
        t_stat     = s$coefficients[2, "t value"],
        p          = s$coefficients[2, "Pr(>|t|)"],
        stringsAsFactors = FALSE
      )
    }
    if (length(out) == 0L) return(NULL)
    do.call(rbind, out)
  }, error = function(e) NULL)
}

# -----------------------------------------------------------------------------
# Sangulo Fig 4C / Section "Taxonomic reorganization" -- GLLVM habitat
# enrichment.
#
# Paper formulation (Materials and Methods, paper):
#   gllvm(y, X = data.frame(habitat), formula = ~ habitat,
#         family       = "negative.binomial",
#         num.lv       = 1,
#         offset       = log(rowSums(y)),
#         row.eff      = ~(1 | site) + (1 | plant_individual))
#
# Paper Fig 4C reports abundance-weighted mean log fold-change (beta) for
# paramo and subparamo relative to forest, at GENUS level.  Strongest paramo
# enrichment: Acephala, Hyaloscypha, Pezicula (all Helotiales).  Strongest
# subparamo enrichment: Meliniomyces, Lachnum, Leohumicola (Helotiales) and
# Serendipita (Sebacinales).
#
# Requires the LONG-FORM phyloseq with >= 2 rows per plant so that plant_id
# is a meaningful random-effect grouping.  Not callable on rules that
# collapse to 1 row per plant (a, pool_1r_*, pool_2r_*) -- for those,
# plant_id is confounded with residual and the model is unidentifiable.
#
# COMPUTATIONAL COST: each GLLVM fit on ~120 samples x ~30 genera takes
# 10-60s depending on convergence.  Gated in dispatch to HEADLINE_NPLANTS
# only (see GLLVM_NPLANTS_MIN below) so the total additional wall time is
# ~3-5 hours at N_CORES = 20.
# -----------------------------------------------------------------------------
fn_gllvm_habitat <- function(ps_long,
                              taxon_rank      = "Genus",
                              min_prevalence  = 5L,
                              min_total_count = 10L,
                              top_n_genera    = 100L,
                              num_lv          = 1L,
                              family_name     = "negative.binomial") {
  if (!requireNamespace("gllvm", quietly = TRUE)) return(NULL)
  tryCatch({
    ps <- .prep_root_only(ps_long)
    if (nsamples(ps) < 8) return(NULL)
    sd <- as(sample_data(ps), "data.frame")
    if (!all(c("habitat", "site") %in% names(sd))) return(NULL)

    plant_id_col <- intersect(c("Individual_ID", "Individual_ID_unique",
                                "Individual_ID_orig", "plant_id", "plant_key"),
                              names(sd))
    if (length(plant_id_col) == 0L) return(NULL)
    plant_id_col <- plant_id_col[1L]

    root_id_col <- intersect(c("root_id"), names(sd))
    if (length(root_id_col) == 0L) return(NULL)
    root_id_col <- root_id_col[1L]

    sd$habitat  <- factor(sd$habitat)
    sd$site     <- factor(sd$site)
    sd$plant_id <- factor(sd[[plant_id_col]])
    sd$root_id  <- factor(sd[[root_id_col]])
    if (nlevels(sd$habitat) < 2 || nlevels(sd$site) < 2 ||
        nlevels(sd$plant_id) < 2) return(NULL)
    # Need at least 2 rows per plant for the plant-id random effect to be
    # identifiable.  Defensive: rules with collapsed long-form (1 row per
    # plant) should not be calling this in the first place.
    if (max(table(sd$plant_id)) < 2L) return(NULL)

    tt <- as(tax_table(ps), "matrix")
    if (!(taxon_rank %in% colnames(tt))) return(NULL)
    X <- as(otu_table(ps), "matrix"); if (taxa_are_rows(ps)) X <- t(X)
    taxa_at_rank <- tt[colnames(X), taxon_rank]
    valid <- !is.na(taxa_at_rank) & nzchar(taxa_at_rank) &
             taxa_at_rank != "unidentified"
    if (sum(valid) == 0L) return(NULL)
    taxa_valid <- taxa_at_rank[valid]
    X_valid    <- X[, valid, drop = FALSE]

    levs <- sort(unique(taxa_valid))
    if (length(levs) == 0L) return(NULL)
    Y <- vapply(levs, function(L) {
      cols <- which(taxa_valid == L)
      rowSums(X_valid[, cols, drop = FALSE])
    }, numeric(nrow(X_valid)))
    if (length(levs) == 1L) {
      Y <- matrix(Y, ncol = 1L, dimnames = list(rownames(X_valid), levs))
    } else {
      rownames(Y) <- rownames(X_valid)
    }

    # Filter genera by prevalence and minimum total count.
    prev <- colSums(Y > 0)
    tot  <- colSums(Y)
    keep <- (prev >= min_prevalence) & (tot >= min_total_count)
    if (sum(keep) < 2L) return(NULL)
    Y <- Y[, keep, drop = FALSE]

    # Cap at top-N genera by total abundance to keep GLLVM tractable.
    # At 380 genera each fit takes ~15-30 min; at 100 genera ~1-3 min.
    top_n <- min(ncol(Y), as.integer(top_n_genera))
    if (top_n < ncol(Y)) {
      Y <- Y[, order(colSums(Y), decreasing = TRUE)[seq_len(top_n)], drop = FALSE]
    }

    # Drop samples with zero library size (gllvm cannot fit those rows).
    lib_size <- rowSums(Y)
    keep_s <- lib_size > 0
    if (sum(keep_s) < 8L) return(NULL)
    Y <- Y[keep_s, , drop = FALSE]
    sd_match <- sd[match(rownames(Y), rownames(sd)), , drop = FALSE]
    lib_size <- rowSums(Y)

    X_design     <- data.frame(habitat = sd_match$habitat)
    study_design <- data.frame(plant_id = sd_match$plant_id,
                               root_id  = sd_match$root_id)

    # Fit GLLVM with EXPERIMENTAL-DESIGN random-effect structure: root nested
    # in plant.  This matches the actual sampling design (PCRs within roots
    # within plants) rather than the paper's site+plant formulation.
    # Fall back to plant_id-only if the nested form fails.
    mod <- tryCatch({
      gllvm::gllvm(
        y           = Y,
        X           = X_design,
        formula     = ~ habitat,
        studyDesign = study_design,
        row.eff     = ~ (1 | plant_id) + (1 | root_id),
        family      = family_name,
        num.lv      = num_lv,
        offset      = log(lib_size),
        seed        = 12345L
      )
    }, error = function(e) NULL)

    if (is.null(mod)) {
      # Fallback: simpler single-random-effect row.eff using plant_id only.
      mod <- tryCatch({
        gllvm::gllvm(
          y           = Y,
          X           = X_design,
          formula     = ~ habitat,
          studyDesign = data.frame(plant_id = sd_match$plant_id),
          row.eff     = ~ (1 | plant_id),
          family      = family_name,
          num.lv      = num_lv,
          offset      = log(lib_size),
          seed        = 12345L
        )
      }, error = function(e) NULL)
    }
    if (is.null(mod)) return(NULL)

    # Extract per-genus habitat coefficients.  mod$params$Xcoef is a
    # species x predictor matrix excluding the intercept.  For habitat as
    # 3-level factor (forest reference), columns are typically
    # 'habitatparamo' and 'habitatsubparamo'.
    Xcoef <- mod$params$Xcoef
    if (is.null(Xcoef)) return(NULL)
    se_Xcoef <- mod$sd$Xcoef

    out <- list()
    for (term_name in colnames(Xcoef)) {
      est <- Xcoef[, term_name]
      se  <- if (!is.null(se_Xcoef)) se_Xcoef[, term_name] else rep(NA_real_, length(est))
      z   <- ifelse(is.na(se) | se <= 0, NA_real_, est / se)
      p   <- ifelse(is.na(z), NA_real_, 2 * pnorm(-abs(z)))
      out[[length(out) + 1L]] <- data.frame(
        lineage  = rownames(Xcoef),
        term     = term_name,
        estimate = est,
        se       = se,
        z        = z,
        p        = p,
        stringsAsFactors = FALSE
      )
    }
    do.call(rbind, out)
  }, error = function(e) NULL)
}

# =============================================================================
# Alpha / gamma (taxonomic and phylogenetic)
# =============================================================================

fn_alpha <- function(ps) {
  tryCatch({
    ps <- .prep_root_only(ps)
    if (nsamples(ps) == 0) return(NULL)
    sd <- as(sample_data(ps), "data.frame")
    X  <- as(otu_table(ps), "matrix"); if (taxa_are_rows(ps)) X <- t(X)
    hills <- t(apply(X, 1, .hill_q012))
    depth <- rowSums(X)
    sd_match <- sd[match(rownames(X), rownames(sd)), , drop = FALSE]
    data.frame(
      sample_id     = rownames(X),
      Individual_ID = sd_match$Individual_ID,
      habitat       = as.character(sd_match$habitat),
      site          = as.character(sd_match$site),
      elevation     = sd_match$elevation,
      q0 = hills[, "q0"], q1 = hills[, "q1"], q2 = hills[, "q2"],
      read_depth = depth,
      stringsAsFactors = FALSE)
  }, error = function(e) NULL)
}

fn_alpha_phylo <- function(ps) {
  if (!.has_pkg("picante") || !.has_pkg("ape")) return(NULL)
  tryCatch({
    ps <- .prep_root_only(ps)
    if (nsamples(ps) == 0) return(NULL)
    if (is.null(phy_tree(ps, errorIfNULL = FALSE))) return(NULL)
    sd <- as(sample_data(ps), "data.frame")
    X  <- as(otu_table(ps), "matrix"); if (taxa_are_rows(ps)) X <- t(X)
    phy <- phy_tree(ps)

    keep <- intersect(colnames(X), phy$tip.label)
    if (length(keep) < 2) return(NULL)
    X   <- X[, keep, drop = FALSE]
    phy <- ape::keep.tip(phy, keep)

    pd_res   <- picante::pd(X, phy, include.root = FALSE)
    coph     <- ape::cophenetic.phylo(phy)
    mpd_res  <- picante::mpd(X, coph, abundance.weighted = FALSE)
    mntd_res <- picante::mntd(X, coph, abundance.weighted = FALSE)

    sd_match <- sd[match(rownames(X), rownames(sd)), , drop = FALSE]
    data.frame(
      sample_id = rownames(X),
      Individual_ID = sd_match$Individual_ID,
      habitat   = as.character(sd_match$habitat),
      site      = as.character(sd_match$site),
      elevation = sd_match$elevation,
      faiths_pd = pd_res$PD, sr = pd_res$SR,
      mpd  = mpd_res, mntd = mntd_res,
      stringsAsFactors = FALSE)
  }, error = function(e) NULL)
}

fn_gamma <- function(ps) {
  tryCatch({
    ps <- .prep_root_only(ps)
    if (nsamples(ps) == 0) return(NULL)
    sd <- as(sample_data(ps), "data.frame")
    X  <- as(otu_table(ps), "matrix"); if (taxa_are_rows(ps)) X <- t(X)
    rows <- list()
    for (hab in unique(sd$habitat)) {
      idx <- which(sd$habitat == hab)
      if (length(idx) == 0) next
      pooled <- colSums(X[idx, , drop = FALSE])
      h <- .hill_q012(pooled)
      rows[[hab]] <- data.frame(habitat = hab,
                                n_samples = length(idx),
                                pooled_reads = sum(pooled),
                                q0 = h["q0"], q1 = h["q1"], q2 = h["q2"],
                                stringsAsFactors = FALSE)
    }
    if (length(rows) == 0) return(NULL)
    do.call(rbind, rows)
  }, error = function(e) NULL)
}

fn_gamma_phylo <- function(ps) {
  if (!.has_pkg("picante") || !.has_pkg("ape")) return(NULL)
  tryCatch({
    ps <- .prep_root_only(ps)
    if (nsamples(ps) == 0) return(NULL)
    if (is.null(phy_tree(ps, errorIfNULL = FALSE))) return(NULL)
    sd <- as(sample_data(ps), "data.frame")
    X  <- as(otu_table(ps), "matrix"); if (taxa_are_rows(ps)) X <- t(X)
    phy <- phy_tree(ps)

    rows <- list()
    for (hab in unique(sd$habitat)) {
      idx <- which(sd$habitat == hab)
      if (length(idx) == 0) next
      pooled <- colSums(X[idx, , drop = FALSE])
      keep   <- names(pooled)[pooled > 0]
      keep   <- intersect(keep, phy$tip.label)
      if (length(keep) < 2) next
      sub_phy <- ape::keep.tip(phy, keep)
      pd_val  <- sum(sub_phy$edge.length)
      rows[[hab]] <- data.frame(habitat = hab,
                                n_samples = length(idx),
                                n_otus    = length(keep),
                                pooled_pd = pd_val,
                                stringsAsFactors = FALSE)
    }
    if (length(rows) == 0) return(NULL)
    do.call(rbind, rows)
  }, error = function(e) NULL)
}

# =============================================================================
# Phylogenetic beta-diversity (UniFrac)
# =============================================================================

fn_unifrac_permanova <- function(ps, perm = PERMUTATIONS, weighted = FALSE) {
  tryCatch({
    ps <- .prep_root_only(ps)
    if (nsamples(ps) < 6) return(NULL)
    if (is.null(phy_tree(ps, errorIfNULL = FALSE))) return(NULL)
    sd <- as(sample_data(ps), "data.frame")
    sd$habitat <- factor(sd$habitat); sd$site <- factor(sd$site)
    if (nlevels(sd$habitat) < 2 || nlevels(sd$site) < 2) return(NULL)

    d <- phyloseq::UniFrac(ps, weighted = weighted)
    res <- vegan::adonis2(d ~ site * habitat, data = sd,
                          by = "terms", permutations = perm)
    data.frame(
      type   = if (weighted) "weighted" else "unweighted",
      term   = rownames(res),
      Df     = res$Df, R2 = res$R2,
      F_stat = res$`F`, p = res$`Pr(>F)`,
      stringsAsFactors = FALSE)
  }, error = function(e) NULL)
}

# =============================================================================
# Soil-vs-root contrast (only when input has soil samples)
# =============================================================================

fn_soil_root_permanova <- function(ps, perm = PERMUTATIONS) {
  tryCatch({
    sd <- as(sample_data(ps), "data.frame")
    if (!"root_rep_num" %in% names(sd)) return(NULL)
    if (!any(is.na(sd$root_rep_num))) return(NULL)

    sd$sample_type <- ifelse(is.na(sd$root_rep_num), "soil", "root")
    sample_data(ps) <- sample_data(sd)
    ps <- prune_taxa(taxa_sums(ps) > 0, ps)
    ps <- prune_samples(sample_sums(ps) > 0, ps)
    if (nsamples(ps) < 6) return(NULL)

    sd <- as(sample_data(ps), "data.frame")
    if (length(unique(sd$sample_type)) < 2) return(NULL)
    X <- as(otu_table(ps), "matrix"); if (taxa_are_rows(ps)) X <- t(X)
    d <- vegan::vegdist(X, method = "robust.aitchison")

    res <- vegan::adonis2(d ~ sample_type, data = sd,
                          by = "terms", permutations = perm)
    data.frame(term = rownames(res),
               Df = res$Df, R2 = res$R2,
               F_stat = res$`F`, p = res$`Pr(>F)`,
               stringsAsFactors = FALSE)
  }, error = function(e) NULL)
}

fn_soil_alpha <- function(ps) {
  tryCatch({
    sd <- as(sample_data(ps), "data.frame")
    if (!"root_rep_num" %in% names(sd)) return(NULL)
    soil_idx <- which(is.na(sd$root_rep_num))
    if (length(soil_idx) == 0) return(NULL)
    ps_soil <- prune_samples(rownames(sd)[soil_idx], ps)
    ps_soil <- prune_taxa(taxa_sums(ps_soil) > 0, ps_soil)
    ps_soil <- prune_samples(sample_sums(ps_soil) > 0, ps_soil)
    if (nsamples(ps_soil) == 0) return(NULL)
    sd <- as(sample_data(ps_soil), "data.frame")
    X  <- as(otu_table(ps_soil), "matrix"); if (taxa_are_rows(ps_soil)) X <- t(X)
    hills <- t(apply(X, 1, .hill_q012))
    depth <- rowSums(X)
    sd_match <- sd[match(rownames(X), rownames(sd)), , drop = FALSE]
    data.frame(
      sample_id = rownames(X),
      Individual_ID = sd_match$Individual_ID,
      habitat   = as.character(sd_match$habitat),
      site      = as.character(sd_match$site),
      elevation = sd_match$elevation,
      q0 = hills[, "q0"], q1 = hills[, "q1"], q2 = hills[, "q2"],
      read_depth = depth,
      stringsAsFactors = FALSE)
  }, error = function(e) NULL)
}

# =============================================================================
# Indicator species
# =============================================================================

fn_indicator <- function(bundle, perm = PERMUTATIONS, top_n = N_INDICATOR_TOP) {
  if (!bundle$ok || !.has_pkg("indicspecies") || !.has_pkg("permute")) return(NULL)
  sd <- bundle$sd
  if (nlevels(sd$habitat) < 2 || nrow(sd) < 6) return(NULL)
  X <- as(otu_table(bundle$ps), "matrix")
  if (taxa_are_rows(bundle$ps)) X <- t(X)
  tryCatch({
    res <- indicspecies::multipatt(X, sd$habitat, func = "IndVal.g",
                                   control = permute::how(nperm = perm),
                                   duleg = TRUE)
    sig_tbl <- res$sign
    sig_tbl$otu          <- rownames(sig_tbl)
    sig_tbl$cluster_name <- levels(sd$habitat)[sig_tbl$index]
    sig_tbl <- sig_tbl[!is.na(sig_tbl$index), ]
    if (nrow(sig_tbl) == 0) return(NULL)
    top <- do.call(rbind, lapply(split(sig_tbl, sig_tbl$cluster_name),
                                 function(g) head(g[order(-g$stat), ], top_n)))
    rownames(top) <- NULL
    data.frame(otu = top$otu, habitat = top$cluster_name,
               stat = top$stat, p = top$p.value,
               stringsAsFactors = FALSE)
  }, error = function(e) NULL)
}

fn_indicator_summary <- function(bundle, perm = PERMUTATIONS) {
  if (!bundle$ok || !.has_pkg("indicspecies") || !.has_pkg("permute")) return(NULL)
  sd <- bundle$sd
  if (nlevels(sd$habitat) < 2 || nrow(sd) < 6) return(NULL)
  X <- as(otu_table(bundle$ps), "matrix")
  if (taxa_are_rows(bundle$ps)) X <- t(X)
  tryCatch({
    res <- indicspecies::multipatt(X, sd$habitat, func = "IndVal.g",
                                   control = permute::how(nperm = perm),
                                   duleg = TRUE)
    sig_tbl <- res$sign
    sig_tbl$cluster_name <- levels(sd$habitat)[sig_tbl$index]
    sig_tbl <- sig_tbl[!is.na(sig_tbl$index), ]
    if (nrow(sig_tbl) == 0) return(NULL)
    do.call(rbind, lapply(split(sig_tbl, sig_tbl$cluster_name), function(g) {
      data.frame(
        habitat            = unique(g$cluster_name),
        n_indicators_total = nrow(g),
        n_significant_05   = sum(g$p.value < 0.05, na.rm = TRUE),
        n_significant_01   = sum(g$p.value < 0.01, na.rm = TRUE),
        mean_stat          = mean(g$stat, na.rm = TRUE),
        median_stat        = median(g$stat, na.rm = TRUE),
        max_stat           = max(g$stat, na.rm = TRUE),
        stringsAsFactors = FALSE)
    }))
  }, error = function(e) NULL)
}

# =============================================================================
# Detection consistency (rule d only)
# =============================================================================

fn_consistency_within_root <- function(ps_long) {
  tryCatch({
    ps_long <- .prep_root_only(ps_long)
    if (nsamples(ps_long) == 0) return(NULL)
    sd <- as(sample_data(ps_long), "data.frame")
    if (!"root_id" %in% names(sd)) return(NULL)
    if (!"Individual_ID_unique" %in% names(sd))
      sd$Individual_ID_unique <- sd$Individual_ID
    X <- as(otu_table(ps_long), "matrix"); if (taxa_are_rows(ps_long)) X <- t(X)
    presence <- X > 0

    rows <- list()
    for (puid in unique(sd$Individual_ID_unique)) {
      plant_idx <- which(sd$Individual_ID_unique == puid)
      meta1 <- sd[plant_idx[1], ]
      for (rid in unique(sd$root_id[plant_idx])) {
        root_idx <- plant_idx[sd$root_id[plant_idx] == rid]
        n_pcrs <- length(root_idx)
        if (n_pcrs < 2) next
        Xr <- presence[root_idx, , drop = FALSE]
        n_per_otu <- colSums(Xr)
        detected  <- n_per_otu > 0
        if (!any(detected)) next
        bins <- table(factor(n_per_otu[detected], levels = seq_len(n_pcrs)))
        rows[[length(rows) + 1L]] <- data.frame(
          plant_id     = meta1$Individual_ID,
          plant_unique = puid,
          root_id      = rid,
          habitat      = as.character(meta1$habitat),
          site         = as.character(meta1$site),
          n_pcrs_total = n_pcrs,
          bin          = as.integer(names(bins)),
          n_otus       = as.integer(bins),
          stringsAsFactors = FALSE)
      }
    }
    if (length(rows) == 0) return(NULL)
    do.call(rbind, rows)
  }, error = function(e) NULL)
}

fn_consistency_cross_root <- function(ps_long) {
  tryCatch({
    ps_long <- .prep_root_only(ps_long)
    if (nsamples(ps_long) == 0) return(NULL)
    sd <- as(sample_data(ps_long), "data.frame")
    if (!"root_id" %in% names(sd)) return(NULL)
    if (!"Individual_ID_unique" %in% names(sd))
      sd$Individual_ID_unique <- sd$Individual_ID
    X <- as(otu_table(ps_long), "matrix"); if (taxa_are_rows(ps_long)) X <- t(X)
    presence <- X > 0

    rows <- list()
    for (puid in unique(sd$Individual_ID_unique)) {
      plant_idx <- which(sd$Individual_ID_unique == puid)
      roots <- unique(sd$root_id[plant_idx])
      n_roots <- length(roots)
      if (n_roots < 2) next

      root_presence <- matrix(FALSE, nrow = n_roots, ncol = ncol(X))
      for (j in seq_along(roots)) {
        r_rows <- plant_idx[sd$root_id[plant_idx] == roots[j]]
        root_presence[j, ] <- colSums(presence[r_rows, , drop = FALSE]) > 0
      }
      n_per_otu <- colSums(root_presence)
      detected  <- n_per_otu > 0
      if (!any(detected)) next
      bins <- table(factor(n_per_otu[detected], levels = seq_len(n_roots)))
      meta1 <- sd[plant_idx[1], ]
      rows[[length(rows) + 1L]] <- data.frame(
        plant_id      = meta1$Individual_ID,
        plant_unique  = puid,
        habitat       = as.character(meta1$habitat),
        site          = as.character(meta1$site),
        n_roots_total = n_roots,
        bin           = as.integer(names(bins)),
        n_otus        = as.integer(bins),
        stringsAsFactors = FALSE)
    }
    if (length(rows) == 0) return(NULL)
    do.call(rbind, rows)
  }, error = function(e) NULL)
}

# =============================================================================
# Bookkeeping
# =============================================================================

fn_dropped <- function(bundle) {
  data.frame(n_root_input = bundle$n_root_input,
             n_kept       = bundle$n_kept,
             n_dropped    = bundle$n_dropped,
             has_tree     = bundle$has_tree,
             stringsAsFactors = FALSE)
}

# =============================================================================
# Asymptotic gamma diversity (iNEXT3D-style Chao estimators per habitat)
# =============================================================================

# Build a species x sampling-units incidence matrix per habitat
.inc_by_habitat <- function(ps) {
  ps <- .prep_root_only(ps)
  if (nsamples(ps) == 0) return(NULL)
  sd <- as(sample_data(ps), "data.frame")
  X <- as(otu_table(ps), "matrix"); if (taxa_are_rows(ps)) X <- t(X)
  out <- lapply(split(rownames(X), sd$habitat), function(s) {
    M <- t(X[s, , drop = FALSE])
    M[] <- as.integer(M > 0)
    M[rowSums(M) > 0, , drop = FALSE]
  })
  out[vapply(out, function(M) nrow(M) > 1 && ncol(M) >= 3, TRUE)]
}

fn_gamma_asymp <- function(ps, nboot = ASYMP_NBOOT) {
  if (!.has_pkg("iNEXT.3D")) return(NULL)
  tryCatch({
    inc <- .inc_by_habitat(ps)
    if (is.null(inc) || length(inc) == 0) return(NULL)
    res <- iNEXT.3D::ObsAsy3D(data = inc, diversity = "TD", q = c(0, 1, 2),
                              datatype = "incidence_raw", nboot = nboot)
    res <- as.data.frame(res)
    .standardise_inext_out(res)
  }, error = function(e) NULL)
}

fn_gamma_phylo_asymp <- function(ps, nboot = ASYMP_NBOOT) {
  if (!.has_pkg("iNEXT.3D") || !.has_pkg("ape")) return(NULL)
  tryCatch({
    if (is.null(phy_tree(ps, errorIfNULL = FALSE))) return(NULL)
    inc <- .inc_by_habitat(ps)
    if (is.null(inc) || length(inc) == 0) return(NULL)
    phy <- phy_tree(.prep_root_only(ps))
    keep <- intersect(unique(unlist(lapply(inc, rownames))), phy$tip.label)
    if (length(keep) < 2) return(NULL)
    phy <- ape::keep.tip(phy, keep)
    inc <- lapply(inc, function(M) M[rownames(M) %in% keep, , drop = FALSE])
    inc <- inc[vapply(inc, function(M) nrow(M) > 1 && ncol(M) > 1, TRUE)]
    if (length(inc) == 0) return(NULL)
    res <- iNEXT.3D::ObsAsy3D(data = inc, diversity = "PD", q = c(0, 1, 2),
                              datatype = "incidence_raw", nboot = nboot,
                              PDtree = phy, PDtype = "meanPD")
    res <- as.data.frame(res)
    .standardise_inext_out(res)
  }, error = function(e) NULL)
}

# Pick a column from a data frame by lowercased name, trying candidates in
# order.  Used to handle iNEXT.3D minor-version column-name drift.
.pick_col <- function(df, candidates) {
  nm <- tolower(names(df))
  for (c in candidates) {
    i <- match(c, nm)
    if (!is.na(i)) return(names(df)[i])
  }
  NA_character_
}

# Standardise an iNEXT.3D::ObsAsy3D output to (habitat, q, method, value, se).
.standardise_inext_out <- function(df) {
  c_assemb <- .pick_col(df, c("assemblage", "site"))
  c_order  <- .pick_col(df, c("order.q", "order", "q"))
  c_method <- .pick_col(df, c("method", "type"))
  excl <- tolower(c(c_assemb, c_order, c_method,
                    "s.e.", "se", "lcl", "ucl", "qd.lcl", "qd.ucl",
                    "reftime", "type", "diversity"))
  c_value <- NA_character_
  for (cn in names(df)) {
    if (tolower(cn) %in% excl) next
    if (is.numeric(df[[cn]])) { c_value <- cn; break }
  }
  if (any(is.na(c(c_assemb, c_order, c_method, c_value)))) return(NULL)
  c_se <- .pick_col(df, c("s.e.", "se", "qd.se"))
  data.frame(
    habitat = as.character(df[[c_assemb]]),
    q       = as.numeric(df[[c_order]]),
    method  = as.character(df[[c_method]]),
    value   = as.numeric(df[[c_value]]),
    se      = if (!is.na(c_se)) as.numeric(df[[c_se]]) else NA_real_,
    stringsAsFactors = FALSE
  )
}

# =============================================================================
# Community phylogenetic structure: NRI / NTI per sample (ses.mpd / ses.mntd)
# Off by default (INCLUDE_NRI_NTI).  When on, runs both abundance-weighted and
# presence-absence versions with NRI_NTI_PERMS permutations.
# =============================================================================

fn_nri_nti <- function(ps, perm = NRI_NTI_PERMS) {
  if (!isTRUE(INCLUDE_NRI_NTI)) return(NULL)
  if (!.has_pkg("picante") || !.has_pkg("ape")) return(NULL)
  tryCatch({
    ps <- .prep_root_only(ps)
    if (nsamples(ps) == 0) return(NULL)
    if (is.null(phy_tree(ps, errorIfNULL = FALSE))) return(NULL)

    sd <- as(sample_data(ps), "data.frame")
    X  <- as(otu_table(ps), "matrix"); if (taxa_are_rows(ps)) X <- t(X)
    phy <- phy_tree(ps)
    keep <- intersect(colnames(X), phy$tip.label)
    if (length(keep) < 3) return(NULL)
    X   <- X[, keep, drop = FALSE]
    phy <- ape::keep.tip(phy, keep)
    Dphy <- ape::cophenetic.phylo(phy)

    Xpa <- (X > 0) * 1L

    mpd_aw  <- picante::ses.mpd (X,   Dphy, null.model = "taxa.labels",
                                 runs = perm, abundance.weighted = TRUE)
    mntd_aw <- picante::ses.mntd(X,   Dphy, null.model = "taxa.labels",
                                 runs = perm, abundance.weighted = TRUE)
    mpd_pa  <- picante::ses.mpd (Xpa, Dphy, null.model = "taxa.labels",
                                 runs = perm, abundance.weighted = FALSE)
    mntd_pa <- picante::ses.mntd(Xpa, Dphy, null.model = "taxa.labels",
                                 runs = perm, abundance.weighted = FALSE)

    sd_match <- sd[match(rownames(X), rownames(sd)), , drop = FALSE]
    data.frame(
      sample_id     = rownames(X),
      Individual_ID = sd_match$Individual_ID,
      habitat       = as.character(sd_match$habitat),
      site          = as.character(sd_match$site),
      elevation     = sd_match$elevation,
      NRI_aw        = -mpd_aw$mpd.obs.z,
      NTI_aw        = -mntd_aw$mntd.obs.z,
      NRI_pa        = -mpd_pa$mpd.obs.z,
      NTI_pa        = -mntd_pa$mntd.obs.z,
      mpd_obs_aw    = mpd_aw$mpd.obs,
      mntd_obs_aw   = mntd_aw$mntd.obs,
      stringsAsFactors = FALSE)
  }, error = function(e) NULL)
}

# =============================================================================
# Beta-NTI summary (pairwise phylogenetic turnover with tip-shuffling null)
# Off by default (INCLUDE_BETA_NTI).  Returns within-habitat and between-
# habitat summary stats per iter, not the full pairwise matrix.
# =============================================================================

fn_beta_nti <- function(ps, perm = BETA_NTI_PERMS) {
  if (!isTRUE(INCLUDE_BETA_NTI)) return(NULL)
  if (!.has_pkg("picante") || !.has_pkg("ape")) return(NULL)
  tryCatch({
    ps <- .prep_root_only(ps)
    if (nsamples(ps) < 4) return(NULL)
    if (is.null(phy_tree(ps, errorIfNULL = FALSE))) return(NULL)

    sd <- as(sample_data(ps), "data.frame")
    X  <- as(otu_table(ps), "matrix"); if (taxa_are_rows(ps)) X <- t(X)
    phy <- phy_tree(ps)
    keep <- intersect(colnames(X), phy$tip.label)
    if (length(keep) < 3) return(NULL)
    X   <- X[, keep, drop = FALSE]
    phy <- ape::keep.tip(phy, keep)
    Dphy <- ape::cophenetic.phylo(phy)

    obs <- as.matrix(picante::comdistnt(X, Dphy, abundance.weighted = TRUE))
    null_arr <- replicate(perm, {
      tr_null <- picante::tipShuffle(phy)
      as.matrix(picante::comdistnt(X, ape::cophenetic.phylo(tr_null),
                                   abundance.weighted = TRUE))
    }, simplify = "array")
    mu  <- apply(null_arr, c(1, 2), mean)
    sdv <- apply(null_arr, c(1, 2), sd)
    sdv[sdv == 0] <- NA_real_
    bnti <- (obs - mu) / sdv

    nms <- rownames(obs)
    utx <- upper.tri(obs)
    sd_m <- sd[match(nms, rownames(sd)), , drop = FALSE]
    pairs <- data.frame(
      i        = nms[row(obs)[utx]],
      j        = nms[col(obs)[utx]],
      bnti     = bnti[utx],
      hab_i    = as.character(sd_m$habitat[row(obs)[utx]]),
      hab_j    = as.character(sd_m$habitat[col(obs)[utx]]),
      stringsAsFactors = FALSE
    )
    pairs$same_habitat <- pairs$hab_i == pairs$hab_j

    grp <- function(g, label) {
      x <- g$bnti
      x <- x[is.finite(x)]
      if (length(x) == 0) return(NULL)
      data.frame(scope = label, n_pairs = length(x),
                 mean_bnti = mean(x), median_bnti = median(x),
                 prop_gt2 = mean(x > 2), prop_lt_neg2 = mean(x < -2),
                 prop_abs_lt2 = mean(abs(x) < 2),
                 stringsAsFactors = FALSE)
    }
    rows <- list(grp(pairs[pairs$same_habitat, ], "within_habitat"),
                 grp(pairs[!pairs$same_habitat, ], "between_habitat"),
                 grp(pairs, "overall"))
    rows <- rows[!vapply(rows, is.null, logical(1))]
    if (length(rows) == 0) return(NULL)
    do.call(rbind, rows)
  }, error = function(e) NULL)
}

# =============================================================================
# UniFrac betadisper (dispersion homogeneity by habitat on UniFrac distance)
# =============================================================================

fn_unifrac_betadisper <- function(ps, perm = PERMUTATIONS, weighted = FALSE) {
  tryCatch({
    ps <- .prep_root_only(ps)
    if (nsamples(ps) < 6) return(NULL)
    if (is.null(phy_tree(ps, errorIfNULL = FALSE))) return(NULL)
    sd <- as(sample_data(ps), "data.frame")
    sd$habitat <- factor(sd$habitat)
    if (nlevels(sd$habitat) < 2) return(NULL)
    d  <- phyloseq::UniFrac(ps, weighted = weighted)
    bd <- vegan::betadisper(d, sd$habitat)
    pt <- vegan::permutest(bd, permutations = perm)
    data.frame(
      type   = if (weighted) "weighted" else "unweighted",
      F_stat = pt$tab$`F`[1], p = pt$tab$`Pr(>F)`[1],
      stringsAsFactors = FALSE)
  }, error = function(e) NULL)
}

# =============================================================================
# Per-chunk processor
# =============================================================================

process_chunk <- function(input_name, rule_name) {
  out_file <- file.path(CHUNKS_DIR,
                        sprintf("chunk_%s_%s.rds", input_name, rule_name))
  if (file.exists(out_file) && !OVERWRITE) {
    return(list(skipped = TRUE, reason = "checkpoint", file = out_file))
  }

  mc_file <- file.path(MC_DIR, sprintf("MC_%s_%s.rds", input_name, rule_name))
  if (!file.exists(mc_file)) {
    return(list(skipped = TRUE, reason = "no_input"))
  }

  is_withsoil <- grepl("_withsoil$", input_name)
  t0  <- Sys.time()
  res <- readRDS(mc_file)

  collect <- list(
    # Community-level (vary family x singleton)
    permanova_full         = list(),
    permanova_marg_habitat = list(),
    permanova_marg_site    = list(),
    permanova_marg_elev    = list(),
    permanova_pairwise     = list(),
    dbrda_habitat_site     = list(),
    dbrda_elev_site        = list(),
    betadisper_habitat     = list(),
    betadisper_site        = list(),
    mantel_elev            = list(),
    nmds_stress            = list(),
    centroid_lm            = list(),     # within-site dispersion (rclr only)
    centroid_turnover      = list(),     # Sangulo 4.3 (vary family)
    # Presence/absence community (singleton-only)
    betadiv_baselga        = list(),
    # Diversity / indicator (singleton-only)
    alpha                  = list(),
    alpha_phylo            = list(),
    gamma                  = list(),
    gamma_phylo            = list(),
    gamma_asymp            = list(),
    gamma_phylo_asymp      = list(),
    hill_parallelism       = list(),     # Sangulo 5.3 (singleton only)
    lineage_beta_reg       = list(),     # Sangulo 6.1 (singleton only)
    gllvm_habitat          = list(),     # Sangulo Fig 4C (long-form rules,
                                         # n_plants >= GLLVM_NPLANTS_MIN)
    indicator              = list(),
    indicator_summary      = list(),
    # Tree-based (no family/singleton expansion -- always tree-conditional)
    unifrac_unweighted     = list(),
    unifrac_weighted       = list(),
    nri_nti                = list(),
    beta_nti               = list(),
    unifrac_betadisper_uw  = list(),
    unifrac_betadisper_w   = list(),
    # Soil contrasts (singleton-only, withsoil only)
    soil_root_permanova    = list(),
    soil_alpha             = list(),
    # Long-form replication consistency (rule d, no family/singleton)
    cwr                    = list(),
    ccr                    = list(),
    # Bookkeeping
    dropped                = list()
  )

  add <- function(slot, df, np, it, family = NA_character_,
                  singletons_removed = NA) {
    if (is.null(df) || nrow(df) == 0) return()
    # np is the slot name -- either "n_plants_1..5" or "point_estimate".
    # For real n_plants_* slots we extract the integer; for the point
    # estimate slot we record n_plants = 5 (the effort level it represents)
    # and set is_point_estimate = TRUE so downstream summarise can filter.
    if (np == "point_estimate") {
      df$n_plants          <- 5L
      df$is_point_estimate <- TRUE
    } else {
      df$n_plants          <- as.integer(sub("n_plants_", "", np))
      df$is_point_estimate <- FALSE
    }
    df$iter                <- as.integer(sub("iter_", "", it))
    df$family              <- family
    df$singletons_removed  <- singletons_removed
    collect[[slot]][[length(collect[[slot]]) + 1L]] <<- df
  }

  n_iters_done <- 0L
  # Iterate over both n_plants_* slots and (if present) point_estimate.
  slot_names <- intersect(c(paste0("n_plants_", 1:5), "point_estimate"),
                          names(res))
  for (np in slot_names) for (it in names(res[[np]])) {
    pair <- res[[np]][[it]]
    ps_c <- pair$collapsed
    if (is.null(ps_c)) next

    # ----- Community-level analyses: family x singleton expansion (4 combos) ----
    for (family in FAMILIES) {
      for (sing in SINGLETON_SETTINGS) {
        bundle <- prep_bundle(ps_c, family = family, singletons_removed = sing)

        add("permanova_full",         fn_permanova_full(bundle),                np, it, family, sing)
        add("permanova_marg_habitat", fn_permanova_marg_habitat(bundle),        np, it, family, sing)
        add("permanova_marg_site",    fn_permanova_marg_site(bundle),           np, it, family, sing)
        add("permanova_marg_elev",    fn_permanova_marg_elev(bundle),           np, it, family, sing)
        add("permanova_pairwise",     fn_permanova_pairwise_habitat(bundle),    np, it, family, sing)
        add("dbrda_habitat_site",     fn_dbrda_habitat_site(bundle),            np, it, family, sing)
        add("dbrda_elev_site",        fn_dbrda_elev_site(bundle),               np, it, family, sing)
        add("betadisper_habitat",     fn_betadisper_habitat(bundle),            np, it, family, sing)
        add("betadisper_site",        fn_betadisper_site(bundle),               np, it, family, sing)
        add("mantel_elev",            fn_mantel_elev(bundle),                   np, it, family, sing)
        add("nmds_stress",            fn_nmds_stress(bundle),                   np, it, family, sing)
        add("centroid_turnover",      fn_centroid_turnover(bundle),             np, it, family, sing)

        # centroid_lm is intrinsically rclr (defined on rclr scores) -- run
        # under the rclr family only, with singleton variation.
        if (family == "rclr") {
          ps_sing <- if (sing) .remove_singletons(.prep_root_only(ps_c))
                     else      .prep_root_only(ps_c)
          add("centroid_lm",  fn_centroid_lm(ps_sing),         np, it, "rclr", sing)
        }

        # Record dropped counts once per (sing) combo (family doesn't affect).
        if (family == "rclr") {
          add("dropped",
              data.frame(n_root_input = bundle$n_root_input,
                         n_kept       = bundle$n_kept,
                         n_dropped    = bundle$n_dropped),
              np, it, NA_character_, sing)
        }
      }
    }

    # ----- Diversity / indicator: singleton-only expansion (2 combos) -----------
    for (sing in SINGLETON_SETTINGS) {
      ps_sing <- if (sing) .remove_singletons(.prep_root_only(ps_c))
                 else      .prep_root_only(ps_c)
      bundle_rclr <- prep_bundle(ps_c, family = "rclr", singletons_removed = sing)

      add("alpha",            fn_alpha(ps_sing),                          np, it, NA_character_, sing)
      add("alpha_phylo",      fn_alpha_phylo(ps_sing),                    np, it, NA_character_, sing)
      add("gamma",            fn_gamma(ps_sing),                          np, it, NA_character_, sing)
      add("gamma_phylo",      fn_gamma_phylo(ps_sing),                    np, it, NA_character_, sing)
      add("gamma_asymp",      fn_gamma_asymp(ps_sing),                    np, it, NA_character_, sing)
      add("gamma_phylo_asymp",fn_gamma_phylo_asymp(ps_sing),              np, it, NA_character_, sing)
      add("hill_parallelism", fn_hill_parallelism(ps_sing),               np, it, NA_character_, sing)
      add("lineage_beta_reg", fn_lineage_beta_regression(ps_sing),        np, it, NA_character_, sing)
      add("indicator",        fn_indicator(bundle_rclr),                  np, it, NA_character_, sing)
      add("indicator_summary",fn_indicator_summary(bundle_rclr),          np, it, NA_character_, sing)
      add("betadiv_baselga",  fn_betadiv_baselga(ps_sing),                np, it, NA_character_, sing)

      if (is_withsoil) {
        # Soil functions need the FULL phyloseq (roots + soil), NOT the
        # root-only-prepped ps_sing.  Apply singleton removal directly to ps_c.
        ps_full_sing <- if (sing) {
          ps_tmp <- prune_taxa(taxa_sums(ps_c) > 1L, ps_c)
          prune_samples(sample_sums(ps_tmp) > 0, ps_tmp)
        } else ps_c
        add("soil_root_permanova", fn_soil_root_permanova(ps_full_sing),  np, it, NA_character_, sing)
        add("soil_alpha",          fn_soil_alpha(ps_full_sing),           np, it, NA_character_, sing)
      }
    }

    # ----- Tree-based and rule-d long-form: no family/singleton expansion -------
    # (These either always require a phylogeny or are conditional on rule d.)
    add("unifrac_unweighted",     fn_unifrac_permanova(ps_c, weighted = FALSE), np, it)
    add("unifrac_weighted",       fn_unifrac_permanova(ps_c, weighted = TRUE),  np, it)
    add("nri_nti",                fn_nri_nti(ps_c),                              np, it)
    add("beta_nti",               fn_beta_nti(ps_c),                             np, it)
    add("unifrac_betadisper_uw",  fn_unifrac_betadisper(ps_c, weighted = FALSE), np, it)
    add("unifrac_betadisper_w",   fn_unifrac_betadisper(ps_c, weighted = TRUE),  np, it)

    if (rule_name == "d" && !is.null(pair$long)) {
      add("cwr", fn_consistency_within_root(pair$long), np, it)
      add("ccr", fn_consistency_cross_root(pair$long),  np, it)
    }

    # ----- GLLVM (Sangulo Fig 4C): requires long-form (>= 2 rows/plant) -------
    # Only the rules a1, b, b1, c, c2, d, lpr_2r_* produce non-NULL pair$long.
    # Gated to plant-count >= GLLVM_NPLANTS_MIN to control wall time.
    if (RUN_GLLVM &&
        !is.null(pair$long) &&
        as.integer(sub("n_plants_", "", np)) >= GLLVM_NPLANTS_MIN) {
      add("gllvm_habitat", fn_gllvm_habitat(pair$long,
                                             top_n_genera = GLLVM_TOP_N_GENERA),
          np, it)
    }
    n_iters_done <- n_iters_done + 1L
  }

  out <- lapply(collect, function(L) {
    if (length(L) == 0) NULL else dplyr::bind_rows(L)
  })
  out <- lapply(out, function(df) {
    if (is.null(df)) return(NULL)
    df$input <- input_name
    df$rule  <- rule_name
    df
  })

  saveRDS(out, out_file)
  list(skipped = FALSE, file = out_file,
       n_iters = n_iters_done,
       elapsed = as.numeric(difftime(Sys.time(), t0, units = "mins")))
}

# =============================================================================
# Run (serial or parallel)
# =============================================================================

# Guard: when sourced by a patch script with DEFINE_ONLY <- TRUE set first,
# only the functions and config above are loaded; the chunk loop and merge
# below are skipped so the patch can drive its own targeted recompute.
if (!exists("DEFINE_ONLY") || !isTRUE(DEFINE_ONLY)) {

inputs <- if (is.null(INPUTS_SUBSET)) ALL_INPUTS else INPUTS_SUBSET
rules  <- if (is.null(RULES_SUBSET))  ALL_RULES  else RULES_SUBSET

chunks <- expand.grid(input = inputs, rule = rules, stringsAsFactors = FALSE)
chunks$mc_file <- file.path(MC_DIR,
                            sprintf("MC_%s_%s.rds", chunks$input, chunks$rule))
chunks <- chunks[file.exists(chunks$mc_file), , drop = FALSE]

cat(sprintf("Diagnostics across %d (input, rule) chunks\n", nrow(chunks)))
cat(sprintf("  permutations = %d\n", PERMUTATIONS))
cat(sprintf("  chunk dir    = %s\n", CHUNKS_DIR))
cat(sprintf("  overwrite    = %s\n", OVERWRITE))
cat(sprintf("  N_CORES      = %d\n\n", N_CORES))

run_one_chunk <- function(i) {
  out <- tryCatch(
    process_chunk(chunks$input[i], chunks$rule[i]),
    error = function(e) list(skipped = FALSE, error = conditionMessage(e))
  )
  cat(sprintf("[%s] %-26s | %-10s  iters=%s  elapsed=%.2f min\n",
              if (isTRUE(out$skipped))      "skip"
              else if (!is.null(out$error)) "ERR "
              else                          "done",
              chunks$input[i], chunks$rule[i],
              if (!is.null(out$n_iters)) out$n_iters else "-",
              if (!is.null(out$elapsed)) out$elapsed else 0))
  if (!is.null(out$error)) cat(sprintf("        -> %s\n", out$error))
  out
}

t0 <- Sys.time()
if (N_CORES > 1L) {
  parallel::mclapply(seq_len(nrow(chunks)), run_one_chunk,
                     mc.cores      = N_CORES,
                     mc.preschedule = FALSE)
} else {
  for (i in seq_len(nrow(chunks))) run_one_chunk(i)
}
cat(sprintf("\nWall time: %.1f minutes\n",
            as.numeric(difftime(Sys.time(), t0, units = "mins"))))

# =============================================================================
# Merge chunks into final per-analysis frames
# =============================================================================

cat("\nMerging chunk files into final result frames...\n")
chunk_files <- list.files(CHUNKS_DIR, pattern = "^chunk_.*\\.rds$",
                          full.names = TRUE)
all_chunks  <- lapply(chunk_files, readRDS)

slots <- c(
  "permanova_full", "permanova_marg_habitat", "permanova_marg_site",
  "permanova_marg_elev", "permanova_pairwise",
  "dbrda_habitat_site", "dbrda_elev_site",
  "betadisper_habitat", "betadisper_site",
  "mantel_elev", "nmds_stress",
  "betadiv_baselga", "centroid_lm", "centroid_turnover",
  "alpha", "alpha_phylo", "gamma", "gamma_phylo",
  "gamma_asymp", "gamma_phylo_asymp",
  "hill_parallelism", "lineage_beta_reg", "gllvm_habitat",
  "unifrac_unweighted", "unifrac_weighted",
  "unifrac_betadisper_uw", "unifrac_betadisper_w",
  "nri_nti", "beta_nti",
  "soil_root_permanova", "soil_alpha",
  "indicator", "indicator_summary",
  "cwr", "ccr", "dropped"
)

for (slot in slots) {
  dfs <- lapply(all_chunks, function(x) x[[slot]])
  dfs <- dfs[!vapply(dfs, is.null, logical(1))]
  if (length(dfs) == 0) {
    cat(sprintf("  %-24s (none)\n", slot)); next
  }
  combined <- dplyr::bind_rows(dfs)
  out_path <- file.path(OUTPUT_DIR, sprintf("%s.rds", slot))
  saveRDS(combined, out_path)
  cat(sprintf("  %-24s %8d rows -> %s\n", slot, nrow(combined), out_path))
}

cat("\nAll done.\n")

}  # end DEFINE_ONLY guard

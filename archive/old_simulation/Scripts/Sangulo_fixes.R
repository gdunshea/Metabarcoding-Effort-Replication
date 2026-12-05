# =============================================================================
# Sangulo_fixes.R
#
# Drop-in corrections to make the three Sangulo MC functions reproduce the
# exact statistical formulations of Angulo Serrano et al. (Sangulo).
#
# WHAT CHANGED AND WHY ---------------------------------------------------------
#
# Sangulo 4.3 (centroid model)
#   PAPER:  lm(distance_to_site_centroid ~ habitat * site)
#           on individual plants, habitat as 3-level factor.
#           Reports habitat F=14.7,p<0.001; site F=3.6,p=0.020;
#           habitat:site F=1.28,p=0.29 (the parallelism null).
#
#   OLD:    inter-habitat centroid distances ~ elev * hab_pair across
#           4 site-mean elevations (12 aggregated points).  Tests a
#           related-but-different question.
#
#   NEW:    matches paper exactly.  Distance is to the SAMPLE's site
#           centroid in the bundle's transformed space (rclr-Aitchison
#           under family=rclr, rarefied Bray-Curtis under family=rarefied).
#           Reports habitat, site, and habitat:site ANOVA terms.
#
# Sangulo 5.3 (Hill parallelism)
#   PAPER:  lm(Hill_q ~ habitat * site)
#           paper specifically uses q=1 for both TD and PD.
#           Reports TD habitat F=4.39,p=0.017; PD marginal p=0.057;
#           habitat:site TD p=0.21, PD p=0.31 (parallelism nulls).
#
#   OLD:    Hill_q ~ elev * site with elev continuous.
#
#   NEW:    Hill_q ~ habitat * site, matching paper.  Still computes all
#           three q values (0, 1, 2) so the summarise can pick q=1 as
#           the paper's headline while keeping q=0 / q=2 in supplementary.
#
# Sangulo 6.1 (lineage beta regression)
#   PAPER:  per ORDER, logit(rel_abund_order) ~ elevation across all
#           60 plants pooled.  Reports Helotiales +10.1%/100m p=0.016;
#           Sebacinales -10%/100m p=0.033; 8 other orders non-significant.
#
#   OLD:    per PHYLUM, logit(rel_abund_phylum) ~ elevation stratified
#           within each habitat.  Entirely different question.
#
#   NEW:    per ORDER, cross-gradient regression, matching paper.
#
# USAGE -----------------------------------------------------------------------
# 1. Replace the three named functions in Monte_Carlo_diagnostics.R with the
#    bodies below (the call sites in process_chunk() do not change).
# 2. Replace the three summarise blocks (sections 13, 14, 15) in
#    Monte_Carlo_summarise.R with the blocks at the bottom of this file.
# 3. Rerun Stage 2 (diagnostics) and Stage 3 (summarise) from scratch.  The
#    output column shapes change (centroid: hab_pair removed; Hill: habitat
#    replaces elev; lineage: per-order, no habitat column) so an in-place
#    patch like soil_patch.R is not appropriate; full rerun is required.
# =============================================================================

# -----------------------------------------------------------------------------
# Sangulo 4.3 -- centroid model (paper formulation, paper-exact)
#
# For each sample, compute its distance to its OWN site's centroid in the
# bundle's transformed space.  Fit lm(d ~ habitat * site) on individual
# plants.  Returns the ANOVA terms with paper-compatible names.
# -----------------------------------------------------------------------------
fn_centroid_turnover <- function(bundle) {
  if (!bundle$ok) return(NULL)
  sd <- bundle$sd
  if (nlevels(sd$habitat) < 2 || nlevels(sd$site) < 2 || nrow(sd) < 8) return(NULL)

  tryCatch({
    X <- as(otu_table(bundle$ps), "matrix")
    if (taxa_are_rows(bundle$ps)) X <- t(X)

    # Transform into the family's space.  Distance-to-centroid in rclr
    # space is Aitchison distance (paper's exact metric).  Under rarefied,
    # we work in the rarefied count space and use Bray-Curtis distance to
    # the per-site centroid as the family-faithful analogue.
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
      # Bray-Curtis distance from each sample to its site's mean profile.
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

# -----------------------------------------------------------------------------
# Sangulo 5.3 -- Hill parallelism (paper formulation)
#
# Hill_q ~ habitat * site, fitted for q in {0, 1, 2}.  Paper uses q=1 in
# Tables S14-S15 but we keep all three so q=0 / q=2 are available in
# supplementary tables.
#
# .hill_q012 is the existing incidence-style helper; it returns q0/q1/q2
# per row of the OTU matrix and matches what `hillR::hill_taxa` would
# return on count data per sample.
# -----------------------------------------------------------------------------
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

# -----------------------------------------------------------------------------
# Sangulo 6.1 -- lineage beta regression (paper formulation)
#
# For each ORDER (not phylum) that exceeds an abundance threshold, fit
# logit(rel_abund) ~ elevation across all samples (not stratified by
# habitat).  Returns one row per order with the slope, t-stat, and p.
#
# Threshold: order must appear in >= 5 samples with non-trivial relative
# abundance.  This drops singleton orders that would give degenerate fits.
# -----------------------------------------------------------------------------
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

    # Aggregate OTU relative abundances up to the requested rank.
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
      # Filter out orders that are too sparse or too constant.
      if (sum(y > min_rel_abund) < min_samples) next
      if (sd(y) < 1e-8) next
      # Smithson-Verkuilen transform to bound away from 0 and 1, then
      # logit-link Gaussian LM as a beta-regression proxy.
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

# =============================================================================
# Updated summarise blocks for Monte_Carlo_summarise.R
# =============================================================================
# Replace sections 13, 14, 15 of summarise with the blocks below.  The column
# shapes have changed so the old aggregation code (filtering on `term == "elev"`
# or `grepl("hab_pair", term)`) will not work.
#
# Paste into Monte_Carlo_summarise.R between the SECTION 13 banner and the
# SECTION 14 banner, etc.
# =============================================================================

# ----- SECTION 13 (replace existing) -----------------------------------------
# cat("\n=== SECTION 13: Centroid model (Sangulo 4.3, paper formulation) ===\n")
#
# if (!is.null(centroid_turnover)) {
#   # Habitat × site interaction = parallelism test.  Paper found p = 0.29.
#   # LOW detection rate = MC supports parallelism (fails to reject null).
#   ct_parallel <- centroid_turnover %>%
#     filter(term == "habitat:site") %>%
#     filter(n_plants == HEADLINE_NPLANTS) %>%
#     group_by(rule_label, pooling, has_soil, family) %>%
#     summarize(p_interaction_rejected = mean(p < ALPHA_LEVEL, na.rm = TRUE),
#               iterations_supporting_parallelism =
#                 mean(p >= ALPHA_LEVEL, na.rm = TRUE),
#               n_iter = n(), .groups = "drop")
#   save_tab(ct_parallel, "13_centroid_interaction")
#
#   # Habitat main effect: paper found F=14.7, p<0.001.
#   ct_habitat <- centroid_turnover %>%
#     filter(term == "habitat") %>%
#     filter(n_plants == HEADLINE_NPLANTS) %>%
#     group_by(rule_label, pooling, has_soil, family) %>%
#     summarize(p_habitat_detected = mean(p < ALPHA_LEVEL, na.rm = TRUE),
#               median_F = median(F_stat, na.rm = TRUE),
#               n_iter = n(), .groups = "drop")
#   save_tab(ct_habitat, "13_centroid_habitat_main")
#
#   # Site main effect: paper found F=3.6, p=0.020.
#   ct_site <- centroid_turnover %>%
#     filter(term == "site") %>%
#     filter(n_plants == HEADLINE_NPLANTS) %>%
#     group_by(rule_label, pooling, has_soil, family) %>%
#     summarize(p_site_detected = mean(p < ALPHA_LEVEL, na.rm = TRUE),
#               n_iter = n(), .groups = "drop")
#   save_tab(ct_site, "13_centroid_site_main")
# }

# ----- SECTION 14 (replace existing) -----------------------------------------
# cat("\n=== SECTION 14: Hill parallelism (Sangulo 5.3, paper formulation) ===\n")
#
# if (!is.null(hill_parallelism)) {
#   # Paper headlines q=1 but we keep all three.
#   hp_detect <- hill_parallelism %>%
#     filter(term %in% c("habitat", "site", "habitat:site")) %>%
#     filter(n_plants == HEADLINE_NPLANTS) %>%
#     group_by(rule_label, pooling, has_soil, q, term) %>%
#     summarize(detection = mean(p < ALPHA_LEVEL, na.rm = TRUE),
#               n_iter = n(), .groups = "drop") %>%
#     mutate(
#       paper_finding = case_when(
#         term == "habitat" & q == "q1" ~ "significant in paper (TD p=0.017)",
#         term == "habitat:site"        ~ "NON-sig in paper (parallelism)",
#         term == "site"                ~ "NON-sig in paper",
#         TRUE                          ~ "not reported in paper"
#       )
#     )
#   save_tab(hp_detect, "14_hill_parallelism_detection")
# }

# ----- SECTION 15 (replace existing) -----------------------------------------
# cat("\n=== SECTION 15: Lineage beta regression (Sangulo 6.1, paper formulation) ===\n")
#
# if (!is.null(lineage_beta_reg)) {
#   # Per-order elevation slopes across the full gradient.  Headline orders
#   # from the paper are Helotiales (+, p=0.016) and Sebacinales (-, p=0.033).
#   lin_by_order <- lineage_beta_reg %>%
#     filter(n_plants == HEADLINE_NPLANTS) %>%
#     group_by(rule_label, pooling, has_soil, lineage) %>%
#     summarize(detection      = mean(p < ALPHA_LEVEL, na.rm = TRUE),
#               median_slope   = median(slope, na.rm = TRUE),
#               pct_pos_slope  = mean(slope > 0, na.rm = TRUE),
#               n_iter         = n(), .groups = "drop")
#   save_tab(lin_by_order, "15_lineage_by_order")
#
#   # Headline focus on the two paper-significant orders.
#   helot <- lin_by_order %>% filter(lineage == "o__Helotiales")
#   sebac <- lin_by_order %>% filter(lineage == "o__Sebacinales")
#   save_tab(helot, "15_lineage_helotiales")
#   save_tab(sebac, "15_lineage_sebacinales")
# }

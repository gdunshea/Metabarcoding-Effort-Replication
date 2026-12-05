# =============================================================================
# Monte_Carlo_summarise_realreads_v1.R
#
# Real-reads version of Monte_Carlo_summarise_v2_with_section20.R.  Same
# sections and table names, so the tables line up with sections 1-16 of the
# synthesis, but:
#
#   - reads <ROOT>/diagnostics_all/<table>.rds (all depths in one file) and
#     writes one full set of tables per READ DEPTH and per DISTANCE FAMILY:
#         <ROOT>/summaries_v1/<depth folder>/<family>/tables/*.csv  (+ figures/)
#     depth folders: depth_native (reads as sequenced, uneven) and depth_004000
#     (every plant thinned to 4,000 reads).  Families: rclr (robust Aitchison)
#     and rarefied (Bray-Curtis after rarefying).  Tables that do not depend on
#     the distance family (diversity, indicators, detection consistency) are
#     identical in the two family folders.
#   - the 12 real-reads designs, with plain names.  "Lab-pooled" designs no
#     longer exist as a separate thing: PCRs of a root always share a library.
#     The variance partition therefore uses "filtered" (an occurrence filter is
#     applied: yes/no) where the earlier script used "lab_pool".
#   - new section 0: how many simulated datasets gave a result per design and
#     family (the rarefied family gives none when the shallowest plant is under
#     100 reads), and reads per plant by design.
#   - section 12 (family x singleton sensitivity) is written once per depth, in
#         <ROOT>/summaries_v1/<depth folder>/family_singleton/tables/
#   - section 16 (the old GLLVM table) is gone; see Monte_Carlo_gllvm_realreads_v3.R.
#   - section 20 reads <ROOT>/<depth folder>/scenarios/scenarios_all.rds from
#     Monte_Carlo_scenarios_realreads_v1.R (skipped with a message if absent).
#   - one extra folder, <ROOT>/summaries_v1/across_depths/, puts the headline
#     detection rates of every depth and family side by side.
#   - needs only dplyr; figures are made if ggplot2 is installed; the mixed
#     model table is made if lme4 is installed.
#
# USAGE (from the repo root)
#   Rscript Scripts/Monte_Carlo_summarise_realreads_v1.R smoke
#   Rscript Scripts/Monte_Carlo_summarise_realreads_v1.R run
#     smoke : reads <ROOT>_smoke
# =============================================================================

suppressPackageStartupMessages(library(dplyr))
.has_pkg <- function(p) requireNamespace(p, quietly = TRUE)

# ---- USER PARAMETERS --------------------------------------------------------
ROOT               <- "Processed_data/MonteCarlo_realreads_v1"
ALPHA_LEVEL        <- 0.05
HEADLINE_NPLANTS   <- 5
PRIMARY_FAMILIES   <- c("rclr", "rarefied")
PRIMARY_SINGLETONS <- FALSE
MAKE_FIGURES       <- TRUE          # switched off automatically if ggplot2 is missing
DPI                <- 200
# -----------------------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)
MODE <- if (length(args)) tolower(args[1]) else ""
if (!MODE %in% c("smoke", "run")) stop("usage: Rscript <this script> smoke|run")
if (nzchar(Sys.getenv("RR_OUTPUT_ROOT"))) ROOT <- Sys.getenv("RR_OUTPUT_ROOT")
if (MODE == "smoke") ROOT <- paste0(ROOT, "_smoke")
DIAG_DIR <- file.path(ROOT, "diagnostics_all")
OUT_ROOT <- file.path(ROOT, "summaries_v1")
if (!dir.exists(DIAG_DIR)) stop("not found: ", DIAG_DIR)
if (MAKE_FIGURES && !.has_pkg("ggplot2")) { MAKE_FIGURES <- FALSE; cat("ggplot2 not installed: tables only, no figures\n") }
if (MAKE_FIGURES) suppressPackageStartupMessages(library(ggplot2))
options(dplyr.summarise.inform = FALSE, stringsAsFactors = FALSE)

# ---- Designs ------------------------------------------------------------------
rule_design <- data.frame(
  rule = c("a", "a1", "b", "b1", "c", "c2", "d", "pool_1r_2p", "pool_1r_3p", "pool_1r_4p", "lpr_2r_2p", "lpr_2r_3p"),
  rule_label = c(
    "1 root x 1 PCR",
    "2 roots x 1 PCR each",
    "1 root x 2 PCRs, OTU kept if in both PCRs",
    "2 roots x 1 PCR each, OTU kept if in both roots",
    "2 roots x 4 PCRs each, OTU kept if in >=2 of a root's 4 PCRs",
    "2 roots x 4 PCRs each, OTU kept if in >=2 of the 8 PCRs",
    "2 roots x 4 PCRs each",
    "1 root x 2 PCRs",
    "1 root x 3 PCRs",
    "1 root x 4 PCRs",
    "2 roots x 2 PCRs each",
    "2 roots x 3 PCRs each"),
  n_roots     = c(1, 2, 1, 2, 2, 2, 2, 1, 1, 1, 2, 2),
  pcrs_per_rt = c(1, 1, 2, 1, 4, 4, 4, 2, 3, 4, 2, 3),
  total_pcrs  = c(1, 2, 2, 2, 8, 8, 8, 2, 3, 4, 4, 6),
  filter      = c("none", "none", "both PCRs", "both roots", ">=2 of 4 within root", ">=2 of 8", "none", "none", "none", "none", "none", "none"),
  stringsAsFactors = FALSE)
rule_design$filtered <- rule_design$filter != "none"
rule_design <- rule_design[order(rule_design$n_roots, rule_design$total_pcrs, rule_design$filtered), ]
rule_design$rule_label <- factor(rule_design$rule_label, levels = rule_design$rule_label)

input_design <- data.frame(
  input    = c("fullps_nopool", "fullps_pool", "fullps_pspool", "fullps_nopool_withsoil", "fullps_pool_withsoil", "fullps_pspool_withsoil"),
  pooling  = factor(c("nopool", "pool", "pspool", "nopool", "pool", "pspool"), levels = c("nopool", "pool", "pspool")),
  has_soil = c(FALSE, FALSE, FALSE, TRUE, TRUE, TRUE), stringsAsFactors = FALSE)

# ---- Loading ------------------------------------------------------------------
RAW <- new.env()
raw_slot <- function(slot) {
  if (!exists(slot, envir = RAW, inherits = FALSE)) {
    fp <- file.path(DIAG_DIR, paste0(slot, ".rds"))
    x <- if (file.exists(fp)) readRDS(fp) else NULL
    if (!is.null(x) && !nrow(x)) x <- NULL
    assign(slot, x, envir = RAW)
  }
  get(slot, envir = RAW, inherits = FALSE)
}
# which = "iter" (the random draws), "point" (the deterministic point estimate) ; family = NULL keeps every family and singleton setting
get_slot <- function(slot, depth, family = NULL, which = "iter") {
  df <- raw_slot(slot)
  if (is.null(df)) return(NULL)
  df <- df[df$depth_label == depth, , drop = FALSE]
  if ("is_point_estimate" %in% names(df)) {
    pt <- !is.na(df$is_point_estimate) & df$is_point_estimate
    df <- df[if (which == "point") pt else !pt, , drop = FALSE]
  } else if (which == "point") return(NULL)
  if (!is.null(family)) {
    if ("family" %in% names(df)) {
      fams <- unique(df$family[!is.na(df$family)])
      if (family %in% fams) df <- df[!is.na(df$family) & df$family == family, , drop = FALSE]
      # otherwise the analysis has no such family (or no family at all): keep what there is
    }
    if ("singletons_removed" %in% names(df) && PRIMARY_SINGLETONS %in% unique(df$singletons_removed))
      df <- df[!is.na(df$singletons_removed) & df$singletons_removed == PRIMARY_SINGLETONS, , drop = FALSE]
  }
  if (!nrow(df)) return(NULL)
  df %>% left_join(rule_design, by = "rule") %>% left_join(input_design, by = "input")
}

# long -> wide without tidyr
wide_tab <- function(df, row_cols, col, val, prefix = "") {
  df <- as.data.frame(df)
  out <- unique(df[, row_cols, drop = FALSE]); out$.ord <- seq_len(nrow(out))
  lv <- if (is.factor(df[[col]])) levels(droplevels(df[[col]])) else unique(as.character(df[[col]]))
  for (l in lv) {
    s <- df[as.character(df[[col]]) == l, c(row_cols, val), drop = FALSE]
    names(s)[names(s) == val] <- paste0(prefix, l)
    out <- merge(out, s, by = row_cols, all.x = TRUE, sort = FALSE)
  }
  out <- out[order(out$.ord), , drop = FALSE]; out$.ord <- NULL; rownames(out) <- NULL
  out
}
theme_paper <- function(base_size = 11) theme_bw(base_size = base_size) +
  theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95", colour = NA),
        plot.title = element_text(face = "bold", size = base_size + 1), legend.position = "right")
soil_lab <- function(x) ifelse(x, "with soil", "no soil")

HYP <- list(
  list(slot = "permanova_marg_habitat", terms = "habitat",       label = "Habitat composition (PERMANOVA)"),
  list(slot = "permanova_marg_site",    terms = "site",          label = "Site composition (PERMANOVA)"),
  list(slot = "permanova_marg_elev",    terms = "elevation_num", label = "Elevation gradient (PERMANOVA)"),
  list(slot = "dbrda_habitat_site",     terms = NULL,            label = "Habitat | site (dbRDA)"),
  list(slot = "dbrda_elev_site",        terms = NULL,            label = "Elevation | site (dbRDA)"),
  list(slot = "betadisper_habitat",     terms = NULL,            label = "Habitat dispersion"),
  list(slot = "mantel_elev",            terms = NULL,            label = "Mantel: community ~ elevation"),
  list(slot = "soil_root_permanova",    terms = "sample_type",   label = "Soil vs root (PERMANOVA)"))
HYP_LEVELS <- vapply(HYP, `[[`, "", "label")
hyp_rows <- function(h, depth, family, which = "iter") {
  df <- get_slot(h$slot, depth, family, which)
  if (is.null(df)) return(NULL)
  if (!is.null(h$terms) && "term" %in% names(df)) df <- df[df$term %in% h$terms, , drop = FALSE]
  if (!nrow(df)) return(NULL)
  if (!"R2" %in% names(df)) df$R2 <- NA_real_
  df$hypothesis <- h$label
  df
}
ACROSS <- list()

# =============================================================================
run_one <- function(depth, fam) {
  TAB_DIR <- file.path(OUT_ROOT, depth, fam, "tables"); FIG_DIR <- file.path(OUT_ROOT, depth, fam, "figures")
  dir.create(TAB_DIR, recursive = TRUE, showWarnings = FALSE)
  if (MAKE_FIGURES) dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)
  save_tab <- function(df, name) write.csv(df, file.path(TAB_DIR, paste0(name, ".csv")), row.names = FALSE)
  save_fig <- function(p, name, w = 9, h = 6) ggsave(file.path(FIG_DIR, paste0(name, ".png")), p, width = w, height = h, dpi = DPI, bg = "white")
  fig <- function(expr) if (MAKE_FIGURES) tryCatch(expr, error = function(e) cat("    [figure skipped:", conditionMessage(e), "]\n"))
  gs <- function(slot, which = "iter") get_slot(slot, depth, fam, which)
  cat(sprintf("\n################ %s | %s ################\n", depth, fam))

  # ---- SECTION 0: what ran, and at what depth -------------------------------
  alpha_df <- gs("alpha")
  if (!is.null(alpha_df)) {
    rd <- alpha_df %>% filter(n_plants == HEADLINE_NPLANTS) %>% group_by(rule_label) %>%
      summarise(plants = n(), median_reads = median(read_depth), p10_reads = quantile(read_depth, 0.10), min_reads = min(read_depth),
                share_below_100 = mean(read_depth < 100), share_below_1000 = mean(read_depth < 1000))
    save_tab(rd, "00_reads_per_plant_by_design")
  }

  # ---- SECTION 1: inference matrix ------------------------------------------
  cat("SECTION 1: inference matrix\n")
  iter_all <- bind_rows(lapply(HYP, hyp_rows, depth = depth, family = fam))
  if (is.null(iter_all) || !nrow(iter_all)) { cat("  no community tests found for this depth and family\n"); return(invisible(NULL)) }
  iter_all$hypothesis <- factor(iter_all$hypothesis, levels = HYP_LEVELS)
  iter_all$detected <- as.integer(iter_all$p < ALPHA_LEVEL)
  inf_long <- iter_all %>% filter(n_plants == HEADLINE_NPLANTS) %>% group_by(rule, rule_label, hypothesis) %>%
    summarise(detection = mean(p < ALPHA_LEVEL, na.rm = TRUE), mean_R2 = mean(R2, na.rm = TRUE), median_R2 = median(R2, na.rm = TRUE),
              n_datasets = sum(!is.na(p))) %>% ungroup()
  save_tab(wide_tab(inf_long, "rule_label", "hypothesis", "detection"), "01_inference_matrix")
  save_tab(inf_long, "01_inference_matrix_long")
  ACROSS[[paste(depth, fam)]] <<- cbind(depth_label = depth, family = fam, as.data.frame(inf_long))
  fig({ p <- ggplot(inf_long, aes(x = hypothesis, y = rule_label, fill = detection)) + geom_tile(colour = "white") +
    geom_text(aes(label = sprintf("%.0f", 100 * detection)), size = 3) +
    scale_fill_gradient(low = "white", high = "steelblue", name = "Detection\nrate (%)", labels = function(x) sprintf("%.0f", 100 * x), limits = c(0, 1)) +
    scale_y_discrete(limits = rev) + labs(title = sprintf("Detection rate, all plants (%s, %s)", depth, fam),
         subtitle = "Share of simulated datasets with p < 0.05, averaged over the six bioinformatic variants", x = NULL, y = NULL) +
    theme_paper() + theme(axis.text.x = element_text(angle = 30, hjust = 1)); save_fig(p, "01_inference_matrix", w = 12, h = 6) })

  # 1b: point estimates
  pt_all <- bind_rows(lapply(HYP, hyp_rows, depth = depth, family = fam, which = "point"))
  if (!is.null(pt_all) && nrow(pt_all)) {
    pt_all$hypothesis <- factor(pt_all$hypothesis, levels = HYP_LEVELS)
    pt_long <- pt_all %>% group_by(rule_label, hypothesis) %>%
      summarise(pt_sig_frac = mean(p < ALPHA_LEVEL, na.rm = TRUE), pt_median_p = median(p, na.rm = TRUE), pt_median_R2 = median(R2, na.rm = TRUE), n_inputs = n()) %>% ungroup()
    save_tab(wide_tab(pt_long, "rule_label", "hypothesis", "pt_sig_frac"), "01b_point_estimate_matrix")
    save_tab(pt_long %>% arrange(hypothesis, rule_label), "01b_point_estimate_detail")
    save_tab(inf_long %>% select(rule_label, hypothesis, stochastic_detect_rate = detection) %>%
               left_join(pt_long %>% select(rule_label, hypothesis, point_sig_frac = pt_sig_frac, point_median_p = pt_median_p), by = c("rule_label", "hypothesis")) %>%
               arrange(hypothesis, rule_label), "01c_point_vs_stochastic")
  }
  save_tab(iter_all %>% filter(n_plants == HEADLINE_NPLANTS) %>% group_by(input, pooling, has_soil, rule, rule_label, hypothesis) %>%
             summarise(detection = mean(p < ALPHA_LEVEL, na.rm = TRUE), median_R2 = median(R2, na.rm = TRUE), n_datasets = sum(!is.na(p))) %>% ungroup(),
           "01_inference_matrix_per_input")
  # detection by number of plants per location (the plant-number question)
  curves <- iter_all %>% group_by(n_plants, rule_label, hypothesis) %>%
    summarise(detection = mean(p < ALPHA_LEVEL, na.rm = TRUE), median_R2 = median(R2, na.rm = TRUE), n_datasets = sum(!is.na(p))) %>% ungroup()
  save_tab(curves, "02_detection_by_n_plants")

  # ---- SECTION 2: variance partition ----------------------------------------
  cat("SECTION 2: variance partition\n")
  var_part <- bind_rows(lapply(split(iter_all, iter_all$hypothesis, drop = TRUE), function(d) {
    d <- d[!is.na(d$detected), ]
    if (nrow(d) < 30 || sd(d$detected) == 0) return(NULL)
    a <- tryCatch(anova(lm(detected ~ total_pcrs + n_roots + n_plants + filtered, data = d)), error = function(e) NULL)
    if (is.null(a)) return(NULL)
    data.frame(hypothesis = d$hypothesis[1], term = rownames(a), SS = a$`Sum Sq`, pct_var = 100 * a$`Sum Sq` / sum(a$`Sum Sq`), F_stat = a$`F value`, p = a$`Pr(>F)`)
  }))
  if (!is.null(var_part) && nrow(var_part)) save_tab(var_part, "02_variance_partition_anova")
  if (.has_pkg("lme4")) {
    vc <- bind_rows(lapply(split(iter_all, iter_all$hypothesis, drop = TRUE), function(d) {
      d <- d[!is.na(d$detected), ]; if (nrow(d) < 50 || length(unique(d$input)) < 2) return(NULL)
      d$total_pcrs_z <- scale(d$total_pcrs)[, 1]; d$n_roots_z <- scale(d$n_roots)[, 1]; d$n_plants_z <- scale(d$n_plants)[, 1]
      fit <- tryCatch(suppressMessages(lme4::lmer(detected ~ total_pcrs_z + n_roots_z + n_plants_z + (1 | input), data = d)), error = function(e) NULL)
      if (is.null(fit)) return(NULL)
      cf <- summary(fit)$coefficients
      data.frame(hypothesis = d$hypothesis[1], term = rownames(cf), estimate = cf[, 1], se = cf[, 2], t = cf[, 3])
    }))
    if (!is.null(vc) && nrow(vc)) save_tab(vc, "02_variance_partition_lmer_coefs")
  }
  fig({ p <- ggplot(curves, aes(x = n_plants, y = detection, colour = rule_label)) + geom_line(linewidth = 0.6) + geom_point(size = 1.2) +
    facet_wrap(~ hypothesis, ncol = 3) + scale_y_continuous(limits = c(0, 1)) + scale_colour_viridis_d(name = "Design", option = "turbo") +
    labs(title = sprintf("Detection rate by plants per location (%s, %s)", depth, fam), x = "plants per location", y = "share of datasets with p < 0.05") +
    theme_paper(10) + theme(legend.text = element_text(size = 7), legend.key.height = grid::unit(0.4, "cm")); save_fig(p, "02_detection_curves_by_hypothesis", w = 15, h = 8) })

  # ---- SECTION 3: bioinformatic variant x design -----------------------------
  cat("SECTION 3: bioinformatic variant x design\n")
  pip <- iter_all %>% filter(n_plants == HEADLINE_NPLANTS) %>% group_by(rule_label, pooling, has_soil, hypothesis) %>%
    summarise(detection = mean(p < ALPHA_LEVEL, na.rm = TRUE), n = n()) %>% ungroup()
  save_tab(pip, "03_pipeline_x_design_table")
  pip_anova <- bind_rows(lapply(split(iter_all, iter_all$hypothesis, drop = TRUE), function(d) {
    d <- d[!is.na(d$detected), ]
    if (nrow(d) < 60 || sd(d$detected) == 0 || length(unique(d$pooling)) < 2) return(NULL)
    a <- tryCatch(anova(lm(detected ~ rule_label * pooling + n_plants, data = droplevels(d))), error = function(e) NULL)
    if (is.null(a)) return(NULL)
    data.frame(hypothesis = d$hypothesis[1], term = rownames(a), Df = a$Df, SS = a$`Sum Sq`, F_stat = a$`F value`, p = a$`Pr(>F)`)
  }))
  if (!is.null(pip_anova) && nrow(pip_anova)) save_tab(pip_anova, "03_pipeline_x_design_anova")

  # ---- SECTION 4: paired flip rates ------------------------------------------
  cat("SECTION 4: paired flip rates\n")
  flip_in <- iter_all[iter_all$n_plants %in% c(2, HEADLINE_NPLANTS) & !is.na(iter_all$detected), ]
  flip_results <- bind_rows(lapply(split(flip_in, list(flip_in$hypothesis, flip_in$n_plants), drop = TRUE), function(d) {
    M <- tapply(d$detected, list(paste(d$input, d$iter), d$rule), function(v) v[1])
    rl <- colnames(M); if (length(rl) < 2) return(NULL)
    pr <- expand.grid(rule_X = rl, rule_Y = rl, stringsAsFactors = FALSE); pr <- pr[pr$rule_X != pr$rule_Y, ]
    bind_rows(lapply(seq_len(nrow(pr)), function(i) {
      x <- M[, pr$rule_X[i]]; y <- M[, pr$rule_Y[i]]; ok <- !is.na(x) & !is.na(y); if (!any(ok)) return(NULL)
      x <- x[ok]; y <- y[ok]
      data.frame(hypothesis = d$hypothesis[1], n_plants = d$n_plants[1], rule_X = pr$rule_X[i], rule_Y = pr$rule_Y[i], n_pairs = length(x),
                 both_sig = mean(x == 1 & y == 1), X_only_sig = mean(x == 1 & y == 0), Y_only_sig = mean(x == 0 & y == 1),
                 neither_sig = mean(x == 0 & y == 0), disagree = mean(x != y))
    }))
  }))
  if (!is.null(flip_results) && nrow(flip_results)) {
    flip_results <- flip_results %>% left_join(rule_design %>% select(rule, rule_label_X = rule_label), by = c("rule_X" = "rule")) %>%
      left_join(rule_design %>% select(rule, rule_label_Y = rule_label), by = c("rule_Y" = "rule"))
    save_tab(flip_results, "04_flip_rates_pairwise")
  }

  # ---- SECTION 5: effect sizes -----------------------------------------------
  cat("SECTION 5: effect sizes\n")
  ph <- gs("permanova_marg_habitat")
  if (!is.null(ph)) {
    R2_hab <- ph %>% filter(term == "habitat", n_plants == HEADLINE_NPLANTS)
    save_tab(R2_hab %>% group_by(rule_label, pooling, has_soil) %>%
               summarise(median_R2 = median(R2, na.rm = TRUE), q25_R2 = quantile(R2, 0.25, na.rm = TRUE), q75_R2 = quantile(R2, 0.75, na.rm = TRUE)) %>% ungroup(),
             "05_effect_size_R2_summary")
    fig({ p <- ggplot(R2_hab, aes(x = rule_label, y = R2)) + geom_boxplot(outlier.size = 0.5) + facet_wrap(~ pooling + soil_lab(has_soil), nrow = 2) +
      labs(title = sprintf("PERMANOVA R2, habitat, all plants (%s, %s)", depth, fam), x = NULL, y = "R2") + theme_paper(9) +
      theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7)); save_fig(p, "05_effect_size_R2_habitat", w = 14, h = 8) })
  }
  r2_all <- iter_all %>% filter(n_plants == HEADLINE_NPLANTS, !is.na(R2)) %>% group_by(hypothesis, rule_label) %>%
    summarise(median_R2 = median(R2), q25_R2 = quantile(R2, 0.25), q75_R2 = quantile(R2, 0.75), detection = mean(p < ALPHA_LEVEL, na.rm = TRUE)) %>% ungroup()
  save_tab(r2_all, "05_effect_size_R2_by_design")

  # ---- SECTION 6: alpha and gamma diversity ----------------------------------
  cat("SECTION 6: alpha and gamma diversity\n")
  if (!is.null(alpha_df)) {
    a5 <- alpha_df %>% filter(n_plants == HEADLINE_NPLANTS)
    save_tab(a5 %>% group_by(rule_label, pooling, has_soil, habitat) %>%
               summarise(median_q0 = median(q0, na.rm = TRUE), median_q1 = median(q1, na.rm = TRUE), median_q2 = median(q2, na.rm = TRUE),
                         median_depth = median(read_depth, na.rm = TRUE), n = n()) %>% ungroup(), "06_alpha_summary")
    save_tab(a5 %>% group_by(rule_label) %>%
               summarise(median_q0 = median(q0, na.rm = TRUE), q25_q0 = quantile(q0, 0.25, na.rm = TRUE), q75_q0 = quantile(q0, 0.75, na.rm = TRUE),
                         median_q1 = median(q1, na.rm = TRUE), median_q2 = median(q2, na.rm = TRUE), median_depth = median(read_depth, na.rm = TRUE), n = n()) %>% ungroup(),
             "06_alpha_by_design")
  }
  gamma_df <- gs("gamma")
  if (!is.null(gamma_df)) {
    g5 <- gamma_df %>% filter(n_plants == HEADLINE_NPLANTS)
    save_tab(g5 %>% group_by(rule_label, pooling, has_soil, habitat) %>%
               summarise(median_q0 = median(q0, na.rm = TRUE), median_q1 = median(q1, na.rm = TRUE), median_q2 = median(q2, na.rm = TRUE)) %>% ungroup(), "06_gamma_summary")
    save_tab(g5 %>% group_by(rule_label, habitat) %>%
               summarise(median_q0 = median(q0, na.rm = TRUE), median_q1 = median(q1, na.rm = TRUE), median_q2 = median(q2, na.rm = TRUE),
                         median_pooled_reads = median(pooled_reads, na.rm = TRUE)) %>% ungroup(), "06_gamma_by_design")
  }
  gamma_asymp <- gs("gamma_asymp")
  if (!is.null(gamma_asymp)) {
    ga <- gamma_asymp %>% filter(n_plants == HEADLINE_NPLANTS)
    save_tab(ga %>% filter(grepl("symp|stim", method, ignore.case = TRUE)) %>% group_by(rule_label, pooling, has_soil, habitat, q) %>%
               summarise(median_value = median(value, na.rm = TRUE), q25 = quantile(value, 0.25, na.rm = TRUE), q75 = quantile(value, 0.75, na.rm = TRUE)) %>% ungroup(),
             "06_gamma_asymp_summary")
    save_tab(ga %>% group_by(rule_label, habitat, q, method) %>% summarise(median_value = median(value, na.rm = TRUE)) %>% ungroup(), "06_gamma_asymp_by_design")
  }
  hp_par <- NULL

  # ---- SECTION 7: indicator OTUs ---------------------------------------------
  cat("SECTION 7: indicator overlap\n")
  indicator <- gs("indicator")
  if (!is.null(indicator)) {
    ind <- indicator %>% filter(n_plants == HEADLINE_NPLANTS, p < ALPHA_LEVEL)
    if (nrow(ind)) {
      sets <- split(ind$otu, list(ind$rule, ind$habitat, paste(ind$input, ind$iter)), drop = TRUE, sep = "\r")
      key <- do.call(rbind, strsplit(names(sets), "\r", fixed = TRUE))
      rl <- sort(unique(key[, 1])); j_rows <- list()
      for (hb in unique(key[, 2])) {
        idx <- which(key[, 2] == hb)
        for (i in seq_along(rl)) for (j in seq_along(rl)) if (i < j) {
          a <- idx[key[idx, 1] == rl[i]]; b <- idx[key[idx, 1] == rl[j]]
          m <- match(key[a, 3], key[b, 3]); ok <- !is.na(m); if (!any(ok)) next
          jac <- mapply(function(A, B) { A <- unique(A); B <- unique(B); u <- length(union(A, B)); if (u == 0) NA_real_ else length(intersect(A, B)) / u },
                        sets[a[ok]], sets[b[m[ok]]])
          j_rows[[length(j_rows) + 1L]] <- data.frame(habitat = hb, rule_X = rl[i], rule_Y = rl[j], median_jaccard = median(jac, na.rm = TRUE),
                                                      mean_jaccard = mean(jac, na.rm = TRUE), n = length(jac))
        }
      }
      if (length(j_rows)) save_tab(bind_rows(j_rows) %>% left_join(rule_design %>% select(rule, rule_label_X = rule_label), by = c("rule_X" = "rule")) %>%
                                     left_join(rule_design %>% select(rule, rule_label_Y = rule_label), by = c("rule_Y" = "rule")), "07_indicator_jaccard")
    }
  }
  indicator_summary <- gs("indicator_summary")
  if (!is.null(indicator_summary)) {
    i5 <- indicator_summary %>% filter(n_plants == HEADLINE_NPLANTS)
    save_tab(i5 %>% group_by(rule_label, pooling, has_soil, habitat) %>%
               summarise(med_n_sig_05 = median(n_significant_05, na.rm = TRUE), med_n_sig_01 = median(n_significant_01, na.rm = TRUE)) %>% ungroup(), "07_indicator_counts")
    save_tab(i5 %>% group_by(rule_label, habitat) %>%
               summarise(med_n_sig_05 = median(n_significant_05, na.rm = TRUE), med_n_sig_01 = median(n_significant_01, na.rm = TRUE),
                         med_n_tested = median(n_indicators_total, na.rm = TRUE)) %>% ungroup(), "07_indicator_counts_by_design")
  }

  # ---- SECTION 8: detection consistency (2 roots x 4 PCRs each) ---------------
  cat("SECTION 8: detection consistency\n")
  cwr <- gs("cwr")
  if (!is.null(cwr)) {
    pct <- function(d, g) d %>% group_by(across(all_of(c(g, "bin")))) %>% summarise(total_n_otus = sum(n_otus, na.rm = TRUE)) %>%
      group_by(across(all_of(g))) %>% mutate(pct = 100 * total_n_otus / sum(total_n_otus)) %>% ungroup()
    save_tab(pct(cwr, c("habitat", "n_pcrs_total")), "08_consistency_within_root")
    save_tab(pct(cwr, "n_pcrs_total"), "08_consistency_within_root_overall")
    save_tab(pct(cwr, c("pooling", "has_soil", "n_pcrs_total")), "08_consistency_within_root_by_input")
  }
  ccr <- gs("ccr")
  if (!is.null(ccr)) {
    pct <- function(d, g) d %>% group_by(across(all_of(c(g, "bin")))) %>% summarise(total_n_otus = sum(n_otus, na.rm = TRUE)) %>%
      group_by(across(all_of(g))) %>% mutate(pct = 100 * total_n_otus / sum(total_n_otus)) %>% ungroup()
    save_tab(pct(ccr, c("habitat", "n_roots_total")), "08_consistency_cross_root")
    save_tab(pct(ccr, "n_roots_total"), "08_consistency_cross_root_overall")
    save_tab(pct(ccr, c("pooling", "has_soil", "n_roots_total")), "08_consistency_cross_root_by_input")
  }

  # ---- SECTION 9: soil against root -------------------------------------------
  srp <- gs("soil_root_permanova")
  if (!is.null(srp)) {
    cat("SECTION 9: soil against root\n")
    save_tab(srp %>% filter(term == "sample_type", n_plants == HEADLINE_NPLANTS) %>% group_by(rule_label, pooling) %>%
               summarise(detection = mean(p < ALPHA_LEVEL, na.rm = TRUE), median_R2 = median(R2, na.rm = TRUE)) %>% ungroup(), "09_soil_root_summary")
  }
  sa <- gs("soil_alpha")
  if (!is.null(sa)) {
    num <- intersect(c("q0", "q1", "q2", "read_depth"), names(sa))
    if (length(num)) save_tab(sa %>% filter(n_plants == HEADLINE_NPLANTS) %>% group_by(rule_label, pooling) %>%
                                summarise(across(all_of(num), ~ median(.x, na.rm = TRUE), .names = "median_{.col}"), n = n()) %>% ungroup(), "09_soil_alpha_summary")
  }

  # ---- SECTION 10: dropped samples --------------------------------------------
  dropped <- gs("dropped")
  if (!is.null(dropped)) {
    cat("SECTION 10: dropped samples\n")
    save_tab(dropped %>% group_by(rule_label, n_plants, pooling, has_soil) %>%
               summarise(mean_input = mean(n_root_input), mean_kept = mean(n_kept), mean_dropped = mean(n_dropped),
                         pct_dropped = 100 * mean(n_dropped / pmax(1, n_root_input))) %>% ungroup(), "10_dropped_summary")
    save_tab(dropped %>% group_by(rule_label, n_plants) %>%
               summarise(mean_input = mean(n_root_input), mean_dropped = mean(n_dropped), pct_dropped = 100 * mean(n_dropped / pmax(1, n_root_input)),
                         share_datasets_with_a_drop = mean(n_dropped > 0)) %>% ungroup(), "10_dropped_by_design")
  }

  # ---- SECTION 11: NMDS stress -------------------------------------------------
  nmds <- gs("nmds_stress")
  if (!is.null(nmds)) {
    cat("SECTION 11: NMDS stress\n")
    save_tab(nmds %>% group_by(rule_label, n_plants, pooling, has_soil) %>%
               summarise(median_stress = median(stress, na.rm = TRUE), q25 = quantile(stress, 0.25, na.rm = TRUE), q75 = quantile(stress, 0.75, na.rm = TRUE), n = n()) %>% ungroup(),
             "11_nmds_stress")
    save_tab(nmds %>% group_by(rule_label, n_plants) %>% summarise(median_stress = median(stress, na.rm = TRUE), n = n()) %>% ungroup(), "11_nmds_stress_by_design")
  }

  # ---- SECTION 13: distance to site centroid ~ habitat * site -------------------
  ct <- gs("centroid_turnover")
  if (!is.null(ct)) {
    cat("SECTION 13: centroid model\n")
    c5 <- ct %>% filter(n_plants == HEADLINE_NPLANTS)
    one <- function(tm, nm) { o <- c5 %>% filter(term == tm) %>% group_by(rule_label, pooling, has_soil, family) %>%
      summarise(rate_p_below_alpha = mean(p < ALPHA_LEVEL, na.rm = TRUE), median_F = median(F_stat, na.rm = TRUE), n_iter = n()) %>% ungroup(); save_tab(o, nm); o }
    one("habitat:site", "13_centroid_interaction"); one("habitat", "13_centroid_habitat_main"); one("site", "13_centroid_site_main")
    save_tab(c5 %>% filter(term %in% c("habitat", "site", "habitat:site")) %>% group_by(term, rule_label) %>%
               summarise(rate_p_below_alpha = mean(p < ALPHA_LEVEL, na.rm = TRUE), median_F = median(F_stat, na.rm = TRUE), n_iter = n()) %>% ungroup(), "13_centroid_by_design")
  }
  cl <- gs("centroid_lm")
  if (!is.null(cl)) save_tab(cl %>% filter(n_plants == HEADLINE_NPLANTS, term != "Residuals") %>% group_by(term, rule_label) %>%
                               summarise(rate_p_below_alpha = mean(p < ALPHA_LEVEL, na.rm = TRUE), median_F = median(F_stat, na.rm = TRUE), n_iter = n()) %>% ungroup(),
                             "13_centroid_lm_elev_site_by_design")

  # ---- SECTION 14: Hill number ~ habitat * site ---------------------------------
  hp <- gs("hill_parallelism")
  if (!is.null(hp)) {
    cat("SECTION 14: Hill parallelism\n")
    h5 <- hp %>% filter(term %in% c("habitat", "site", "habitat:site"), n_plants == HEADLINE_NPLANTS)
    save_tab(h5 %>% group_by(q, term, rule_label, pooling, has_soil) %>%
               summarise(detection_p_below_alpha = mean(p < ALPHA_LEVEL, na.rm = TRUE), median_F = median(F_stat, na.rm = TRUE), n_iter = n()) %>% ungroup(),
             "14_hill_parallelism_detection")
    save_tab(h5 %>% group_by(q, term, rule_label) %>%
               summarise(detection_p_below_alpha = mean(p < ALPHA_LEVEL, na.rm = TRUE), median_F = median(F_stat, na.rm = TRUE), n_iter = n()) %>% ungroup(),
             "14_hill_parallelism_by_design")
  }

  # ---- SECTION 15: order-level regression on elevation ---------------------------
  lin <- gs("lineage_beta_reg")
  if (!is.null(lin)) {
    cat("SECTION 15: lineage regression\n")
    l5 <- lin %>% filter(n_plants == HEADLINE_NPLANTS)
    lbo <- l5 %>% group_by(rule_label, pooling, has_soil, lineage) %>%
      summarise(detection_p_below_alpha = mean(p < ALPHA_LEVEL, na.rm = TRUE), pct_positive_slope = mean(slope > 0, na.rm = TRUE), median_slope = median(slope, na.rm = TRUE),
                q25_slope = quantile(slope, 0.25, na.rm = TRUE), q75_slope = quantile(slope, 0.75, na.rm = TRUE), n_iter = n()) %>% ungroup()
    save_tab(lbo, "15_lineage_by_order")
    save_tab(lbo %>% filter(grepl("Helotiales", lineage, ignore.case = TRUE)), "15_lineage_helotiales")
    save_tab(lbo %>% filter(grepl("Sebacinales", lineage, ignore.case = TRUE)), "15_lineage_sebacinales")
    save_tab(l5 %>% group_by(rule_label, lineage) %>%
               summarise(detection_p_below_alpha = mean(p < ALPHA_LEVEL, na.rm = TRUE), pct_positive_slope = mean(slope > 0, na.rm = TRUE),
                         median_slope = median(slope, na.rm = TRUE), n_iter = n()) %>% ungroup() %>%
               filter(grepl("Helotiales|Sebacinales", lineage, ignore.case = TRUE)), "15_lineage_headline_by_design")
  }

  # ---- SECTION 20: reduced-contrast scenarios and genus tests ---------------------
  sf <- file.path(ROOT, depth, "scenarios", "scenarios_all.rds")
  if (!file.exists(sf)) cat(sprintf("SECTION 20: skipped (no %s; run Monte_Carlo_scenarios_realreads_v1.R)\n", sf)) else {
    cat("SECTION 20: scenarios\n")
    scen <- readRDS(sf); scen <- scen[scen$family %in% c(fam, "any"), , drop = FALSE]
    scen <- scen %>% left_join(rule_design[, c("rule", "rule_label")], by = "rule")
    scen$scenario <- factor(scen$scenario, levels = intersect(c("full", "forest_only", "subparamo_only", "dom_only", "nv_only"), unique(scen$scenario)))
    is_genus <- grepl("^genus_da_", scen$test)
    st <- scen[!scen$is_point_estimate, ]; pt <- scen[scen$is_point_estimate, ]
    save_tab(st[!grepl("^genus_da_", st$test), ] %>% group_by(rule, rule_label, scenario, test) %>%
               summarise(detection = mean(!is.na(p) & p < ALPHA_LEVEL), median_R2 = median(R2, na.rm = TRUE), n_iters = n()) %>% ungroup(), "20_scenario_detection")
    save_tab(pt[!grepl("^genus_da_", pt$test), ] %>% group_by(rule, rule_label, scenario, test) %>%
               summarise(pt_sig_frac = mean(!is.na(p) & p < ALPHA_LEVEL), pt_median_p = median(p, na.rm = TRUE), n_inputs = n()) %>% ungroup(), "20_scenario_pointest")
    gst <- st[grepl("^genus_da_", st$test), ]; gpt <- pt[grepl("^genus_da_", pt$test), ]
    if (nrow(gst) || nrow(gpt)) {
      gsum <- gst %>% group_by(rule, rule_label, scenario, test) %>%
        summarise(stoch_median_n_sig = median(n_sig_genera, na.rm = TRUE), stoch_q25_n_sig = quantile(n_sig_genera, 0.25, na.rm = TRUE),
                  stoch_q75_n_sig = quantile(n_sig_genera, 0.75, na.rm = TRUE), stoch_median_n_tested = median(n_genera_tested, na.rm = TRUE)) %>% ungroup() %>%
        full_join(gpt %>% group_by(rule, rule_label, scenario, test) %>% summarise(pt_median_n_sig = median(n_sig_genera, na.rm = TRUE), pt_n_inputs = n()) %>% ungroup(),
                  by = c("rule", "rule_label", "scenario", "test"))
      save_tab(gsum, "20_genus_da_summary")
      jr <- list()
      for (sn in unique(as.character(gpt$scenario))) for (tst in unique(gpt$test[gpt$scenario == sn])) {
        sub <- gpt[gpt$scenario == sn & gpt$test == tst, ]
        rs <- lapply(split(sub$sig_genera_ids, sub$rule), function(v) { u <- unique(unlist(strsplit(paste(v, collapse = ";"), ";"))); u[nzchar(u)] })
        rn <- names(rs); if (length(rn) < 2) next
        for (i in seq_along(rn)[-length(rn)]) for (j in (i + 1L):length(rn)) {
          a <- rs[[rn[i]]]; b <- rs[[rn[j]]]; u <- length(union(a, b))
          jr[[length(jr) + 1L]] <- data.frame(scenario = sn, test = tst, rule_a = rn[i], rule_b = rn[j], jaccard = if (u == 0) NA_real_ else length(intersect(a, b)) / u,
                                              n_sig_a = length(a), n_sig_b = length(b), n_common = length(intersect(a, b)))
        }
      }
      if (length(jr)) save_tab(bind_rows(jr) %>% left_join(rule_design %>% select(rule, rule_a_label = rule_label), by = c("rule_a" = "rule")) %>%
                                 left_join(rule_design %>% select(rule, rule_b_label = rule_label), by = c("rule_b" = "rule")), "20_genus_da_jaccard")
    }
  }
  cat(sprintf("  %d tables in %s\n", length(list.files(TAB_DIR, pattern = "\\.csv$")), TAB_DIR))
  invisible(NULL)
}

# =============================================================================
# SECTION 12 (once per depth): every family x singleton combination side by side,
# and how many simulated datasets gave a result in each
# =============================================================================
run_sensitivity <- function(depth) {
  TAB_DIR <- file.path(OUT_ROOT, depth, "family_singleton", "tables"); dir.create(TAB_DIR, recursive = TRUE, showWarnings = FALSE)
  save_tab <- function(df, name) write.csv(df, file.path(TAB_DIR, paste0(name, ".csv")), row.names = FALSE)
  cat(sprintf("\n################ %s | family x singleton ################\n", depth))
  all6 <- bind_rows(lapply(HYP[c(1:5, 7)], hyp_rows, depth = depth, family = NULL))
  if (is.null(all6) || !nrow(all6) || !all(c("family", "singletons_removed") %in% names(all6))) { cat("  nothing to compare\n"); return(invisible(NULL)) }
  all6$hypothesis <- factor(all6$hypothesis, levels = HYP_LEVELS[c(1:5, 7)])
  all6$combo <- sprintf("%s_sing%s", all6$family, ifelse(all6$singletons_removed, "Y", "N"))
  sens <- all6 %>% filter(n_plants == HEADLINE_NPLANTS) %>% group_by(hypothesis, family, singletons_removed, combo, rule, rule_label) %>%
    summarise(detection = mean(p < ALPHA_LEVEL, na.rm = TRUE), median_R2 = median(R2, na.rm = TRUE), n_iter = n()) %>% ungroup()
  save_tab(sens, "12_sensitivity_detection_long")
  save_tab(wide_tab(sens, c("hypothesis", "rule", "rule_label"), "combo", "detection", prefix = "det_"), "12_sensitivity_detection_wide")
  save_tab(wide_tab(sens, c("hypothesis", "rule", "rule_label"), "combo", "median_R2", prefix = "R2_"), "12_sensitivity_R2_wide")
  save_tab(sens %>% group_by(hypothesis, rule, rule_label) %>%
             summarise(min_detection = min(detection, na.rm = TRUE), max_detection = max(detection, na.rm = TRUE), range = max_detection - min_detection) %>% ungroup() %>%
             arrange(desc(range)), "12_sensitivity_per_rule_range")
  # completed analyses: expected = the largest count seen for that number of plants
  done <- all6 %>% filter(hypothesis == HYP_LEVELS[1]) %>% group_by(combo, rule_label, n_plants) %>% summarise(datasets_with_result = sum(!is.na(p))) %>% ungroup() %>%
    group_by(n_plants) %>% mutate(datasets_expected = max(datasets_with_result), share_with_result = datasets_with_result / datasets_expected) %>% ungroup()
  save_tab(done, "00_datasets_with_a_result")
  cat(sprintf("  %d tables in %s\n", length(list.files(TAB_DIR, pattern = "\\.csv$")), TAB_DIR))
}

# =============================================================================
probe <- raw_slot("permanova_marg_habitat")
if (is.null(probe)) stop("permanova_marg_habitat.rds missing or empty in ", DIAG_DIR)
depths <- sort(unique(probe$depth_label)); fams <- intersect(PRIMARY_FAMILIES, unique(probe$family))
cat(sprintf("Summaries of real-read diagnostics (v1)   mode = %s\n  source = %s\n  depth folders: %s\n  families: %s\n  designs: %d   inputs: %d   plants per location: %s   random draws: %d\n",
            MODE, DIAG_DIR, paste(depths, collapse = ", "), paste(fams, collapse = ", "), length(unique(probe$rule)), length(unique(probe$input)),
            paste(sort(unique(probe$n_plants)), collapse = ","), max(probe$iter)))
unknown <- setdiff(unique(probe$rule), rule_design$rule)
if (length(unknown)) cat("  NOTE: designs without a label (kept, shown as NA):", paste(unknown, collapse = ", "), "\n")
t0 <- Sys.time()
for (d in depths) { for (f in fams) run_one(d, f); run_sensitivity(d) }

if (length(ACROSS)) {
  AD <- file.path(OUT_ROOT, "across_depths"); dir.create(AD, recursive = TRUE, showWarnings = FALSE)
  ac <- bind_rows(ACROSS); ac$cell <- paste(ac$depth_label, ac$family, sep = " | ")
  write.csv(ac[, c("depth_label", "family", "rule_label", "hypothesis", "detection", "median_R2", "n_datasets")], file.path(AD, "inference_long.csv"), row.names = FALSE)
  write.csv(wide_tab(ac, c("hypothesis", "rule_label"), "cell", "detection", prefix = "detection: "), file.path(AD, "inference_detection_wide.csv"), row.names = FALSE)
  write.csv(wide_tab(ac, c("hypothesis", "rule_label"), "cell", "median_R2", prefix = "median R2: "), file.path(AD, "inference_R2_wide.csv"), row.names = FALSE)
  hab <- ac[ac$hypothesis == HYP_LEVELS[1], ]
  cat("\nHabitat composition (PERMANOVA), all plants: detection rate by depth and family\n")
  print(wide_tab(transform(hab, detection = round(detection, 2)), "rule_label", "cell", "detection"), row.names = FALSE)
  cat("\nHabitat composition (PERMANOVA), all plants: median R2 by depth and family\n")
  print(wide_tab(transform(hab, median_R2 = round(median_R2, 3)), "rule_label", "cell", "median_R2"), row.names = FALSE)
}
n_tab <- length(list.files(OUT_ROOT, pattern = "\\.csv$", recursive = TRUE)); n_fig <- length(list.files(OUT_ROOT, pattern = "\\.png$", recursive = TRUE))
cat(sprintf("\nAll done.  %d tables, %d figures under %s   (%.1f min)\n", n_tab, n_fig, OUT_ROOT, as.numeric(difftime(Sys.time(), t0, units = "mins"))))

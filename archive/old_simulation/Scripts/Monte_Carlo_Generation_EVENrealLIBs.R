# =============================================================================
# Monte_Carlo_Generation_EVENrealLIBs.R
#
# Per-plant sequencing budget version of Monte_Carlo_Generation.R.
#
# WHAT'S DIFFERENT FROM THE ORIGINAL ----------------------------------------
# Original Generation.R rarefied lab-pooled libraries to a single global
# constant `target_depth = median(per-PCR depth)`.  Non-lab-pool rules
# (a, a1, b, b1, c, c2, d) had NO rarefaction -- each sequenced PCR kept its
# native depth, which under rule `d` meant 8 indexed libraries each at ~18k
# reads (median) = ~144k reads per plant, vs lab-pooled rules getting 1 or 2
# libraries each capped at ~18k = ~18-36k reads per plant.  This badly
# confounded "rule effect" with "per-plant sequencing investment".
#
# This new version fixes that by:
#
# 1. Computing the empirical per-PLANT sequencing depth distribution from
#    the source data:  rowSums(otu_full) summed within each Individual_ID
#    across all 8 raw PCRs.  This is the distribution of "what a typical
#    plant's total reads looks like in real life", median ~165k per the
#    `fullps_nopool` data.
#
# 2. For every iteration of every (rule, plant) cell, drawing a per-plant
#    budget B_plant from that empirical distribution.  The same plant_seed
#    is used to seed the draw across all 15 rules within one (input,
#    n_plants, iter) cell, so paired comparisons stay fair.
#
# 3. Dividing B_plant equally across the libraries the rule produces:
#    - libs_per_plant(rule) = roots * pcrs_per_root  (non-lab-pool rules,
#      since each PCR is its own indexed library)
#    - libs_per_plant(rule) = 1                       (pool_* rules; 1
#      indexed library per plant)
#    - libs_per_plant(rule) = roots                   (lpr_* rules; 1
#      indexed library per root)
#
# 4. Rarefying EACH library down to its per-library target = B_plant /
#    libs_per_plant.  Applies uniformly to every rule, not just lab-pool.
#    When the source native depth is less than the per-library target, we
#    CAP at native (we cannot add reads we don't have).  This is the
#    "iteration 1" limitation -- iteration 2 will use species-accumulation
#    extrapolation to add expected diversity when the source under-samples.
#
# KEY CONSEQUENCES ------------------------------------------------------------
#   - All rules now spend roughly the same per-plant sequencing budget.
#   - The previous "d wins on gamma" advantage shrinks because d's reads are
#     now spread across 8 lower-depth libraries instead of 8 native-depth ones.
#   - lpr_2r_* rules become more competitive: 2 libraries at high per-library
#     depth, drawing from broader pre-pool template.
#   - `a` (1 lib/plant) is the only rule for which the per-library target
#     consistently exceeds source native depth, so it's the most cap-limited.
#     This will underestimate `a`'s diversity in iteration 1 -- documented
#     caveat in the markdown.
#
# OUTPUT ----------------------------------------------------------------------
# Writes to `Processed_data/MonteCarlo_evenLibs/MC_<input>_<rule>.rds`,
# leaving the original `Processed_data/MonteCarlo/` outputs untouched.  To
# rerun the diagnostics on the new MC pairs:
#   - in Monte_Carlo_diagnostics.R, set
#       MC_DIR <- "Processed_data/MonteCarlo_evenLibs"
#       OUTPUT_DIR <- "Processed_data/MonteCarlo_evenLibs/diagnostics"
#       CHUNKS_DIR <- file.path(OUTPUT_DIR, "chunks")
#     and rerun from scratch (the chunk files cannot be reused).
# =============================================================================

# ---- USER PARAMETERS --------------------------------------------------------
ITERATIONS         <- 200       # MC iterations per (input, rule, n_plants) cell
N_PLANTS_RANGE     <- 1:5       # plants per location to subsample
BOOTSTRAP_AT_FULL  <- TRUE      # bootstrap at n_plants = max plants/location
INPUT_DIR          <- "Processed_data"
OUTPUT_DIR         <- "Processed_data/MonteCarlo_evenLibs"
SEED               <- 42
SKIP_EXISTING      <- TRUE
N_CORES            <- 8L
# -----------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(phyloseq)
  library(dplyr)
  library(vegan)
})
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

input_files <- c(
  fullps_nopool          = "fullps_nopool.rds",
  fullps_pool            = "fullps_pool.rds",
  fullps_pspool          = "fullps_pspool.rds",
  fullps_nopool_withsoil = "fullps_nopool_withsoil.rds",
  fullps_pool_withsoil   = "fullps_pool_withsoil.rds",
  fullps_pspool_withsoil = "fullps_pspool_withsoil.rds"
)

# ---- Rule specifications (unchanged) ----------------------------------------
rules <- list(
  a          = list(roots="1_random", pcrs_per_root=1, pcr_select="random",
                    filter="none",              lab_pool=FALSE, lab_pool_unit="plant"),
  a1         = list(roots="all",      pcrs_per_root=1, pcr_select="random",
                    filter="none",              lab_pool=FALSE, lab_pool_unit="plant"),
  b          = list(roots="1_random", pcrs_per_root=2, pcr_select="random",
                    filter="min2_within_root",  lab_pool=FALSE, lab_pool_unit="plant"),
  b1         = list(roots="all",      pcrs_per_root=1, pcr_select="random",
                    filter="all_roots_present", lab_pool=FALSE, lab_pool_unit="plant"),
  c          = list(roots="all",      pcrs_per_root=4, pcr_select="all",
                    filter="min2_within_root",  lab_pool=FALSE, lab_pool_unit="plant"),
  c2         = list(roots="all",      pcrs_per_root=4, pcr_select="all",
                    filter="min2_across_roots", lab_pool=FALSE, lab_pool_unit="plant"),
  d          = list(roots="all",      pcrs_per_root=4, pcr_select="all",
                    filter="none",              lab_pool=FALSE, lab_pool_unit="plant"),
  pool_1r_2p = list(roots="1_random", pcrs_per_root=2, pcr_select="random",
                    filter="none",              lab_pool=TRUE,  lab_pool_unit="plant"),
  pool_1r_3p = list(roots="1_random", pcrs_per_root=3, pcr_select="random",
                    filter="none",              lab_pool=TRUE,  lab_pool_unit="plant"),
  pool_1r_4p = list(roots="1_random", pcrs_per_root=4, pcr_select="all",
                    filter="none",              lab_pool=TRUE,  lab_pool_unit="plant"),
  pool_2r_2p = list(roots="all",      pcrs_per_root=2, pcr_select="random",
                    filter="none",              lab_pool=TRUE,  lab_pool_unit="plant"),
  pool_2r_3p = list(roots="all",      pcrs_per_root=3, pcr_select="random",
                    filter="none",              lab_pool=TRUE,  lab_pool_unit="plant"),
  lpr_2r_2p  = list(roots="all",      pcrs_per_root=2, pcr_select="random",
                    filter="none",              lab_pool=TRUE,  lab_pool_unit="root"),
  lpr_2r_3p  = list(roots="all",      pcrs_per_root=3, pcr_select="random",
                    filter="none",              lab_pool=TRUE,  lab_pool_unit="root"),
  lpr_2r_4p  = list(roots="all",      pcrs_per_root=4, pcr_select="all",
                    filter="none",              lab_pool=TRUE,  lab_pool_unit="root")
)

# Number of indexed libraries this rule produces per plant.
libs_per_plant <- function(rule, n_roots_actual) {
  if (rule$lab_pool && rule$lab_pool_unit == "plant") return(1L)
  if (rule$lab_pool && rule$lab_pool_unit == "root")  return(as.integer(n_roots_actual))
  # Non-lab-pool: each selected PCR is its own indexed library.
  as.integer(n_roots_actual * rule$pcrs_per_root)
}

is_deterministic <- function(rule, n_plants, max_plants_per_loc, bootstrap_full) {
  # Even with deterministic PCR selection, per-plant budget is randomly drawn
  # each iteration, so the result is no longer deterministic.  Always run
  # ITERATIONS at n_plants = full.
  FALSE
}

has_long_form <- function(rule) {
  if (rule$lab_pool) return(rule$lab_pool_unit == "root")
  rule$pcrs_per_root > 1L || rule$roots == "all"
}

# ---- Plant draw (unchanged) -------------------------------------------------
draw_plants <- function(plants_by_loc, n_plants, bootstrap_full, plant_seed) {
  set.seed(plant_seed)
  out <- character()
  for (loc in names(plants_by_loc)) {
    pool <- plants_by_loc[[loc]]
    if (n_plants < length(pool) || !bootstrap_full) {
      out <- c(out, sample(pool, min(n_plants, length(pool))))
    } else {
      out <- c(out, sample(pool, n_plants, replace = TRUE))
    }
  }
  out
}

# ---- PCR selection (unchanged) ----------------------------------------------
select_pcrs_for_plant <- function(plant_meta, rule) {
  roots <- if (rule$roots == "all") unique(plant_meta$root_id)
           else sample(unique(plant_meta$root_id), 1L)
  ids <- character()
  for (r in roots) {
    pm <- plant_meta[plant_meta$root_id == r, ]
    if (rule$pcr_select == "all" || nrow(pm) <= rule$pcrs_per_root) {
      ids <- c(ids, pm$pcr_sample_id)
    } else {
      ids <- c(ids, sample(pm$pcr_sample_id, rule$pcrs_per_root))
    }
  }
  ids
}

# ---- Detection filter (unchanged) -------------------------------------------
apply_filter <- function(otu_mat, pcr_meta_plant, filter_type) {
  if (filter_type == "none") return(otu_mat)
  presence <- otu_mat > 0
  if (filter_type == "min2_across_roots") {
    keep <- colSums(presence) >= 2L
    otu_mat[, !keep] <- 0
  } else if (filter_type == "min2_within_root") {
    for (r in unique(pcr_meta_plant$root_id)) {
      rows <- which(pcr_meta_plant$root_id == r)
      if (length(rows) < 2L) next
      keep <- colSums(presence[rows, , drop = FALSE]) >= 2L
      otu_mat[rows, !keep] <- 0
    }
  } else if (filter_type == "all_roots_present") {
    roots <- unique(pcr_meta_plant$root_id)
    in_root <- matrix(FALSE, nrow = length(roots), ncol = ncol(otu_mat))
    for (j in seq_along(roots)) {
      r_rows <- which(pcr_meta_plant$root_id == roots[j])
      in_root[j, ] <- colSums(presence[r_rows, , drop = FALSE]) > 0
    }
    keep <- colSums(in_root) >= length(roots)
    otu_mat[, !keep] <- 0
  } else {
    stop("Unknown filter type: ", filter_type)
  }
  otu_mat
}

# ---- Rarefy one library to target, cap at native if target > native ---------
rarefy_lib <- function(counts, target_D) {
  native_D <- sum(counts)
  if (native_D <= 0L) return(counts)
  if (target_D >= native_D) return(counts)  # cap at native; iteration-2 fix
  as.integer(vegan::rrarefy(matrix(counts, nrow = 1L), sample = target_D)[1, ])
}

# ---- Single iteration of (rule, n_plants) -----------------------------------
# Now takes:
#   - `plant_budgets`: named numeric vector of per-plant budgets, one per
#     selected plant (keyed by the same plant_keys built here).  Sampled
#     by the caller from the empirical per-plant depth distribution.
#     Identical across rules within one (input, n_plants, iter) cell so
#     paired comparisons are fair.
simulate_one <- function(otu_full, root_meta, selected_plants, rule, pcr_seed,
                         plant_budgets) {
  set.seed(pcr_seed)

  occ <- ave(seq_along(selected_plants), selected_plants, FUN = seq_along)
  cnt <- ave(seq_along(selected_plants), selected_plants, FUN = length)
  suffixes   <- ifelse(cnt > 1L, sprintf("__b%d", occ), "")
  plant_keys <- paste0(selected_plants, suffixes)

  long_blocks <- vector("list", length(selected_plants))
  for (i in seq_along(selected_plants)) {
    plant   <- selected_plants[i]
    suffix  <- suffixes[i]
    plant_key <- plant_keys[i]

    plant_meta <- root_meta[root_meta$plant_id == plant, ]
    sel_pcrs   <- select_pcrs_for_plant(plant_meta, rule)
    plant_mat  <- otu_full[sel_pcrs, , drop = FALSE]
    sel_meta   <- plant_meta[match(sel_pcrs, plant_meta$pcr_sample_id), ]
    plant_mat  <- apply_filter(plant_mat, sel_meta, rule$filter)

    n_roots_actual <- length(unique(sel_meta$root_id))
    n_libs         <- libs_per_plant(rule, n_roots_actual)
    B_plant        <- plant_budgets[[plant_key]]
    per_lib_D      <- as.integer(round(B_plant / n_libs))

    # Apply per-library rarefaction depending on rule type --------------------
    if (rule$lab_pool && rule$lab_pool_unit == "root") {
      # lpr_*: sum PCRs within each root, rarefy each root-pool to per_lib_D
      for (r in unique(sel_meta$root_id)) {
        rows <- which(sel_meta$root_id == r)
        pooled <- colSums(plant_mat[rows, , drop = FALSE])
        rarefied <- rarefy_lib(pooled, per_lib_D)
        # Replace the rows for this root with one rarefied vector (single lib).
        # We collapse to one row per root here so the long-form below has
        # one row per (plant, root).
        # Mark by setting all but the first row to 0 and overwriting that row.
        plant_mat[rows[1L], ] <- rarefied
        if (length(rows) > 1L) plant_mat[rows[-1L], ] <- 0L
      }
      # Drop the 0-rows (collapse to one row per root)
      keep_rows <- which(rowSums(plant_mat) > 0L | seq_len(nrow(plant_mat)) %in%
                         match(unique(sel_meta$root_id), sel_meta$root_id))
      first_per_root <- match(unique(sel_meta$root_id), sel_meta$root_id)
      plant_mat <- plant_mat[first_per_root, , drop = FALSE]
      sel_meta  <- sel_meta[first_per_root, , drop = FALSE]

    } else if (rule$lab_pool && rule$lab_pool_unit == "plant") {
      # pool_*: sum all selected PCRs, rarefy the pooled vector to per_lib_D
      # (= B_plant since libs_per_plant = 1).
      pooled <- colSums(plant_mat)
      rarefied <- rarefy_lib(pooled, per_lib_D)
      plant_mat <- matrix(rarefied, nrow = 1L, dimnames = list(NULL, names(rarefied)))
      sel_meta  <- sel_meta[1L, , drop = FALSE]

    } else {
      # Non-lab-pool: each PCR is its own indexed library.  Rarefy each row
      # independently to per_lib_D.
      for (k in seq_len(nrow(plant_mat))) {
        plant_mat[k, ] <- rarefy_lib(plant_mat[k, ], per_lib_D)
      }
    }

    if (nzchar(suffix)) {
      rownames(plant_mat) <- paste0(rownames(plant_mat), suffix)
    }

    long_blocks[[i]] <- list(
      mat            = plant_mat,
      orig_pcr_ids   = sel_meta$pcr_sample_id,
      root_ids       = sel_meta$root_id,
      suffix         = suffix,
      boot_rep       = occ[i],
      plant_orig     = plant,
      plant_key      = plant_key,
      B_plant        = B_plant,
      n_libs         = n_libs,
      per_lib_D      = per_lib_D
    )
  }

  long_otu <- do.call(rbind, lapply(long_blocks, `[[`, "mat"))
  long_meta_min <- do.call(rbind, lapply(long_blocks, function(b) {
    n <- length(b$orig_pcr_ids)
    data.frame(
      pcr_sample_id_orig = b$orig_pcr_ids,
      suffix             = rep(b$suffix, n),
      boot_rep           = rep(b$boot_rep, n),
      plant_orig         = rep(b$plant_orig, n),
      plant_key          = rep(b$plant_key, n),
      Individual_ID_orig = rep(b$plant_orig, n),
      root_id            = b$root_ids,
      B_plant            = rep(b$B_plant, n),
      n_libs             = rep(b$n_libs, n),
      per_lib_D          = rep(b$per_lib_D, n),
      stringsAsFactors = FALSE
    )
  }))

  # Collapsed (one row per plant) -- sum the per-library rows.
  pool_unit <- if (rule$lab_pool) rule$lab_pool_unit else "plant"
  if (pool_unit == "root") {
    # Long has 2 rows per plant; collapsed = sum those 2 rows.
    plant_keys_in_order <- vapply(long_blocks, `[[`, character(1), "plant_key")
    collapsed_otu <- do.call(rbind, lapply(seq_along(long_blocks), function(j) {
      colSums(long_blocks[[j]]$mat)
    }))
    rownames(collapsed_otu) <- plant_keys_in_order
    collapsed_meta_min <- data.frame(
      Individual_ID_orig = vapply(long_blocks, `[[`, character(1), "plant_orig"),
      plant_key          = plant_keys_in_order,
      suffix             = vapply(long_blocks, `[[`, character(1), "suffix"),
      boot_rep           = vapply(long_blocks, function(b) b$boot_rep, integer(1)),
      B_plant            = vapply(long_blocks, function(b) b$B_plant, numeric(1)),
      n_libs             = vapply(long_blocks, function(b) b$n_libs, integer(1)),
      per_lib_D          = vapply(long_blocks, function(b) b$per_lib_D, integer(1)),
      stringsAsFactors = FALSE
    )
  } else {
    collapsed_otu <- do.call(rbind, lapply(long_blocks, function(b) colSums(b$mat)))
    rownames(collapsed_otu) <- vapply(long_blocks, `[[`, character(1), "plant_key")
    collapsed_meta_min <- data.frame(
      Individual_ID_orig = vapply(long_blocks, `[[`, character(1), "plant_orig"),
      plant_key          = vapply(long_blocks, `[[`, character(1), "plant_key"),
      suffix             = vapply(long_blocks, `[[`, character(1), "suffix"),
      boot_rep           = vapply(long_blocks, function(b) b$boot_rep, integer(1)),
      B_plant            = vapply(long_blocks, function(b) b$B_plant, numeric(1)),
      n_libs             = vapply(long_blocks, function(b) b$n_libs, integer(1)),
      per_lib_D          = vapply(long_blocks, function(b) b$per_lib_D, integer(1)),
      stringsAsFactors = FALSE
    )
  }

  list(long_otu = long_otu, long_meta_min = long_meta_min,
       collapsed_otu = collapsed_otu, collapsed_meta_min = collapsed_meta_min)
}

# ---- Build phyloseq pair (mostly unchanged; carries new budget metadata) ----
extract_soil <- function(ps) {
  sd <- as(sample_data(ps), "data.frame")
  is_soil <- is.na(sd$root_rep_num) & sd$sampletype == "S"
  if (!any(is_soil)) return(NULL)
  prune_samples(rownames(sd)[is_soil], ps)
}

build_phyloseq <- function(sim, full_sd, tt, soil = NULL,
                           lab_pool = FALSE, include_long = TRUE,
                           tree = NULL) {
  # Build collapsed phyloseq
  coll_keys <- rownames(sim$collapsed_otu)
  orig_keys <- sim$collapsed_meta_min$Individual_ID_orig
  base_sd   <- full_sd[match(orig_keys, full_sd$Individual_ID), , drop = FALSE]
  base_sd   <- cbind(base_sd, sim$collapsed_meta_min[, setdiff(
    names(sim$collapsed_meta_min), names(base_sd)), drop = FALSE])
  rownames(base_sd) <- coll_keys
  rownames(sim$collapsed_otu) <- coll_keys

  ps_c <- phyloseq(
    otu_table(sim$collapsed_otu, taxa_are_rows = FALSE),
    sample_data(base_sd),
    tax_table(tt)
  )
  if (!is.null(tree)) phy_tree(ps_c) <- tree

  # Optionally append soil samples
  if (!is.null(soil)) {
    soil_otu <- as(otu_table(soil), "matrix")
    if (taxa_are_rows(soil)) soil_otu <- t(soil_otu)
    cols <- colnames(sim$collapsed_otu)
    soil_otu <- soil_otu[, cols[cols %in% colnames(soil_otu)], drop = FALSE]
    if (ncol(soil_otu) < length(cols)) {
      add <- setdiff(cols, colnames(soil_otu))
      soil_otu <- cbind(soil_otu,
                        matrix(0L, nrow = nrow(soil_otu), ncol = length(add),
                               dimnames = list(rownames(soil_otu), add)))
    }
    soil_otu <- soil_otu[, cols, drop = FALSE]
    soil_sd  <- as(sample_data(soil), "data.frame")
    # pad missing meta cols
    miss <- setdiff(names(base_sd), names(soil_sd))
    if (length(miss) > 0L) soil_sd[, miss] <- NA
    soil_sd <- soil_sd[, names(base_sd), drop = FALSE]
    base_sd2 <- rbind(base_sd, soil_sd)
    otu2 <- rbind(sim$collapsed_otu, soil_otu)
    ps_c <- phyloseq(otu_table(otu2, taxa_are_rows = FALSE),
                     sample_data(base_sd2), tax_table(tt))
    if (!is.null(tree)) phy_tree(ps_c) <- tree
  }

  # Build long phyloseq if requested
  ps_l <- NULL
  if (include_long) {
    long_keys <- rownames(sim$long_otu)
    base_sd_l <- full_sd[match(sim$long_meta_min$Individual_ID_orig,
                               full_sd$Individual_ID), , drop = FALSE]
    base_sd_l <- cbind(base_sd_l, sim$long_meta_min[, setdiff(
      names(sim$long_meta_min), names(base_sd_l)), drop = FALSE])
    if (is.null(long_keys) || any(duplicated(long_keys))) {
      long_keys <- make.unique(as.character(seq_len(nrow(sim$long_otu))))
      rownames(sim$long_otu) <- long_keys
    }
    rownames(base_sd_l) <- long_keys
    ps_l <- phyloseq(
      otu_table(sim$long_otu, taxa_are_rows = FALSE),
      sample_data(base_sd_l),
      tax_table(tt)
    )
    if (!is.null(tree)) phy_tree(ps_l) <- tree
  }

  list(collapsed = ps_c, long = ps_l)
}

# ---- Load one input phyloseq + precompute empirical depth distributions ----
load_input <- function(input_name) {
  path <- file.path(INPUT_DIR, input_files[[input_name]])
  ps <- readRDS(path)

  full_sd <- as(sample_data(ps), "data.frame")
  tt      <- as(tax_table(ps), "matrix")
  tree    <- if (!is.null(phy_tree(ps, errorIfNULL = FALSE))) phy_tree(ps) else NULL
  soil    <- extract_soil(ps)

  is_root <- !is.na(full_sd$root_rep_num)
  root_sd <- full_sd[is_root, ]
  root_meta <- data.frame(
    pcr_sample_id = root_sd$pcr_sample_id,
    plant_id      = root_sd$Individual_ID,
    root_id       = root_sd$root_id,
    pcr_rep_num   = root_sd$pcr_rep_num,
    location      = root_sd$site_elevation,
    stringsAsFactors = FALSE
  )
  rownames(root_meta) <- root_meta$pcr_sample_id

  uniq_plants   <- root_meta[!duplicated(root_meta$plant_id),
                             c("plant_id", "location")]
  plants_by_loc <- split(uniq_plants$plant_id, uniq_plants$location)
  max_plants    <- max(lengths(plants_by_loc))

  otu_full <- as(otu_table(ps), "matrix")
  if (taxa_are_rows(ps)) otu_full <- t(otu_full)
  otu_full <- otu_full[root_meta$pcr_sample_id, , drop = FALSE]

  # Empirical per-PLANT total depth distribution (sum of 8 raw PCRs per plant)
  per_plant_total <- tapply(rowSums(otu_full), root_meta$plant_id, sum)
  empirical_plant_depths <- as.integer(per_plant_total)

  list(full_sd = full_sd, tt = tt, tree = tree, soil = soil,
       root_meta = root_meta, plants_by_loc = plants_by_loc,
       max_plants = max_plants, otu_full = otu_full,
       empirical_plant_depths = empirical_plant_depths)
}

# ---- Process one (input, rule) combo ---------------------------------------
process_combo <- function(input_name, rule_name, inputs_data) {
  data      <- inputs_data[[input_name]]
  rule      <- rules[[rule_name]]
  rule_idx  <- match(rule_name, names(rules))
  input_idx <- match(input_name, names(input_files))

  out_path <- file.path(OUTPUT_DIR,
                        sprintf("MC_%s_%s.rds", input_name, rule_name))
  if (SKIP_EXISTING && file.exists(out_path)) {
    return(list(input = input_name, rule = rule_name, status = "skipped"))
  }

  rule_out <- list()
  for (np in N_PLANTS_RANGE) {
    np_key <- sprintf("n_plants_%d", np)

    iter_results <- vector("list", ITERATIONS)
    names(iter_results) <- sprintf("iter_%d", seq_len(ITERATIONS))

    for (it in seq_len(ITERATIONS)) {
      # Seeds depend ONLY on indices so the parallel loop is safe.
      plant_seed  <- SEED + 1000000L * input_idx + 1000L * np + it
      pcr_seed    <- plant_seed + 100000000L * rule_idx
      # Budget seed: deliberately rule-INDEPENDENT so the same plant gets the
      # same budget across all rules within (input, n_plants, iter).
      budget_seed <- SEED * 7L + 1000000L * input_idx + 1000L * np + it

      selected_plants <- draw_plants(data$plants_by_loc, np, BOOTSTRAP_AT_FULL,
                                     plant_seed)

      # Build per-plant budget vector.  Use the same suffixed plant_keys the
      # simulator will use so simulator can look up by name.
      occ <- ave(seq_along(selected_plants), selected_plants, FUN = seq_along)
      cnt <- ave(seq_along(selected_plants), selected_plants, FUN = length)
      sufs <- ifelse(cnt > 1L, sprintf("__b%d", occ), "")
      plant_keys <- paste0(selected_plants, sufs)

      set.seed(budget_seed)
      plant_budgets <- setNames(
        sample(data$empirical_plant_depths, length(plant_keys), replace = TRUE),
        plant_keys
      )

      sim <- simulate_one(data$otu_full, data$root_meta, selected_plants, rule,
                          pcr_seed, plant_budgets = plant_budgets)
      iter_results[[it]] <- build_phyloseq(
        sim, data$full_sd, data$tt, soil = data$soil,
        lab_pool     = rule$lab_pool,
        include_long = has_long_form(rule),
        tree         = data$tree
      )
    }
    rule_out[[np_key]] <- iter_results
  }

  saveRDS(rule_out, out_path)
  list(input = input_name, rule = rule_name, status = "done")
}

# ---- Main run ---------------------------------------------------------------
cat(sprintf("Monte Carlo simulation (EVEN-libs version)\n"))
cat(sprintf("  ITERATIONS        = %d\n", ITERATIONS))
cat(sprintf("  N_PLANTS_RANGE    = %s\n", paste(N_PLANTS_RANGE, collapse = ",")))
cat(sprintf("  BOOTSTRAP_AT_FULL = %s\n", BOOTSTRAP_AT_FULL))
cat(sprintf("  Inputs            = %d\n", length(input_files)))
cat(sprintf("  Rules             = %d\n", length(rules)))
cat(sprintf("  Output dir        = %s\n", OUTPUT_DIR))
cat(sprintf("  Seed              = %d\n", SEED))
cat(sprintf("  N_CORES           = %d\n", N_CORES))
cat(sprintf("  Per-plant sequencing budget drawn from empirical per-plant depth\n"))
cat(sprintf("  distribution; budget split equally across libs_per_plant.\n\n"))

overall_t0 <- Sys.time()

cat("Loading inputs...\n")
inputs_data <- lapply(setNames(names(input_files), names(input_files)),
                      function(n) {
  d <- load_input(n)
  ed <- d$empirical_plant_depths
  cat(sprintf("  %-26s empirical per-plant depth median=%d, IQR=[%d, %d], n=%d\n",
              n, as.integer(median(ed)),
              as.integer(quantile(ed, 0.25)),
              as.integer(quantile(ed, 0.75)),
              length(ed)))
  d
})

combos <- expand.grid(input_name = names(input_files),
                      rule_name  = names(rules),
                      stringsAsFactors = FALSE)
cat(sprintf("\nRunning %d (input, rule) combos with %d cores...\n\n",
            nrow(combos), N_CORES))

run_one <- function(i) {
  tryCatch(process_combo(combos$input_name[i], combos$rule_name[i], inputs_data),
           error = function(e) list(input = combos$input_name[i],
                                     rule  = combos$rule_name[i],
                                     status = "error",
                                     msg    = conditionMessage(e)))
}

if (N_CORES > 1L) {
  results <- parallel::mclapply(seq_len(nrow(combos)), run_one,
                                mc.cores      = N_CORES,
                                mc.preschedule = FALSE)
} else {
  results <- lapply(seq_len(nrow(combos)), run_one)
}

n_done <- n_skip <- n_err <- 0L
for (r in results) {
  status <- if (is.null(r$status)) "?" else r$status
  if (status == "done")    { n_done <- n_done + 1L; tag <- "done" }
  else if (status == "skipped") { n_skip <- n_skip + 1L; tag <- "skip" }
  else if (status == "error")   { n_err  <- n_err  + 1L; tag <- "ERR " }
  else                          { tag <- "?  " }
  cat(sprintf("  [%s] %s | %s%s\n", tag, r$input, r$rule,
              if (!is.null(r$msg)) paste0("  -- ", r$msg) else ""))
}
cat(sprintf("\nDone: %d   skipped: %d   errors: %d\n", n_done, n_skip, n_err))
cat(sprintf("\n=== Done.  Wall time: %.1f min ===\n",
            as.numeric(difftime(Sys.time(), overall_t0, units = "mins"))))
cat(sprintf("Saved %d files to %s\n",
            length(input_files) * length(rules), OUTPUT_DIR))

# =============================================================================
# Monte_Carlo_Generation.R
#
# Monte Carlo simulation of study-design choices for the ITS metabarcoding
# methods paper.  For each of six input phyloseq objects (3 DADA2 pooling
# strategies x {with-soil, no-soil}), simulates phyloseq datasets under 15
# rules describing how many roots, how many PCR replicates, what within-plant
# detection filter, and what lab-pooling strategy were applied, crossed with
# plant subsampling per location.
#
# *** Paired plant subsampling ***
# Within each (input, n_plants, iter) cell, the SAME plant subset is drawn
# regardless of rule.  Rules differ only in their PCR/root selection.  This
# enables proper paired comparisons across rules (same biological draw,
# different design rule applied) -- needed for paired flip-rate analyses.
#
# *** Output structure (post-2026-05 refactor) ***
# Every rule produces a "collapsed" phyloseq with EXACTLY one row per plant
# (and one row per soil sample for *_withsoil inputs).  This is what every
# community-level / diversity / indicator analysis in Monte_Carlo_diagnostics.R
# operates on -- there is no longer any pseudoreplication at the analysis step.
#
# A "long" phyloseq is optionally produced for downstream random-effects
# (GLLVM-style) analyses:
#   - non-lab-pool rules with >1 selected PCR per plant: long has 1 row per PCR
#   - lpr_* rules (per-root lab pooling): long has 1 row per (plant, root)
#       pair, with root-pooled-and-rarefied counts
#   - rule a and pool_* rules: no long form (single row per plant already)
#
# Inputs : Processed_data/fullps_<strategy>[_withsoil].rds   (6 files)
# Outputs: <OUTPUT_DIR>/MC_<input>_<rule>.rds                (90 files)
#
# Each output file is a nested list:
#   result[["n_plants_<k>"]][["iter_<i>"]] = list(collapsed = ps, long = ps|NULL)
#
# Plant sampling:
# - n_plants < 5 : sampled WITHOUT replacement (study-effort interpretation)
# - n_plants = 5 :
#     BOOTSTRAP_AT_FULL = TRUE  -> sampled WITH replacement (bootstrap
#                                  interpretation)
#     BOOTSTRAP_AT_FULL = FALSE -> all 5 plants taken; deterministic for
#                                  rules c/c2/d (short-circuited to 1 iter)
# =============================================================================

# ---- USER PARAMETERS --------------------------------------------------------
ITERATIONS         <- 200       # MC iterations per (input, rule, n_plants) cell
N_PLANTS_RANGE     <- 1:5       # plants per location to subsample
BOOTSTRAP_AT_FULL  <- TRUE      # bootstrap at n_plants = max plants/location
INPUT_DIR          <- "Processed_data"
OUTPUT_DIR         <- "Processed_data/MonteCarlo"
SEED               <- 42
SKIP_EXISTING      <- TRUE      # skip (input,rule) combos with output already on disk
N_CORES            <- 4L        # parallel workers for the (input, rule) loop
# -----------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(phyloseq)
  library(dplyr)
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

# ---- Rule specifications ----------------------------------------------------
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
  # Lab-pooled to ONE indexed sample per plant (sum across all selected
  # PCRs/roots, then rarefy back to single-PCR depth).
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
  # Lab-pooled per ROOT: PCRs within each root summed and rarefied to
  # single-PCR depth, kept as separate indexed samples (n_roots samples per
  # plant in the matrix).
  lpr_2r_2p  = list(roots="all",      pcrs_per_root=2, pcr_select="random",
                    filter="none",              lab_pool=TRUE,  lab_pool_unit="root"),
  lpr_2r_3p  = list(roots="all",      pcrs_per_root=3, pcr_select="random",
                    filter="none",              lab_pool=TRUE,  lab_pool_unit="root"),
  lpr_2r_4p  = list(roots="all",      pcrs_per_root=4, pcr_select="all",
                    filter="none",              lab_pool=TRUE,  lab_pool_unit="root")
)

is_deterministic <- function(rule, n_plants, max_plants_per_loc, bootstrap_full) {
  rule$pcr_select == "all" && rule$roots == "all" &&
    n_plants == max_plants_per_loc && !bootstrap_full
}

has_long_form <- function(rule) {
  # Long form (>1 row per plant in the matrix) is built for any rule that
  # naturally produces multiple rows per plant:
  #   - non-lab-pool rules with >1 selected PCR per plant (a1, b, b1, c, c2, d)
  #   - lpr_* rules: per-root pooling preserves 2 root-level rows per plant
  # pool_* rules collapse everything to 1 row per plant, so no long form.
  if (rule$lab_pool) {
    return(rule$lab_pool_unit == "root")
  }
  total_pcrs <- if (rule$roots == "all") 2L * rule$pcrs_per_root else rule$pcrs_per_root
  total_pcrs > 1L
}

# ---- Plant subsampling (rule-INDEPENDENT) -----------------------------------
# Same seed -> same plant draw across rules.  Use this to get paired plant
# subsets for cross-rule comparisons within a single (input, n_plants, iter).
draw_plants <- function(plants_by_loc, n_plants, bootstrap_full, seed) {
  set.seed(seed)
  unlist(lapply(plants_by_loc, function(p) {
    use_replace <- (n_plants == length(p)) && bootstrap_full
    sample(p, n_plants, replace = use_replace)
  }), use.names = FALSE)
}

# ---- Per-plant PCR selection ------------------------------------------------
select_pcrs_for_plant <- function(plant_meta, rule) {
  roots_avail <- unique(plant_meta$root_id)

  chosen_roots <- if (rule$roots == "1_random") {
    sample(roots_avail, 1L)
  } else {
    roots_avail
  }

  unlist(lapply(chosen_roots, function(r) {
    root_pcrs <- plant_meta$pcr_sample_id[plant_meta$root_id == r]
    if (rule$pcr_select == "all") return(root_pcrs)
    n_take <- min(rule$pcrs_per_root, length(root_pcrs))
    sample(root_pcrs, n_take)
  }))
}

# ---- Detection filter -------------------------------------------------------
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

# ---- Single iteration of (rule, n_plants) -----------------------------------
# Takes a pre-drawn `selected_plants` vector (so plant subsampling is
# rule-independent) and a rule-specific `pcr_seed` for the PCR/root selection
# randomness.
simulate_one <- function(otu_full, root_meta, selected_plants, rule, pcr_seed,
                         target_depth = NA_real_) {
  set.seed(pcr_seed)

  # Bookkeeping for duplicated draws (under bootstrap)
  occ <- ave(seq_along(selected_plants), selected_plants, FUN = seq_along)
  cnt <- ave(seq_along(selected_plants), selected_plants, FUN = length)
  suffixes   <- ifelse(cnt > 1L, sprintf("__b%d", occ), "")
  plant_keys <- paste0(selected_plants, suffixes)

  long_blocks <- vector("list", length(selected_plants))
  for (i in seq_along(selected_plants)) {
    plant   <- selected_plants[i]
    suffix  <- suffixes[i]

    plant_meta <- root_meta[root_meta$plant_id == plant, ]
    sel_pcrs   <- select_pcrs_for_plant(plant_meta, rule)
    plant_mat  <- otu_full[sel_pcrs, , drop = FALSE]
    sel_meta   <- plant_meta[match(sel_pcrs, plant_meta$pcr_sample_id), ]
    plant_mat  <- apply_filter(plant_mat, sel_meta, rule$filter)

    if (nzchar(suffix)) {
      rownames(plant_mat) <- paste0(rownames(plant_mat), suffix)
    }

    long_blocks[[i]] <- list(
      mat            = plant_mat,
      orig_pcr_ids   = sel_pcrs,
      root_ids       = sel_meta$root_id,
      suffix         = suffix,
      boot_rep       = occ[i],
      plant_orig     = plant,
      plant_key      = plant_keys[i]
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
      stringsAsFactors = FALSE
    )
  }))

  # ---- Build collapsed_otu (1 row per plant) and long_otu (multi-row) ------
  # New design (post-2026-05 refactor): collapsed_otu has EXACTLY one row per
  # plant for every rule.  long_otu is the multi-row version preserved for
  # GLLVM-style random-effects analyses:
  #   - non-lab-pool rules with >1 PCR per plant: long = per-PCR rows
  #   - lpr_* rules: long = per-root pooled+rarefied rows
  #   - pool_* rules: no long form (single per-plant pool)
  pool_unit <- if (rule$lab_pool) rule$lab_pool_unit else "plant"

  if (pool_unit == "root") {
    # lpr_* rules.
    # Step 1: build per-root summed vectors (PCRs within a root combined).
    coll_blocks <- list()
    for (b in long_blocks) {
      for (r in unique(b$root_ids)) {
        rmask <- b$root_ids == r
        rsum  <- colSums(b$mat[rmask, , drop = FALSE])
        coll_blocks[[length(coll_blocks) + 1L]] <- list(
          counts = rsum, plant_orig = b$plant_orig, plant_key = b$plant_key,
          suffix = b$suffix, boot_rep = b$boot_rep, root_id = r
        )
      }
    }
    root_otu <- do.call(rbind, lapply(coll_blocks, `[[`, "counts"))
    root_sample_keys <- paste0(vapply(coll_blocks, `[[`, character(1), "plant_key"),
                                "__r", vapply(coll_blocks, `[[`, character(1), "root_id"))
    rownames(root_otu) <- root_sample_keys

    # Step 2: rarefy each per-root vector to single-PCR depth (simulates the
    # physical lab fact that each indexed library gets one sample's worth of
    # reads on the sequencing run, regardless of how many PCRs were pooled).
    if (!is.na(target_depth)) {
      for (i in seq_len(nrow(root_otu))) {
        if (sum(root_otu[i, ]) > target_depth) {
          root_otu[i, ] <- vegan::rrarefy(
            matrix(root_otu[i, ], nrow = 1L), sample = target_depth
          )[1, ]
        }
      }
    }

    # Step 3: long_otu = per-root rarefied vectors (2 rows per plant).
    long_otu <- root_otu
    long_meta_min <- data.frame(
      pcr_sample_id_orig = root_sample_keys,
      Individual_ID_orig = vapply(coll_blocks, `[[`, character(1), "plant_orig"),
      plant_key          = vapply(coll_blocks, `[[`, character(1), "plant_key"),
      root_id            = vapply(coll_blocks, `[[`, character(1), "root_id"),
      suffix             = vapply(coll_blocks, `[[`, character(1), "suffix"),
      boot_rep           = vapply(coll_blocks, function(b) b$boot_rep, integer(1)),
      stringsAsFactors = FALSE
    )

    # Step 4: collapsed_otu = sum within plant of the rarefied root vectors
    # (1 row per plant).  rclr/iNEXT handle the resulting variable per-plant
    # depth correctly; rarefaction-style analyses will rarefy to common
    # minimum at analysis time.
    plant_keys_in_order <- vapply(coll_blocks, `[[`, character(1), "plant_key")
    plant_keys_unique <- unique(plant_keys_in_order)
    collapsed_otu <- do.call(rbind, lapply(plant_keys_unique, function(pk) {
      idx <- which(plant_keys_in_order == pk)
      colSums(root_otu[idx, , drop = FALSE])
    }))
    rownames(collapsed_otu) <- plant_keys_unique

    first_idx <- match(plant_keys_unique, plant_keys_in_order)
    collapsed_meta_min <- data.frame(
      Individual_ID_orig = vapply(coll_blocks[first_idx], `[[`, character(1), "plant_orig"),
      plant_key          = plant_keys_unique,
      suffix             = vapply(coll_blocks[first_idx], `[[`, character(1), "suffix"),
      boot_rep           = vapply(coll_blocks[first_idx], function(b) b$boot_rep, integer(1)),
      stringsAsFactors = FALSE
    )

  } else {
    # Non-lpr rules (a, a1, b, b1, c, c2, d, pool_*):
    # collapsed_otu is the sum of all selected PCRs within plant (1 row per
    # plant).  long_otu stays as the per-PCR matrix built in long_blocks.
    collapsed_otu <- do.call(rbind, lapply(long_blocks, function(b) colSums(b$mat)))
    rownames(collapsed_otu) <- vapply(long_blocks, `[[`, character(1), "plant_key")

    collapsed_meta_min <- data.frame(
      Individual_ID_orig = vapply(long_blocks, `[[`, character(1), "plant_orig"),
      plant_key          = vapply(long_blocks, `[[`, character(1), "plant_key"),
      suffix             = vapply(long_blocks, `[[`, character(1), "suffix"),
      boot_rep           = vapply(long_blocks, function(b) b$boot_rep, integer(1)),
      stringsAsFactors = FALSE
    )

    # For pool_* rules: rarefy the per-plant pool to single-PCR depth.
    # (For non-lab-pool rules, no rarefaction -- raw sum at native depth.)
    if (rule$lab_pool && !is.na(target_depth)) {
      for (i in seq_len(nrow(collapsed_otu))) {
        if (sum(collapsed_otu[i, ]) > target_depth) {
          collapsed_otu[i, ] <- vegan::rrarefy(
            matrix(collapsed_otu[i, ], nrow = 1L), sample = target_depth
          )[1, ]
        }
      }
    }
  }

  list(long_otu = long_otu, long_meta_min = long_meta_min,
       collapsed_otu = collapsed_otu, collapsed_meta_min = collapsed_meta_min)
}

# ---- Build phyloseq pair from simulation result -----------------------------
build_phyloseq <- function(sim, full_sd, tt, soil = NULL,
                           lab_pool = FALSE, include_long = TRUE,
                           tree = NULL) {

  ## Collapsed (one row per plant draw)
  c_min <- sim$collapsed_meta_min
  collapsed_meta <- full_sd[match(c_min$Individual_ID_orig,
                                  full_sd$Individual_ID), , drop = FALSE]
  collapsed_meta$Individual_ID_unique <- c_min$plant_key
  collapsed_meta$boot_rep             <- c_min$boot_rep
  if (!is.null(c_min$root_id)) collapsed_meta$root_id <- c_min$root_id
  rownames(collapsed_meta) <- c_min$plant_key

  collapsed_components <- list(
    otu_table(sim$collapsed_otu, taxa_are_rows = FALSE),
    sample_data(collapsed_meta),
    tt
  )
  if (!is.null(tree)) collapsed_components <- c(collapsed_components, list(tree))
  collapsed_ps <- do.call(phyloseq, collapsed_components)
  if (!is.null(soil$collapsed)) {
    collapsed_ps <- merge_phyloseq(collapsed_ps, soil$collapsed)
  }

  ## Long (one row per retained PCR draw OR per retained root-pool draw)
  long_ps <- NULL
  if (include_long) {
    l_min <- sim$long_meta_min

    if (lab_pool && !is.null(l_min$root_id)) {
      # lpr_* rule: long form is per-root rarefied (2 rows per plant).
      # Build meta from plant-level rows, attach root_id for random effects.
      long_meta <- full_sd[match(l_min$Individual_ID_orig,
                                 full_sd$Individual_ID), , drop = FALSE]
      long_meta$pcr_sample_id        <- l_min$pcr_sample_id_orig   # plant_key__rN
      long_meta$Individual_ID_unique <- l_min$plant_key
      long_meta$root_id              <- l_min$root_id
      long_meta$boot_rep             <- l_min$boot_rep
      rownames(long_meta) <- long_meta$pcr_sample_id
    } else if (!lab_pool) {
      # Non-lab-pool rule with multi-PCR long form (a1, b, b1, c, c2, d).
      long_meta <- full_sd[match(l_min$pcr_sample_id_orig,
                                 full_sd$pcr_sample_id), , drop = FALSE]
      long_meta$pcr_sample_id        <- paste0(long_meta$pcr_sample_id,
                                                l_min$suffix)
      long_meta$Individual_ID_unique <- l_min$plant_key
      long_meta$boot_rep             <- l_min$boot_rep
      rownames(long_meta) <- long_meta$pcr_sample_id
    } else {
      # pool_* rules: no long form expected here (has_long_form returns FALSE).
      long_meta <- NULL
    }

    if (!is.null(long_meta)) {
      long_components <- list(
        otu_table(sim$long_otu, taxa_are_rows = FALSE),
        sample_data(long_meta),
        tt
      )
      if (!is.null(tree)) long_components <- c(long_components, list(tree))
      long_ps <- do.call(phyloseq, long_components)
      if (!is.null(soil$long)) {
        long_ps <- merge_phyloseq(long_ps, soil$long)
      }
    }
  }

  list(collapsed = collapsed_ps, long = long_ps)
}

# ---- Soil pre-processing for *_withsoil inputs ------------------------------
extract_soil <- function(ps) {
  sd <- as(sample_data(ps), "data.frame")
  soil_pcrs <- rownames(sd)[is.na(sd$root_rep_num)]
  if (length(soil_pcrs) == 0L) return(NULL)

  soil_sd <- sd[soil_pcrs, , drop = FALSE]
  soil_sd$Individual_ID_unique <- soil_sd$Individual_ID
  soil_sd$boot_rep             <- 1L

  soil_otu <- as(otu_table(ps), "matrix")
  if (taxa_are_rows(ps)) soil_otu <- t(soil_otu)
  soil_otu <- soil_otu[soil_pcrs, , drop = FALSE]

  long_soil_ps <- phyloseq(
    otu_table(soil_otu, taxa_are_rows = FALSE),
    sample_data(soil_sd),
    tax_table(ps)
  )

  collapsed <- rowsum(soil_otu, group = soil_sd$Individual_ID)
  collapsed_meta <- soil_sd[!duplicated(soil_sd$Individual_ID), , drop = FALSE]
  rownames(collapsed_meta) <- collapsed_meta$Individual_ID
  collapsed_meta <- collapsed_meta[rownames(collapsed), , drop = FALSE]

  collapsed_soil_ps <- phyloseq(
    otu_table(collapsed, taxa_are_rows = FALSE),
    sample_data(collapsed_meta),
    tax_table(ps)
  )

  list(long = long_soil_ps, collapsed = collapsed_soil_ps)
}

# ---- Pre-load all inputs in parent (cheaper for fork() copy-on-write) -------
load_input <- function(input_name) {
  ps <- readRDS(file.path(INPUT_DIR, input_files[[input_name]]))
  full_sd <- as(sample_data(ps), "data.frame")
  tt      <- tax_table(ps)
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

  target_depth <- as.integer(round(median(rowSums(otu_full))))

  list(full_sd = full_sd, tt = tt, tree = tree, soil = soil,
       root_meta = root_meta, plants_by_loc = plants_by_loc,
       max_plants = max_plants, otu_full = otu_full,
       target_depth = target_depth)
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
    np_key  <- sprintf("n_plants_%d", np)
    n_iters <- if (is_deterministic(rule, np, data$max_plants, BOOTSTRAP_AT_FULL)) 1L else ITERATIONS

    iter_results <- vector("list", n_iters)
    names(iter_results) <- sprintf("iter_%d", seq_len(n_iters))

    for (it in seq_len(n_iters)) {
      # Seeds depend ONLY on indices, not on sequence order, so this is
      # safe to parallelise across (input, rule).
      plant_seed <- SEED + 1000000L * input_idx + 1000L * np + it
      pcr_seed   <- plant_seed + 100000000L * rule_idx

      selected_plants <- draw_plants(data$plants_by_loc, np, BOOTSTRAP_AT_FULL,
                                     plant_seed)
      sim <- simulate_one(data$otu_full, data$root_meta, selected_plants, rule,
                          pcr_seed, target_depth = data$target_depth)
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
cat(sprintf("Monte Carlo simulation\n"))
cat(sprintf("  ITERATIONS        = %d\n", ITERATIONS))
cat(sprintf("  N_PLANTS_RANGE    = %s\n", paste(N_PLANTS_RANGE, collapse = ",")))
cat(sprintf("  BOOTSTRAP_AT_FULL = %s\n", BOOTSTRAP_AT_FULL))
cat(sprintf("  Inputs            = %d\n", length(input_files)))
cat(sprintf("  Rules             = %d\n", length(rules)))
cat(sprintf("  Output dir        = %s\n", OUTPUT_DIR))
cat(sprintf("  Seed              = %d\n", SEED))
cat(sprintf("  N_CORES           = %d\n", N_CORES))
cat(sprintf("  Plant draws are PAIRED across rules within each (input, n_plants, iter).\n\n"))

overall_t0 <- Sys.time()

cat("Loading inputs...\n")
inputs_data <- lapply(setNames(names(input_files), names(input_files)),
                      function(n) {
  d <- load_input(n)
  cat(sprintf("  %s: target depth = %d reads\n", n, d$target_depth))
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

# Report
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

# ---- Quick sanity-check on one output --------------------------------------
example_path <- file.path(OUTPUT_DIR,
                          sprintf("MC_%s_%s.rds",
                                  names(input_files)[1], names(rules)[5]))
if (file.exists(example_path)) {
  ex <- readRDS(example_path)
  cat(sprintf("\nSanity check on %s (rule c):\n", basename(example_path)))
  cat(sprintf("  n_plants levels: %s\n", paste(names(ex), collapse = ", ")))
  for (np_key in names(ex)) {
    iter_n <- length(ex[[np_key]])
    one    <- ex[[np_key]][[1]]
    coll_n <- nsamples(one$collapsed)
    long_n <- if (is.null(one$long)) NA_integer_ else nsamples(one$long)
    sd_one <- as(sample_data(one$collapsed), "data.frame")
    n_dup  <- sum(sd_one$boot_rep > 1, na.rm = TRUE)
    cat(sprintf("    %-12s : %d iters | collapsed n = %d (%d boot duplicates) | long n = %s\n",
                np_key, iter_n, coll_n, n_dup,
                ifelse(is.na(long_n), "NULL", as.character(long_n))))
  }
}

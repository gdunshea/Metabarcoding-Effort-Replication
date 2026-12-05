# =============================================================================
# Monte_Carlo_Generation_EVENrealLIBs_v3.R
#
# v3 replaces v2's canonical-accumulation-curve extrapolation with PER-LIBRARY
# Chao1 extrapolation derived from fullps_pool (the singleton-faithful DADA2
# variant).  When a library's per-library depth target exceeds its native
# source depth, we:
#
#   1. Look up the Chao1 estimate (and its standard error) for each
#      contributing PCR in the library, computed once at startup from
#      fullps_pool.  Combined Chao1 gap = sum of per-PCR Chao1 gaps
#      across contributing PCRs (minus any already-detected OTUs in the
#      current library).  Combined SE = sqrt(sum of variances).
#
#   2. Draw n_new ~ TruncatedNormal(combined_gap, combined_se, [0, extra_reads])
#      *Stochastic draw per iteration* -- different MC iterations get different
#      new-OTU counts within the per-library Chao1 uncertainty.
#
#   3. Sample n_new OTU identities hierarchically (unchanged from v2):
#        Tier 1: other PCRs from same root
#        Tier 2: other PCRs from same plant
#        Tier 3: other plants from same (site, habitat)
#        Fallback: global pool weighted by abundance
#
#   4. Count assignment unchanged: each new OTU gets 1 read; remaining
#      reads distributed multinomially across already-detected OTUs.
#
# WHY fullps_pool FOR CHAO1?
# v1 of this Chao1 attempt used fullps_nopool, which has had per-sample
# DADA2 singleton-filtering applied (only 0.47% of cells are 1-read).
# Chao1 needs intact singletons to estimate asymptotic richness; with
# singletons stripped, Chao1 = S_obs trivially.  fullps_pool preserves
# singletons (19% of cells) because DADA2's pool mode infers ASVs across
# all samples, so 1-read evidence in one sample is corroborated by
# multi-read evidence in another sample.  Chao1 gaps on fullps_pool
# are biologically reasonable (median 18 OTUs, IQR 9-39).
#
# Note: simulation still operates on whichever fullps_* input it's
# processing (the rule comparison still tests all 3 DADA2 strategies).
# We use fullps_pool ONLY to compute the per-PCR Chao1 reference table,
# which represents "what's actually there to find" with deeper sequencing.
#
# OUTPUT ---------------------------------------------------------------------
# Writes to Processed_data/MonteCarlo_evenLibs_v3/.
#
# CHANGE (post-2026-07): full-effort semantics reworked
# ----------------------------------------------------------------------------
# At n_plants = 5 (equal to the maximum available plants/location), the
# earlier behaviour used BOOTSTRAP_AT_FULL = TRUE (sampling with replacement)
# so iterations still differed from each other.  Effective unique-plant count
# per iteration was ~40 instead of 60 -- iteration variance conflated
# resampling-with-replacement noise with the biological variance the paper
# actually uses.
#
# The new behaviour uses BOOTSTRAP_AT_FULL = FALSE.  At n_plants = 5 every
# iteration deterministically uses all 60 available plants (matching the
# paper's sampling design).  Iteration variance at n_plants = 5 now comes
# purely from within-plant randomness:
#   - random PCR selection for rules that don't use all PCRs (a, b, b1,
#     pool_1r_*p, pool_2r_2p, pool_2r_3p, lpr_2r_2p, lpr_2r_3p)
#   - random per-plant sequencing budget draw from empirical distribution
#   - stochastic Chao1 extrapolation SE draw + hierarchical tier sampling
#
# For n_plants < 5 the behaviour is unchanged: sampling is without
# replacement so iterations draw genuinely different plant subsets.
#
# POINT-ESTIMATE SLOT (added at n_plants = 5): each (input, rule) file also
# gets a `point_estimate` slot containing ONE fully deterministic iteration
# with:
#   - All 60 plants
#   - PCR selection: first-in-canonical-order for rules that would randomise
#   - Per-plant budget = median empirical per-plant depth (no random draw)
#   - Chao1 n_new = round(mean gap) with no SE-based draw
#   - Hierarchical tier sampling: highest-weight OTUs first (no random)
#   - Deterministic multinomial: proportional rounded allocation
# This gives a single reproducible p-value per rule per test, directly
# comparable to what the paper produces as a single p-value on the same data.
# =============================================================================

# ---- USER PARAMETERS --------------------------------------------------------
ITERATIONS              <- 200
N_PLANTS_RANGE          <- 1:5
BOOTSTRAP_AT_FULL       <- FALSE     # was TRUE; see header note
INCLUDE_POINT_ESTIMATE  <- TRUE      # generate deterministic n=5 point estimate
INPUT_DIR               <- "Processed_data"
OUTPUT_DIR              <- "Processed_data/MonteCarlo_evenLibs_v3"
CHAO1_REFERENCE_INPUT   <- "fullps_pool.rds"  # singleton-faithful source
SEED                    <- 42
SKIP_EXISTING           <- TRUE
N_CORES                 <- 20L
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

# ---- Rule specifications (unchanged from v1/v2) ----------------------------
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

libs_per_plant <- function(rule, n_roots_actual) {
  if (rule$lab_pool && rule$lab_pool_unit == "plant") return(1L)
  if (rule$lab_pool && rule$lab_pool_unit == "root")  return(as.integer(n_roots_actual))
  as.integer(n_roots_actual * rule$pcrs_per_root)
}

is_deterministic <- function(rule, n_plants, max_plants_per_loc, bootstrap_full) {
  FALSE
}

has_long_form <- function(rule) {
  if (rule$lab_pool) return(rule$lab_pool_unit == "root")
  rule$pcrs_per_root > 1L || rule$roots == "all"
}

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

select_pcrs_for_plant <- function(plant_meta, rule, deterministic = FALSE) {
  roots <- if (rule$roots == "all") unique(plant_meta$root_id)
           else if (deterministic)  sort(unique(plant_meta$root_id))[1L]
           else                     sample(unique(plant_meta$root_id), 1L)
  ids <- character()
  for (r in roots) {
    pm <- plant_meta[plant_meta$root_id == r, ]
    if (rule$pcr_select == "all" || nrow(pm) <= rule$pcrs_per_root) {
      ids <- c(ids, pm$pcr_sample_id)
    } else if (deterministic) {
      ids <- c(ids, head(sort(pm$pcr_sample_id), rule$pcrs_per_root))
    } else {
      ids <- c(ids, sample(pm$pcr_sample_id, rule$pcrs_per_root))
    }
  }
  ids
}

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

# ---- NEW IN v3: per-PCR Chao1 reference table from fullps_pool -------------
build_chao1_reference <- function(ref_otu_full) {
  # ref_otu_full: matrix of (n_pcrs x n_otus) from the singleton-faithful
  # DADA2 variant (fullps_pool).  Compute Chao1 per row.
  cat("  computing per-PCR Chao1 reference from singleton-faithful pool...\n")
  ref <- t(apply(ref_otu_full, 1, function(counts) {
    D     <- as.integer(sum(counts))
    S_obs <- as.integer(sum(counts > 0))
    f1    <- as.integer(sum(counts == 1))
    f2    <- as.integer(sum(counts == 2))
    chao1 <- if (f2 > 0) S_obs + f1^2 / (2 * f2)
             else if (f1 > 0) S_obs + f1 * (f1 - 1) / 2
             else S_obs
    # Chao1 variance (Chao 1987)
    chao1_var <- if (f2 > 0) {
      f2 * ((1/2)*(f1/f2)^2 + (f1/f2)^3 + (1/4)*(f1/f2)^4)
    } else if (f1 > 0) {
      (f1 * (f1 - 1)) / 2  # bias-corrected variance for f2 = 0
    } else {
      0
    }
    chao1_se <- sqrt(max(chao1_var, 0))
    gap <- max(chao1 - S_obs, 0)
    c(D = D, S_obs = S_obs, f1 = f1, f2 = f2,
      chao1 = chao1, chao1_se = chao1_se, gap = gap)
  }))
  ref <- as.data.frame(ref)
  ref$pcr_sample_id <- rownames(ref_otu_full)
  cat(sprintf("    %d PCRs reference: median Chao1 gap=%.0f, IQR=[%.0f, %.0f]\n",
              nrow(ref), median(ref$gap),
              quantile(ref$gap, 0.25), quantile(ref$gap, 0.75)))
  ref
}

# ---- NEW IN v3: stochastic draw of new-OTU count for one library ------------
# Combined Chao1 across contributing PCRs:
#   gap_combined = sum(gap_i) over contributing PCRs
#   se_combined  = sqrt(sum(se_i^2)) over contributing PCRs
# Then draw n_new from a truncated normal on [0, extra_reads].
draw_n_new <- function(lib_pcr_ids, chao1_ref, extra_reads,
                        already_in_lib_n, deterministic = FALSE) {
  rows <- chao1_ref[chao1_ref$pcr_sample_id %in% lib_pcr_ids, , drop = FALSE]
  if (nrow(rows) == 0L) return(0L)
  gap_combined <- sum(rows$gap)
  se_combined  <- sqrt(sum(rows$chao1_se^2))
  n_new <- if (deterministic)
    as.integer(round(gap_combined))
  else
    as.integer(round(rnorm(1, gap_combined, se_combined)))
  max(0L, min(n_new, extra_reads))
}

# ---- Hierarchical tier OTU sampling (unchanged from v2) --------------------
extrapolate_library <- function(counts, target_D,
                                 lib_pcr_ids, plant_id, root_ids,
                                 site, habitat,
                                 otu_full, root_meta, chao1_ref,
                                 global_abundance, deterministic = FALSE) {
  native_D <- as.integer(sum(counts))
  if (native_D <= 0L || target_D <= native_D) {
    if (target_D < native_D) {
      return(as.integer(suppressWarnings(
        vegan::rrarefy(matrix(counts, nrow = 1L), sample = target_D)
      )[1, ]))
    }
    return(as.integer(counts))
  }

  extra_reads <- target_D - native_D
  already_in_lib <- which(counts > 0L)

  # Step 1: n_new from per-library Chao1 (stochastic or deterministic)
  n_new <- draw_n_new(lib_pcr_ids, chao1_ref, extra_reads,
                       length(already_in_lib), deterministic = deterministic)

  # Step 2: hierarchical tier sampling for OTU identities
  pick_tier <- function(tier_pcr_ids, excluded_otus) {
    tier_pcr_ids <- intersect(tier_pcr_ids, rownames(otu_full))
    if (length(tier_pcr_ids) == 0L) return(list(candidates = integer(),
                                                 weights = numeric()))
    tier_otu <- if (length(tier_pcr_ids) == 1L)
      otu_full[tier_pcr_ids, , drop = TRUE]
    else
      colSums(otu_full[tier_pcr_ids, , drop = FALSE])
    candidates <- setdiff(which(tier_otu > 0L), excluded_otus)
    list(candidates = candidates, weights = tier_otu[candidates])
  }

  t1 <- pick_tier(
    root_meta$pcr_sample_id[root_meta$root_id %in% root_ids &
                             !(root_meta$pcr_sample_id %in% lib_pcr_ids)],
    already_in_lib)
  t2 <- pick_tier(
    root_meta$pcr_sample_id[root_meta$plant_id == plant_id &
                             !(root_meta$pcr_sample_id %in% lib_pcr_ids)],
    c(already_in_lib, t1$candidates))
  t3 <- pick_tier(
    root_meta$pcr_sample_id[root_meta$site == site &
                             root_meta$habitat == habitat &
                             root_meta$plant_id != plant_id],
    c(already_in_lib, t1$candidates, t2$candidates))

  new_otus <- integer()
  remaining <- n_new
  for (tier in list(t1, t2, t3)) {
    if (remaining == 0L) break
    pool <- tier$candidates
    if (length(pool) == 0L) next
    take <- min(remaining, length(pool))
    drawn <- if (deterministic) {
      pool[order(tier$weights, decreasing = TRUE)][seq_len(take)]
    } else if (take == length(pool)) {
      pool
    } else {
      sample(pool, take, prob = pmax(tier$weights, .Machine$double.eps),
              replace = FALSE)
    }
    new_otus <- c(new_otus, drawn)
    remaining <- remaining - take
  }
  if (remaining > 0L) {
    global_pool <- setdiff(seq_along(counts), c(already_in_lib, new_otus))
    if (length(global_pool) > 0L) {
      take <- min(remaining, length(global_pool))
      drawn <- if (deterministic) {
        global_pool[order(global_abundance[global_pool],
                          decreasing = TRUE)][seq_len(take)]
      } else {
        sample(global_pool, take,
                prob = pmax(global_abundance[global_pool],
                            .Machine$double.eps),
                replace = FALSE)
      }
      new_otus <- c(new_otus, drawn)
    }
  }

  # Step 3: assign counts
  counts <- as.integer(counts)
  if (length(new_otus) > 0L) counts[new_otus] <- 1L
  reads_left <- extra_reads - length(new_otus)
  if (reads_left > 0L && length(already_in_lib) > 0L) {
    props <- counts[already_in_lib] / sum(counts[already_in_lib])
    if (deterministic) {
      add <- as.integer(round(props * reads_left))
      # Correct rounding so it sums to exactly reads_left
      diff_ <- as.integer(reads_left) - sum(add)
      if (diff_ != 0L) {
        idx <- which.max(add)
        add[idx] <- add[idx] + diff_
      }
    } else {
      add <- as.integer(rmultinom(1, reads_left, props)[, 1])
    }
    counts[already_in_lib] <- counts[already_in_lib] + add
  }

  counts
}

# ---- Per-library rarefaction-or-extrapolation entry point ------------------
process_lib <- function(counts, target_D, lib_pcr_ids,
                        plant_id, root_ids, site, habitat,
                        otu_full, root_meta, chao1_ref, global_abundance,
                        deterministic = FALSE) {
  native_D <- as.integer(sum(counts))
  if (native_D <= 0L) return(as.integer(counts))
  if (target_D >= native_D) {
    return(extrapolate_library(counts, target_D, lib_pcr_ids,
                                plant_id, root_ids, site, habitat,
                                otu_full, root_meta, chao1_ref,
                                global_abundance,
                                deterministic = deterministic))
  }
  as.integer(suppressWarnings(
    vegan::rrarefy(matrix(counts, nrow = 1L), sample = target_D)
  )[1, ])
}

# ---- simulate_one (v3): same shape as v2 but uses chao1_ref ----------------
simulate_one <- function(otu_full, root_meta, selected_plants, rule, pcr_seed,
                         plant_budgets, chao1_ref, global_abundance,
                         plant_loc_lookup, deterministic = FALSE) {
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
    sel_pcrs   <- select_pcrs_for_plant(plant_meta, rule,
                                        deterministic = deterministic)
    plant_mat  <- otu_full[sel_pcrs, , drop = FALSE]
    sel_meta   <- plant_meta[match(sel_pcrs, plant_meta$pcr_sample_id), ]
    plant_mat  <- apply_filter(plant_mat, sel_meta, rule$filter)

    n_roots_actual <- length(unique(sel_meta$root_id))
    n_libs         <- libs_per_plant(rule, n_roots_actual)
    B_plant        <- plant_budgets[[plant_key]]
    per_lib_D      <- as.integer(round(B_plant / n_libs))

    site    <- plant_loc_lookup$site[[plant]]
    habitat <- plant_loc_lookup$habitat[[plant]]

    if (rule$lab_pool && rule$lab_pool_unit == "root") {
      for (r in unique(sel_meta$root_id)) {
        rows <- which(sel_meta$root_id == r)
        pooled <- as.integer(colSums(plant_mat[rows, , drop = FALSE]))
        lib_pcr_ids <- sel_meta$pcr_sample_id[rows]
        proc <- process_lib(pooled, per_lib_D, lib_pcr_ids,
                             plant_id = plant, root_ids = r,
                             site = site, habitat = habitat,
                             otu_full = otu_full, root_meta = root_meta,
                             chao1_ref = chao1_ref,
                             global_abundance = global_abundance,
                             deterministic = deterministic)
        plant_mat[rows[1L], ] <- proc
        if (length(rows) > 1L) plant_mat[rows[-1L], ] <- 0L
      }
      first_per_root <- match(unique(sel_meta$root_id), sel_meta$root_id)
      plant_mat <- plant_mat[first_per_root, , drop = FALSE]
      sel_meta  <- sel_meta[first_per_root, , drop = FALSE]
    } else if (rule$lab_pool && rule$lab_pool_unit == "plant") {
      pooled      <- as.integer(colSums(plant_mat))
      lib_pcr_ids <- sel_meta$pcr_sample_id
      proc <- process_lib(pooled, per_lib_D, lib_pcr_ids,
                           plant_id = plant,
                           root_ids = unique(sel_meta$root_id),
                           site = site, habitat = habitat,
                           otu_full = otu_full, root_meta = root_meta,
                           chao1_ref = chao1_ref,
                           global_abundance = global_abundance,
                           deterministic = deterministic)
      plant_mat <- matrix(proc, nrow = 1L,
                          dimnames = list(NULL, colnames(plant_mat)))
      sel_meta  <- sel_meta[1L, , drop = FALSE]
    } else {
      for (k in seq_len(nrow(plant_mat))) {
        plant_mat[k, ] <- process_lib(
          plant_mat[k, ], per_lib_D,
          lib_pcr_ids = sel_meta$pcr_sample_id[k],
          plant_id = plant,
          root_ids = sel_meta$root_id[k],
          site = site, habitat = habitat,
          otu_full = otu_full, root_meta = root_meta,
          chao1_ref = chao1_ref,
          global_abundance = global_abundance,
          deterministic = deterministic
        )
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

  pool_unit <- if (rule$lab_pool) rule$lab_pool_unit else "plant"
  if (pool_unit == "root") {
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

# ---- Build phyloseq pair (unchanged from v2) -------------------------------
extract_soil <- function(ps) {
  sd <- as(sample_data(ps), "data.frame")
  is_soil <- is.na(sd$root_rep_num) & sd$sampletype == "S"
  if (!any(is_soil)) return(NULL)
  prune_samples(rownames(sd)[is_soil], ps)
}

build_phyloseq <- function(sim, full_sd, tt, soil = NULL,
                           lab_pool = FALSE, include_long = TRUE,
                           tree = NULL) {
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
    miss <- setdiff(names(base_sd), names(soil_sd))
    if (length(miss) > 0L) soil_sd[, miss] <- NA
    soil_sd <- soil_sd[, names(base_sd), drop = FALSE]
    base_sd2 <- rbind(base_sd, soil_sd)
    otu2 <- rbind(sim$collapsed_otu, soil_otu)
    ps_c <- phyloseq(otu_table(otu2, taxa_are_rows = FALSE),
                     sample_data(base_sd2), tax_table(tt))
    if (!is.null(tree)) phy_tree(ps_c) <- tree
  }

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

# ---- Load one input + precompute chao1_ref, abundances, location lookup ----
load_input <- function(input_name, chao1_ref_global) {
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
    site          = root_sd$site,
    habitat       = root_sd$habitat,
    stringsAsFactors = FALSE
  )
  rownames(root_meta) <- root_meta$pcr_sample_id

  uniq_plants   <- root_meta[!duplicated(root_meta$plant_id),
                             c("plant_id", "location")]
  plants_by_loc <- split(uniq_plants$plant_id, uniq_plants$location)
  max_plants    <- max(lengths(plants_by_loc))

  uniq_plant_loc <- root_meta[!duplicated(root_meta$plant_id),
                              c("plant_id", "site", "habitat")]
  plant_loc_lookup <- list(
    site    = setNames(uniq_plant_loc$site,    uniq_plant_loc$plant_id),
    habitat = setNames(uniq_plant_loc$habitat, uniq_plant_loc$plant_id)
  )

  otu_full <- as(otu_table(ps), "matrix")
  if (taxa_are_rows(ps)) otu_full <- t(otu_full)
  otu_full <- otu_full[root_meta$pcr_sample_id, , drop = FALSE]

  per_plant_total <- tapply(rowSums(otu_full), root_meta$plant_id, sum)
  empirical_plant_depths <- as.integer(per_plant_total)

  # Restrict the global Chao1 reference to PCRs that actually appear here.
  # PCR IDs should match across DADA2 variants since they index the same
  # physical PCR samples.  If a PCR is missing from the reference (shouldn't
  # happen but defensive), treat its gap as 0 (no extrapolation possible).
  ref_subset <- chao1_ref_global[chao1_ref_global$pcr_sample_id %in%
                                  root_meta$pcr_sample_id, , drop = FALSE]
  missing_pcrs <- setdiff(root_meta$pcr_sample_id, ref_subset$pcr_sample_id)
  if (length(missing_pcrs) > 0L) {
    cat(sprintf("    NOTE: %d PCRs not in Chao1 reference, gap=0 fallback\n",
                length(missing_pcrs)))
    pad <- data.frame(D = 0, S_obs = 0, f1 = 0, f2 = 0, chao1 = 0,
                      chao1_se = 0, gap = 0, pcr_sample_id = missing_pcrs)
    ref_subset <- rbind(ref_subset, pad)
  }

  global_abundance <- colSums(otu_full)

  list(full_sd = full_sd, tt = tt, tree = tree, soil = soil,
       root_meta = root_meta, plants_by_loc = plants_by_loc,
       plant_loc_lookup = plant_loc_lookup,
       max_plants = max_plants, otu_full = otu_full,
       empirical_plant_depths = empirical_plant_depths,
       chao1_ref = ref_subset,
       global_abundance = global_abundance)
}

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
      plant_seed  <- SEED + 1000000L * input_idx + 1000L * np + it
      pcr_seed    <- plant_seed + 100000000L * rule_idx
      budget_seed <- SEED * 7L + 1000000L * input_idx + 1000L * np + it
      selected_plants <- draw_plants(data$plants_by_loc, np, BOOTSTRAP_AT_FULL,
                                     plant_seed)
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
                          pcr_seed,
                          plant_budgets = plant_budgets,
                          chao1_ref = data$chao1_ref,
                          global_abundance = data$global_abundance,
                          plant_loc_lookup = data$plant_loc_lookup,
                          deterministic = FALSE)
      iter_results[[it]] <- build_phyloseq(
        sim, data$full_sd, data$tt, soil = data$soil,
        lab_pool     = rule$lab_pool,
        include_long = has_long_form(rule),
        tree         = data$tree
      )
    }
    rule_out[[np_key]] <- iter_results
  }

  # ---- Point estimate: single deterministic iteration at n_plants = 5 -------
  # No randomness anywhere:
  #   - all 60 plants (no sampling)
  #   - PCR selection: first-in-canonical-order for random-select rules
  #   - B_plant = median empirical per-plant total depth (no draw)
  #   - Chao1 n_new = round(gap) (no SE-based draw)
  #   - Tier candidate sampling: top-weight-first (no random)
  #   - Post-extrap read allocation: proportional rounding (no rmultinom)
  # Gives one reproducible p-value per test per rule, directly comparable
  # to what a single analysis of the real data would produce.
  if (INCLUDE_POINT_ESTIMATE) {
    plant_seed  <- SEED + 1000000L * input_idx + 1000L * 5L + 999999L
    pcr_seed    <- plant_seed + 100000000L * rule_idx
    # Force deterministic full-effort plant selection: BOOTSTRAP=FALSE at
    # np=5 already picks all available plants; we call draw_plants with
    # bootstrap=FALSE regardless of the config here.
    selected_plants <- draw_plants(data$plants_by_loc, 5L,
                                    bootstrap_full = FALSE, plant_seed)
    # Deterministic budgets: median of empirical distribution for every plant
    plant_keys <- selected_plants  # no suffixes possible at bootstrap=FALSE
    plant_budgets <- setNames(
      rep(as.integer(median(data$empirical_plant_depths)),
          length(plant_keys)),
      plant_keys
    )
    sim <- simulate_one(data$otu_full, data$root_meta, selected_plants, rule,
                        pcr_seed,
                        plant_budgets = plant_budgets,
                        chao1_ref = data$chao1_ref,
                        global_abundance = data$global_abundance,
                        plant_loc_lookup = data$plant_loc_lookup,
                        deterministic = TRUE)
    rule_out$point_estimate <- list(iter_1 = build_phyloseq(
      sim, data$full_sd, data$tt, soil = data$soil,
      lab_pool     = rule$lab_pool,
      include_long = has_long_form(rule),
      tree         = data$tree
    ))
  }

  saveRDS(rule_out, out_path)
  list(input = input_name, rule = rule_name, status = "done")
}

# ---- Main run ---------------------------------------------------------------
cat(sprintf("Monte Carlo simulation (EVEN-libs v3: per-library Chao1 extrap)\n"))
cat(sprintf("  ITERATIONS              = %d\n", ITERATIONS))
cat(sprintf("  N_PLANTS_RANGE          = %s\n", paste(N_PLANTS_RANGE, collapse = ",")))
cat(sprintf("  BOOTSTRAP_AT_FULL       = %s\n", BOOTSTRAP_AT_FULL))
cat(sprintf("  Inputs                  = %d\n", length(input_files)))
cat(sprintf("  Rules                   = %d\n", length(rules)))
cat(sprintf("  Output dir              = %s\n", OUTPUT_DIR))
cat(sprintf("  Chao1 reference source  = %s\n", CHAO1_REFERENCE_INPUT))
cat(sprintf("  Seed                    = %d\n", SEED))
cat(sprintf("  N_CORES                 = %d\n\n", N_CORES))

# ---- DEFINE_ONLY guard -----------------------------------------------------
# Patch scripts can source this file with DEFINE_ONLY <- TRUE set first, and
# only the functions and configuration above will be loaded.  The main-run
# block below is skipped so the patch can drive its own targeted logic.
if (!exists("DEFINE_ONLY") || !isTRUE(DEFINE_ONLY)) {

overall_t0 <- Sys.time()

# ---- Build chao1 reference ONCE from the singleton-faithful pool input ----
cat("Building Chao1 reference from singleton-faithful source...\n")
ref_path <- file.path(INPUT_DIR, CHAO1_REFERENCE_INPUT)
ref_ps   <- readRDS(ref_path)
ref_sd   <- as(sample_data(ref_ps), "data.frame")
ref_is_root <- !is.na(ref_sd$root_rep_num)
ref_otu <- as(otu_table(ref_ps), "matrix")
if (taxa_are_rows(ref_ps)) ref_otu <- t(ref_otu)
ref_otu <- ref_otu[ref_is_root, , drop = FALSE]
chao1_ref_global <- build_chao1_reference(ref_otu)
rm(ref_ps, ref_otu); gc(verbose = FALSE)

cat("\nLoading inputs...\n")
inputs_data <- lapply(setNames(names(input_files), names(input_files)),
                      function(n) {
  cat(sprintf("  %s:\n", n))
  d <- load_input(n, chao1_ref_global)
  ed <- d$empirical_plant_depths
  cat(sprintf("    empirical per-plant depth: median=%d, IQR=[%d, %d]\n",
              as.integer(median(ed)),
              as.integer(quantile(ed, 0.25)),
              as.integer(quantile(ed, 0.75))))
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

}  # end DEFINE_ONLY guard

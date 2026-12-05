# =============================================================================
# Monte_Carlo_Generation_realreads_v2.R
#
# Replaces Monte_Carlo_Generation_EVENrealLIBs_v3.R.  Every read in every
# simulated library is a real sequenced read.  Nothing is extrapolated.
#
# THE MODEL (matches the wet lab)
# ----------------------------------------------------------------------------
# One sequencing library per ROOT.  A root library is made from k of that
# root's 4 PCRs.  The PCRs carry primer tags, so reads can be assigned to a
# PCR after sequencing; that changes nothing about the library itself.
#
#   Design = number of roots (1 or 2) x PCRs per root (1-4) x optional filter.
#
#   2 roots x 4 PCRs "fully indexed" (d) and "pooled per root" (lpr_2r_4p) are
#   the same libraries, so only d is generated.  Pooling both roots into one
#   plant library gives the same plant-level counts as two root libraries at
#   half the depth each, so pool_2r_2p / pool_2r_3p duplicate lpr_2r_2p /
#   lpr_2r_3p and are not generated.  That leaves 12 distinct designs.
#
# EQUAL DEPTH
# ----------------------------------------------------------------------------
# DEPTH_STEPS are reads PER PLANT.  A 1-root design puts the whole step into
# one library; a 2-root design puts half into each root library.
#   same step            -> designs compared at equal reads per plant
#   2-root at step 2T vs
#   1-root at step T     -> designs compared at equal reads per library
# (the steps double for that reason).  "native" = no thinning at all.
#
# A library is built by drawing its reads at random, without replacement, from
# the real reads of its selected PCRs taken together, so each PCR contributes
# in proportion to its real yield (as in an equal-volume pool).  Filters are
# applied AFTER thinning, as they would be after demultiplexing.
#
# WHAT HAPPENS WHEN REAL READS RUN OUT
# ----------------------------------------------------------------------------
# reach = share of randomly chosen libraries of a design whose PCRs hold at
#         least the reads the step asks for.
# A (design, step) is generated only if reach >= MIN_REACH.
# Inside a generated (design, step), a random PCR choice that cannot reach the
# depth is redrawn from the choices that can (flag: redrawn).  If no choice
# for that root/plant can, the deepest one is used at its real depth (flag:
# shortfall).  Both are counted in manifest.csv and stored in sample_data.
#
# OUTPUT
# ----------------------------------------------------------------------------
#   <OUTPUT_ROOT>/plan.csv                       reach of every design x step
#   <OUTPUT_ROOT>/manifest.csv                   what was generated
#   <OUTPUT_ROOT>/depth_<reads>/MC_<input>_<rule>.rds
# Each MC file has the same shape the diagnostics script already reads:
#   n_plants_1..5 -> iter_1..N -> list(collapsed = phyloseq, long = phyloseq/NULL)
#   point_estimate -> iter_1   (one fixed-seed realisation with first-in-order
#                               PCR choice; a realisation, not an expectation)
#
# PCR-LEVEL ("long") DATA, for analyses that need tagged PCRs (GLLVM etc.)
#   Because every PCR is tagged, the long form is always one row per PCR, with
#   its own root_id and plant.  (In EVENrealLIBs_v3 every PCR of a plant carried
#   the root_id of the plant's first PCR.)  An untagged version of the same
#   design is obtained later by summing rows within root.
#   Kept for: every dataset of LONG_FORM_FULL_RULES (consistency tables), and
#   for LONG_FORM_RULES at the largest plant number, iterations 1..LONG_FORM_ITERS
#   plus the point estimate.
#
# CHANGES FROM v1
#   - default depth steps are now native + one equal-depth control (4000)
#   - long form is PCR-level for all designs and kept for the designs above
#   - smoke mode clears its own _smoke folder first
#
# USAGE (from the repo root)
#   Rscript Scripts/Monte_Carlo_Generation_realreads_v2.R plan
#   Rscript Scripts/Monte_Carlo_Generation_realreads_v2.R smoke
#   Rscript Scripts/Monte_Carlo_Generation_realreads_v2.R run
#     plan  : prints the reach table, writes plan.csv, generates nothing
#     smoke : 1 input, 3 iterations, n_plants 2 and 5, into <OUTPUT_ROOT>_smoke
#     run   : everything
# =============================================================================

# ---- USER PARAMETERS --------------------------------------------------------
ITERATIONS             <- 200
N_PLANTS_RANGE         <- 1:5
INCLUDE_POINT_ESTIMATE <- TRUE
INPUT_DIR              <- "Processed_data"
OUTPUT_ROOT            <- "Processed_data/MonteCarlo_realreads_v1"
INCLUDE_NATIVE         <- TRUE       # every design with its real reads, no thinning (the main analysis)
DEPTH_STEPS            <- c(4000)    # equal-depth control(s), reads per plant; c() for none
MIN_REACH              <- 0.90
RULES_TO_RUN           <- c("a", "a1", "b", "b1", "c", "c2", "d",
                            "pool_1r_2p", "pool_1r_3p", "pool_1r_4p",
                            "lpr_2r_2p", "lpr_2r_3p")
INPUTS_TO_RUN          <- NULL       # NULL = all six
LONG_FORM_FULL_RULES   <- c("d")     # PCR-level rows kept for every dataset
LONG_FORM_RULES        <- c("a1", "d", "pool_1r_2p", "pool_1r_3p", "pool_1r_4p",
                            "lpr_2r_2p", "lpr_2r_3p")   # PCR-level rows kept for model-based analyses
LONG_FORM_ITERS        <- 50         # ... for this many iterations at the largest plant number
PRUNE_EMPTY_TAXA       <- TRUE       # drop all-zero OTUs from each saved object
SEED                   <- 42
SKIP_EXISTING          <- TRUE
N_CORES                <- 20L
# -----------------------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)
MODE <- if (length(args)) tolower(args[1]) else "plan"
if (!MODE %in% c("plan", "smoke", "run"))
  stop("mode must be one of: plan, smoke, run")
if (nzchar(Sys.getenv("RR_INPUT_DIR")))   INPUT_DIR   <- Sys.getenv("RR_INPUT_DIR")
if (nzchar(Sys.getenv("RR_OUTPUT_ROOT"))) OUTPUT_ROOT <- Sys.getenv("RR_OUTPUT_ROOT")
if (nzchar(Sys.getenv("RR_N_CORES")))     N_CORES     <- as.integer(Sys.getenv("RR_N_CORES"))
if (MODE == "smoke") {
  ITERATIONS     <- 3
  N_PLANTS_RANGE <- c(2, 5)
  INPUTS_TO_RUN  <- "fullps_nopool"
  OUTPUT_ROOT    <- paste0(OUTPUT_ROOT, "_smoke")
  SKIP_EXISTING  <- FALSE
  if (grepl("_smoke$", OUTPUT_ROOT) && dir.exists(OUTPUT_ROOT)) unlink(OUTPUT_ROOT, recursive = TRUE)
}

suppressPackageStartupMessages({
  library(phyloseq)
  library(dplyr)
  library(vegan)
})
options(stringsAsFactors = FALSE, width = 200)

input_files <- c(
  fullps_nopool          = "fullps_nopool.rds",
  fullps_pool            = "fullps_pool.rds",
  fullps_pspool          = "fullps_pspool.rds",
  fullps_nopool_withsoil = "fullps_nopool_withsoil.rds",
  fullps_pool_withsoil   = "fullps_pool_withsoil.rds",
  fullps_pspool_withsoil = "fullps_pspool_withsoil.rds"
)
inputs_run <- if (is.null(INPUTS_TO_RUN)) names(input_files) else INPUTS_TO_RUN

# ---- Rule specifications (unchanged from v3; seeds depend on this order) ----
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
bad <- setdiff(RULES_TO_RUN, names(rules))
if (length(bad)) stop("unknown rule(s): ", paste(bad, collapse = ", "))

RULE_LABEL <- c(
  a = "1 root x 1 PCR", a1 = "2 roots x 1 PCR each",
  b = "1 root x 2 PCRs (both-PCR filter)", b1 = "2 roots x 1 PCR each (both-root filter)",
  c = "2 roots x 4 PCRs each (>=2/4 within-root filter)",
  c2 = "2 roots x 4 PCRs each (>=2/8 filter)", d = "2 roots x 4 PCRs each",
  pool_1r_2p = "1 root x 2 PCRs", pool_1r_3p = "1 root x 3 PCRs", pool_1r_4p = "1 root x 4 PCRs",
  pool_2r_2p = "2 roots x 2 PCRs each (one plant library)",
  pool_2r_3p = "2 roots x 3 PCRs each (one plant library)",
  lpr_2r_2p = "2 roots x 2 PCRs each", lpr_2r_3p = "2 roots x 3 PCRs each",
  lpr_2r_4p = "2 roots x 4 PCRs each (same as d)")

depth_label <- function(d) if (is.finite(d)) sprintf("depth_%06d", as.integer(d)) else "depth_native"
all_depths  <- c(DEPTH_STEPS, if (INCLUDE_NATIVE) Inf)

# ---- helpers kept from v3 ---------------------------------------------------
draw_plants <- function(plants_by_loc, n_plants, plant_seed) {
  set.seed(plant_seed)
  out <- character()
  for (loc in names(plants_by_loc)) {
    pool <- plants_by_loc[[loc]]
    out <- c(out, sample(pool, min(n_plants, length(pool))))
  }
  out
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

extract_soil <- function(ps) {
  sd <- as(sample_data(ps), "data.frame")
  is_soil <- is.na(sd$root_rep_num) & sd$sampletype == "S"
  if (!any(is_soil)) return(NULL)
  prune_samples(rownames(sd)[is_soil], ps)
}

# ---- real-read thinning -----------------------------------------------------
# Draw `size` reads without replacement from all reads in the block (rows =
# the PCRs in one library), keeping track of which PCR and OTU each came from.
thin_block <- function(M, size) {
  N <- sum(M)
  if (!is.finite(size) || size >= N) return(M)
  nz  <- which(M > 0)
  cnt <- as.numeric(M[nz])
  idx <- sample.int(N, size)
  bin <- findInterval(idx, cumsum(cnt), left.open = TRUE) + 1L
  out <- M; out[] <- 0
  out[nz] <- tabulate(bin, nbins = length(nz))
  out
}

# ---- choose the k PCRs of one root -----------------------------------------
# sub = list(ids = k x n_choices matrix of PCR ids, sum = reads of each choice)
choose_subset <- function(sub, D_lib, deterministic) {
  n <- length(sub$sum)
  j <- if (deterministic || n == 1L) 1L else sample.int(n, 1L)
  redrawn <- FALSE; shortfall <- FALSE
  if (is.finite(D_lib) && sub$sum[j] < D_lib) {
    ok <- which(sub$sum >= D_lib)
    if (length(ok)) {
      j <- if (deterministic || length(ok) == 1L) ok[1L] else ok[sample.int(length(ok), 1L)]
      redrawn <- TRUE
    } else {
      j <- which.max(sub$sum); shortfall <- TRUE
    }
  }
  list(ids = sub$ids[, j], redrawn = redrawn, shortfall = shortfall)
}

choose_one_root <- function(subs_by_root, D_lib, deterministic) {
  roots <- names(subs_by_root)
  r <- if (deterministic || length(roots) == 1L) roots[1L] else roots[sample.int(length(roots), 1L)]
  n <- length(subs_by_root[[r]]$sum)
  j <- if (deterministic || n == 1L) 1L else sample.int(n, 1L)
  if (!is.finite(D_lib) || subs_by_root[[r]]$sum[j] >= D_lib)
    return(list(ids = subs_by_root[[r]]$ids[, j], redrawn = FALSE, shortfall = FALSE))
  # the random choice cannot reach the depth: redraw across the plant's roots
  cand <- do.call(rbind, lapply(roots, function(rr)
    data.frame(root = rr, j = seq_along(subs_by_root[[rr]]$sum),
               sum = subs_by_root[[rr]]$sum, stringsAsFactors = FALSE)))
  ok <- which(cand$sum >= D_lib)
  if (length(ok)) {
    pick <- if (deterministic || length(ok) == 1L) ok[1L] else ok[sample.int(length(ok), 1L)]
    return(list(ids = subs_by_root[[cand$root[pick]]]$ids[, cand$j[pick]],
                redrawn = TRUE, shortfall = FALSE))
  }
  pick <- which.max(cand$sum)
  list(ids = subs_by_root[[cand$root[pick]]]$ids[, cand$j[pick]],
       redrawn = FALSE, shortfall = TRUE)
}

# ---- one simulated dataset --------------------------------------------------
simulate_one <- function(data, selected_plants, rule, pcr_seed, depth_plant,
                         deterministic = FALSE) {
  set.seed(pcr_seed)
  otu_full <- data$otu_full; root_meta <- data$root_meta
  k <- rule$pcrs_per_root

  blocks <- vector("list", length(selected_plants))
  for (i in seq_along(selected_plants)) {
    plant <- selected_plants[i]
    plant_roots <- data$roots_by_plant[[plant]]
    n_roots_design <- if (rule$roots == "all") length(plant_roots) else 1L
    D_lib <- if (is.finite(depth_plant)) round(depth_plant / n_roots_design) else Inf

    if (rule$roots == "all") {
      ch <- lapply(plant_roots, function(r)
        choose_subset(data$subsets[[r]][[min(k, length(data$subsets[[r]]))]], D_lib, deterministic))
    } else {
      subs <- lapply(setNames(plant_roots, plant_roots), function(r)
        data$subsets[[r]][[min(k, length(data$subsets[[r]]))]])
      ch <- list(choose_one_root(subs, D_lib, deterministic))
    }
    sel_pcrs <- unlist(lapply(ch, `[[`, "ids"), use.names = FALSE)
    sel_meta <- root_meta[sel_pcrs, , drop = FALSE]
    plant_mat <- otu_full[sel_pcrs, , drop = FALSE]

    lib_native <- lib_reads <- numeric(0)
    for (r in unique(sel_meta$root_id)) {
      rows <- which(sel_meta$root_id == r)
      blk  <- plant_mat[rows, , drop = FALSE]
      lib_native <- c(lib_native, sum(blk))
      blk  <- thin_block(blk, D_lib)
      lib_reads <- c(lib_reads, sum(blk))
      plant_mat[rows, ] <- blk
    }
    plant_mat <- apply_filter(plant_mat, sel_meta, rule$filter)

    # long form: always one row per PCR (the PCRs are tagged)
    long_mat <- plant_mat; long_meta <- sel_meta

    blocks[[i]] <- list(
      collapsed = colSums(plant_mat), long_mat = long_mat,
      orig_pcr_ids = long_meta$pcr_sample_id, root_ids = long_meta$root_id,
      plant = plant, n_libs = length(lib_reads),
      per_lib_D = if (is.finite(D_lib)) as.integer(D_lib) else NA_integer_,
      B_plant = if (is.finite(depth_plant)) as.integer(depth_plant) else NA_integer_,
      n_pcrs_used = length(sel_pcrs),
      lib_reads_min = min(lib_reads), reads_before_filter = sum(lib_reads),
      n_redrawn = sum(vapply(ch, function(x) isTRUE(x$redrawn), TRUE)),
      n_shortfall = sum(vapply(ch, function(x) isTRUE(x$shortfall), TRUE)))
  }

  g  <- function(nm, proto) vapply(blocks, function(b) b[[nm]], proto)
  collapsed_otu <- do.call(rbind, lapply(blocks, `[[`, "collapsed"))
  rownames(collapsed_otu) <- g("plant", "")
  collapsed_meta_min <- data.frame(
    Individual_ID_orig = g("plant", ""), plant_key = g("plant", ""),
    suffix = "", boot_rep = 1L,
    B_plant = g("B_plant", 1L), n_libs = g("n_libs", 1L), per_lib_D = g("per_lib_D", 1L),
    n_pcrs_used = g("n_pcrs_used", 1L), lib_reads_min = g("lib_reads_min", 1),
    reads_before_filter = g("reads_before_filter", 1),
    n_redrawn = g("n_redrawn", 1L), n_shortfall = g("n_shortfall", 1L),
    stringsAsFactors = FALSE)

  long_otu <- do.call(rbind, lapply(blocks, `[[`, "long_mat"))
  long_meta_min <- do.call(rbind, lapply(blocks, function(b) data.frame(
    pcr_sample_id_orig = b$orig_pcr_ids, plant_orig = b$plant, plant_key = b$plant,
    Individual_ID_orig = b$plant, suffix = "", boot_rep = 1L,
    B_plant = b$B_plant, n_libs = b$n_libs, per_lib_D = b$per_lib_D,
    stringsAsFactors = FALSE)))

  list(collapsed_otu = collapsed_otu, collapsed_meta_min = collapsed_meta_min,
       long_otu = long_otu, long_meta_min = long_meta_min,
       n_libs = sum(collapsed_meta_min$n_libs),
       n_redrawn = sum(collapsed_meta_min$n_redrawn),
       n_shortfall = sum(collapsed_meta_min$n_shortfall))
}

# ---- phyloseq pair ----------------------------------------------------------
# columns (OTUs) to keep in a saved object: those with at least one read
.keep_cols <- function(m) {
  if (!PRUNE_EMPTY_TAXA) return(rep(TRUE, ncol(m)))
  k <- colSums(m) > 0
  if (sum(k) >= 2L) k else rep(TRUE, ncol(m))
}

build_phyloseq <- function(sim, full_sd, tt, soil = NULL, include_long = TRUE,
                           tree = NULL) {
  coll_keys <- rownames(sim$collapsed_otu)
  base_sd <- full_sd[match(sim$collapsed_meta_min$Individual_ID_orig,
                           full_sd$Individual_ID), , drop = FALSE]
  base_sd <- cbind(base_sd, sim$collapsed_meta_min[, setdiff(
    names(sim$collapsed_meta_min), names(base_sd)), drop = FALSE])
  rownames(base_sd) <- coll_keys

  otu_c <- sim$collapsed_otu
  if (!is.null(soil)) {
    soil_otu <- as(otu_table(soil), "matrix")
    if (taxa_are_rows(soil)) soil_otu <- t(soil_otu)
    cols <- colnames(otu_c)
    soil_otu <- soil_otu[, cols[cols %in% colnames(soil_otu)], drop = FALSE]
    if (ncol(soil_otu) < length(cols)) {
      add <- setdiff(cols, colnames(soil_otu))
      soil_otu <- cbind(soil_otu,
                        matrix(0, nrow = nrow(soil_otu), ncol = length(add),
                               dimnames = list(rownames(soil_otu), add)))
    }
    soil_otu <- soil_otu[, cols, drop = FALSE]
    soil_sd  <- as(sample_data(soil), "data.frame")
    miss <- setdiff(names(base_sd), names(soil_sd))
    if (length(miss) > 0L) soil_sd[, miss] <- NA
    soil_sd <- soil_sd[, names(base_sd), drop = FALSE]
    base_sd <- rbind(base_sd, soil_sd)
    otu_c   <- rbind(otu_c, soil_otu)
  }
  kc   <- .keep_cols(otu_c)
  ps_c <- phyloseq(otu_table(otu_c[, kc, drop = FALSE], taxa_are_rows = FALSE),
                   sample_data(base_sd),
                   tax_table(tt[colnames(otu_c)[kc], , drop = FALSE]))
  if (!is.null(tree)) phy_tree(ps_c) <- tree

  ps_l <- NULL
  if (include_long) {
    # each long row takes the metadata of ITS OWN PCR / root (v3 took the
    # plant's first PCR for every row, which mislabelled root_id)
    base_sd_l <- full_sd[match(sim$long_meta_min$pcr_sample_id_orig,
                               full_sd$pcr_sample_id), , drop = FALSE]
    base_sd_l <- cbind(base_sd_l, sim$long_meta_min[, setdiff(
      names(sim$long_meta_min), names(base_sd_l)), drop = FALSE])
    long_otu <- sim$long_otu
    long_keys <- rownames(long_otu)
    if (is.null(long_keys) || any(duplicated(long_keys))) {
      long_keys <- make.unique(as.character(seq_len(nrow(long_otu))))
      rownames(long_otu) <- long_keys
    }
    rownames(base_sd_l) <- long_keys
    kl <- .keep_cols(long_otu)
    long_otu <- long_otu[, kl, drop = FALSE]
    storage.mode(long_otu) <- "integer"
    ps_l <- phyloseq(otu_table(long_otu, taxa_are_rows = FALSE),
                     sample_data(base_sd_l),
                     tax_table(tt[colnames(long_otu), , drop = FALSE]))
    if (!is.null(tree)) phy_tree(ps_l) <- tree
  }
  list(collapsed = ps_c, long = ps_l)
}

# ---- load one input ---------------------------------------------------------
load_input <- function(input_name) {
  path <- file.path(INPUT_DIR, input_files[[input_name]])
  if (!file.exists(path)) stop("input not found: ", path)
  ps <- readRDS(path)

  full_sd <- as(sample_data(ps), "data.frame")
  tt      <- as(tax_table(ps), "matrix")
  tree    <- if (!is.null(phy_tree(ps, errorIfNULL = FALSE))) phy_tree(ps) else NULL
  soil    <- extract_soil(ps)

  is_root <- !is.na(full_sd$root_rep_num)
  root_sd <- full_sd[is_root, ]
  root_meta <- data.frame(
    pcr_sample_id = as.character(root_sd$pcr_sample_id),
    plant_id      = as.character(root_sd$Individual_ID),
    root_id       = as.character(root_sd$root_id),
    pcr_rep_num   = root_sd$pcr_rep_num,
    location      = as.character(root_sd$site_elevation),
    site          = as.character(root_sd$site),
    habitat       = as.character(root_sd$habitat),
    stringsAsFactors = FALSE)
  rownames(root_meta) <- root_meta$pcr_sample_id

  uniq_plants   <- root_meta[!duplicated(root_meta$plant_id), c("plant_id", "location")]
  plants_by_loc <- split(uniq_plants$plant_id, uniq_plants$location)

  otu_full <- as(otu_table(ps), "matrix")
  if (taxa_are_rows(ps)) otu_full <- t(otu_full)
  otu_full <- otu_full[root_meta$pcr_sample_id, , drop = FALSE]
  storage.mode(otu_full) <- "numeric"
  pcr_reads <- rowSums(otu_full)

  roots_by_plant <- lapply(split(root_meta$root_id, root_meta$plant_id),
                           function(v) sort(unique(v)))
  # every choice of k PCRs within every root, with its real read total
  subsets <- lapply(split(root_meta$pcr_sample_id, root_meta$root_id), function(ids) {
    ids <- sort(ids)
    lapply(seq_along(ids), function(k) {
      cm <- combn(ids, k)
      if (is.null(dim(cm))) cm <- matrix(cm, nrow = k)
      list(ids = cm, sum = colSums(matrix(pcr_reads[cm], nrow = k)))
    })
  })

  list(full_sd = full_sd, tt = tt, tree = tree, soil = soil,
       root_meta = root_meta, plants_by_loc = plants_by_loc,
       roots_by_plant = roots_by_plant, subsets = subsets,
       otu_full = otu_full, pcr_reads = pcr_reads)
}

# reach of one design at one per-plant depth, for one input
reach_one <- function(data, rule, depth_plant) {
  if (!is.finite(depth_plant)) return(1)
  n_roots <- if (rule$roots == "all") 2L else 1L
  D_lib <- depth_plant / n_roots
  mean(vapply(data$subsets, function(s) {
    ss <- s[[min(rule$pcrs_per_root, length(s))]]$sum
    mean(ss >= D_lib)
  }, 0))
}

# =============================================================================
# Main
# =============================================================================
cat(sprintf("Monte Carlo generation, real reads only (v1)   mode = %s\n", MODE))
cat(sprintf("  ITERATIONS = %d   N_PLANTS = %s   MIN_REACH = %.2f\n",
            ITERATIONS, paste(N_PLANTS_RANGE, collapse = ","), MIN_REACH))
cat(sprintf("  depth steps (reads per plant) = %s%s\n",
            paste(DEPTH_STEPS, collapse = ", "), if (INCLUDE_NATIVE) ", native" else ""))
cat(sprintf("  output root = %s\n  N_CORES = %d\n\n", OUTPUT_ROOT, N_CORES))

overall_t0 <- Sys.time()
dir.create(OUTPUT_ROOT, recursive = TRUE, showWarnings = FALSE)

cat("Loading inputs...\n")
inputs_data <- lapply(setNames(inputs_run, inputs_run), function(n) {
  d <- load_input(n)
  cat(sprintf("  %-24s %d PCRs, %d roots, %d plants; reads per PCR median %d; zero-read PCRs %d\n",
              n, nrow(d$root_meta), length(d$subsets), length(d$roots_by_plant),
              as.integer(median(d$pcr_reads)), sum(d$pcr_reads == 0)))
  d
})

# ---- plan -------------------------------------------------------------------
plan <- expand.grid(rule = RULES_TO_RUN, depth = all_depths, stringsAsFactors = FALSE)
plan$reach <- vapply(seq_len(nrow(plan)), function(i)
  min(vapply(inputs_data, function(d) reach_one(d, rules[[plan$rule[i]]], plan$depth[i]), 0)), 0)
plan$generate    <- plan$reach >= MIN_REACH - 1e-9
plan$depth_label <- vapply(plan$depth, depth_label, "")
plan$design      <- RULE_LABEL[plan$rule]
plan$reads_per_library <- ifelse(is.finite(plan$depth),
  plan$depth / ifelse(vapply(plan$rule, function(r) rules[[r]]$roots == "all", TRUE), 2, 1), NA)

cat("\nReach (% of randomly chosen libraries holding enough real reads; lowest of the inputs).\n")
cat(sprintf("Cells below %.0f%% are NOT generated and are shown in brackets.\n\n", 100 * MIN_REACH))
wide <- sapply(all_depths, function(dp) {
  p <- plan[plan$depth == dp | (!is.finite(dp) & !is.finite(plan$depth)), ]
  p <- p[match(RULES_TO_RUN, p$rule), ]
  ifelse(p$generate, sprintf("%5.1f ", 100 * p$reach), sprintf("(%4.1f)", 100 * p$reach))
})
if (is.null(dim(wide))) wide <- matrix(wide, nrow = length(RULES_TO_RUN))
dimnames(wide) <- list(sprintf("%-11s %-48s", RULES_TO_RUN, RULE_LABEL[RULES_TO_RUN]),
                       ifelse(is.finite(all_depths), as.character(all_depths), "native"))
print(noquote(wide))
write.csv(plan[, c("rule", "design", "depth_label", "depth", "reads_per_library", "reach", "generate")],
          file.path(OUTPUT_ROOT, "plan.csv"), row.names = FALSE)
cat(sprintf("\n%d of %d (design, step) cells will be generated x %d input(s) = %d files\n",
            sum(plan$generate), nrow(plan), length(inputs_run), sum(plan$generate) * length(inputs_run)))
cat("plan written to ", file.path(OUTPUT_ROOT, "plan.csv"), "\n", sep = "")

if (MODE == "plan") {
  cat("\nplan mode: nothing generated.\n")
  quit(save = "no", status = 0)
}

# ---- tasks ------------------------------------------------------------------
todo  <- plan[plan$generate, ]
tasks <- merge(todo[, c("rule", "depth", "depth_label")],
               data.frame(input = inputs_run, stringsAsFactors = FALSE), by = NULL)
# big designs first so the long ones are not left to the end
tasks <- tasks[order(-vapply(tasks$rule, function(r) rules[[r]]$pcrs_per_root, 0), tasks$depth_label), ]
for (dl in unique(tasks$depth_label))
  dir.create(file.path(OUTPUT_ROOT, dl), recursive = TRUE, showWarnings = FALSE)

process_task <- function(i) {
  input_name <- tasks$input[i]; rule_name <- tasks$rule[i]; depth <- tasks$depth[i]
  out_path <- file.path(OUTPUT_ROOT, tasks$depth_label[i],
                        sprintf("MC_%s_%s.rds", input_name, rule_name))
  if (SKIP_EXISTING && file.exists(out_path) && file.size(out_path) > 0)
    return(data.frame(input = input_name, rule = rule_name, depth_label = tasks$depth_label[i],
                      status = "skipped", n_libs = NA, n_redrawn = NA, n_shortfall = NA, minutes = 0))
  t0 <- Sys.time()
  data <- inputs_data[[input_name]]; rule <- rules[[rule_name]]
  rule_idx  <- match(rule_name, names(rules))
  input_idx <- match(input_name, names(input_files))
  long_full <- rule_name %in% LONG_FORM_FULL_RULES
  long_some <- rule_name %in% LONG_FORM_RULES
  np_top    <- max(N_PLANTS_RANGE)
  n_libs <- n_red <- n_short <- 0

  rule_out <- list()
  for (np in N_PLANTS_RANGE) {
    iter_results <- vector("list", ITERATIONS)
    names(iter_results) <- sprintf("iter_%d", seq_len(ITERATIONS))
    for (it in seq_len(ITERATIONS)) {
      plant_seed <- SEED + 1000000L * input_idx + 1000L * as.integer(np) + it
      pcr_seed   <- plant_seed + 100000000L * rule_idx
      selected_plants <- draw_plants(data$plants_by_loc, np, plant_seed)
      sim <- simulate_one(data, selected_plants, rule, pcr_seed, depth)
      n_libs <- n_libs + sim$n_libs; n_red <- n_red + sim$n_redrawn; n_short <- n_short + sim$n_shortfall
      iter_results[[it]] <- build_phyloseq(sim, data$full_sd, data$tt, soil = data$soil,
                                           include_long = long_full || (long_some && np == np_top && it <= LONG_FORM_ITERS),
                                           tree = data$tree)
    }
    rule_out[[sprintf("n_plants_%d", as.integer(np))]] <- iter_results
  }
  if (INCLUDE_POINT_ESTIMATE) {
    plant_seed <- SEED + 1000000L * input_idx + 1000L * 5L + 999999L
    pcr_seed   <- plant_seed + 100000000L * rule_idx
    selected_plants <- draw_plants(data$plants_by_loc, 5L, plant_seed)
    sim <- simulate_one(data, selected_plants, rule, pcr_seed, depth, deterministic = TRUE)
    rule_out$point_estimate <- list(iter_1 = build_phyloseq(
      sim, data$full_sd, data$tt, soil = data$soil, include_long = long_full || long_some, tree = data$tree))
  }
  tmp <- paste0(out_path, ".tmp")
  saveRDS(rule_out, tmp)
  if (!file.rename(tmp, out_path)) stop("could not move ", tmp)
  data.frame(input = input_name, rule = rule_name, depth_label = tasks$depth_label[i],
             status = "done", n_libs = n_libs, n_redrawn = n_red, n_shortfall = n_short,
             minutes = round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 2))
}

run_one <- function(i) {
  res <- tryCatch(process_task(i), error = function(e)
    data.frame(input = tasks$input[i], rule = tasks$rule[i], depth_label = tasks$depth_label[i],
               status = paste("ERROR:", conditionMessage(e)),
               n_libs = NA, n_redrawn = NA, n_shortfall = NA, minutes = NA))
  cat(sprintf("  [%s] %-13s %-24s %-11s %s min\n", substr(res$status, 1, 5), res$depth_label,
              res$input, res$rule, format(res$minutes)))
  res
}

cat(sprintf("\nGenerating %d files with %d core(s)...\n", nrow(tasks), N_CORES))
results <- if (N_CORES > 1L) {
  parallel::mclapply(seq_len(nrow(tasks)), run_one, mc.cores = N_CORES, mc.preschedule = FALSE)
} else lapply(seq_len(nrow(tasks)), run_one)

# a worker that died returns something that is not a data frame: redo it here
dead <- which(!vapply(results, is.data.frame, TRUE))
if (length(dead)) {
  cat(sprintf("\n%d task(s) lost a worker; redoing them one at a time...\n", length(dead)))
  for (i in dead) results[[i]] <- run_one(i)
}
manifest <- do.call(rbind, results)
manifest$pct_redrawn   <- round(100 * manifest$n_redrawn / manifest$n_libs, 2)
manifest$pct_shortfall <- round(100 * manifest$n_shortfall / manifest$n_libs, 2)
manifest$file_exists <- file.exists(file.path(OUTPUT_ROOT, manifest$depth_label,
                                              sprintf("MC_%s_%s.rds", manifest$input, manifest$rule)))
this_run <- manifest
mf <- file.path(OUTPUT_ROOT, "manifest.csv")
if (file.exists(mf) && SKIP_EXISTING) {
  # keep the earlier record of files that were already there
  old <- tryCatch(read.csv(mf, stringsAsFactors = FALSE), error = function(e) NULL)
  if (!is.null(old) && all(names(manifest) %in% names(old))) {
    key <- function(d) paste(d$input, d$rule, d$depth_label)
    skipped <- manifest$status == "skipped"
    keep_old <- old[key(old) %in% key(manifest)[skipped], names(manifest)]
    manifest <- rbind(manifest[!skipped | !(key(manifest) %in% key(keep_old)), ], keep_old)
    manifest$file_exists <- file.exists(file.path(OUTPUT_ROOT, manifest$depth_label,
                                                  sprintf("MC_%s_%s.rds", manifest$input, manifest$rule)))
  }
}
write.csv(manifest, mf, row.names = FALSE)

done <- this_run[this_run$status == "done", ]
if (nrow(done)) {
  cat("\nLibraries redrawn / short of the step, % of libraries, by design and step (files generated in this run):\n")
  ag <- aggregate(cbind(n_libs, n_redrawn, n_shortfall) ~ rule + depth_label, data = done, FUN = sum)
  ag$pct_redrawn   <- round(100 * ag$n_redrawn / ag$n_libs, 2)
  ag$pct_shortfall <- round(100 * ag$n_shortfall / ag$n_libs, 2)
  print(ag[order(ag$depth_label, ag$rule), c("depth_label", "rule", "n_libs", "pct_redrawn", "pct_shortfall")],
        row.names = FALSE)
}
n_err <- sum(grepl("^ERROR", this_run$status)); n_missing <- sum(!this_run$file_exists)
cat(sprintf("\ngenerated in this run: %d   already there (skipped): %d   errors: %d   files missing: %d\n",
            sum(this_run$status == "done"), sum(this_run$status == "skipped"), n_err, n_missing))
if (n_err) print(this_run[grepl("^ERROR", this_run$status), c("depth_label", "input", "rule", "status")], row.names = FALSE)
wall_min <- as.numeric(difftime(Sys.time(), overall_t0, units = "mins"))
if (MODE == "smoke" && nrow(done))
  cat(sprintf("\nRough projection for the full generation on %d cores: about %.1f hours\n",
              N_CORES, sum(done$minutes) * 6 * 1001 / 7 / 60 / N_CORES))
cat(sprintf("manifest: %s\n=== Wall time: %.1f min ===\n", mf, wall_min))

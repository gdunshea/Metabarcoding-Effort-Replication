# Signal or Noise? PCR Replication and Sample Number Control Taxonomic Recovery in Root eDNA Studies

Monte Carlo framework for evaluating how study design choices affect ecological inference in fungal ITS metabarcoding data.

---

## 1. Project context

The analysis subsamples a 4-site Andean root eDNA dataset (sites → locations → plants → roots → PCR replicates, plus soil controls) under 15 sampling design rules crossed with 6 bioinformatic input pipelines, evaluating each combination on 9 ecological hypotheses across 5 levels of plant-replication, with 200 Monte Carlo iterations per cell.

The paper's distinct contribution is to treat **inference outcome** (p<α, R²) as the response variable — testing not whether metrics are stable across design choices, but whether the ecological conclusions a paper would reach actually change.

Compute: `glennd@vm-srv-astbury.vm.ntnu.no` (shared NTNU Linux box, ~138 GB RAM).

---

## 2. Pipeline architecture

Three sequential R scripts in `Scripts/`, run from the repo root.

**Stage 1 — `Monte_Carlo_Generation.R`.** Reads the 6 input phyloseqs in `Processed_data/`, subsamples plants/roots/PCRs according to each rule, and writes 90 MC output files (`Processed_data/MonteCarlo/MC_<input>_<rule>.rds`). Runtime: a few hours at 200 iter / 2 cores.

**Stage 2 — `Monte_Carlo_diagnostics.R`.** Reads the 90 MC files and computes the full ecological-test battery for every `(input, rule, n_plants, iter)` cell, writes per-chunk files in `Processed_data/MonteCarlo/diagnostics/chunks/`, then merges them into per-analysis frames at `Processed_data/MonteCarlo/diagnostics/<slot>.rds`. Runtime: 9 298 minutes wall time (~6.5 days) at 200 iter / 999 perms / 4 cores.

**Stage 3 — `Monte_Carlo_summarise.R`.** Reads the merged diagnostic frames and writes 18 summary tables to `Processed_data/MonteCarlo/summaries/tables/` plus 14 figures to `summaries/figures/`. Runtime: a few minutes.

`Posthoc_gamma_asymp.R` (now deprecated) was an earlier standalone script; the asymptotic gamma computation is now integrated into `Monte_Carlo_diagnostics.R`.

---

## 3. The 15 design rules

### Compact reference table

| Rule | Label | Roots | PCRs/root | Filter | Lab pool | Pool unit |
|---|---|---|---|---|---|---|
| `a` | 1 root × 1 PCR | 1 | 1 | none | – | – |
| `a1` | 2 roots × 1 PCR each | 2 | 1 | none | – | – |
| `b` | 1 root × 2 PCRs (≥2/2 filter) | 1 | 2 | min2_within_root | – | – |
| `b1` | 2 roots × 1 PCR each (both-roots filter) | 2 | 1 | all_roots_present | – | – |
| `c` | 2 roots × 4 PCRs (≥2/4 within-root) | 2 | 4 | min2_within_root | – | – |
| `c2` | 2 roots × 4 PCRs (≥2/8 pooled) | 2 | 4 | min2_across_roots | – | – |
| `d` | 2 roots × 4 PCRs (no filter) | 2 | 4 | none | – | – |
| `pool_1r_2p` | 1 root × 2 PCRs (lab-pooled, 1/plant) | 1 | 2 | none | TRUE | plant |
| `pool_1r_3p` | 1 root × 3 PCRs (lab-pooled, 1/plant) | 1 | 3 | none | TRUE | plant |
| `pool_1r_4p` | 1 root × 4 PCRs (lab-pooled, 1/plant) | 1 | 4 | none | TRUE | plant |
| `pool_2r_2p` | 2 roots × 2 PCRs each (lab-pooled, 1/plant) | 2 | 2 | none | TRUE | plant |
| `pool_2r_3p` | 2 roots × 3 PCRs each (lab-pooled, 1/plant) | 2 | 3 | none | TRUE | plant |
| `lpr_2r_2p` | 2 roots × 2 PCRs each (lab-pooled, 1/root) | 2 | 2 | none | TRUE | root |
| `lpr_2r_3p` | 2 roots × 3 PCRs each (lab-pooled, 1/root) | 2 | 3 | none | TRUE | root |
| `lpr_2r_4p` | 2 roots × 4 PCRs each (lab-pooled, 1/root) | 2 | 4 | none | TRUE | root |

The `pool_*` rules simulate physical pre-indexing pooling to **one** indexed library per plant (count vectors from all selected PCRs across all roots are summed, then the resulting vector is rarefied to single-PCR read depth). The `lpr_*` rules simulate physical pre-indexing pooling per **root** (count vectors are summed within each root, each pool is rarefied to single-PCR depth, and roots remain separate samples in the community matrix).

The six inputs cross three DADA2 pooling modes (`nopool`, `pool`, `pspool`) with two soil-inclusion choices (with-soil / no-soil).

### What each rule actually does

For every plant selected at the location level, the rule determines (1) how many of that plant's two roots are sampled, (2) how many of each root's four PCRs are sampled, (3) whether the resulting PCR count vectors are kept as separate indexed libraries or summed into a pool and rarefied, and (4) whether any cross-replicate filter is applied to the OTU table before downstream analyses.

- **`a` — 1 root × 1 PCR.** For each plant, one root is chosen at random and one PCR from that root is chosen at random. That single PCR's count vector is used as the plant's sample. No filtering. The plant contributes one row to the community matrix. This is the minimum-effort baseline — the "modal mycorrhizal protocol" — and represents the cheapest possible design with no replication of any kind.

- **`a1` — 2 roots × 1 PCR each.** Both of the plant's roots are used. One PCR is chosen at random from each root. Each PCR is kept as a separate row in the community matrix (two indexed libraries per plant). No filtering. Represents cheap biological replication: spatial coverage at the root level, no technical replication at the PCR level, every PCR individually indexed and sequenced.

- **`b` — 1 root × 2 PCRs, ≥2/2 filter.** One root is chosen at random, and two PCRs from that root are chosen at random. Both PCRs are kept as separate rows in the community matrix, but the OTU table is filtered so that only OTUs detected in **both** of those PCRs survive. Represents the literature-standard strict consensus filter applied to within-root PCR replication: an OTU "counts" only if it shows up in every replicate.

- **`b1` — 2 roots × 1 PCR each, both-roots filter.** Both roots are used and one PCR from each is chosen at random. Each PCR is kept as a separate row in the matrix, but OTUs are filtered to require detection in **both** of the plant's roots. Represents biological replication paired with a strict cross-root reproducibility filter — a common "be conservative" design choice in the literature.

- **`c` — 2 roots × 4 PCRs, ≥2/4 within-root.** Both roots are used and all four PCRs per root are kept (eight rows per plant in the community matrix). Per root, OTUs are filtered to require detection in at least 2 of the 4 PCRs from that root. Represents full technical replication with a moderate per-root consensus filter — what some studies call a "robust" protocol.

- **`c2` — 2 roots × 4 PCRs, ≥2/8 pooled.** Both roots, all four PCRs per root, eight rows per plant in the matrix. OTUs are filtered to require detection in at least 2 of the 8 PCRs pooled across both roots (rather than per-root as in rule `c`). Represents full technical replication with a "presence in at least two replicates" filter applied at the plant level.

- **`d` — 2 roots × 4 PCRs, no filter.** Both roots, all four PCRs per root, eight rows per plant in the matrix. No OTU filtering of any kind — every taxon detected in any PCR is retained. The maximum-data baseline used as the reference against which the filtered rules above are compared.

- **`pool_1r_2p` — 1 root × 2 PCRs, lab-pooled to one sample per plant.** One root chosen at random. Two PCRs from that root chosen at random. Their count vectors are **summed** into a single pooled vector, then **rarefied** back down to median single-PCR read depth. The result is **one** indexed library per plant. This simulates the physical lab protocol of doing two PCRs on one root, mixing the PCR products equimolar before indexing, and sequencing the pool as a single sample — which on a typical equimolar-balanced run yields the same per-sample read budget as any other indexed library.

- **`pool_1r_3p` — 1 root × 3 PCRs, lab-pooled to one sample per plant.** As above, but three PCRs from one root are pooled and rarefied to single-PCR depth.

- **`pool_1r_4p` — 1 root × 4 PCRs, lab-pooled to one sample per plant.** As above, but all four PCRs from one root are pooled and rarefied to single-PCR depth.

- **`pool_2r_2p` — 2 roots × 2 PCRs each, lab-pooled to one sample per plant.** Both roots, two randomly-chosen PCRs per root (four PCRs total). All four count vectors are summed into a single pooled vector, then rarefied to single-PCR depth. The plant contributes **one** indexed library to the matrix. Represents the maximum cost-saving lab-pooling design: pool everything from a plant into one indexed library and sequence the plant as the unit.

- **`pool_2r_3p` — 2 roots × 3 PCRs each, lab-pooled to one sample per plant.** As above, but with three PCRs per root pooled (six PCRs total). One indexed library per plant.

- **`lpr_2r_2p` — 2 roots × 2 PCRs each, lab-pooled to one sample per root.** Both roots, two randomly-chosen PCRs per root. The two PCR count vectors for each root are summed and rarefied to single-PCR depth, yielding **one indexed library per root** and therefore **two indexed libraries per plant**. Represents the more biologically-meaningful lab-pooling design: pool PCRs within a root to denoise at the PCR level, but keep roots as separate indexed samples to preserve within-plant spatial-replicate information.

- **`lpr_2r_3p` — 2 roots × 3 PCRs each, lab-pooled to one sample per root.** As above, with three PCRs per root pooled and rarefied. Two indexed libraries per plant.

- **`lpr_2r_4p` — 2 roots × 4 PCRs each, lab-pooled to one sample per root.** As above, with all four PCRs per root pooled and rarefied. Two indexed libraries per plant. Represents the "maximum PCR replication, pooled per root" design — the practical analog of "individually index every PCR" (rule `d`) but at half the indexing cost and with each root contributing one library instead of four.

---

## 4. Run parameters (final values used)

| Parameter | Value | Script |
|---|---|---|
| `ITERATIONS` | 200 | Generation |
| `N_PLANTS_RANGE` | 1:5 | Generation |
| `BOOTSTRAP_AT_FULL` | TRUE | Generation |
| `SEED` | 42 | Generation |
| `N_CORES` (Generation) | 2 | Generation |
| `PERMUTATIONS` | 999 | Diagnostics |
| `N_CORES` (Diagnostics) | 4 | Diagnostics |
| `OVERWRITE` (Diagnostics) | FALSE (restart-safe after partial run) | Diagnostics |
| `ALPHA_LEVEL` | 0.05 | Summarise |
| `HEADLINE_NPLANTS` | 5 | Summarise |

Seeds are deterministic from `(input_idx, n_plants, iter, rule_idx)` — paired plant draws across rules within each iteration enable the pairwise flip-rate analysis.

---

## 5. Patches and fixes log

Chronological record of changes made to the pipeline during this analysis cycle:

1. **Added rarefaction to lab-pool rules.** Original `pool_*` rules summed count vectors across PCRs without rarefying, which idealised summed-in-silico depth and did not represent physical lab pooling. Patched `simulate_one()` in `Monte_Carlo_Generation.R` to rarefy each pooled count vector down to median single-PCR depth (`target_depth`).

2. **Added `lab_pool_unit` design parameter and `lpr_*` rules.** Existing `pool_*` rules pool all PCRs from a plant into one indexed library. The new `lpr_*` rules pool per root, producing `n_roots` indexed libraries per plant (the more common physical design).

3. **Folded `Posthoc_gamma_asymp.R` into the diagnostics.** Asymptotic gamma (iNEXT.3D-based Chao2) was originally a separate post-run script because the earlier 5 h serial diagnostics run had finished before that analysis was added. It is now natively part of `Monte_Carlo_diagnostics.R` (function `fn_gamma_asymp`, slot `gamma_asymp`).

4. **Parallelised both Generation and Diagnostics via `parallel::mclapply`.** Deterministic seeds make this safe — output is bit-identical to a serial run.

5. **Added `SKIP_EXISTING` flag to Generation** and confirmed `OVERWRITE = FALSE` in Diagnostics, allowing partial runs to be resumed without re-doing completed chunks.

6. **Fixed `group_modify` bug in summarise.** `dplyr::group_modify` strips grouping columns from the data frame it passes to its function; `flip_pairs()` was referencing the stripped `n_plants`. Patched to drop the redundant reference.

7. **Increased iterations 50 → 200** (target ≈ 3.5 pp SE on detection-rate proportions).

8. **Increased permutations 99 → 999** (smallest reportable p = 0.001; standard methods-paper rigor).

9. **Patched the `rule_design` table in summarise** to include the three new `lpr_*` rules. Without this, the left-join in `load_slot()` produced `rule_label = NA` for those rules and `pivot_wider` failed on duplicate `(NA, hypothesis)` pairs.

10. **N_CORES tuned downward** during execution after observing memory pressure on the shared compute node — final settings 2 (Generation) and 4 (Diagnostics) for polite coexistence with other users.

---

## 6. Output file structure

**Top-level Monte Carlo output** (`Processed_data/MonteCarlo/`)

- `MC_<input>_<rule>.rds` — 90 files (15 rules × 6 inputs), each containing 5 × 200 phyloseq objects (n_plants × iter).

**Diagnostics** (`Processed_data/MonteCarlo/diagnostics/`)

Per-chunk files in `chunks/`:

- `chunk_<input>_<rule>.rds` — 90 files, one per (input, rule) combination.

Merged per-analysis frames at the top level (one row per `(input, rule, n_plants, iter, [term])` cell):

- `permanova_full.rds` — full site × habitat PERMANOVA (449 990 rows)
- `permanova_marg_habitat.rds` — marginal habitat term (270 000)
- `permanova_marg_site.rds` — marginal site term (270 000)
- `permanova_marg_elev.rds` — marginal elevation term (270 000)
- `permanova_pairwise.rds` — pairwise habitat contrasts (270 000)
- `dbrda_habitat_site.rds` — habitat \| site partial (90 000)
- `dbrda_elev_site.rds` — elevation \| site partial (90 000)
- `betadisper_habitat.rds` — habitat dispersion homogeneity (90 000)
- `betadisper_site.rds` — site dispersion homogeneity (90 000)
- `anosim_habitat.rds` — ANOSIM by habitat (90 000)
- `mantel_elev.rds` — community ~ elevation Mantel (90 000)
- `nmds_stress.rds` — k=2 NMDS stress (90 000)
- `betadiv_baselga.rds` — Sørensen turnover/nestedness decomposition (359 867)
- `centroid_lm.rds` — distance-to-centroid ~ elev × site (360 000)
- `alpha.rds` — Hill q=0,1,2 + read depth, per sample (3 874 556)
- `gamma.rds` — Hill q=0,1,2 per habitat, pooled (270 000)
- `gamma_asymp.rds` — iNEXT.3D asymptotic q=0,1,2 per habitat (1 362 204)
- `soil_root_permanova.rds` — sample_type effect (135 000)
- `soil_alpha.rds` — soil sample alpha diversity (540 000)
- `indicator.rds` — per-taxon indicator stats (5 399 931)
- `indicator_summary.rds` — counts and significance per habitat (270 000)
- `cwr.rds` — within-root OTU consistency, rule `d` only (1 717 214)
- `ccr.rds` — cross-root OTU consistency, rule `d` only (432 000)
- `dropped.rds` — samples dropped during prep (90 000)

Tree-dependent slots (`alpha_phylo`, `gamma_phylo`, `gamma_phylo_asymp`, `unifrac_*`, `nri_nti`, `beta_nti`) are absent because no phylogeny is attached to the inputs.

**Summaries** (`Processed_data/MonteCarlo/summaries/`)

Tables in `tables/`:

- `01_inference_matrix.csv` — headline detection rates, rule × hypothesis
- `01_inference_matrix_per_input.csv` — same, broken out by pipeline input
- `02_variance_partition_anova.csv` — SS decomposition of detection by design covariates
- `02_variance_partition_lmer_coefs.csv` — standardised lmer coefs per hypothesis
- `03_pipeline_x_design_anova.csv` — interaction tests (pipeline × design)
- `03_pipeline_x_design_table.csv` — detection per (rule, pipeline, soil) cell
- `04_flip_rates_pairwise.csv` — pairwise rule disagreement rates (the headline pairing claim)
- `05_effect_size_R2_summary.csv` — R² distributions within fixed n_plants
- `06_alpha_summary.csv` — per-rule median observed richness by habitat
- `06_gamma_summary.csv` — pooled gamma richness per rule
- `06_gamma_asymp_summary.csv` — asymptotic gamma (Chao2) per rule
- `07_indicator_counts.csv` — indicator counts at p<.05 and p<.01 per habitat
- `07_indicator_jaccard.csv` — indicator-list Jaccard between rule pairs
- `08_consistency_within_root.csv` — fraction of OTU detections in N/M PCRs
- `08_consistency_cross_root.csv` — fraction of OTUs in 1 vs 2 roots
- `09_soil_root_summary.csv` — soil-vs-root contrast strength per rule
- `10_dropped_summary.csv` — fraction of plant locations lost to filtering
- `11_nmds_stress.csv` — NMDS ordination quality per rule

Figures in `figures/` (14 PNGs): the same numerical content rendered as heatmaps, bar charts, detection-curve facets, and similar.

---

## 7. R environment

R 4.4.2 (2024-10-31) on Linux. Key package versions used:

| Package | Version |
|---|---|
| phyloseq | 1.48.0 |
| dplyr | 1.1.4 |
| tidyr | 1.3.1 |
| ggplot2 | 3.5.1 |
| vegan | 2.6.6.1 |
| iNEXT.3D | 1.0.5 |
| ape | 5.8 |
| lme4 | 1.1.35.5 |
| picante | 1.8.2 |
| betapart | 1.6.1 |
| indicspecies | 1.8.0 |
| permute | 0.9.7 |
| scales | 1.3.0 |

---

## 8. Results summary

*To be filled in once the 18 CSVs in `summaries/tables/` have been reviewed.*


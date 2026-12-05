# Signal or Noise? PCR Replication and Sample Number Control Taxonomic Recovery in Root eDNA Studies

How do the number of plants, roots and PCRs, and the use of PCR tags, change the ecological conclusions drawn from fungal ITS metabarcoding of roots? This repository holds the bioinformatic pipeline that produced the Andean root mycobiome dataset and the Monte Carlo evaluation of 12 sampling designs run on it.

**Current results:** [`methods_paper_results_synthesis_v10.md`](methods_paper_results_synthesis_v10.md) (rendered: `methods_paper_results_synthesis_v10.html`). It contains the full description of the sampling, the tests and the results.

**Web version:** https://gdunshea.github.io/Metabarcoding-Effort-Replication/ (the latest results synthesis, updated automatically on every push).

---

## 1. Repository layout

```
├── README.md
├── methods_paper_results_synthesis_v10.md     current results synthesis
├── methods_paper_results_synthesis_v10.html   rendered with build.sh
├── build.sh, style.html, after.html          markdown -> HTML (pandoc)
├── Figures/                                  figures used by the results synthesis
├── Scripts/                                  pipeline scripts (sections 3 and 4)
├── Processed_data/                           inputs to the Monte Carlo evaluation
└── archive/                                  superseded scripts, documents and outputs (see archive/README.md)
```

Monte Carlo output is written to `Processed_data/MonteCarlo_realreads_v1/`. It is large, is not kept in git (`.gitignore`), and lives on the compute server.

---

## 2. Data

4 sites (BEL, DOM, MA, NV) → 12 elevational locations (each a site × habitat × altitudinal level; habitats forest, subparamo, paramo) → 5 plants per location → 2 roots per plant → 4 PCRs per root: **60 plants, 120 roots, 480 PCRs**, plus one soil sample per location (12 soil samples, 4 PCRs each).

For each root the four PCRs were mixed in equal volume and given one Illumina index (one library per root). The locus-specific primers carried a different tag in each PCR, which is what allows reads to be assigned to a PCR.

`Processed_data/`:

| File | Content |
|---|---|
| `fullps_nopool.rds`, `fullps_pool.rds`, `fullps_pspool.rds` | phyloseq objects, one row per PCR (480 rows), DADA2 run with no pooling, pooling or pseudo-pooling |
| `fullps_*_withsoil.rds` | the same three, processed together with the soil samples (528 rows) |
| `ITS_pcr_metadata.csv` | one row per PCR (528 rows); `pcr_sample_id`, `root_id`, `Individual_ID`, site, habitat, elevation, soil chemistry |
| `matches_out_taxonomy_<variant>.csv` | PlutoF taxonomy matches, one file per DADA2 variant |
| `plutof_top100_<variant>_withsoil.fasta`, `..._table.csv` | the 100 most abundant OTUs per variant, as submitted to PlutoF |

These six phyloseq objects are the six "bioinformatic variants" of the results synthesis.

---

## 3. Upstream pipeline (raw reads → phyloseq objects)

Numbered in execution order. Paths inside these scripts point to the server on which they were run.

| Script | Does |
|---|---|
| `1_demultiplexing.R` | demultiplexing (sabre) and primer trimming (cutadapt). Shell commands with notes, not an R script |
| `2_DADA2_lulu.R` | DADA2 (three pooling modes), chimera removal, LULU, control handling; writes the `fullps_*.rds` objects and `ITS_pcr_metadata.csv` |
| `3_taxonomic_assignment.R` | taxonomy against UNITE |
| `4_data_prep.R` | metadata, PlutoF taxonomy per variant, final `fullps_*.rds` |
| `5_community_composition.R` | ordinations and composition figures of the original analysis |
| `6_diversity_analyses.R` | alpha and beta diversity of the original analysis |
| `7_gllvm.R` | GLLVM of the original analysis |
| `8_functional_guilds.R` | FUNGuild |

---

## 4. Monte Carlo evaluation of sampling designs (current pipeline)

All scripts are run from the repository root. Steps 1 to 5 each have a `smoke` mode (one variant and a few draws, written to `Processed_data/MonteCarlo_realreads_v1_smoke/`) and a `run` mode.

| Step | Script | Reads | Writes (under `Processed_data/MonteCarlo_realreads_v1/`) |
|---|---|---|---|
| 1 | `Monte_Carlo_Generation_realreads_v2.R` | `Processed_data/fullps_*.rds` | `plan.csv`, `manifest.csv`, `depth_native/MC_<variant>_<design>.rds`, `depth_004000/MC_<variant>_<design>.rds` |
| 2 | `Monte_Carlo_diagnostics_realreads_v2.R` | the `MC_*.rds` files | `depth_*/diagnostics/`, `diagnostics_all/<test>.rds` |
| 3 | `Monte_Carlo_scenarios_realreads_v1.R` | the `MC_*.rds` files | `depth_*/scenarios/scenarios_all.rds` |
| 4 | `Monte_Carlo_summarise_realreads_v1.R` | `diagnostics_all/`, `depth_*/scenarios/` | `summaries_v1/<depth>/<family>/tables/*.csv` and `figures/*.png`, `summaries_v1/<depth>/family_singleton/tables/`, `summaries_v1/across_depths/` |
| 5 | `Monte_Carlo_gllvm_realreads_v3.R` | the PCR-level rows in `depth_native/MC_*.rds` | `gllvm_v3/*.csv`, `gllvm_v3/gllvm_coefficients.rds` |
| 6 | `PCR_level_variation_v1.R` | a phyloseq object of PCR rows | four CSV tables in the output folder given |
| 7 | `collect_figures_realreads_v1.sh` | `summaries_v1/*/*/figures/` | `Figures/realreads_*.png` |

`Monte_Carlo_diagnostics.R` holds the test functions. It is not run directly: step 2 loads it and applies it to each depth folder.

`realreads_checks_v1.R` recomputes three designs directly from the input and compares them with the generator's smoke output.

### Commands

```bash
# 1. simulated datasets
Rscript Scripts/Monte_Carlo_Generation_realreads_v2.R plan      # reach table only, generates nothing
Rscript Scripts/Monte_Carlo_Generation_realreads_v2.R smoke
Rscript Scripts/realreads_checks_v1.R                           # checks the smoke output
Rscript Scripts/Monte_Carlo_Generation_realreads_v2.R run

# 2. tests on every simulated dataset
Rscript Scripts/Monte_Carlo_diagnostics_realreads_v2.R smoke
Rscript Scripts/Monte_Carlo_diagnostics_realreads_v2.R run      # can be re-run to resume

# 3. reduced-contrast scenarios and genus-level rank test (before step 4, which reads its output)
Rscript Scripts/Monte_Carlo_scenarios_realreads_v1.R run

# 4. tables and figures
Rscript Scripts/Monte_Carlo_summarise_realreads_v1.R run

# 5. habitat effects on genera: joint GLLVM against the nested per-genus model
OMP_NUM_THREADS=1 Rscript Scripts/Monte_Carlo_gllvm_realreads_v3.R run

# 6. PCR-level variation (variant without pooling)
Rscript Scripts/PCR_level_variation_v1.R Processed_data/fullps_nopool.rds pcr_level_variation_v1_nopool

# 7. figures for the document, then the HTML
bash Scripts/collect_figures_realreads_v1.sh
bash build.sh
```

Settings are in the `USER PARAMETERS` block at the top of each script. Environment variables override them without editing: `RR_OUTPUT_ROOT` (output root, steps 1 to 5), `RR_N_CORES` (default 20), `RR_INPUT_DIR` (input folder, step 1), `RR_PERMS` (permutations in step 2, default 199), `RR_TOP_N` (genera modelled in step 5, default 100).

### What is generated

12 designs × 6 variants × 1 to 5 plants per location × 200 draws × 2 read depths (native, and 4,000 reads per plant) = 144,000 simulated datasets, plus one fixed point estimate per design, variant and depth. Every read in every simulated dataset is a real sequenced read. Plant draws are paired across designs and depths (seed 42).

| Design | Roots | PCRs per root | Occurrence filter | Code in output files |
|---|---|---|---|---|
| 1 root × 1 PCR | 1 | 1 | none | `a` |
| 1 root × 2 PCRs | 1 | 2 | none | `pool_1r_2p` |
| 1 root × 3 PCRs | 1 | 3 | none | `pool_1r_3p` |
| 1 root × 4 PCRs | 1 | 4 | none | `pool_1r_4p` |
| 1 root × 2 PCRs, OTU kept if in both PCRs | 1 | 2 | in both PCRs | `b` |
| 2 roots × 1 PCR each | 2 | 1 | none | `a1` |
| 2 roots × 2 PCRs each | 2 | 2 | none | `lpr_2r_2p` |
| 2 roots × 3 PCRs each | 2 | 3 | none | `lpr_2r_3p` |
| 2 roots × 4 PCRs each (the full design) | 2 | 4 | none | `d` |
| 2 roots × 1 PCR each, OTU kept if in both roots | 2 | 1 | in both roots | `b1` |
| 2 roots × 4 PCRs each, OTU kept if in ≥2 of a root's 4 PCRs | 2 | 4 | ≥2 of the 4 PCRs of a root | `c` |
| 2 roots × 4 PCRs each, OTU kept if in ≥2 of the 8 PCRs | 2 | 4 | ≥2 of the plant's 8 PCRs | `c2` |

### Which output feeds which section of the results synthesis

| Section | Source |
|---|---|
| 1 to 15 | `summaries_v1/<depth>/<family>/tables/NN_*.csv`; the number at the start of the file name is the section number (`00_*` and `01_*` feed Section 1; Section 12 is in `family_singleton/tables/`) |
| 8, the three PCR-level tables | `PCR_level_variation_v1.R` on `fullps_nopool.rds` |
| 16 | `summaries_v1/<depth>/<family>/tables/20_*.csv` (from step 3) |
| 17 | `gllvm_v3/gllvm_null_check.csv`, `gllvm_real_vs_shuffled.csv`, `gllvm_vs_reference.csv`, `gllvm_joint_vs_per_genus.csv` |
| Figures | `summaries_v1/<depth>/<family>/figures/`, copied by step 7 |

---

## 5. Building the HTML

```bash
bash build.sh                                   # methods_paper_results_synthesis_v10.md -> .html
bash build.sh some_other_file.md
```

Needs pandoc. `style.html` is the stylesheet and `after.html` the click-to-zoom and table-of-contents script. The HTML refers to `Figures/` by relative path, so keep them together.

---

## 6. R packages

Required: `phyloseq`, `vegan`, `dplyr`. Step 5 also needs `gllvm`.

Optional, each test is skipped if its package is missing: `indicspecies` and `permute` (indicator OTUs), `iNEXT.3D` (asymptotic richness), `betapart` (turnover and nestedness), `lme4` (mixed-model table in step 4), `ggplot2` (figures in step 4), `picante` and `ape` (phylogenetic measures; off, the inputs have no tree).

---

## 7. Notes

- Loading `Monte_Carlo_diagnostics.R` creates an empty folder `Processed_data/MonteCarlo_evenLibs_v3/`. It is ignored by git and can be deleted.
- `archive/` holds the earlier simulation (which equalised depth by extrapolating reads), earlier versions of the real-reads scripts and of the results synthesis, and their tables, figures and logs. Nothing in `archive/` is needed to reproduce the current results.

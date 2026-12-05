# Archive

Superseded material, kept for reference. Nothing here is needed to reproduce the current results (`methods_paper_results_synthesis_v8.md`); the current pipeline is described in the top-level `README.md`. Scripts in this folder expect to be run from `Scripts/` at the repository root and will not run from here without being moved back.

## `old_simulation/`

The earlier Monte Carlo evaluation (May to August 2026): 15 design rules, with sequencing depth equalised by rarefying or extrapolating reads. Replaced in December 2026 by the real-reads evaluation.

| Item | Content |
|---|---|
| `methods_paper_results_synthesis_old_simulation.md` | results synthesis of that simulation; its figures are in `Figures/` next to it |
| `section20_scenarios_genusDA_v1.md`, `.html` | stand-alone draft of its Section 20 |
| `methods_paper.html`, `methods_paper_results_synthesis--6-.html` | HTML renders from June 2026 |
| `methods_paper_v3_bundle.tar.gz` | snapshot of document, figures and tables from 15 July 2026 |
| `README_old_simulation.md`, `README.html` | the README that described that pipeline |
| `Figures/`, `tables/` | figures and summary tables of the final run of that simulation (4 August 2026) |
| `Plots/MC_diagnostics/` | three early diagnostic plots (May 2026) |
| `logs/` | run logs of the first runs (May 2026) |
| `Scripts/` | see below |

`old_simulation/Scripts/`:

| Scripts | Role |
|---|---|
| `Monte_Carlo_Generation.R` | first generator (15 rules, pooled libraries rarefied) |
| `Monte_Carlo_Generation_EVENrealLIBs.R`, `_v2.R`, `_v3.R` | generators with equal library depth; v3 used per-library Chao1 extrapolation |
| `Monte_Carlo_Generation_EVENrealLIBs_TEST*.R`, `_TIERCHECK*.R` | tests of those generators |
| `bootstrap_off_n5_patch.R`, `bootstrap_off_n5_rescue*.R` | regenerated the all-plants datasets without resampling plants |
| `Monte_Carlo_summarise.R`, `Monte_Carlo_summarise_v2_with_section20.R` | summary tables and figures |
| `Monte_Carlo_scenarios_v1.R` | reduced-contrast scenarios and genus-level rank test |
| `Sangulo_fixes.R`, `sangulo_patch.R`, `sangulo_patch_restamp.R`, `soil_patch.R`, `gllvm_probe.R` | one-off patches and probes; their corrections are already in `Scripts/Monte_Carlo_diagnostics.R` |
| `chao1_sanity_check.R`, `diversity_saturation_curves.R`, `gamma_extrapolation_audit_v1.R` to `_v3.R` | checks on Chao1 extrapolation and richness saturation |
| `extrapolation_validation_v1.R` | tested whether extrapolating a thin library reproduces a really deeper one |

## `realreads_superseded/`

Earlier versions from the current (real-reads) evaluation.

| Item | Content |
|---|---|
| `synthesis_versions/` | results synthesis v3, v5, v6, v7 (and the v6 HTML); v8 at the repository root replaces them. Their figures are the ones in the top-level `Figures/` |
| `Scripts/Monte_Carlo_Generation_realreads_v1.R` | replaced by `_v2` |
| `Scripts/Monte_Carlo_diagnostics_realreads_v1.R` | replaced by `_v2` |
| `Scripts/Monte_Carlo_gllvm_realreads_v1.R`, `_v2.R` | replaced by `_v3` |

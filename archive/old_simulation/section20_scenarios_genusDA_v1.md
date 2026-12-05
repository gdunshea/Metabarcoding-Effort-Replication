## 20. Reduced-contrast scenarios and genus-level differential abundance

### 20.1 Why this section exists

Two objections can be raised against the results in Sections 1–15, and this section is written to answer them.

**The generalisability objection.** Every conclusion so far rests on one contrast: the Sangulo elevational gradient, with four sites × three habitats and a habitat separation strong enough that PERMANOVA on habitat reaches 100 % detection under almost every design rule. A reviewer is entitled to ask whether the design rankings we report are a property of the *designs* or a property of *this unusually clean signal*. If `d` and `lpr_2r_*` win only because the signal is loud, the recommendations do not transfer.

**The count-fidelity objection.** Sections 1–15 consistently find that per-PCR indexing buys little over lab pooling at equal PCR effort, which sits uncomfortably with standard sampling theory: PCR is a stochastic process, and replication is conventionally required at the level where the stochasticity is generated. The resolution proposed in Section 0.4 is that lab pooling preserves PCR stochasticity *physically* in the template, so tests that operate on among-sample distances are largely indifferent to whether the pooling happened in a tube or in a spreadsheet. But that argument has a boundary: analyses that require an *unbiased per-sample count vector* — compositional inference, differential abundance — should be more sensitive to how counts were assembled. Sections 1–15 contain no such test. Every hypothesis tested there is a distance-based or diversity-based community test.

This section therefore adds (i) a **reduced-contrast scenario sweep** that replays the framework on biologically restricted subsets of the same data, and (ii) a **genus-level differential-abundance test** as a deliberately delicate probe of per-sample count fidelity.

### 20.2 Design

Both analyses are performed by *subsetting* existing Monte Carlo output, not by re-simulating. Each MC iteration already stores full `sample_data`; a scenario is a filter on that table, applied to the collapsed phyloseq before the tests are run. This keeps the underlying simulated communities identical across scenarios, so any change in design ranking is attributable to the contrast, not to a different draw.

Five scenarios, defined at `n_plants = 5` (all 60 plants, per Section 0.3):

| Scenario | Filter | Structure retained | Contrast |
|---|---|---|---|
| `full` | none | 4 sites × 3 habitats, 60 plants | Baseline — the paper's contrast |
| `forest_only` | `habitat == "forest"` | 4 sites, ~20 plants | Habitat held constant; site + elevation only |
| `subparamo_only` | `habitat == "subparamo"` | 3 sites, ~15 plants | Habitat held constant, low power |
| `dom_only` | `site == "DOM"` | 3 habitats, 15 plants | Site held constant |
| `nv_only` | `site == "NV"` | 3 habitats, 15 plants | Independent replicate of `dom_only` |

Tests whose grouping factor collapses to a single level are skipped, so each scenario runs only the applicable subset of `permanova_habitat`, `permanova_site`, `permanova_elev`, `betadisper_habitat`, `betadisper_site`, `mantel_elev`, and the genus DA. Detection rates are computed over 1 200 iterations per cell (200 stochastic iterations × 6 input pipelines); point estimates are the deterministic paper-analogue iteration, summarised as the fraction of the 6 input pipelines returning $p < 0.05$.

**Genus-level differential abundance.** Counts are aggregated to genus, filtered to a minimum prevalence, robust-CLR transformed, and tested per genus by Kruskal–Wallis across the grouping factor with Benjamini–Hochberg FDR control at $\alpha = 0.05$ (compositional framing following Gloor et al. 2017). Two outputs are retained per iteration: the *number* of genera passing FDR, and the *identity* of that set, so that agreement between rules can be measured directly by Jaccard index rather than inferred from counts.

Note that the genus DA is not a single-$p$-value hypothesis test and therefore has no meaningful entry in the detection-rate matrix; the `genus_da_*` columns of Figure 20.1 are structurally zero and should be read as "not applicable", not as "never significant". The genus DA results are in §20.6–20.8.

---

### 20.3 Community tests under reduced contrast

![Detection rates across reduced-contrast scenarios](Figures/20_scenario_detection.png)

*Figure 20.1 — Detection rate (% of 1 200 iterations with $p < 0.05$) for each design rule across the five scenarios. Blank cells indicate tests not applicable to that scenario.*

Collapsing across the applicable tests within each scenario gives a composite detection score per rule — a crude but useful single number for "how much of the available signal does this design recover?"

**Table 20.1 — Composite mean detection (%) across applicable tests**

| Rule | Full | Forest only | Subpáramo only | DOM only | NV only |
|---|---|---|---|---|---|
| `a` (1 root × 1 PCR) | 61.6 | 60.8 | 37.6 | 52.8 | 39.7 |
| `b` (1 root × 2 PCRs, ≥2/2) | 60.5 | 58.2 | 35.1 | 54.4 | 44.0 |
| `a1` (2 roots × 1 PCR each) | 66.8 | 66.8 | 54.4 | 72.0 | 56.0 |
| `b1` (2 roots × 1 PCR, both-roots filter) | 62.0 | 63.7 | 38.3 | 46.5 | 42.6 |
| `c` (2 roots × 4 PCRs, ≥2/4 within-root) | 62.2 | 60.4 | 50.7 | 74.5 | 55.7 |
| `c2` (2 roots × 4 PCRs, ≥2/8 pooled) | 62.2 | 61.3 | 51.2 | 74.7 | 56.4 |
| **`d` (2 roots × 4 PCRs, no filter)** | **76.2** | **72.5** | **68.2** | 71.9 | **65.2** |
| `pool_1r_2p` | 64.2 | 62.5 | 47.0 | 58.4 | 44.5 |
| `pool_1r_3p` | 63.4 | 59.7 | 48.0 | 54.7 | 42.2 |
| `pool_1r_4p` | 60.3 | 56.3 | 46.2 | 48.1 | 39.7 |
| `pool_2r_2p` | 64.9 | 60.3 | 54.5 | 67.2 | 42.6 |
| `pool_2r_3p` | 54.5 | 44.6 | 39.1 | 37.5 | 37.0 |
| `lpr_2r_2p` | 68.3 | 66.4 | 59.4 | **74.0** | 59.8 |
| `lpr_2r_3p` | 66.3 | 63.0 | 61.5 | 70.3 | 54.4 |
| `lpr_2r_4p` | 63.8 | 59.4 | 59.1 | 59.4 | 44.5 |

**Table 20.2 — Rank of each rule within scenario (1 = best)**

| Rule | Full | Forest only | Subpáramo only | DOM only | NV only |
|---|---|---|---|---|---|
| `a` | 12 | 8 | 14 | 12 | 14 |
| `b` | 13 | 13 | 15 | 11 | 9 |
| `a1` | 3 | 2 | 6 | 4 | 4 |
| `b1` | 11 | 4 | 13 | 14 | 10 |
| `c` | 10 | 9 | 8 | 2 | 5 |
| `c2` | 9 | 7 | 7 | 1 | 3 |
| `d` | 1 | 1 | 1 | 5 | 1 |
| `pool_1r_2p` | 6 | 6 | 10 | 9 | 8 |
| `pool_1r_3p` | 8 | 11 | 9 | 10 | 12 |
| `pool_1r_4p` | 14 | 14 | 11 | 13 | 13 |
| `pool_2r_2p` | 5 | 10 | 5 | 7 | 11 |
| `pool_2r_3p` | 15 | 15 | 12 | 15 | 15 |
| `lpr_2r_2p` | 2 | 3 | 3 | 3 | 2 |
| `lpr_2r_3p` | 4 | 5 | 2 | 6 | 6 |
| `lpr_2r_4p` | 7 | 12 | 4 | 8 | 7 |

Four features of Table 20.2 matter for the paper's argument.

**The top and bottom of the ranking are stable.** `d` is rank 1 in four of five scenarios and rank 5 in the fifth. `lpr_2r_2p` never falls below rank 3. `pool_2r_3p` is rank 15 in four of five scenarios and rank 12 in the fifth. The designs we recommend and the designs we warn against are the same designs regardless of contrast strength — this is the single most important result in the section, because it is what licenses generalising the recommendations beyond Sangulo.

**Reducing contrast widens the spread rather than reordering it.** At full contrast the composite score runs 54.5–76.2 (a 21.7-point spread). Under `subparamo_only` it runs 35.1–68.2 (33.1 points) and under `nv_only` 37.0–65.2 (28.2 points). Weakening the signal does not scramble which designs are good; it increases the *penalty* for choosing a bad one. Design choice matters more, not less, as the ecological signal gets quieter — which is precisely the regime most studies operate in.

**The middle of the ranking is genuinely unstable.** `b1` moves from rank 4 (`forest_only`) to rank 14 (`dom_only`). `pool_2r_2p` moves from rank 5 to rank 11. `c` and `c2` move from ranks 9–10 at full contrast to ranks 1–2 under `dom_only`. Claims about fine distinctions among mid-tier rules should not be made from the full-contrast analysis alone.

**Site-constant scenarios reward different things than habitat-constant scenarios.** Under `dom_only` and `nv_only` — where habitat is the factor and site is fixed — the frequency-filtered rules `c` and `c2` rise sharply (ranks 2/1 and 5/3). Under the habitat-constant scenarios they sit mid-table. Frequency filtering removes low-prevalence noise that competes with a within-site habitat signal, but discards taxa that carry the between-site signal.

**Table 20.3 — Spearman rank correlation of composite score between scenarios**

| | Full | Forest only | Subpáramo only | DOM only | NV only |
|---|---|---|---|---|---|
| **Full** | 1.00 | 0.76 | 0.86 | 0.68 | 0.74 |
| **Forest only** | 0.76 | 1.00 | 0.51 | 0.53 | 0.72 |
| **Subpáramo only** | 0.86 | 0.51 | 1.00 | 0.71 | 0.71 |
| **DOM only** | 0.68 | 0.53 | 0.71 | 1.00 | 0.86 |
| **NV only** | 0.74 | 0.72 | 0.71 | 0.86 | 1.00 |

Correlations with the full contrast range from 0.68 to 0.86 — substantial but not near-unity. The highest off-diagonal correlation (0.86) is between `dom_only` and `nv_only`, the two independent single-site replicates, which is the internal consistency check: two disjoint subsets of the data that share a factor structure produce nearly the same design ranking. The lowest (0.51, `forest_only` vs `subparamo_only`) is between the two habitat-constant scenarios, which differ substantially in sample size (~20 vs ~15 plants) and in which sites are represented.

### 20.4 Where contrast reduction bites hardest: the elevation Mantel test

The Mantel test on community-distance versus elevation-distance is the most rare-taxon-dependent metric in the framework and the one on which the PCR-splitting penalty was strongest (Section 3, $\beta_{\text{pcrs}} = -0.028$). It is also the test that responds most dramatically to changing the contrast.

**Table 20.4 — Mantel (elevation) detection rate (%) by rule and scenario**

| Rule | Full | Forest only | Subpáramo only | DOM only | NV only |
|---|---|---|---|---|---|
| `a` | 16.2 | 44.3 | 8.9 | 14.9 | 4.5 |
| `b` | 13.7 | 35.0 | 4.8 | 19.1 | 8.8 |
| `a1` | 22.8 | 65.4 | 20.3 | 53.1 | 9.9 |
| `b1` | 13.6 | 57.1 | 9.3 | 21.7 | 4.7 |
| `c` | 6.6 | 41.1 | 9.2 | 68.8 | 6.2 |
| `c2` | 8.7 | 44.8 | 10.8 | 69.2 | 6.8 |
| **`d`** | **27.3** | **89.8** | **52.3** | **77.8** | 9.5 |
| `pool_1r_2p` | 12.3 | 47.8 | 10.8 | 23.8 | 4.2 |
| `pool_1r_3p` | 9.2 | 38.2 | 7.0 | 23.3 | 4.2 |
| `pool_1r_4p` | 7.2 | 30.7 | 5.2 | 22.9 | 4.3 |
| `pool_2r_2p` | 10.3 | 40.8 | 13.8 | 53.1 | 4.9 |
| `pool_2r_3p` | 4.8 | 23.7 | 5.1 | 28.7 | 3.3 |
| `lpr_2r_2p` | 18.6 | 65.1 | 32.1 | 69.0 | 7.0 |
| `lpr_2r_3p` | 10.2 | 51.9 | 40.2 | 65.1 | 6.0 |
| `lpr_2r_4p` | 9.8 | 38.8 | 35.5 | 57.2 | 9.5 |

The pattern is counter-intuitive on first reading: detection is *higher* in several reduced-contrast scenarios than at full contrast. This is not a power gain but a specification effect. At full contrast the elevation gradient is confounded with the habitat gradient, and habitat is by far the dominant axis of community turnover; the Mantel correlation on raw elevation distance is diluted by habitat-driven structure that is not monotonic in elevation. Holding habitat constant (`forest_only`) removes the confound and the elevation signal becomes cleanly detectable — `d` reaches 89.8 %. Holding site constant (`dom_only`) reduces elevation to a within-site three-level contrast that tracks habitat almost perfectly, and again detection rises.

The `nv_only` column is the exception: no rule exceeds 10 %. NV is the site where the elevation–community relationship is weakest, and it functions here as a negative control. Crucially, **no design rule manufactures a signal that isn't there** — the thin rules do not produce spuriously high detection under `nv_only`. Design choice governs sensitivity, not false-positive rate, which is the reassuring half of this section.

Across the four scenarios where elevation is detectable at all, the ordering is consistent: `d` first or near-first, `lpr_2r_*` next, `pool_*` and the single-PCR rules trailing, and `pool_2r_3p` last. The Section 3 conclusion that PCR splitting damages the elevation Mantel is reproduced in every scenario.

### 20.5 The `betadisper` inversion

One result reverses direction under reduced contrast and deserves flagging rather than burying. At full contrast, `d` detects habitat dispersion differences at 91.1 % — the highest of any rule. Under `dom_only` it detects them at 10.0 %, the *lowest* of any rule, and under `forest_only` its site-dispersion detection is 0.0 %.

This is a real property of the metric, not an artefact. `betadisper` tests homogeneity of within-group dispersion. Rules that retain all PCRs without filtering (`d`) produce richer, more even per-sample count vectors, which *reduces* within-group dispersion heterogeneity. At full contrast, genuine dispersion differences between habitats exceed that compression and `d` detects them. Within a single site, the dispersion differences are small, and `d`'s compression removes them entirely. `betadisper` results are therefore the one place in this framework where a high-information design is *less* likely to reject the null, and the direction depends on the contrast. Any recommendation about designs for dispersion-based hypotheses must be made scenario-specifically.

### 20.6 Genus-level differential abundance at full contrast

![Genus-level differential abundance across scenarios](Figures/20_genus_da_bars.png)

*Figure 20.2 — Number of genera passing BH-FDR at $\alpha = 0.05$ per design rule and scenario. Bars are the median over 1 200 stochastic iterations with IQR whiskers; diamonds are the point estimate (median across the 6 input pipelines).*

**Table 20.5 — Genus DA at full contrast, habitat and site**

Median and upper-quartile counts are over 1 200 stochastic iterations; "point" is the median across the 6 input pipelines of the deterministic paper-analogue iteration; "union" is the cumulative set of distinct genera declared significant at any point across iterations; "churn" is union ÷ median, i.e. how many distinct genera the design cycles through to produce a typical single-analysis result; "mean J" is the mean Jaccard index of that rule's significant-genus set against all other rules.

*Habitat:*

| Rule | Median | IQR upper | Point | Union | Churn | Mean J |
|---|---|---|---|---|---|---|
| `a` | 1.0 | 16 | 7.5 | 71 | 71.0 | 0.46 |
| `b` | 2.0 | 17 | 3.0 | 73 | 36.5 | 0.50 |
| `a1` | 2.0 | 19 | 7.5 | 73 | 36.5 | 0.54 |
| `b1` | 1.0 | 18 | 3.5 | 74 | 74.0 | 0.50 |
| `c` | 2.0 | 19 | 4.0 | 67 | 33.5 | 0.54 |
| `c2` | 2.0 | 20 | 3.0 | 63 | 31.5 | 0.51 |
| **`d`** | **3.5** | 17 | 6.0 | **52** | **14.9** | 0.47 |
| `pool_1r_2p` | 1.0 | 16 | 6.5 | 67 | 67.0 | 0.48 |
| `pool_1r_3p` | 1.0 | 14 | 4.5 | 61 | 61.0 | 0.48 |
| `pool_1r_4p` | 1.0 | 13 | 1.5 | 43 | 43.0 | 0.44 |
| `pool_2r_2p` | 2.0 | 16 | 5.5 | 42 | 21.0 | 0.52 |
| `pool_2r_3p` | 2.0 | 13 | 4.5 | 40 | 20.0 | 0.45 |
| `lpr_2r_2p` | 2.0 | 18 | 2.5 | 43 | 21.5 | 0.47 |
| **`lpr_2r_3p`** | 2.0 | 16 | 4.0 | **34** | **17.0** | 0.43 |
| `lpr_2r_4p` | 1.5 | 12 | 5.0 | 39 | 26.0 | 0.46 |

*Site:*

| Rule | Median | IQR upper | Point | Union | Churn | Mean J |
|---|---|---|---|---|---|---|
| `a` | 17.5 | 50.0 | 21.5 | 163 | 9.31 | 0.54 |
| `b` | 19.5 | 52.0 | 21.0 | 176 | 9.03 | 0.53 |
| `a1` | 19.5 | 50.3 | 26.5 | 179 | 9.18 | **0.61** |
| `b1` | 17.5 | 55.0 | 25.5 | **200** | 11.43 | 0.49 |
| `c` | 18.5 | 50.0 | 25.5 | 189 | 10.22 | 0.57 |
| `c2` | 21.0 | 50.0 | 25.5 | 183 | 8.71 | 0.57 |
| **`d`** | **23.5** | 50.0 | **27.0** | 179 | 7.62 | 0.56 |
| `pool_1r_2p` | 17.5 | 47.0 | 20.5 | 165 | 9.43 | 0.57 |
| `pool_1r_3p` | 14.5 | 45.0 | 18.5 | 158 | 10.90 | 0.56 |
| `pool_1r_4p` | 14.0 | 42.0 | 20.0 | 145 | 10.36 | 0.53 |
| `pool_2r_2p` | 18.0 | 44.0 | 22.5 | **133** | **7.39** | 0.56 |
| `pool_2r_3p` | 14.5 | 38.0 | 17.5 | 125 | 8.62 | 0.49 |
| `lpr_2r_2p` | 20.5 | 50.0 | 22.0 | 155 | 7.56 | 0.58 |
| `lpr_2r_3p` | 19.5 | 49.0 | 21.5 | 169 | 8.67 | 0.58 |
| `lpr_2r_4p` | 17.0 | 46.0 | 18.5 | 148 | 8.71 | 0.57 |

**The count comparison is nearly uninformative.** On the habitat contrast, median counts span 1.0–3.5 genera and every IQR spans 0 to 12–20. On the site contrast, medians span 14.0–23.5 with every IQR upper bound at 38–55. If the paper reported only "how many genera does each design recover", the honest conclusion would be that design choice barely matters for genus-level DA — the distributions overlap almost completely. `d` is highest on both contrasts (3.5 and 23.5) and `pool_1r_4p` / `pool_2r_3p` lowest, but the separation is small relative to iteration-to-iteration variance.

**The identity comparison is highly informative, and it points the other way.** The union column shows how many *distinct* genera each design ever flags. On the habitat contrast, the thin rules cycle through the largest sets: `b1` reaches 74 distinct genera while typically reporting 1, a churn of 74. `a` reaches 71 while typically reporting 1. By contrast `d` reaches 52 while typically reporting 3.5 (churn 14.9) and `lpr_2r_3p` reaches 34 while typically reporting 2 (churn 17.0).

Read that carefully, because it is the central finding of this section. A design with a high churn index is not finding more biology. It is finding a **different, largely arbitrary handful of genera on each realisation**. Two investigators running the same `b1` design on the same system would each report ~1–3 significant genera and would agree on almost none of them. The same two investigators running `d` or `lpr_2r_3p` would report a similar number and would substantially agree.

This is a failure mode that no count-based summary detects. It is invisible in Figure 20.2, where the bars for `b1` and `d` look comparable. It is only visible because the framework retained genus identities.

**Cross-rule agreement is modest for everyone.** Mean pairwise Jaccard sits at 0.43–0.54 (habitat) and 0.49–0.61 (site). Even the best-agreeing designs share only about half their significant-genus set with the average alternative design. Note that mean Jaccard does *not* separate the designs the way churn does — `d` has mean J of 0.47 on habitat, below `a1` at 0.54 — because Jaccard is computed between the pooled sets, and a rule that flags many genera can overlap broadly with everything while still being individually unstable. Churn and Jaccard are measuring different things and both are needed.

![Cross-rule Jaccard on significant-genus sets](Figures/20_genus_da_jaccard.png)

*Figure 20.3 — Pairwise Jaccard index on the significant-genus sets, by scenario and grouping factor.*

### 20.7 Genus DA under reduced contrast

The delicate test collapses under reduced contrast, and how it collapses is informative.

Under `forest_only` (site contrast, habitat held constant), median counts run 1–7 genera with `c2` and `d` highest at 7. Churn drops for the high-information rules (`c2` 8.1, `d` 9.9) and stays high for the thin ones (`b1` 59.0, `pool_1r_3p` 33.5). The full-contrast pattern is reproduced at lower absolute counts.

Under `subparamo_only`, `dom_only`, and `nv_only`, medians are 0–1 genera for essentially every rule. There is no genus-level differential abundance to detect within a single site, or across three subpáramo sites, at this sample size. The union columns are nonetheless revealing: under `subparamo_only`, `c` and `c2` accumulate 51 and 54 distinct genera respectively across iterations while their median is 1, and `a1` accumulates 50 while its median is 0. These rules are generating an essentially random significant-genus set on each iteration. The corresponding mean Jaccard values (0.11–0.23) confirm it — near-zero agreement.

**This is the false-positive-instability signature, and it is the one place in the whole framework where a thin design produces something worse than a null result.** In the community tests (§20.4), thin designs simply fail to detect; they do not fabricate. In genus-level DA under weak contrast, thin and frequency-filtered designs produce small, unstable, non-reproducible lists of "significant" genera that would be written up as findings.

### 20.8 What this means for per-PCR indexing

The framework can now give a properly conditional answer to the question raised in Section 0.4.

**For community-level hypothesis tests — PERMANOVA, dbRDA, Mantel, Hill-number comparisons — per-PCR indexing is not necessary.** This holds at full contrast (Sections 1–15) and, per §20.3–20.4, at every reduced contrast tested. `lpr_2r_2p` and `lpr_2r_3p` sit at ranks 2–3 across scenarios, within a few points of `d`, at a fraction of the indexing cost. Lab pooling preserves PCR stochasticity in the template; the among-sample distance structure does not care whether the pooling was physical or computational.

**For genus-level differential abundance, the conclusion is different, and it is not the conclusion one would predict.** The relevant comparison is not `d` versus `lpr_2r_4p` — those perform similarly (churn 14.9 vs 26.0 on habitat; 7.62 vs 8.71 on site). The relevant comparison is *total PCR and root effort* versus *thin effort*, irrespective of how the PCRs were indexed. `pool_2r_2p` — four PCRs across two roots, lab-pooled to a single library per plant, no per-PCR indexing at all — achieves the *lowest* churn on the site contrast (7.39) and the second-lowest union size (133). It is at least as stable as `d` on this delicate test, at a quarter of the library count.

So the count-fidelity objection does not resolve in favour of indexing. It resolves in favour of **effort**: what stabilises a differential-abundance result is sampling enough roots and enough PCRs per root, not distributing indices across them. The mechanism is that lab pooling of $k$ PCRs averages the stochastic amplification draw across $k$ realisations before sequencing, which is exactly what a per-sample count vector needs; splitting those $k$ PCRs into $k$ indexed libraries and then summing computationally achieves the same average but spends $k\times$ the library budget to do it.

The one caveat is that this framework tests DA on lab-pooled libraries whose composition was *simulated* from the indexed data. The simulation preserves the stochastic structure by construction (Section 0.2), so it cannot detect a bias introduced by physical pooling itself — differential pipetting error, or template-concentration differences between PCR products that a real pooling step would introduce and an in-silico pooling step would not. That is an empirical question this dataset can address directly, since both the indexed and the lab-pooled libraries exist, and it should be stated as a limitation rather than assumed away.

### 20.9 Summary

1. **Design rankings generalise.** Spearman correlation of composite detection score between the full contrast and each reduced contrast is 0.68–0.86; between the two independent single-site scenarios it is 0.86. `d` and `lpr_2r_2p` are top-3 in essentially every scenario; `pool_2r_3p` and `pool_1r_4p` are bottom-3 in essentially every scenario.

2. **Weaker contrast increases the cost of a bad design.** The spread in composite score widens from 21.7 points at full contrast to 28–33 points in the single-site scenarios. The recommendations matter more in the low-signal regime that most studies occupy.

3. **Mid-tier rules are not reliably ordered.** `b1`, `pool_2r_2p`, `c` and `c2` move by up to ten rank positions between scenarios. Fine distinctions among mid-tier designs should not be drawn from a single contrast.

4. **Design choice governs sensitivity, not false-positive rate, for community tests.** Under `nv_only`, where the elevation signal is genuinely weak, no rule exceeds 10 % detection. Thin designs fail to detect; they do not fabricate.

5. **Genus-level DA is where thin designs become actively misleading.** Counts alone show almost no difference between designs. Identity tracking shows that thin designs cycle through 3–5× more distinct genera to produce the same number of "findings" — a churn index of 71–74 for `a` and `b1` versus 15–17 for `d` and `lpr_2r_3p` on the habitat contrast. Under weak contrast the effect is starker still: `c`, `c2` and `a1` accumulate 50+ distinct genera at a median count of 0–1 under `subparamo_only`, with mean pairwise Jaccard of 0.11–0.23.

6. **Per-PCR indexing is not what rescues differential abundance — effort is.** `pool_2r_2p`, with no per-PCR indexing, gives the most stable significant-genus set on the site contrast (churn 7.39). The recommendation from Sections 1–15 — pool in the lab, spend the saved library budget on roots and plants — survives the delicate test.

7. **`betadisper` is the exception to every generalisation above.** Its direction of response to design richness reverses between full and single-site contrasts. Dispersion-based hypotheses require scenario-specific design advice.

---

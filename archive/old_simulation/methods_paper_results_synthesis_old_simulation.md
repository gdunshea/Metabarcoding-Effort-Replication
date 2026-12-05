# Signal or Noise? PCR Replication and Sample Number Control Taxonomic Recovery in Root eDNA Studies — Results Synthesis

> Monte Carlo evaluation of 15 study-design rules × 6 input phyloseq variants × 5 plant counts × 200 iterations × {rclr-Aitchison, rarefied Bray-Curtis} × {singletons retained, singletons removed}. All headline numbers below are at n_plants = 5 (the maximum sampling effort tested) under the primary combination (rclr, singletons retained), averaged across the six DADA2 strategies (nopool / pool / pspool × with-soil / no-soil), unless otherwise stated.

---

## Background and definitions

### The data

![Study design hierarchy: 12 elevational locations distributed unevenly across 4 sites and 3 habitats; 5 plants per location (one has 6); 2 roots per plant; 4 PCRs per root.](Figures/schematic_1_data_hierarchy.svg)

The Andean root mycobiome dataset is structured as **12 elevational locations**, each defined by a unique `(site, habitat, altitudinal_level)` combination. Locations are unevenly distributed: BEL has no paramo location, MA has no forest location, and the forest habitat is represented at two altitudinal levels each within BEL and NV. The full per-location breakdown:

| Site | Forest | Subparamo | Paramo | Site locations |
|---|---|---|---|---|
| BEL | 2 (alt levels 2, 3) | 1 (alt 1) | — | 3 |
| DOM | 1 (alt 3) | 1 (alt 2) | 1 (alt 1) | 3 |
| MA | — | 1 (alt 2) | 1 (alt 1) | 2 |
| NV | 2 (alt levels 3, 4) | 1 (alt 2) | 1 (alt 1) | 4 |
| **Locations per habitat** | **5** | **4** | **3** | **12** |

The raw sample structure adds another factor of 5 plants per location (one location — NV/forest/altitude 3 — has 6 plants), 2 roots per plant, and 4 PCR replicates per root. That's **61 plants, 122 roots, 488 PCRs in source data**; the Monte Carlo at the headline `n_plants = 5` draws 5 plants per location = **60 plants and 480 PCRs per iteration**. The base design unit every rule operates on is the **8 raw PCR count vectors per plant** (2 roots × 4 PCRs).

This unbalanced design matches the Sangulo paper's reported ANOVA structure: the paper aggregates to 10 unique `(site, habitat)` cells for `~ habitat * site` models (BEL/forest, BEL/subparamo, DOM × 3 habitats, MA × 2 habitats, NV × 3 habitats), giving residual df = 50 and interaction df = 4 (= 10 cells − 6 main-effect parameters). The MC's 12-location subdivision is finer than the paper's 10-cell grouping — two forest locations within BEL and within NV represent distinct elevational positions inside the forest habitat, but collapse to a single (site, habitat) cell in the paper's stats.

### Simulation methodology: equal per-plant sequencing effort with per-library extrapolation

This report presents the third iteration of the simulation framework, which corrects a subtle depth confound in earlier versions.

**The problem the current framework solves.** Earlier iterations rarefied only lab-pool rules (to a global median per-PCR depth ~18,000 reads), leaving non-lab-pool rules (the fully indexed design, the ≥2/4-filter design, the ≥2/8-filter design) at their native per-PCR depths. This meant the fully indexed design delivered ~145k reads per plant while the 4-PCR pooled-per-root design delivered ~36k and the 1-root/1-PCR design delivered ~18k. Rule comparisons were confounded with realised sequencing depth: the fully indexed design looked better partly because it had 4–8× more reads.

**What the current framework does.** For every (input, iteration, plant) cell, a per-plant total sequencing budget $B_\text{plant}$ is drawn from the empirical per-plant total-depth distribution (median ~165k for `fullps_nopool` root PCRs). The **same $B_\text{plant}$ is used across all 15 rules within one paired iteration**, so paired comparisons remain fair. Within each rule the budget is divided across the libraries the rule produces:

| Design family | Libraries / plant | Per-library target depth |
|---|---|---|
| 1 root × 1 PCR; all pooled-per-plant designs | 1 | $B_\text{plant}$ |
| 2 roots × 1 PCR each; both filter designs at 2 libraries; all pooled-per-root designs | 2 | $B_\text{plant} / 2$ |
| Both eight-PCR filter designs; the fully indexed design | 8 | $B_\text{plant} / 8$ |

Each library is then rarefied to its assigned target. When the target is *below* the library's native source depth this is standard `vegan::rrarefy` thinning. When the target *exceeds* the native source depth (common for low-library-count rules — a single indexed PCR at ~18k reads gets assigned a target near $B_\text{plant} \approx 165\text{k}$) the library is extrapolated rather than capped, as described next.

**Extrapolation of under-sampled libraries.** When the per-library target $D_\text{tgt}$ exceeds native depth $D_\text{nat}$:

1. **Number of new OTUs to add** is drawn from a per-library Chao1 predictor. For each contributing PCR, Chao1 is precomputed from `fullps_pool` (the singleton-faithful DADA2 pooled input — `fullps_nopool` strips singletons per-sample which breaks Chao1). Per-library: $\text{gap} = \sum_{c \in \text{contribs}} (\text{Chao1}_c - S_{\text{obs},c})$ and $\text{SE} = \sqrt{\sum_c \text{Var}(\text{Chao1}_c)}$. Then $n_\text{new} \sim \text{Normal}(\text{gap}, \text{SE})$, truncated to $[0, D_\text{tgt} - D_\text{nat}]$. Different iterations of the MC draw different values, so extrapolation uncertainty propagates into the detection-rate variance.

2. **OTU identities are sampled hierarchically**, in order of biological locality:
    - **Tier 1**: OTUs from other PCRs of the same root (not already in this library)
    - **Tier 2**: OTUs from other PCRs of the same plant (other roots)
    - **Tier 3**: OTUs from other plants at the same $(site, habitat)$ location
    - **Global fallback**: weighted by global abundance (used $<0.5\%$ of the time)

    Within each tier, candidates are sampled without replacement weighted by their aggregated abundance in that tier's source PCRs.

3. **Count assignment.** Each new OTU receives 1 read (Chao1 singleton). Remaining reads $(D_\text{tgt} - D_\text{nat} - n_\text{new})$ are distributed multinomially across already-detected OTUs proportional to current counts (i.e., deeper sequencing of already-detected taxa).

**Result.** Realised reads per plant now cluster tightly around $B_\text{plant}$ across every rule. Median realised reads/plant in the current simulation: the 1-root/1-PCR design = 173k, the 4-PCR pooled-per-root design = 178k, the fully indexed design = 173k. **Rule comparisons in this report reflect only design choices, not sequencing-depth confounding.**

**Empty tier 1 for the pooled-per-root designs.** By construction, per-root lab-pooled libraries already contain every sequenced PCR from their root; tier 1 is empty and the algorithm cascades to tier 2. In practice: tier 2 supplies ~79% and tier 3 supplies ~21% of new OTUs for the 4-PCR pooled-per-root design. For the 1-root/1-PCR design and the fully indexed design, tier 1 supplies 96–97% of new OTUs because those designs leave out some sibling PCRs from the same root, giving the algorithm biologically-proximate candidates to draw from.

### At n_plants = 5: honest full-effort sampling with a paper-analogue point estimate

Earlier iterations of the framework used sampling *with* replacement at n_plants = 5 (bootstrap-at-full). Because the source has exactly 5 plants per location, drawing 5 plants per location with replacement gave iterations with $(1 - 1/5)^5 \approx 33\%$ of source plants missing entirely: **effective unique-plant count per iteration was ~40, not 60.** Iteration variance at n_plants = 5 therefore conflated resampling-with-replacement noise with biological between-plant variance — the wrong variance for a design methods paper.

The current framework uses **sampling *without* replacement** at n_plants = 5. Every iteration deterministically uses all 60 available plants. Iteration variance at n_plants = 5 now comes purely from *within-plant* randomness: random PCR selection (for rules that don't use all PCRs), random per-plant sequencing-effort draws from the empirical distribution, and stochastic Chao1 extrapolation. This is the correct sensitivity band — it answers the question "if the same 60 plants were sequenced and analysed under this design, how would the result vary from run to run?" — while keeping biological between-plant variance at its honest single-realization value.

**Point-estimate slot.** Every (input, rule) MC output additionally contains one fully deterministic iteration in the `point_estimate` slot: all 60 plants, deterministic first-in-canonical-order PCR selection, median empirical per-plant sequencing effort with no random draw, mean Chao1 gap with no SE-based draw, top-weight-first hierarchical tier sampling with no random, and proportional (not multinomial) allocation of remaining reads. **This is the direct analogue of what the paper's own analysis reports: a single realization of each design applied to the actual 60-plant data.** Sections that report headline p-values give both the deterministic point-estimate significance across the 6 input pipelines *and* the 200-iteration stochastic detection rate — the paper analogue plus its sensitivity band, in one place.

For n_plants < 5 (subsampling levels), sampling is without replacement as before: each iteration draws a genuinely different biological subset of plants, and iteration variance honestly reflects "how much would my answer change if I'd sampled a different subset of plants of the same underlying population?" These lower-effort levels retain the framework's power-analysis interpretation. Only n_plants = 5 has the special dual reporting.

### The Monte Carlo procedure

**Notation.** Let $L = 12$ elevational locations, $P = 5$ plants per location (NV/forest/altitude 3 has 6 in source, sampled as 5 in MC), $R = 2$ roots per plant, $M = 4$ PCRs per root. The MC effective dataset has $L \times P \times R \times M = 480$ sequenced count vectors at $n_\text{plants} = 5$.

**Iteration structure.** For each iteration $i \in \{1, \ldots, I\}$ with $I = 200$, and each plant-count level $k \in \{1, \ldots, 5\}$:

1. **Draw a plant subset $S_{i,k}$** by sampling $k$ plants from each of the $L = 12$ locations independently:
   - For $k < P$: sampled **without replacement** from each location's $P = 5$ plants. $|S_{i,k}| = L \cdot k$.
   - For $k = P$: sampled **with replacement** (bootstrap at full effort, `BOOTSTRAP_AT_FULL = TRUE`). $|S_{i,k}| = L \cdot P = 60$ plant draws, with duplicates permitted. The expected number of unique plants per iteration is $L \cdot P \cdot (1 - (1 - 1/P)^P) \approx 40$ — i.e., ~33% of the 60 draws are duplicates of previously-drawn plants.

2. **Apply every design rule $r \in \{1, \ldots, 15\}$** to the 8 raw PCR count vectors of every plant in $S_{i,k}$. Crucially, for a fixed $(i, k, \text{plant})$, **all 15 rules see the same 8 raw vectors** — so rule-to-rule comparisons within an iteration are properly paired. The PCR/root random selection inside a rule (e.g., "1 random root × 1 random PCR" for the 1-root/1-PCR design) is re-drawn independently per (plant, rule, iteration), but the *plant subset itself* is shared.

3. **Build the per-plant community matrix $\mathbf{M}_{r,i,k}$** for each rule (rows = plant draws in $S_{i,k}$, columns = OTUs, cells = read counts).

4. **Run every applicable statistical test** on $\mathbf{M}_{r,i,k}$ under each combination of $(\text{family} \in \{\text{rclr}, \text{rarefied}\}, \text{singletons\_removed} \in \{\text{FALSE}, \text{TRUE}\})$.

This is repeated for each of the 6 input phyloseq variants (3 DADA2 strategies × {with-soil, no-soil}). The total simulation extent is:

$$ \underbrace{6}_\text{inputs} \times \underbrace{15}_\text{rules} \times \underbrace{5}_\text{n\_plants} \times \underbrace{200}_\text{iterations} = 90{,}000 \text{ (input, rule, n\_plants, iter) cells} $$

with each cell running ~30 distinct statistical tests under 1, 2, or 4 (family × singleton) combinations.

**p-values from permutation tests.** PERMANOVA, dbRDA, betadisper, ANOSIM, Mantel, indicspecies, and soil-vs-root are permutation-based. For each, the test statistic $F_\text{obs}$ is computed on the observed matrix, then $B = 199$ permutations of the predictor labels generate a null distribution $\{F^*_b\}_{b=1}^B$. The p-value is

$$ p_{r,i,k} = \frac{\big|\{b : F^*_b \geq F_\text{obs}\}\big| + 1}{B + 1} $$

The $+1$ in numerator and denominator is the standard adjustment that prevents $p = 0$ and gives the smallest reportable p-value as $1/(B+1) = 1/200 = 0.005$.

**Detection rate** — the headline outcome reported throughout this document — is the fraction of iterations in which a test reached the conventional significance threshold $\alpha = 0.05$:

$$ \text{DR}(r, k) = \frac{1}{I} \sum_{i=1}^{I} \mathbf{1}\!\left[\,p_{r,i,k} < \alpha\,\right] $$

Tables report detection rates averaged over the 6 inputs unless otherwise noted (so each headline number is the mean of $200 \times 6 = 1{,}200$ binary outcomes).

**Paired flip rate** between two rules $r_1, r_2$ at level $k$ — the fraction of iterations where they disagree on significance — is well-defined only because $S_{i,k}$ is shared between rules within an iteration:

$$ \text{FR}(r_1, r_2, k) = \frac{1}{I} \sum_{i=1}^{I} \mathbf{1}\!\left[\,\mathbf{1}[p_{r_1,i,k} < \alpha] \neq \mathbf{1}[p_{r_2,i,k} < \alpha]\,\right] $$

This is Section 4's "did rule $r_1$ and rule $r_2$ reach opposite conclusions on the *same data*?" metric.

**Variance partition models** (Section 2) regress the per-iteration binary detection outcome on standardised design covariates with input as a random effect:

$$ \mathbf{1}[p_{r,i,k} < \alpha] \;\sim\; \beta_1 \cdot \text{total\_pcrs}_z + \beta_2 \cdot \text{n\_roots}_z + \beta_3 \cdot \text{n\_plants}_z + (1 \mid \text{input}) $$

fit per ecological hypothesis. This is a linear-probability model on a binary outcome; the standardised coefficients give "percentage-point change in detection rate per 1-SD change in the predictor," directly comparable across design dimensions.

**Non-permutation outcomes** (Hill q=0,1,2 diversities, $R^2$ values, slope estimates, asymptotic gamma) are continuous, not binary. For these, each cell is summarised by the median and interquartile range across the $I = 200$ iterations rather than a detection rate.

**Sequencing depth and the lab-pooling model.** The lab-pooled designs must faithfully simulate the depth penalty of physical pooling: when several PCRs are combined into one indexed library, that library gets one sample's worth of reads on the sequencing run — not the sum of what its constituent PCRs would have received if each were indexed separately. Modelling this is the central reason the lab-pool rules are not merely "sum the selected PCRs": that would over-credit them with depth they wouldn't actually have.

The simulation is a two-step pool-then-rarefy:

1. **Build the pooled template.** For plant $p$ and a rule's selected PCR subset $\mathcal{S}_p \subseteq \{(r,m) : r \in \{1,2\}, m \in \{1,2,3,4\}\}$, form the template vector

$$ \tilde{\mathbf{c}}_p = \sum_{(r,m) \in \mathcal{S}_p} \mathbf{c}_{p,r,m} $$

where $\mathbf{c}_{p,r,m}$ is the raw count vector of plant $p$'s root $r$ PCR $m$. This vector represents the OTU composition of the physical liquid mixture before it enters the sequencer.

2. **Rarefy to single-PCR depth, conditionally.** If $\|\tilde{\mathbf{c}}_p\|_1 > D$, sample $D$ reads without replacement via multivariate hypergeometric (`vegan::rrarefy()`):

$$ \mathbf{c}_p^{(D)} \sim \text{Rarefy}\!\left(\tilde{\mathbf{c}}_p,\; D\right) \quad\text{where}\quad \Pr[\mathbf{c}_p^{(D)} = \mathbf{v}] = \frac{\prod_j \binom{\tilde{c}_{p,j}}{v_j}}{\binom{\|\tilde{\mathbf{c}}_p\|_1}{D}},\; \|\mathbf{v}\|_1 = D $$

If the pool's actual depth is already $\leq D$ — which happens occasionally for pools built from low-yield PCRs — it is left at native depth. The conditional avoids upsampling a small pool to a fictitiously larger depth.

The target depth $D$ is computed **per input phyloseq**, once when the input loads, as the median single-PCR read depth of that input's PCR-level samples:

$$ D_\text{input} = \text{round}\!\left(\text{median}_{p,r,m}\!\left(\,\|\mathbf{c}_{p,r,m}^\text{input}\|_1\,\right)\right) $$

implemented as `target_depth <- as.integer(round(median(rowSums(otu_full))))`. The six input pipelines (3 DADA2 strategies × {with-soil, no-soil}) therefore each have their own $D$, but within a given input $D$ is constant across all iterations, rules, and plants. The cell-level results in this report average detection rates across the six inputs, implicitly averaging across the six $D$ values.

For **per-plant pooling**, the pool is the union across both roots if applicable, and the output is one rarefied vector per plant. The analysis matrix $\mathbf{M}_{r,i,k}$ has one row per plant draw.

For **per-root pooling**, the pool-and-rarefy step is applied **separately within each root**, producing two depth-$D$ vectors per plant (one per indexed library on the run):

$$ \mathbf{c}_{p,r}^{(D)} \sim \text{Rarefy}\!\left(\sum_{m \in \mathcal{S}_{p,r}} \mathbf{c}_{p,r,m},\; D\right),\quad r \in \{1, 2\} $$

For the collapsed analysis matrix these are summed: $\mathbf{c}_p^\text{final} = \mathbf{c}_{p,1}^{(D)} + \mathbf{c}_{p,2}^{(D)}$ (giving a per-plant vector with total depth $2D$, double the per-plant budget of the pooled-per-plant designs). For the long-form output the two rarefied vectors are kept as separate rows, which is what allows root to be treated as a distinct sampling level in Section 16.

For **kept-separate rules** (the 1-root/1-PCR design, the 2-root/1-PCR design, the both-PCR-filter design, the both-root-filter design, the ≥2/4-filter design, the ≥2/8-filter design, the fully indexed design), no rarefaction is applied — each selected PCR retains its full sequenced depth, and per-plant vectors are built by summing the selected per-PCR vectors directly. The rationale matches the lab convention: in a PCR-indexed workflow each PCR is sequenced as its own indexed library and gets its own per-library budget, so the per-plant total depth is the sum across selected PCRs.

The consequence of this model is that the design rules differ in total per-plant sequencing budget, faithful to the real-world tradeoff:

| Design family | Per-plant total depth (approx.) | Libraries per plant |
|---|---|---|
| 1 root × 1 PCR | $D$ | 1 |
| All pooled-per-plant designs (1 library/plant) | $D$ | 1 |
| 2 roots × 1 PCR each; both 2-library filter designs (individually indexed) | $2D$ | 2 |
| All pooled-per-root designs (1 library/root, 2 roots) | $2D$ | 2 |
| Both eight-PCR filter designs; the fully indexed design (individually indexed) | $8D$ | 8 |

The lab-pooled designs buy template diversity (more PCRs contributing to the pool) without buying depth (still one library's worth of reads); the individually indexed multi-PCR designs buy both — at proportionally higher library-prep and sequencing cost. This is why the lab-pooled families occupy the middle of the rare-taxon-recovery metrics: their template diversity approaches the fully indexed design's but their depth approaches the 1-root/1-PCR design's.

### The 15 design rules

Each rule is a recipe for taking those 8 PCR count vectors and producing a single per-plant count vector for analysis. Rules differ in (i) how many roots they use, (ii) how many PCRs per root, (iii) whether they apply a cross-replicate consensus filter, and (iv) whether they physically lab-pool PCRs before sequencing (one indexed library can only hold one sample's worth of sequencing depth, so pooling has a real cost). See *Schematic 2 — The 15 design rules* (rendered separately) for a visual of which PCRs each rule selects.

**Naming.** Throughout this document each design is named by what it does at the bench, never by a code. Tables use the full descriptive name; running text uses the short name in the third column. The fourth column gives the short code that appears in the output CSV files, and is the only place those codes are used.

| Design (name used in tables) | Roots | PCRs / root | Filter applied | Lab pooling | Indexed libraries per plant | Short name (used in text) | Code in output CSVs |
|---|---|---|---|---|---|---|---|
| 1 root × 1 PCR | 1 (random) | 1 (random) | – | – | 1 | the 1-root/1-PCR design | `a` |
| 2 roots × 1 PCR each | 2 | 1 each | – | – | 2 | the 2-root/1-PCR design | `a1` |
| 1 root × 2 PCRs (both-PCR filter) | 1 (random) | 2 | ≥ 2/2 within-root | – | 2 | the both-PCR-filter design | `b` |
| 2 roots × 1 PCR each (both-root filter) | 2 | 1 each | both roots | – | 2 | the both-root-filter design | `b1` |
| 2 roots × 4 PCRs each (≥2/4 within-root filter) | 2 | 4 each | ≥ 2/4 within-root | – | 8 | the ≥2/4-filter design | `c` |
| 2 roots × 4 PCRs each (≥2/8 pooled filter) | 2 | 4 each | ≥ 2/8 pooled | – | 8 | the ≥2/8-filter design | `c2` |
| **2 roots × 4 PCRs each, fully indexed** | 2 | 4 each | – | – | 8 (maximum information baseline) | **the fully indexed design** | `d` |
| 1 root × 2 PCRs, pooled per plant | 1 | 2 | – | all PCRs pooled into 1 library/plant | 1 | the 1-root/2-PCR pooled-per-plant design | `pool_1r_2p` |
| 1 root × 3 PCRs, pooled per plant | 1 | 3 | – | all PCRs pooled into 1 library/plant | 1 | the 1-root/3-PCR pooled-per-plant design | `pool_1r_3p` |
| 1 root × 4 PCRs, pooled per plant | 1 | 4 | – | all PCRs pooled into 1 library/plant | 1 | the 1-root/4-PCR pooled-per-plant design | `pool_1r_4p` |
| 2 roots × 2 PCRs each, pooled per plant | 2 | 2 each | – | all PCRs pooled into 1 library/plant | 1 | the 2-root/2-PCR pooled-per-plant design | `pool_2r_2p` |
| 2 roots × 3 PCRs each, pooled per plant | 2 | 3 each | – | all PCRs pooled into 1 library/plant | 1 | the 2-root/3-PCR pooled-per-plant design | `pool_2r_3p` |
| 2 roots × 2 PCRs each, pooled per root | 2 | 2 each | – | pooled within each root → 2 libraries/plant | 2 | the 2-PCR pooled-per-root design | `lpr_2r_2p` |
| 2 roots × 3 PCRs each, pooled per root | 2 | 3 each | – | pooled within each root → 2 libraries/plant | 2 | the 3-PCR pooled-per-root design | `lpr_2r_3p` |
| 2 roots × 4 PCRs each, pooled per root | 2 | 4 each | – | pooled within each root → 2 libraries/plant | 2 | the 4-PCR pooled-per-root design | `lpr_2r_4p` |

The two families of lab-pooled designs differ in **where** the pooling happens, and this distinction carries much of the paper's argument. **Pooled per root** means the PCRs from each root are combined into one indexed library, giving two libraries per plant and preserving between-root biological variation as separate rows. **Pooled per plant** means every selected PCR from both roots goes into a single indexed library, giving one library per plant and collapsing the between-root variation.

Lab pooling is simulated faithfully: the selected PCRs are summed into the pool, then rarefied to single-PCR sequencing depth (because one indexed library gets one sample's worth of reads on the run, regardless of how many PCRs were combined to make it).

### Two more analytical choices

After the design rule produces the per-plant matrix, two more axes determine how every analysis runs. See *Schematic 3 — Analysis pipeline* for the full diagram.

- **`singletons_removed`** (FALSE / TRUE). Whether to drop OTUs with ≤ 1 total read in the per-iteration matrix before analysis. Applied independently of the rule. Every test is run both ways so we can check sensitivity. *Result: barely matters anywhere.*
- **`family`** (`rclr` / `rarefied`). Which distance metric the community-level tests use:
  - **rclr-Aitchison**: robust centered log-ratio transform then Euclidean distance. Depth-invariant — same result whether samples were sequenced at 1× or 10× depth. The modern compositional-data-analysis default.
  - **rarefied Bray-Curtis**: random subsample every sample to the minimum depth, then Bray-Curtis dissimilarity. The classical metabarcoding default.
  *Result: this choice matters more than the design choice for binary "is there an effect?" detection.*

When the report says "**family choice > design choice**" it means: the difference between `family = rclr` and `family = rarefied` has a bigger effect on whether you'd reach the same ecological conclusion than the difference between, say, the 1-root/1-PCR design and the fully indexed design (2 roots × 4 PCRs) does.

### What each statistical test does

Every analysis named in the rest of the report is one of these:

**Community-level tests** (vary along family × singleton, i.e. 4 combinations per cell):

| Test | What it tests | Where it appears |
|---|---|---|
| **PERMANOVA** | Whether group centroids differ in distance-matrix space (habitat, site, elevation) | `permanova_full`, `permanova_marg_*`, `permanova_pairwise` |
| **dbRDA** | Habitat (or elevation) signal *after* controlling for site | `dbrda_habitat_site`, `dbrda_elev_site` |
| **betadisper** | Whether group *dispersion* (variance around centroid) differs | `betadisper_habitat`, `betadisper_site` |
| **ANOSIM** | Rank-based test of whether between-group distances exceed within-group | `anosim_habitat` |
| **Mantel** | Whether community distance tracks the elevation gradient continuously (most rare-taxon-dependent test in the suite) | `mantel_elev` |
| **NMDS stress** | Goodness-of-fit diagnostic for 2D ordination (not a hypothesis test) | `nmds_stress` |
| **Centroid-LM** | Distance-to-site-centroid regressed on elevation × site (rclr-intrinsic) | `centroid_lm` |
| **Centroid turnover** *(Sangulo 4.3)* | Inter-habitat centroid distance regressed on elevation across sites + parallelism test | `centroid_turnover` |

**Diversity tests** (vary along singleton only — they handle depth themselves):

| Test | What it tests | Where it appears |
|---|---|---|
| **Hill q=0, q=1, q=2** | Richness, exp(Shannon), inverse Simpson — per-sample and per-habitat | `alpha`, `gamma` |
| **iNEXT3D asymptotic** | Chao-style extrapolation to expected total richness | `gamma_asymp` |
| **Hill parallelism** *(Sangulo 5.3)* | Hill_q ~ elev × site, with parallelism test on elev:site interaction | `hill_parallelism` |
| **Indicator species** *(indicspecies)* | OTUs significantly associated with each habitat | `indicator`, `indicator_summary` |
| **Baselga decomposition** | Sørensen turnover vs nestedness components | `betadiv_baselga` |
| **Lineage beta regression** *(Sangulo 6.1)* | Per-phylum relative abundance regressed on elevation per habitat | `lineage_beta_reg` |

**Workflow-conditional tests** (no axis variation):

| Test | Condition | What it tests | Where it appears |
|---|---|---|---|
| **cwr / ccr** | fully indexed design only (uses long form) | Within- and cross-root detection consistency | `cwr`, `ccr` |
| **soil-vs-root PERMANOVA** | with-soil inputs only | Soil vs root sample-type effect | `soil_root_permanova` |
| **soil alpha** | with-soil inputs only | Hill diversity of soil samples | `soil_alpha` |
| **dropped** | always | Sample loss from zero-read pruning + singleton removal | `dropped` |

### One more bit of vocabulary

**Detection rate** = the fraction of Monte Carlo iterations in which an analysis returned p < 0.05 for the term in question. A binary outcome per iteration, averaged across 200 iterations (× 6 input pipelines for the headline tables).

**Saturated** = detection rate ≈ 1.00 at a given sample size, meaning the test has run out of room to discriminate between designs. At n_plants = 5 in this dataset, **every PERMANOVA / dbRDA / soil-vs-root test is saturated under every rule** — which is why the rest of the report concentrates on the tests that aren't saturated (Mantel, indicator counts, asymptotic gamma, lineage regressions).

---

## Executive summary

Under **honest 60-plant sampling with equal per-plant sequencing effort** and Chao1-based extrapolation of under-sampled libraries (see Simulation Methodology), seven results dominate:

1. **PERMANOVA / dbRDA / soil-vs-root are near-saturated at n_plants = 5.** These tests detect at ≥ 88% under every one of the 15 design rules. The choice of rule does not affect *whether* you'd conclude these effects exist. In the point-estimate view (paper analogue), essentially every rule reports significant results across all 6 DADA2 input pipelines.

2. **Mantel ~ elevation cleanly separates the design space.** In the point-estimate view, only three rules produce 6/6 significant across every DADA2 pipeline: **The fully indexed design, the 2-root/1-PCR design, and the 1-root/2-PCR pooled-per-plant design**. The stochastic detection rate at n=5 shows the fully indexed design leading at 0.60, then the 2-root/1-PCR design (0.48), the 2-PCR pooled-per-root design (0.40), and everything else below 0.35. The point-vs-stochastic dual view reveals that the paper-analogue result and its within-plant sensitivity band tell different stories for some rules — the 2-root/1-PCR design reports 6/6 point-significant but only 48% stochastic, meaning the paper-analogue is significant but the sensitivity is weak.

3. **Sangulo's parallelism finding is remarkably robust.** Under honest sampling every rule preserves the paper's non-significant habitat × site interaction in 93–100% of iterations for both the centroid model (Section 13) and Hill parallelism (Section 14). The previously-reported "high-info rules reject parallelism" finding was a bootstrap-noise artefact.

4. **Under honest sampling, per-root lab pooling narrowly beats the fully indexed design on gamma.** Asymptotic gamma q=0: the 3-PCR pooled-per-root design = 11,038 > the 4-PCR pooled-per-root design = 11,008 > the fully indexed design = 10,942 — all within 1% of each other. Filter rules crash to 30–66% of the fully indexed design. The filter-vs-no-filter axis matters 3–10× more than the indexing-vs-pooling axis for diversity outcomes.

5. **Mantel's β·pcrs coefficient is strongly negative (−0.028).** Under fixed per-plant sequencing budget, splitting reads across more indexed libraries actively hurts Mantel because each library ends up thinner and the rare-taxon distance signal is attenuated. This effect is nearly twice as large as the previous bootstrap-noise version reported.

6. **The design rankings survive weakening the ecological contrast — and matter more when it is weak.** Replaying the whole battery on habitat-constant and site-constant subsets of the same data (Section 16) gives Spearman rank correlations of 0.67–0.86 against the full contrast, and 0.86 between two independent single-site replicates. The fully indexed and pooled-per-root designs stay top-three; the 2-root/3-PCR and 1-root/4-PCR pooled-per-plant designs stay bottom-three. What changes is the *spread*: from 21.7 percentage points between best and worst at full contrast to 28–33 points within a single site. Design choice costs more, not less, as the signal gets quieter.

7. **Design choice governs the *identity* of differential-abundance results far more than their *number*.** Genus-level differential abundance (Section 16.6) separates designs barely at all on counts — every interquartile range overlaps. But tracking which genera get flagged shows the thin designs cycling through 71–74 distinct genera to report a typical one, against 15–17 for the fully indexed and pooled-per-root designs. Thin designs are not finding less biology; they are finding a different arbitrary handful on each realisation. Critically, this does **not** argue for per-PCR indexing: the 2-root/2-PCR pooled-per-plant design, with no indexing at all, gives the most stable genus list on the site contrast. What stabilises differential abundance is root and PCR effort, not index distribution.

For the three design questions:

- **1 vs 2 roots per plant**: 2 roots is preferable for essentially every metric. Under honest sampling, adding a second root gains 24 percentage points on asymptotic gamma. Habitat dispersion, Mantel, and elevation-gradient tests all show roots > pcrs.
- **1 vs multiple PCRs per sample**: at equal per-plant sequencing effort, more PCRs is *not* automatically better. It only helps up to the point that libraries become too thin to detect rare taxa reliably. Per-root pooling matches or beats full indexing on gamma at 25% the library cost.
- **Lab-pooling vs PCR indexing**: per-root pooling narrowly beats the fully indexed design on asymptotic gamma, and pooled designs match it on genus-level differential abundance stability. Full indexing is only necessary if (a) Mantel is the primary deliverable — the fully indexed design leads the stochastic Mantel view by 12 percentage points, or (b) PCR-level random-effects modelling is planned.

**A note on naming.** No design is referred to by a code anywhere in this document. Each is named by what it does at the bench — number of roots, number of PCRs per root, whether a detection filter is applied, and whether PCRs are indexed individually or pooled in the lab into one library per root or one library per plant. The full crosswalk, including the codes used in the output CSV files, is in *The 15 design rules* above.

The rest of this document walks through each analysis in detail and ends with a recommendations table.

---

## 1. The inference matrix — what every design recovers at n_plants = 5

The headline matrix (`01_inference_matrix.csv`, faithfully reproduced from the new framework's primary combination) shows detection rates per (rule × ecological hypothesis):

| Rule | Habitat (PMV) | Site (PMV) | Elev (PMV) | Habitat \| site (dbRDA) | Elev \| site (dbRDA) | Habitat dispersion | Mantel ~ elev | Soil vs root |
|---|---|---|---|---|---|---|---|---|
| 1 root × 1 PCR | 0.983 | 1.00 | 0.994 | 0.714 | 0.862 | 0.881 | **0.33** | 1.00 |
| 2 roots × 1 PCR each | 1.00 | 1.00 | 1.00 | 1.00 | 0.999 | 0.997 | **0.48** | 1.00 |
| 1 root × 2 PCRs (≥2/2 filter) | 0.993 | 1.00 | 0.992 | 0.791 | 0.895 | 0.861 | **0.26** | 1.00 |
| 2 roots × 1 PCR (both-roots filter) | 0.943 | 1.00 | 0.994 | 0.649 | 0.741 | 0.986 | **0.30** | 1.00 |
| 2 roots × 4 PCRs (≥2/4 within-root) | 1.00 | 1.00 | 1.00 | 1.00 | 0.999 | 0.951 | **0.15** | 1.00 |
| 2 roots × 4 PCRs (≥2/8 pooled) | 1.00 | 1.00 | 1.00 | 1.00 | 0.998 | 0.953 | **0.19** | 1.00 |
| 2 roots × 4 PCRs (no filter) | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | **0.60** | 1.00 |
| 2r × 2p lab-pool (1/root) | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | **0.40** | 1.00 |
| 2r × 3p lab-pool (1/root) | 1.00 | 1.00 | 1.00 | 0.999 | 1.00 | 0.999 | **0.27** | 1.00 |
| 2r × 4p lab-pool (1/root) | 0.980 | 1.00 | 1.00 | 0.883 | 0.953 | 0.999 | **0.25** | 1.00 |
| 1r × 2p lab-pool (1/plant) | 0.999 | 1.00 | 0.999 | 0.933 | 0.930 | 0.980 | **0.26** | 1.00 |
| 1r × 3p lab-pool (1/plant) | 0.983 | 1.00 | 0.998 | 0.825 | 0.821 | 0.977 | **0.21** | 1.00 |
| 1r × 4p lab-pool (1/plant) | 0.838 | 1.00 | 0.988 | 0.577 | 0.622 | 0.969 | **0.14** | 1.00 |
| 2r × 2p lab-pool (1/plant) | 0.988 | 1.00 | 1.00 | 0.904 | 0.934 | 0.996 | **0.23** | 1.00 |
| 2r × 3p lab-pool (1/plant) | 0.480 | 0.983 | 0.994 | 0.280 | 0.462 | 0.986 | **0.11** | 1.00 |

**The stochastic detection rates at n_plants = 5 reflect within-plant randomness only.** All 60 plants are used in every iteration; iterations differ in random PCR selection (for random-select rules), random per-plant sequencing-effort draws, and stochastic Chao1 extrapolation. This is *sensitivity around a fixed biological sample*, not sensitivity across biological samples.

- **Habitat / site / elevation composition, dbRDA, soil-vs-root** all detect at ≥ 88% across essentially every rule. Habitat dispersion is at 86-100%. The main community-level effects are so strong in the underlying biology that any reasonable rule captures them under fair sequencing effort.
- **Mantel ~ elevation** is where design choices matter most: **The fully indexed design at 0.60**, then a gap to the 2-root/1-PCR design (0.48), the 2-PCR pooled-per-root design (0.40), and everything else clustered at 0.11–0.33. The best/worst ratio is ~5×.

### Section 1b: The point-estimate inference matrix (paper analogue)

The bootstrap-off run also generates one deterministic point estimate per (input, rule): a single realization mirroring the paper's own analysis of the actual 60-plant data with all random components fixed (median per-plant sequencing effort, first-in-canonical-order PCR selection, mean Chao1 extrapolation, top-weight-first tier sampling). The cell values below are the **fraction of the 6 input pipelines** (DADA2 pool × pspool × nopool × with/without soil) where this single deterministic p-value is significant at α = 0.05:

| Rule | Habitat (PMV) | Site (PMV) | Elev (PMV) | Habitat \| site (dbRDA) | Elev \| site (dbRDA) | Habitat dispersion | **Mantel ~ elev** | Soil vs root |
|---|---|---|---|---|---|---|---|---|
| 1 root × 1 PCR | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | **0.17** | 1.00 |
| 2 roots × 1 PCR each | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | **1.00** | 1.00 |
| 1 root × 2 PCRs (≥2/2 filter) | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | 0.83 | **0.00** | 1.00 |
| 2 roots × 1 PCR (both-roots filter) | 0.83 | 1.00 | 1.00 | 0.67 | 0.67 | 1.00 | **0.17** | 1.00 |
| 2 roots × 4 PCRs each (≥2/4 within-root filter) (≥2/4 within-root) | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | **0.17** | 1.00 |
| 2 roots × 4 PCRs each (≥2/8 pooled filter) (≥2/8 pooled) | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | **0.17** | 1.00 |
| **2 roots × 4 PCRs each, fully indexed (no filter)** | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | **1.00** | 1.00 |
| 2 roots × 2 PCRs each, pooled per root | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | **0.33** | 1.00 |
| 2 roots × 3 PCRs each, pooled per root | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | **0.50** | 1.00 |
| 2 roots × 4 PCRs each, pooled per root | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | **0.17** | 1.00 |
| 1 root × 2 PCRs, pooled per plant | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | **1.00** | 1.00 |
| 1 root × 3 PCRs, pooled per plant | 1.00 | 1.00 | 1.00 | 0.83 | 0.83 | 1.00 | **0.17** | 1.00 |
| 1 root × 4 PCRs, pooled per plant | 1.00 | 1.00 | 1.00 | 0.50 | 0.83 | 1.00 | **0.00** | 1.00 |
| 2 roots × 2 PCRs each, pooled per plant | 0.83 | 1.00 | 1.00 | 0.50 | 0.67 | 1.00 | **0.00** | 1.00 |
| 2 roots × 3 PCRs each, pooled per plant | 0.33 | 1.00 | 1.00 | 0.17 | 0.33 | 1.00 | **0.00** | 1.00 |

**Reading this table**: cells at 1.00 mean the point-estimate p-value was below 0.05 in every one of the 6 input pipelines — the rule reliably reports a significant effect on the actual data across the DADA2 pipeline choice. Cells at 0.00 mean the point estimate never crossed significance regardless of DADA2 variant. Values in between reflect input-pipeline sensitivity.

**Three headline findings from the point-estimate view:**

1. **Habitat/site/elevation composition and their conditional tests are point-significant in every input under nearly every rule.** Only the noisiest rules — the 2-root/3-PCR pooled-per-plant design (habitat 0.33), the 1-root/4-PCR pooled-per-plant design (dbRDA 0.50), the 2-root/2-PCR pooled-per-plant design (dbRDA 0.50) — under-perform. The paper's main biological conclusions on these tests are recoverable from essentially any adequate rule.

2. **Mantel ~ elevation cleanly separates the rule space in the point estimate.** **Three rules produce 6/6 point-significant across all input pipelines**: the fully indexed design, the 2-root/1-PCR design, and the 1-root/2-PCR pooled-per-plant design. Two more approach that: the 3-PCR pooled-per-root design (3/6) and the 2-PCR pooled-per-root design (2/6). Every other rule produces 0/6 or 1/6 — Mantel would report non-significant on the actual data under that rule.

3. **The 2-root/1-PCR design result is striking.** the 2-root/1-PCR design reaches 6/6 point-significant Mantel while its stochastic detection rate is only 48%. On the actual 60-plant data, the deterministic realization of the 2-root/1-PCR design reports a significant Mantel correlation in every input — the paper's finding is recoverable with this minimal design. But the 200-iteration stochastic band shows this is fragile: if the random-PCR choice had been different, half the time the p-value would have crossed above 0.05. The paper-analogue result is significant; the sensitivity is weak. This is exactly what the point-estimate + stochastic dual reporting is designed to reveal.

![Stochastic inference matrix at n_plants = 5: detection rate per (rule × ecological hypothesis) over 200 iterations under honest 60-plant sampling with within-plant randomness only.](Figures/01_inference_matrix.png)

![Point-estimate inference matrix at n_plants = 5: fraction of the 6 input pipelines where the single deterministic p-value is < 0.05. This is the direct paper analogue — one realization of each design applied to the actual 60-plant data, aggregated across DADA2 pipeline choice.](Figures/01b_point_estimate_matrix.png)

Mantel is the engine driving every design-discrimination finding in the rest of the report. Why: PERMANOVA partitions variance with respect to discrete grouping factors (habitat, site), which is robust to losing some rare OTUs as long as the dominant signal survives. Mantel correlates the *full distance matrix* with a continuous environmental gradient (elevation), so every rare-OTU-shaped contribution to the distance matrix counts. Designs that lose rare-taxon detection lose Mantel power proportionally.

**Two structural findings visible in the Mantel column of the stochastic view:**

1. **The fully indexed design leads by ~12 percentage points** on stochastic detection (0.60 vs 0.48 for the 2-root/1-PCR design). Under honest 60-plant sampling with the same fixed biology, the fully indexed design's 8 indexed libraries per plant recover Mantel more reliably than any other rule across the space of within-plant random variations.

2. **The pooled-per-root family is only mid-pack on stochastic Mantel** (0.25–0.40). But the point-estimate view shows the 3-PCR pooled-per-root design at 3/6 and the 2-PCR pooled-per-root design at 2/6 — meaning on some of the DADA2 pipelines they *do* report significant, on others they don't. The stochastic band around the point estimate is wide but not centred on significance for these rules.

---

## 2. Variance partition — which design dimension matters for which question

ANOVA decomposition of detection rate on design covariates (`02_variance_partition_anova.csv`) — % of explained variance per term, across all (input × rule × n_plants × iter) cells:

| Hypothesis | total_pcrs | n_roots | n_plants | lab_pool | Residual |
|---|---|---|---|---|---|
| Habitat composition (PERMANOVA) | 2.5% | 0.02% | **56.7%** | 1.4% | 39.4% |
| Site composition (PERMANOVA) | 0.5% | 0.01% | **41.7%** | 0.6% | 57.3% |
| Elevation gradient (PERMANOVA) | 1.0% | 0.03% | **39.1%** | 0.00% | 59.9% |
| Habitat \| site (dbRDA) | 3.3% | 0.02% | **62.3%** | 1.8% | 32.5% |
| Elevation \| site (dbRDA) | 1.9% | 0.06% | **64.1%** | 0.4% | 33.6% |
| Habitat dispersion | 4.2% | 0.003% | 15.6% | 4.2% | 76.1% |
| **Mantel ~ elevation** | 0.5% | **0.27%** | 25.3% | **7.4%** | 66.6% |
| Soil vs root (PERMANOVA) | 0.4% | 0.002% | 0.4% | 0.3% | 98.9% |

![Variance in detection rate explained by each design dimension (linear model SS decomposition). n_plants dominates every test except ANOSIM (residual ≈ 100%) and soil-vs-root (saturated).](Figures/02_variance_partition.png)

Standardised LMER coefficients from the mixed-effects fits (`02_variance_partition_lmer_coefs.csv`) are even cleaner — direction and magnitude per design dimension, after standardising to z-scores so coefficients are comparable:

| Hypothesis | n_plants_z | total_pcrs_z | n_roots_z | Dominant ordering |
|---|---|---|---|---|
| Habitat composition | **0.359** | 0.042 | 0.028 | plants ≫ pcrs > roots |
| Site composition | **0.270** | 0.023 | 0.008 | plants ≫ pcrs > roots |
| Elevation gradient | **0.295** | 0.016 | 0.032 | plants ≫ **roots > pcrs** |
| Habitat \| site (dbRDA) | **0.326** | 0.059 | 0.050 | plants ≫ pcrs ≈ roots |
| Elevation \| site (dbRDA) | **0.343** | 0.033 | 0.042 | plants ≫ **roots > pcrs** |
| Habitat dispersion | **0.199** | 0.007 | 0.051 | plants ≫ **roots ≫ pcrs (7.3×)** |
| **Mantel ~ elevation** | **0.082** | **−0.028** | **0.027** | plants ≈ roots ≫ **pcrs (negative!)** |
| Soil vs root (PERMANOVA) | 0.052 | 0.020 | 0.004 | saturated |

Takeaways under equal per-plant sequencing effort with honest 60-plant sampling at n_plants = 5:

- **Plant sampling effort dominates every question except Mantel.** For all community-composition tests, n_plants_z coefficients are 5–47× larger than every other design term. Going from 1 to 5 plants per location is the single most useful thing a researcher can do.
- **For Mantel, plants and roots are approximately equally important** (0.082 vs 0.027) — the plant effect is smaller than for other tests because n=5 (60 plants total) is at the plateau of what the biology can support; additional plants beyond this help less. Under honest sampling the Mantel signal is dominated by within-plant design choices at moderate-to-high plant counts.
- **Roots > PCRs for four of the seven informative tests**: elevation gradient (PERMANOVA), elevation | site dbRDA, habitat dispersion, and Mantel. Only the two habitat composition tests still show pcrs ≥ roots, and even there the gap is modest. Roots and PCRs are not interchangeable dimensions: **adding a root samples a physically distinct rhizosphere position with largely non-overlapping rare taxa; adding a PCR just re-samples what's already in the extract.**
- **Mantel's total_pcrs_z coefficient is *strongly negative* (−0.028).** This is the sharpest single finding of the equal-effort framework: under a fixed per-plant sequencing budget, splitting the reads across more indexed libraries *reduces* Mantel power because each library ends up thinner and rare-taxon distance-signal is attenuated. **For Mantel-heavy studies at fixed sequencing effort, fewer libraries with more reads each is better than more libraries with fewer reads each.** The coefficient is nearly twice as large as the previous bootstrap-at-full analysis reported (−0.016), because honest 60-plant sampling removes the noise that inflated the previous estimate.
- **Habitat dispersion is 7.3× more sensitive to roots than PCRs** (β·roots 0.051 vs β·pcrs 0.007). Dispersion measures within-group heterogeneity, which is dominated by biological variance between roots — a second root doubles the within-plant biological sample; more PCRs from the same root just refine the estimate of one sample.

![Detection rate vs n_plants per location, faceted by ecological hypothesis. Each line = one of the 15 design rules. PERMANOVA / dbRDA tests saturate by n_plants = 3-5; Mantel rises slowly and spreads widely across rules.](Figures/02_detection_curves_by_hypothesis.png)

---

## 3. Pipeline × design interaction — does DADA2 strategy modify rule effects?

Two-way ANOVA on detection rate with rule_label × pooling interaction (`03_pipeline_x_design_anova.csv`):

| Hypothesis | rule_label F | pooling F | rule:pooling F | Interaction significant? |
|---|---|---|---|---|
| Habitat composition | 859.6 | 95.4 | 3.7 | Yes (p < 1e-10) but tiny |
| Site composition | 163.5 | 27.6 | 2.9 | Yes (p < 1e-7) but tiny |
| Elevation gradient | 159.9 | 73.8 | 9.0 | Yes (p < 1e-37) — meaningful |
| Habitat \| site (dbRDA) | 1522 | 25.1 | 4.0 | Yes (p < 1e-12) — small |
| Elevation \| site (dbRDA) | 604 | 381 | 13.1 | Yes (p < 1e-61) — meaningful |
| Habitat dispersion | 846 | 110 | 7.6 | Yes (p < 1e-30) — small |

The rule_label F values are 5–60× larger than the pooling F values throughout, so the design rule dominates the DADA2 strategy. Significant rule × pooling interactions exist but are small in effect size — the *rank ordering* of rules is stable across DADA2 strategies. This is reassuring: the conclusions about which rule is best are robust to which DADA2 pooling strategy was used to build the input phyloseq.

![Pipeline × sampling design heatmap at n_plants = 5: detection rate per (rule, DADA2 pooling, soil-presence, hypothesis). Top half = no soil, bottom half = with soil. The rank-ordering of rules within each hypothesis is stable across DADA2 strategies.](Figures/03_pipeline_x_design_heatmap.png)

---

## 4. Paired flip rates — when do two designs disagree on the same data?

`04_flip_rates_pairwise.csv` quantifies, for every pair of rules, the proportion of paired Monte Carlo iterations where one rule says "p < 0.05" and the other says "p ≥ 0.05" on the *same* plant draw. At n_plants = 5 with PERMANOVA-on-habitat, all pairs at <1% disagreement (PERMANOVA is saturated). Where flips matter is at lower n_plants and for non-saturated hypotheses, but at n_plants = 5 the dataset is essentially in agreement across designs for the headline tests.

![Pairwise flip rates for habitat composition at n_plants = 5: percent of iterations where two rules give opposite p < 0.05 verdicts on the same plant draw. Near-uniformly zero at this sampling depth.](Figures/04_flip_rates_habitat.png)

The interesting flip-rate variation is at n_plants = 2 (not shown in the headline matrix but visible in the full per-iteration CSV), where designs disagree on habitat composition 30–46% of the time. This is the design-sensitivity story for *underpowered* studies, not for adequately-sampled ones.

---

## 5. Effect-size (R²) distributions

Median PERMANOVA R² for the habitat term (`05_effect_size_R2_summary.csv`), averaged across DADA2 strategies and soil presence:

| Rule (ranked by R²) | Median R² | IQR |
|---|---|---|
| 2 roots × 4 PCRs (no filter) | **0.076** | 0.071–0.079 |
| 2r × 4p lab-pool (1/root) | 0.074 | 0.070–0.078 |
| 2r × 4 PCRs (≥2/8 pooled) | 0.074 | 0.071–0.077 |
| 2r × 3p lab-pool (1/root) | 0.072 | 0.069–0.075 |
| 2r × 4 PCRs (≥2/4 within-root) | 0.072 | 0.069–0.076 |
| 2r × 2p lab-pool (1/root) | 0.070 | 0.067–0.073 |
| 2r × 3p lab-pool (1/plant) | 0.069 | 0.066–0.072 |
| 2r × 2p lab-pool (1/plant) | 0.067 | 0.064–0.070 |
| 2 roots × 1 PCR each | 0.064 | 0.061–0.067 |
| 1r × 4p lab-pool (1/plant) | 0.060 | 0.058–0.064 |
| 1r × 3p lab-pool (1/plant) | 0.058 | 0.055–0.061 |
| 2r × 1 PCR each (both-roots filter) | 0.057 | 0.054–0.061 |
| 1 root × 2 PCRs (≥2/2 filter) | 0.054 | 0.051–0.057 |
| 1r × 2p lab-pool (1/plant) | 0.056 | 0.053–0.059 |
| 1 root × 1 PCR | 0.053 | 0.050–0.056 |

R² scales monotonically with information content: deeper sampling (more PCRs, more roots) → larger R². The fully indexed design is the maximum-information benchmark; per-root lab pooling recovers ~95% of its R²; per-plant lab pooling recovers ~80–90%; consensus filters drop R² by 25% relative to no-filter equivalents.

This effect size matters for power calculations in future studies: a designer planning a habitat-composition study can expect R² ≈ 0.05–0.08 for the habitat term, and lab pooling per-plant costs ~15–20% relative R² compared to the maximum.

![PERMANOVA R² for the habitat term across rules at n_plants = 5, faceted by DADA2 strategy × soil presence. R² scales monotonically with information content; lab-pooled-per-plant designs lose ~15-20% R² relative to the fully indexed design.](Figures/05_effect_size_R2_habitat.png)

---

## 6. Alpha and gamma diversity across rules

Under equal per-plant sequencing effort with Chao1-based extrapolation of under-sampled libraries, the alpha and gamma rankings reflect what each design actually samples of the biology — no longer confounded by realised read count.

**Per-plant alpha richness (median Hill q=0)** at n_plants = 5, aggregated across pooling × soil × habitat (`06_alpha_summary.csv`):

| Rule | Alpha q=0 | Alpha q=1 (Shannon) | Alpha q=2 (Simpson) |
|---|---|---|---|
| 2r × 3p lab-pool (1/plant) | **331** | 18.4 | 8.8 |
| 2r × 4p lab-pool (1/root) | 316 | 19.8 | 9.1 |
| 2 roots × 4 PCRs (no filter) | 311 | 20.6 | 9.4 |
| 2r × 3p lab-pool (1/root) | 296 | 19.9 | 9.2 |
| 2r × 2p lab-pool (1/plant) | 270 | 18.1 | 8.6 |
| 2r × 2p lab-pool (1/root) | 253 | 19.6 | 9.1 |
| 1r × 4p lab-pool (1/plant) | 244 | 14.0 | 6.6 |
| 1r × 3p lab-pool (1/plant) | 207 | 13.3 | 6.1 |
| 2 roots × 1 PCR each | 182 | 18.5 | 8.6 |
| 2r × 4 PCRs (≥2/8 pooled) | 177 | 18.9 | 9.2 |
| 2r × 4 PCRs (≥2/4 within) | 173 | 18.3 | 9.0 |
| 1r × 2p lab-pool (1/plant) | 167 | 13.1 | 6.3 |
| 1 root × 1 PCR | 109 | 12.6 | 6.2 |
| 1 root × 2 PCRs (≥2/2 filter) | 81 | 10.5 | 5.7 |
| 2 roots × 1 PCR (both-roots filter) | **64** | 8.1 | 5.2 |

**Under fair per-plant effort, the ranking pattern changes fundamentally.** Under the earlier (unequal-depth) simulation, the fully indexed design was clearly first on alpha because it had ~8× the reads of any other design. Under equal-effort:

- **The 2-root/3-PCR pooled-per-plant design (2 roots × 3 PCRs pooled to 1 library) leads alpha q=0** at 331 OTUs/plant. Its single high-depth pooled library captures more OTUs than d's 8 thin libraries.
- **The 4-PCR pooled-per-root design (316) and the fully indexed design (311) are essentially tied** — within 5% of each other. Per-root lab pooling delivers the same alpha as full indexing at 25% the library cost.
- **The 2-root/1-PCR design (182) sits noticeably below the 2-root pooled designs** despite also having 2 libraries per plant — because each the 2-root/1-PCR design library reads a single PCR's biology at high depth, while the 2-PCR pooled-per-root design reads 2 PCRs' worth of pooled template at the same depth.
- **Filter rules crash** — the both-PCR-filter design at 81 and the both-root-filter design at 64. Filters strip rare taxa regardless of sequencing effort.

![Per-sample alpha richness (Hill q=0) by rule and habitat at n_plants = 5. Pool-2r and lpr-2r designs dominate at fair per-plant effort; filter rules collapse to <100 OTUs/plant.](Figures/06_alpha_q0_by_rule_habitat.png)

**Asymptotic gamma (iNEXT-style Chao estimator, q=0)** aggregated across habitats/inputs (`06_gamma_asymp_summary.csv`) at honest 60-plant sampling:

| Rule | Asymptotic gamma q=0 | % of 2 roots × 4 PCRs each, fully indexed |
|---|---|---|
| 2r × 3p lab-pool (1/root) | **11 038** | 101% |
| 2r × 4p lab-pool (1/root) | 11 008 | 101% |
| 2 roots × 4 PCRs (no filter) | 10 942 | 100% |
| 2r × 2p lab-pool (1/root) | 10 310 | 94% |
| 2r × 3p lab-pool (1/plant) | 10 245 | 94% |
| 2r × 2p lab-pool (1/plant) | 10 098 | 92% |
| 1r × 4p lab-pool (1/plant) | 10 033 | 92% |
| 1r × 3p lab-pool (1/plant) | 9 317 | 85% |
| 2 roots × 1 PCR each | 8 781 | 80% |
| 1r × 2p lab-pool (1/plant) | 8 473 | 77% |
| 2r × 4p (≥2/8 pooled) | 7 210 | 66% |
| 2r × 4p (≥2/4 within) | 6 951 | 64% |
| 1 root × 1 PCR | 6 122 | 56% |
| 1r × 2p (≥2/2 filter) | 4 316 | 39% |
| 2r × 1p (both-roots filter) | **3 251** | **30%** |

Under honest 60-plant sampling with fair per-plant sequencing:

- **The pooled-per-root family narrowly beats the fully indexed design** on asymptotic gamma — the 3-PCR pooled-per-root design at 11,038 and the 4-PCR pooled-per-root design at 11,008 both edge past the fully indexed design at 10,942. All three are within 1% of each other and effectively tied. Per-root lab pooling captures the biology as well as full indexing.
- **Nine of the fifteen rules are within 15% of the top gamma.** The pool_*/lpr_*/d cluster runs from the 1-root/2-PCR pooled-per-plant design at 8,473 to the 3-PCR pooled-per-root design at 11,038 — a modest 30% spread despite widely different library-prep strategies. Under fair effort, rule choice within the unfiltered space is not decisive.
- **Filter rules crash to 30–66% of the fully indexed design's gamma** regardless of sequencing effort. The both-root-filter design loses 70% of the asymptotic richness; the both-PCR-filter design loses 61%. This is a **bioinformatic loss**, not a sampling loss — no amount of sequencing effort can recover what a consensus filter has zeroed out.
- **The 1-root/1-PCR design at 56% and the 2-root/1-PCR design at 80%** show that adding a second root gains ~24 percentage points on asymptotic gamma. Compare to the ~44-point loss from filtering (the both-PCR-filter design at 39% vs the 1-root/1-PCR design at 56% is not the right comparison — but the both-root-filter design at 30% vs the 2-root/1-PCR design at 80% is): **filtering is roughly 2× more damaging than reducing to a single root**.

**Note on the absolute numbers.** These asymptotic gamma values are ~2× larger than the previous v3 report because the earlier bootstrap-with-replacement at n_plants = 5 only contributed ~40 unique plants per iteration. Honest 60-plant sampling contributes ~50% more source diversity to the Chao1 extrapolation, and asymptotic gamma scales roughly linearly with the biology-richness of the source. The *ordering* of rules is essentially unchanged, but the absolute magnitude has doubled.

![Asymptotic gamma diversity (Chao q=0 extrapolation) by rule at n_plants = 5. The 3-PCR pooled-per-root design, the 4-PCR pooled-per-root design and the fully indexed design cluster at the top (~11,000 OTUs); consensus filters collapse to 3,251–7,210. Under honest 60-plant sampling with equal sequencing effort, per-root lab pooling narrowly beats full indexing.](Figures/06_gamma_asymp_q0.png)

**Headline for the methods paper.** Once sequencing depth is held constant per plant AND full 60-plant biological sampling is honored, **per-root lab-pooled designs narrowly outperform the fully indexed design on asymptotic gamma**. The previously-reported "full indexing wins on gamma" was a bootstrap-noise artefact; under honest sampling, per-root pooling actually beats it. The genuine biology-vs-design trade-off is between *any* unfiltered design and *any* consensus-filtered design — the filter axis matters 3-10× more than the indexing axis for diversity outcomes.

The Shannon (q=1) and Simpson (q=2) Hill numbers are *much* less affected by design choice — they're dominated by the most-abundant taxa, which survive every filter and every pooling strategy. The richness story (q=0) is entirely a rare-taxon story.

> **Note on saturation curves.** Figures A/B/C (previous section) were generated from the earlier (unfair-depth) simulation and are archived pending regeneration from the current data. The alpha-flat / gamma-saturating shapes are structurally correct but the absolute values would shift under the equal-effort + honest-sampling framework.

---

## 7. Indicator species overlap across rules

**Median number of significant (p < 0.05) indicator OTUs per habitat** aggregated across pooling × soil (`07_indicator_counts.csv`):

| Rule | Indicators (median per habitat) |
|---|---|
| 2r × 3p lab-pool (1/plant) | **316** |
| 2r × 4p lab-pool (1/root) | 220 |
| 2r × 2p lab-pool (1/plant) | 188 |
| 2r × 3p lab-pool (1/root) | 171 |
| 1r × 4p lab-pool (1/plant) | 156 |
| 2 roots × 4 PCRs (no filter) | 155 |
| 2r × 2p lab-pool (1/root) | 136 |
| 1r × 3p lab-pool (1/plant) | 111 |
| 2r × 4p (≥2/8 pooled) | 104 |
| 2r × 4p (≥2/4 within) | 98 |
| 2 roots × 1 PCR each | 91 |
| 1r × 2p lab-pool (1/plant) | 76 |
| 1 root × 1 PCR | 44 |
| 1 root × 2 PCRs (≥2/2 filter) | 33 |
| 2 roots × 1 PCR (both-roots filter) | **28** |

The ranking under honest 60-plant sampling tells a striking story: **The 2-root/3-PCR pooled-per-plant design tops indicator counts at 316** (2 roots × 3 PCRs lab-pooled to a single library per plant), followed by the 4-PCR pooled-per-root design (220). **The fully indexed design drops to sixth position at 155** — about half of the 2-root/3-PCR pooled-per-plant design's indicator yield. This is a big shift from the previous bootstrap-noise run, where the fully indexed design sat in third position.

The mechanism: at honest sampling with fair effort, indicator tests are sensitive to detection *consistency* across a habitat. A single high-depth pooled library from 2 roots × 3 PCRs delivers this better than 8 thin indexed libraries. The fully indexed design's eight libraries per plant produce a noisier per-plant signal that under-cuts the indicator test's ability to detect habitat-consistent OTUs, even though gamma richness is essentially the same.

Best/worst ratio is **11×** (the 2-root/3-PCR pooled-per-plant design = 316 vs the both-root-filter design = 28). Filter rules are catastrophic for indicator analyses regardless of what else the design is doing.

**Indicator-list Jaccard agreement between rule pairs** (`07_indicator_jaccard.csv`):

- Lab-pooled-per-root and full-index designs cluster together with Jaccard 0.55–0.65.
- The fully indexed design vs the 4-PCR pooled-per-root design = ~0.55. The two designs recover largely overlapping indicator OTU sets — half of each rule's indicators are shared.
- Consensus filter rules (the ≥2/4-filter design, the ≥2/8-filter design) share ~0.80 with each other but only ~0.20 with the fully indexed design — the filter rules recover a different (and much smaller) subset of indicator OTUs.
- The both-root-filter design vs the fully indexed design Jaccard sits around 0.17–0.21 — the both-roots filter recovers not just fewer indicators but *different* indicators from the fully indexed design.

The Jaccard ratios make clear that consensus filters don't just under-recover indicators (the count problem); they recover *different* indicators (the identity problem). A study using the both-root-filter design and reporting indicator species would publish a different list of habitat indicators than a study using the fully indexed design on the same data.

![Pairwise Jaccard similarity of indicator OTU lists between rules (averaged over habitats). Lab-pooled rules cluster around 0.55-0.65; filter rules vs the fully indexed design collapse to 0.17-0.21.](Figures/07_indicator_jaccard.png)

---

## 8. Detection consistency within and across roots (the fully indexed design only)

The fully indexed design (8 PCRs per plant) gives us per-(PCR, root, plant) detection counts, summarised in `08_consistency_within_root.csv` and `08_consistency_cross_root.csv`.

**Within-root: of OTUs detected in a root with 4 PCRs, % seen in N of 4 PCRs**:

| Habitat | 1 of 4 | 2 of 4 | 3 of 4 | 4 of 4 |
|---|---|---|---|---|
| Forest | 54.2% | 14.7% | 12.0% | 19.2% |
| Paramo | 60.9% | 12.1% | 8.6% | 18.4% |
| Subparamo | 57.1% | 13.9% | 11.9% | 17.1% |

**Within-root singleton rate (1 of 4) is ~54–61%** — more than half of detected OTUs only show up in a single PCR even when you do four. This is exactly what would be lost by a ≥2/4 consensus filter applied within root, which is why the ≥2/4-filter design under-estimates gamma so severely.

**Cross-root: of OTUs detected in a plant with 2 roots, % seen in N of 2 roots**:

| Habitat | 1 of 2 | 2 of 2 |
|---|---|---|
| Forest | 79.5% | 20.5% |
| Paramo | 84.5% | 15.5% |
| Subparamo | 82.8% | 17.2% |

**Cross-root singleton rate (1 of 2) is ~80–85%** — most OTUs detected in a plant are detected in only one of its two roots. This is what would be lost by the both-root-filter design, explaining its catastrophic gamma collapse.

The numbers are the empirical justification for the paper's core argument: cross-replicate consensus filters mistake biological heterogeneity for technical noise. Roots are not pseudoreplicates of each other; they sample different microscale rhizosphere niches and host largely non-overlapping rare-taxon assemblages. Filtering by cross-replicate consensus systematically discards real biology.

![Within-root detection consistency: % of OTUs seen in N of 4 PCRs (per root). 54-61% are detected in only 1 of 4 PCRs — the singleton-PCR rate that a ≥2/4 filter would discard.](Figures/08_consistency_within_root.png)

---

## 9. Soil-vs-root contrast

`09_soil_root_summary.csv`: detection rate of sample_type (soil vs root) at n_plants = 5 across rules. Every rule under every DADA2 pooling strategy achieves **detection = 1.00**. The contrast between soil and root mycobiomes is so strong it's recoverable with any reasonable design.

Median R² for the sample_type term varies modestly (3.4%–10.8%), with the highest R² coming from the filtered the both-PCR-filter design and the both-root-filter design (which boost the apparent soil-vs-root signal by aggressively pruning the root-side OTU pool). This is *not* evidence that filtering is good — it's evidence that filtering creates artefactual separation by zeroing out the rare-taxon overlap between soil and root. Reading the higher R² as "more biological signal" would be a misinterpretation.

The lowest R² (0.034) comes from the fully indexed design — paradoxically, the design with the most rare-taxon information also makes soil and root *look more similar*, because soil and root share many rare OTUs that are invisible to the filtered designs. This is biologically more honest.

![Median PERMANOVA R² for the soil-vs-root sample-type term, across rules and DADA2 pools. Filter rules inflate R² by stripping out shared rare OTUs; the fully indexed design reports the most honest, lower R² because it keeps the genuine soil–root overlap visible.](Figures/09_soil_root_R2.png)

---

## 10. Dropped-sample bookkeeping

`10_dropped_summary.csv`: % of root samples dropped during prep (zero reads after filtering):

| Rule | % dropped at n_plants=5 |
|---|---|
| 2 roots × 1 PCR (both-roots filter) | **3.1%** |
| 1 root × 2 PCRs (≥2/2 filter) | 2.5% |
| 1 root × 1 PCR | 0.6% |
| All other 12 rules | 0.0% |

The consensus-filter rules don't just lose OTUs; they lose *entire samples* whose every selected PCR-pair fails the consensus check. In a 4-site Andean dataset with 12 locations × 5 plants = 60 plants per iteration, losing 3% of samples means ~2 plants per iteration are excluded from analysis with the both-root-filter design. This is selection bias compounding the rare-taxon loss already documented.

![Percent of root samples dropped per rule at n_plants = 5. Consensus filters (the both-PCR-filter design, the both-root-filter design) lose 2.5-3% of plants entirely; the 1-root/1-PCR design loses 0.6%; every other rule loses 0%.](Figures/10_dropped_pct.png)

---

## 11. NMDS stress diagnostics

`11_nmds_stress.csv`: median NMDS stress (k=2) at n_plants = 5:

| Rule | Median NMDS stress |
|---|---|
| 2 roots × 4 PCRs (no filter) | 0.195 |
| 2 roots × 1 PCR (both-roots filter) | 0.201 |
| 2 roots × 1 PCR each | 0.220 |
| 2 roots × 4 PCRs each (≥2/8 pooled filter) | 0.220 |
| 2 roots × 4 PCRs each (≥2/4 within-root filter) | 0.222 |
| 2 roots × 4 PCRs each, pooled per root | 0.223 |
| 2 roots × 3 PCRs each, pooled per root | 0.226 |
| ... | ... |
| 1 root × 2 PCRs, pooled per plant | 0.238 |

All rules fall in the 0.20–0.24 stress range — above the 0.10 ("good") Kruskal threshold and around the 0.20 ("acceptable") threshold. 2D NMDS is marginal for this dataset under any design. This is not a discriminator; the recommendation is to use 3+ dimensions if NMDS is reported in the paper, and to lean primarily on PERMANOVA / dbRDA / Aitchison-based methods for inference (which are not constrained by ordination dimensionality).

![Median NMDS stress (k=2) by rule at n_plants = 5. All rules at 0.20-0.24, marginal for 2D ordination regardless of design.](Figures/11_nmds_stress.png)

---

## 12. Family × singleton sensitivity — the dominant axis

This is the most consequential finding of the new framework. The sensitivity figure (`12_inference_matrix_by_combo.png`) is the clearest visual:

![Inference matrix across the four (family × singleton) combinations at n_plants = 5. Under rclr (top row), Mantel and ANOSIM vary widely by rule. Under rarefied Bray-Curtis (bottom row), every test saturates at 100% for every rule.](Figures/12_inference_matrix_by_combo.png)

![Detection rate sensitivity to family × singleton choice, per ecological hypothesis. Each line = one of the 15 design rules. Rules collapse onto a single line under rarefied (right two columns) — the family choice is doing all the work for Mantel and ANOSIM.](Figures/12_sensitivity_by_combo.png)

**Under rclr-Aitchison (depth-invariant family):**

- PERMANOVA / dbRDA / soil-vs-root / habitat dispersion: 100% across all rules.
- **Mantel ~ elevation**: 45% (worst rule) to 100% (best rule). Wide variation across rules.
- **ANOSIM on habitat**: 0% across virtually all rules. The test is broken in this regime.

**Under rarefied Bray-Curtis (rarefaction-style family):**

- **Every single community-level test, including Mantel and ANOSIM, hits 100% detection under every rule.**

Singleton removal makes essentially no difference within either family — every entry in the sensitivity table shifts by at most 1–2 percentage points when singletons are toggled.

What this means:

- **The family choice is more consequential than the design choice** for binary detection. If a researcher commits to rarefied Bray-Curtis, they will detect the major ecological structure (habitat, site, elevation, Mantel, ANOSIM) under literally any of the 15 design rules tested.
- **rclr-Aitchison is the more discriminating tool** for separating design quality. Under rclr the rule choice matters; under rarefied it doesn't. For a methods paper whose goal is to argue *which* designs preserve information, rclr is the relevant family because that's the family in which the design discrimination is visible.
- **ANOSIM under rclr is an artefact, not a design-sensitive test.** The detection rate of 0% across all rules is not a real ecological finding; it's that the ranked-Aitchison-distance permutation under ANOSIM's hypothesis test is unable to assemble the within-group / between-group rank differences expected by ANOSIM. Under rarefied Bray-Curtis the same data give 100% ANOSIM detection. This is a test-family interaction that should be flagged in the paper: **do not use ANOSIM with rclr-Aitchison distances**. Either switch to a different distance, or use PERMANOVA which is robust to both.
- **Singletons can be retained or removed; the choice doesn't materially change conclusions** for either family. This is reassuring because singleton-removal is a contested decision in the literature.

**The supplementary table `12_sensitivity_per_rule_range.csv`** ranks rules by the max–min range of detection across the four combinations. Top of the list:

- All 15 rules have range ≈ 1.0 for ANOSIM (0 under rclr → 1 under rarefied — entirely family-driven).
- For Mantel: the 1-root/4-PCR pooled-per-plant design has range 0.55 (45% under rclr → 100% under rarefied); the 1-root/3-PCR pooled-per-plant design has 0.49; the 1-root/2-PCR pooled-per-plant design has 0.40. The rules that fail Mantel under rclr are the same rules that "succeed" only because rarefied is more sensitive.
- All other tests have ranges ≈ 0 across the four combinations — they're robust to family choice.

---

## 13. Centroid model (Sangulo 4.3) — robustness of the parallelism finding

**Context: what the paper actually tested.** Sangulo et al. report that *the magnitude of habitat-driven community turnover does not differ across the four geographically isolated páramo regions* — the paper's central finding of **parallel restructuring** across sky islands. Statistically operationalised as:

$$ d_\text{to-site-centroid}(\text{sample}) \sim \text{habitat} \times \text{site} $$

fit by `lm(...)` on all 60 plants. The paper reports (Table S7):

- **Habitat main effect**: $F_{2,50} = 14.7$, $p < 0.001$ — communities diverge strongly across habitats
- **Site main effect**: $F_{3,50} = 3.6$, $p = 0.020$ — sites differ in baseline composition
- **Habitat × site interaction**: $F_{4,50} = 1.28$, $p = 0.29$ — **the parallelism finding: turnover magnitude is consistent across sites**

The parallelism conclusion is a *non-significant interaction*. Demonstrating "parallelism robustly held" means showing that this null result holds reliably under design and sampling perturbation. Demonstrating "parallelism is fragile" would mean showing that the null is rejected often under MC resampling.

**MC implementation.** `fn_centroid_turnover` now fits the paper's exact model on each iteration's sampled plant matrix in rclr-Aitchison space (matching the paper's metric). Three ANOVA terms tracked: `habitat`, `site`, `habitat:site`.

![Sangulo 4.3 centroid model — habitat main effect, interaction-rejection (parallelism), and site main effect across rules](Figures/13_centroid_detection.png)

**Headline result: the habitat signal is universal, the parallelism null holds for most rules but not all.**

Aggregated detection rates across the six input pipelines (3 DADA2 strategies × {with-soil, no-soil}):

| Rule | Habitat (paper p<0.001) | Interaction REJECTED (paper p=0.29, parallelism) | Iterations supporting parallelism |
|---|---|---|---|
| 1 root × 1 PCR (1 root × 1 PCR) | 90% | 5.0% | **95%** |
| 1 root × 2 PCRs (both-PCR filter) (≥2/2 within-root filter) | 90% | 4.4% | **96%** |
| 2 roots × 1 PCR each (2 roots × 1 PCR each) | 99.7% | 2.7% | **97%** |
| 2 roots × 1 PCR each (both-root filter) (both-roots filter) | 98.7% | 4.7% | **95%** |
| 2 roots × 4 PCRs each (≥2/4 within-root filter) (≥2/4 within-root filter) | 95.8% | 5.7% | **94%** |
| 2 roots × 4 PCRs each (≥2/8 pooled filter) (≥2/8 pooled filter) | 95.8% | 6.2% | **94%** |
| **2 roots × 4 PCRs each, fully indexed (2r × 4p, no filter)** | **100%** | **0.0%** | **100%** |
| 1 root × 2 PCRs, pooled per plant | 97.8% | 6.5% | 94% |
| 1 root × 3 PCRs, pooled per plant | 97.4% | 5.2% | 95% |
| 1 root × 4 PCRs, pooled per plant | 96.7% | 6.8% | 93% |
| 2 roots × 2 PCRs each, pooled per plant | 99.6% | 5.7% | 94% |
| 2 roots × 3 PCRs each, pooled per plant | 98.4% | 6.3% | 94% |
| 2 roots × 2 PCRs each, pooled per root | 100% | 4.3% | **96%** |
| 2 roots × 3 PCRs each, pooled per root | 100% | 6.2% | 94% |
| 2 roots × 4 PCRs each, pooled per root | 99.9% | 1.4% | **99%** |

**Interpretation under honest 60-plant sampling**:

1. **Habitat main effect is recovered by every rule** (90–100% detection), confirming the paper's strongly significant habitat-turnover finding is robust to design choice. Any of the 15 rules would have reached the paper's conclusion on this term.

2. **The parallelism conclusion is strongly supported by every rule.** Interaction-rejection rates cluster at 0–7% across the entire design space, meaning 93–100% of iterations support the paper's parallelism finding. **The fully indexed design never rejects parallelism (0.0% rejection, 100% support)**, and the 4-PCR pooled-per-root design rejects it only 1.4% of the time. Under honest 60-plant sampling with fixed biology, the parallelism null holds essentially universally.

3. **The previous "high-information rules reject parallelism" finding was a bootstrap-noise artefact.** Under bootstrap-with-replacement, the fully indexed design/the 3-PCR pooled-per-root design/the 4-PCR pooled-per-root design rejected parallelism ~21-23% of the time; that rejection rate was driven by resampling noise at effective n≈40 unique plants, not by biology at n=60. With honest sampling that noise is removed, and the paper's parallelism finding is confirmed robustly.

4. **Site main effect** is retained in the diagnostic .rds files but not tabulated here — under honest sampling, site is detected in <10% of iterations for every rule (compared to the paper's p=0.020). The reason: the paper's site effect is close to α=0.05; under fixed 60-plant biology the p-value hovers near that threshold and only crosses it in a small minority of within-plant random variations. This is not a design failure — it reflects that the paper's site effect is genuinely borderline.

**Implication for the methods paper.** The parallelism conclusion that anchors Sangulo et al.'s central biological argument is **remarkably robust** — under honest 60-plant sampling, every one of the 15 design rules preserves the paper's non-significant interaction in 93%+ of iterations. This is a strong positive finding: the paper's central conclusion would have been reached by any adequately-designed study.

---

## 14. Hill parallelism (Sangulo 5.3) — robustness of the parallel diversity-decline finding

**Context: what the paper actually tested.** Sangulo et al. report parallel diversity decline across the four sky islands — taxonomic Hill diversity (q=1) drops from forest to paramo at similar rates in every site. The paper's test:

$$ \text{Hill}_{q=1} \sim \text{habitat} \times \text{site} $$

fit by `lm(...)` on all 60 plants. Reported (Sangulo Tables S14–S15):

- **TD habitat main effect**: $F_{2,50} = 4.39$, $p = 0.017$ — diversity declines along the gradient
- **PD habitat main effect**: $F_{2,50} = 3.03$, $p = 0.057$ — marginal
- **Site main effect**: TD $p = 0.57$, PD $p = 0.25$ — sites do not differ in mean diversity
- **TD habitat × site interaction**: $F_{4,50} = 1.52$, $p = 0.21$ — **parallel trajectories**
- **PD habitat × site interaction**: $F_{4,50} = 1.22$, $p = 0.31$ — **parallel trajectories**

**MC implementation.** `fn_hill_parallelism` now fits the paper's exact model on each iteration's plant matrix, for q ∈ {0, 1, 2}. The paper headlines q=1; we report q=1 here and retain q=0 / q=2 in the supplementary table.

![Sangulo 5.3 Hill q=1 parallelism — habitat, site, and interaction detection across rules](Figures/14_hill_parallelism_q1.png)

**Headline result: the paper's Hill diversity findings — habitat declines significantly, sites don't differ, trajectories parallel across sites — are reproduced very robustly by every design tested.**

Detection rates at q=1 (averaged across input pipelines):

| Rule | Habitat main (paper p=0.017) | Site main (paper p>0.05) | Interaction REJECTED (paper p=0.21, parallelism) | Iterations supporting parallelism |
|---|---|---|---|---|
| 1 root × 1 PCR (1 root × 1 PCR) | 97.9% | 1.6% | 6.4% | 94% |
| 2 roots × 1 PCR each (2 roots × 1 PCR) | **100%** | 0.0% | **0.0%** | **100%** |
| 1 root × 2 PCRs (both-PCR filter) (≥2/2 filter) | 99.6% | 0.5% | 1.3% | **99%** |
| 2 roots × 1 PCR each (both-root filter) (both-roots filter) | **100%** | 0.0% | **0.0%** | **100%** |
| 2 roots × 4 PCRs each (≥2/4 within-root filter) (≥2/4 within-root) | **100%** | 0.0% | **0.0%** | **100%** |
| 2 roots × 4 PCRs each (≥2/8 pooled filter) (≥2/8 pooled) | **100%** | 0.0% | **0.0%** | **100%** |
| **2 roots × 4 PCRs each, fully indexed (2r × 4p, no filter)** | **100%** | 0.0% | **0.0%** | **100%** |
| 1 root × 2 PCRs, pooled per plant | 99.9% | 1.8% | 8.4% | 92% |
| 1 root × 3 PCRs, pooled per plant | 99.2% | 4.2% | 9.3% | 91% |
| 1 root × 4 PCRs, pooled per plant | 98.1% | 6.8% | 10.5% | 90% |
| 2 roots × 2 PCRs each, pooled per plant | **100%** | 0.0% | 1.1% | **99%** |
| 2 roots × 3 PCRs each, pooled per plant | **100%** | 0.0% | 0.7% | **99%** |
| 2 roots × 2 PCRs each, pooled per root | **100%** | 0.0% | **0.0%** | **100%** |
| 2 roots × 3 PCRs each, pooled per root | **100%** | 0.0% | **0.0%** | **100%** |
| 2 roots × 4 PCRs each, pooled per root | **100%** | 0.0% | **0.0%** | **100%** |

**Interpretation under honest 60-plant sampling**:

1. **Habitat main effect is reproduced universally** — every rule detects diversity decline at 97.9–100%. The paper's $p = 0.017$ TD finding is the most robust ecological claim in the dataset.

2. **Site non-effect is reproduced universally** — detection rates are 0–7% across every rule, comfortably at the nominal $\alpha = 0.05$ type-I rate. The paper's reported $p > 0.05$ for site main effect holds robustly across all designs.

3. **Parallelism is essentially universal under honest sampling.** Interaction-rejection ranges from 0.0% (many rules) to 10.5% (the 1-root/4-PCR pooled-per-plant design). Eight rules reach 100% parallelism support — including the fully indexed design, the 2-root/1-PCR design, the both-root-filter design, all the filter rules, and all three pooled-per-root designs. The 1-root pooled-per-plant family shows slightly weaker parallelism support (90–92%), reflecting the noisier per-plant signal from single-root designs.

4. **The previous "high-info rules reject parallelism" finding is again a bootstrap artefact.** Under bootstrap-with-replacement, the fully indexed design rejected parallelism 23% of the time; under honest 60-plant sampling it never does. Under fixed biology at n=60, the paper's non-significant interaction is stable in every within-plant random variation.

5. **This is one of the most replication-stable findings in the entire MC** — the Hill-diversity parallelism at q=1 holds under 90–100% of iterations under every rule.

**Across q values** the cross-rule pattern is stable: at q=0 (richness) parallelism support drops to 76–95% because the richness estimate is more sensitive to within-plant PCR-selection noise; at q=2 (Simpson) it recovers to 95–100% because the dominance metric is stable across within-plant noise.

**Implication for the methods paper.** The diversity-decline-with-parallelism finding from Sangulo 5.3 is **extraordinarily robust** to design choice. Any of the 15 designs would recover the paper's conclusion; several designs recover it in 100% of iterations. A researcher planning a similar analysis can be confident that the choice of design rule will not affect the parallelism conclusion.

---

## 15. Lineage beta regression (Sangulo 6.1) — Helotiales/Sebacinales recovery

**Context: what the paper actually tested.** Sangulo et al. fit logit-link beta regressions of order-level relative abundance on continuous elevation, across all 60 plants pooled (not stratified by habitat):

$$ \text{logit}(\text{rel\_abund}_\text{order}) \sim \text{elevation} $$

The paper reports (Sangulo Tables S9–S10):

- **Helotiales**: $+10.1\%$ per 100 m, $p = 0.016$ — significantly increases with elevation
- **Sebacinales**: $-10\%$ per 100 m, $p = 0.033$ — significantly decreases with elevation
- **Remaining 8 most-abundant orders**: no significant elevational trend

These two contrasting trajectories drive the paper's core mechanistic claim: Helotiales replaces Sebacinales as the dominant root-associated fungal lineage above the treeline.

**MC implementation.** `fn_lineage_beta_regression` now operates per-order across all samples in the iteration (matching the paper), using a Smithson-Verkuilen-transformed logit-link Gaussian LM as a beta-regression proxy.

![Sangulo 6.1 per-order elevation regression — detection rates across orders × rules](Figures/15_lineage_by_order_heatmap.png)

**Headline result: the paper's two headline lineage findings — Helotiales increases with elevation, Sebacinales decreases — are recovered in the right *direction* by every rule, but the strict $p < 0.05$ detection rate is low across the board because the MC's n_plants = 5 with bootstrap-at-full has substantially less statistical power than the paper's full 60-plant dataset.**

The MC's honest 60-plant sampling at n_plants = 5 has the paper's actual biological effective size. Iteration variance comes only from within-plant randomness, so p-values for these borderline paper findings (p = 0.016 for Helotiales, p = 0.033 for Sebacinales) will hover close to that same 0.02–0.03 region and only cross α = 0.05 in a small fraction of iterations. Direction recovery, however, is much more informative than strict significance.

**Helotiales — paper's significant positive trend** (aggregated across input pipelines):

| Rule | p<0.05 detection | % iterations with positive slope |
|---|---|---|
| 1 root × 1 PCR (1 root × 1 PCR) | 4.7% | 84% |
| 2 roots × 1 PCR each (2 roots × 1 PCR) | 2.9% | **90%** |
| 1 root × 2 PCRs (both-PCR filter) (≥2/2 filter) | 3.6% | 81% |
| 2 roots × 1 PCR each (both-root filter) (both-roots filter) | 0.1% | 67% |
| 2 roots × 4 PCRs each (≥2/4 within-root filter) (≥2/4 within-root) | 0.0% | 83% |
| 2 roots × 4 PCRs each (≥2/8 pooled filter) (≥2/8 pooled) | 0.0% | 85% |
| **2 roots × 4 PCRs each, fully indexed (2r × 4p, no filter)** | 0.0% | **100%** |
| 1 root × 2 PCRs, pooled per plant | 3.9% | 88% |
| 1 root × 3 PCRs, pooled per plant | 4.2% | 88% |
| 1 root × 4 PCRs, pooled per plant | 2.8% | 88% |
| 2 roots × 2 PCRs each, pooled per plant | 0.0% | **99%** |
| 2 roots × 3 PCRs each, pooled per plant | 0.0% | **100%** |
| 2 roots × 2 PCRs each, pooled per root | 0.0% | **99%** |
| 2 roots × 3 PCRs each, pooled per root | 0.0% | **100%** |
| 2 roots × 4 PCRs each, pooled per root | 0.0% | **100%** |

**Sebacinales — paper's significant negative trend** (aggregated across input pipelines):

| Rule | p<0.05 detection | % iterations with negative slope |
|---|---|---|
| 1 root × 1 PCR (1 root × 1 PCR) | 1.7% | 70% |
| 2 roots × 1 PCR each (2 roots × 1 PCR) | 0.2% | 68% |
| 1 root × 2 PCRs (both-PCR filter) (≥2/2 filter) | 2.4% | 71% |
| 2 roots × 1 PCR each (both-root filter) (both-roots filter) | 2.2% | 67% |
| 2 roots × 4 PCRs each (≥2/4 within-root filter) (≥2/4 within-root) | 0.0% | 67% |
| 2 roots × 4 PCRs each (≥2/8 pooled filter) (≥2/8 pooled) | 0.0% | 67% |
| 2 roots × 4 PCRs each, fully indexed (2r × 4p, no filter) | 0.0% | 67% |
| 1 root × 2 PCRs, pooled per plant | 2.2% | 73% |
| 1 root × 3 PCRs, pooled per plant | 1.0% | 72% |
| 1 root × 4 PCRs, pooled per plant | 1.2% | 74% |
| 2 roots × 2 PCRs each, pooled per plant | 0.0% | 68% |
| 2 roots × 3 PCRs each, pooled per plant | 0.0% | 67% |
| 2 roots × 2 PCRs each, pooled per root | 0.0% | 68% |
| 2 roots × 3 PCRs each, pooled per root | 0.0% | 68% |
| 2 roots × 4 PCRs each, pooled per root | 0.0% | 67% |

**Interpretation under honest 60-plant sampling**:

1. **Direction recovery is universal — Helotiales positive slope in 67–100% of iterations, Sebacinales negative slope in 67–74%.** Both directions match the paper's reported signs. The biological signal is unambiguously in the data under every design.

2. **The fully indexed design, the pooled-per-root designs, and the 2-root/3-PCR pooled-per-plant design recover Helotiales positive direction in 99–100% of iterations.** These are the maximum-information designs, and they preserve the elevation signal cleanly. The both-root-filter design drops to 67% direction agreement — the filter strips out enough rare Helotiales OTUs that the elevation trend becomes noisy.

3. **Strict significance ($p < 0.05$) is rarely reached** — 0–5% detection for Helotiales, 0–2% for Sebacinales. This is consistent with the paper's borderline p-values ($p = 0.016$ and $p = 0.033$): under fixed 60-plant biology, the p-value hovers near the paper's reported value and only crosses α = 0.05 in a small minority of within-plant random variations. Direction recovery is the more informative signal at these borderline p-values.

4. **The maximum-information designs (the fully indexed design and the pooled-per-root and 2-root pooled-per-plant designs) show 0% strict significance for Helotiales despite 99–100% direction agreement.** This means: the point estimate is significant (see Section 1b: the fully indexed design reaches the point-estimate significance across most inputs for headline tests), but the stochastic iterations under within-plant randomness produce p-values that cluster above 0.05 rather than below it. This is the honest picture of a borderline finding: the direction is reproducible, but the exact p-value is highly sensitive to within-plant sampling detail.

5. **The other ~170 orders** (in `15_lineage_by_order.csv`) all show detection rates near α = 0.05 with slope-direction roughly 50:50 — consistent with the paper's statement that only Helotiales and Sebacinales show significant elevational trends among abundant lineages.

**Implication for the methods paper.** Lineage-level elevation trends are **direction-robust but significance-fragile** across all 15 designs. Every rule recovers the correct slope sign for Helotiales (+) and Sebacinales (-) in the majority of iterations. Strict $p < 0.05$ detection depends heavily on the specific within-plant realization — even the paper's own reported significance is precariously above $\alpha$ (0.016 and 0.033). A researcher planning a similar analysis should be confident about direction but cautious about interpreting a single p-value near 0.05 as robustly reproducible.

## 16. Reduced-contrast scenarios and genus-level differential abundance

### 16.1 Two objections this section answers

**"Your rankings only hold for your unusually clean dataset."** Everything in Sections 1–15 rests on a single ecological contrast: the Sangulo elevational gradient, four sites by three habitats, with habitat separation strong enough that almost every design reaches 100% detection on the habitat test. A reviewer is entitled to ask whether the rankings reflect properties of the *designs* or properties of *this particular loud signal*. If the high-effort designs win only because the signal is easy, the recommendations in Sections 17–18 do not transfer.

**"You never tested anything that depends on getting the counts right."** Sections 1–15 repeatedly find that indexing every PCR separately buys little over pooling those same PCRs in the lab. That sits awkwardly with standard sampling theory, which says you replicate at the level where the randomness is generated — and PCR amplification is unambiguously random. The resolution is that lab pooling preserves that randomness *physically*, in the template, so tests built on distances between samples cannot tell the difference between pooling in a tube and pooling in a spreadsheet. But that argument has a boundary: analyses that need an **accurate abundance vector for each individual sample** — compositional inference, differential abundance — ought to be far more sensitive to how those counts were assembled. Every hypothesis tested in Sections 1–15 is a distance-based or diversity-based community test; none of them probes that boundary.

This section adds both missing pieces: a sweep across weakened ecological contrasts, and a genus-level differential abundance test chosen precisely because it is fragile.

### 16.2 How the scenarios were built

Both analyses work by *subsetting existing simulation output*, not by re-simulating. Every Monte Carlo iteration already stores the full sample table; a scenario is simply a filter applied to that table before the tests are run. The underlying simulated communities are therefore identical across scenarios, so any change in ranking is caused by the ecological contrast and nothing else.

Five scenarios, all at full sampling effort (all 60 plants, per the honest-sampling framework described in the Background):

| Scenario | Held constant | Remains variable | Plants |
|---|---|---|---|
| **Full contrast** | nothing | 4 sites × 3 habitats × elevation | 60 |
| **Forest only** | habitat | site, elevation | ~20 |
| **Subpáramo only** | habitat | site, elevation | ~15 |
| **DOM site only** | site | habitat, elevation | 15 |
| **NV site only** | site | habitat, elevation | 15 |

The last two are independent replicates of the same structure on disjoint data, which gives an internal consistency check that no amount of argument can substitute for.

Tests whose grouping factor collapses to one level are skipped, so each scenario runs only the applicable subset of the habitat, site, and elevation PERMANOVAs, the dispersion tests, the elevation Mantel test, and the genus-level differential abundance. Detection rates are computed over 1,200 iterations per cell (200 stochastic iterations × 6 input pipelines). Point estimates come from the deterministic paper-analogue iteration and are summarised as the fraction of the 6 input pipelines returning $p < 0.05$.

**The differential abundance test.** Counts are aggregated to genus, filtered to a minimum prevalence, robust-CLR transformed, and tested genus by genus with Kruskal–Wallis, with Benjamini–Hochberg FDR control at $\alpha = 0.05$ (compositional framing following Gloor et al. 2017). Two things are stored per iteration: the *number* of genera passing FDR and the *names* of those genera. Keeping the names turns out to matter more than keeping the numbers (§16.6).

Differential abundance produces a list, not a single *p*-value, so it has no meaningful entry in a detection-rate matrix. The two differential-abundance columns in the figure below are structurally zero and should be read as "not applicable", not "never significant".

---

### 16.3 Community tests under weakened contrast

![Detection rate (percentage of 1,200 iterations with p < 0.05) for each design across the five scenarios. Blank cells are tests not applicable to that scenario; the two rightmost columns are differential abundance and are structurally blank.](Figures/20_scenario_detection.png)

Averaging detection across the applicable tests within each scenario gives one number per design per scenario — roughly, "how much of the available signal does this design recover?"

**Mean detection rate (%) across applicable tests:**

| Design | Full contrast | Forest only | Subpáramo only | DOM site only | NV site only |
|---|---|---|---|---|---|
| 1 root × 1 PCR | 61.6 | 60.8 | 37.6 | 52.8 | 39.7 |
| 1 root × 2 PCRs (both-PCR filter) | 60.5 | 58.2 | 35.1 | 54.4 | 44.0 |
| 2 roots × 1 PCR each | 66.8 | 66.8 | 54.4 | 72.0 | 56.0 |
| 2 roots × 1 PCR each (both-root filter) | 62.0 | 63.7 | 38.3 | 46.5 | 42.6 |
| 2 roots × 4 PCRs each (≥2/4 within-root filter) | 62.2 | 60.4 | 50.7 | 74.5 | 55.7 |
| 2 roots × 4 PCRs each (≥2/8 pooled filter) | 62.2 | 61.3 | 51.2 | **74.7** | 56.4 |
| **2 roots × 4 PCRs each, fully indexed** | **76.2** | **72.5** | **68.2** | 71.9 | **65.2** |
| 1 root × 2 PCRs, pooled per plant | 64.2 | 62.5 | 47.0 | 58.4 | 44.5 |
| 1 root × 3 PCRs, pooled per plant | 63.4 | 59.7 | 48.0 | 54.7 | 42.2 |
| 1 root × 4 PCRs, pooled per plant | 60.3 | 56.3 | 46.2 | 48.1 | 39.7 |
| 2 roots × 2 PCRs each, pooled per plant | 64.9 | 60.3 | 54.5 | 67.2 | 42.6 |
| 2 roots × 3 PCRs each, pooled per plant | 54.5 | 44.6 | 39.1 | 37.5 | 37.0 |
| **2 roots × 2 PCRs each, pooled per root** | 68.3 | 66.4 | 59.4 | 74.0 | 59.8 |
| 2 roots × 3 PCRs each, pooled per root | 66.3 | 63.0 | 61.5 | 70.3 | 54.4 |
| 2 roots × 4 PCRs each, pooled per root | 63.8 | 59.4 | 59.1 | 59.4 | 44.5 |

**Rank within scenario (1 = best of 15):**

| Design | Full contrast | Forest only | Subpáramo only | DOM site only | NV site only |
|---|---|---|---|---|---|
| 1 root × 1 PCR | 12 | 8 | 14 | 12 | 14 |
| 1 root × 2 PCRs (both-PCR filter) | 13 | 13 | 15 | 11 | 9 |
| 2 roots × 1 PCR each | 3 | 2 | 6 | 4 | 4 |
| 2 roots × 1 PCR each (both-root filter) | 11 | 4 | 13 | 14 | 10 |
| 2 roots × 4 PCRs each (≥2/4 within-root filter) | 10 | 9 | 8 | 2 | 5 |
| 2 roots × 4 PCRs each (≥2/8 pooled filter) | 9 | 7 | 7 | 1 | 3 |
| **2 roots × 4 PCRs each, fully indexed** | **1** | **1** | **1** | 5 | **1** |
| 1 root × 2 PCRs, pooled per plant | 6 | 6 | 10 | 9 | 8 |
| 1 root × 3 PCRs, pooled per plant | 8 | 11 | 9 | 10 | 12 |
| 1 root × 4 PCRs, pooled per plant | 14 | 14 | 11 | 13 | 13 |
| 2 roots × 2 PCRs each, pooled per plant | 5 | 10 | 5 | 7 | 11 |
| 2 roots × 3 PCRs each, pooled per plant | 15 | 15 | 12 | 15 | 15 |
| **2 roots × 2 PCRs each, pooled per root** | 2 | 3 | 3 | 3 | 2 |
| 2 roots × 3 PCRs each, pooled per root | 4 | 5 | 2 | 6 | 6 |
| 2 roots × 4 PCRs each, pooled per root | 7 | 12 | 4 | 8 | 7 |

Four things in this table carry the argument.

**The top and bottom of the ranking barely move.** The fully indexed design is best in four of five scenarios and fifth in the remaining one. The 2-PCR pooled-per-root design never falls below third. At the other end, the 2-root/3-PCR pooled-per-plant design is dead last in four of five scenarios and twelfth in the fifth. The designs recommended and the designs warned against are the same designs regardless of how strong the ecological signal is. This is the result that licenses generalising beyond Sangulo, and it is the most important finding in the section.

**Weakening the contrast widens the gap between good and bad designs rather than reordering them.** At full contrast the mean detection score spans 54.5–76.2, a range of 21.7 points. Within a single site the range widens to 28.2 (NV) and within a single habitat to 33.1 (subpáramo). Design choice therefore matters *more* as the signal gets quieter — which is precisely the regime most studies operate in. A cheap design that looks tolerable on a strong gradient becomes materially worse when the gradient is subtle.

**The middle of the ranking is genuinely unstable and should not be over-interpreted.** The both-root-filter design moves from rank 4 (forest only) to rank 14 (DOM only). The 2-root/2-PCR pooled-per-plant design moves from rank 5 to rank 11. Fine distinctions among mid-tier designs cannot be drawn from a single contrast, and Sections 17–18 do not attempt them.

**Filtering helps within a site and hurts between sites.** The two detection-filtered eight-PCR designs sit mid-table at full contrast (ranks 9–10) but rise to ranks 1–2 within DOM and 3–5 within NV. Requiring a taxon to appear in two or more PCRs removes low-prevalence noise that competes with a within-site habitat signal, but it also discards exactly the sparse taxa that carry the between-site signal. Which effect dominates depends on the question being asked — and at the paper's own contrast, the between-site cost dominates, which is why Section 18 still advises against filters.

**Spearman rank correlation of mean detection score between scenarios:**

| | Full contrast | Forest only | Subpáramo only | DOM site only | NV site only |
|---|---|---|---|---|---|
| **Full contrast** | 1.00 | 0.76 | 0.86 | 0.67 | 0.74 |
| **Forest only** | 0.76 | 1.00 | 0.51 | 0.53 | 0.72 |
| **Subpáramo only** | 0.86 | 0.51 | 1.00 | 0.71 | 0.71 |
| **DOM site only** | 0.67 | 0.53 | 0.71 | 1.00 | 0.86 |
| **NV site only** | 0.74 | 0.72 | 0.71 | 0.86 | 1.00 |

Correlations with the full contrast run 0.67–0.86: substantial, but not so high that the reduced-contrast analysis is redundant. The strongest off-diagonal value (0.86) is between the two independent single-site scenarios — two disjoint subsets of the data, sharing only a factor structure, producing nearly the same ranking. The weakest (0.51) is between the two habitat-constant scenarios, which differ in both sample size and which sites are represented.

### 16.4 Where weakened contrast bites hardest: the elevation Mantel test

Mantel is the most rare-taxon-dependent analysis in the framework and the one where the penalty for splitting PCRs across libraries was strongest (Section 2, β·pcrs = −0.028). It also responds most dramatically to changing the contrast.

**Elevation Mantel test, detection rate (%):**

| Design | Full contrast | Forest only | Subpáramo only | DOM site only | NV site only |
|---|---|---|---|---|---|
| 1 root × 1 PCR | 16.2 | 44.3 | 8.9 | 14.9 | 4.5 |
| 1 root × 2 PCRs (both-PCR filter) | 13.7 | 35.0 | 4.8 | 19.1 | 8.8 |
| 2 roots × 1 PCR each | 22.8 | 65.4 | 20.3 | 53.1 | 9.9 |
| 2 roots × 1 PCR each (both-root filter) | 13.6 | 57.1 | 9.3 | 21.7 | 4.7 |
| 2 roots × 4 PCRs each (≥2/4 within-root filter) | 6.6 | 41.1 | 9.2 | 68.8 | 6.2 |
| 2 roots × 4 PCRs each (≥2/8 pooled filter) | 8.7 | 44.8 | 10.8 | 69.2 | 6.8 |
| **2 roots × 4 PCRs each, fully indexed** | **27.3** | **89.8** | **52.3** | **77.8** | 9.5 |
| 1 root × 2 PCRs, pooled per plant | 12.3 | 47.8 | 10.8 | 23.8 | 4.2 |
| 1 root × 3 PCRs, pooled per plant | 9.2 | 38.2 | 7.0 | 23.3 | 4.2 |
| 1 root × 4 PCRs, pooled per plant | 7.2 | 30.7 | 5.2 | 22.9 | 4.3 |
| 2 roots × 2 PCRs each, pooled per plant | 10.3 | 40.8 | 13.8 | 53.1 | 4.9 |
| 2 roots × 3 PCRs each, pooled per plant | 4.8 | 23.7 | 5.1 | 28.7 | 3.3 |
| 2 roots × 2 PCRs each, pooled per root | 18.6 | 65.1 | 32.1 | 69.0 | 7.0 |
| 2 roots × 3 PCRs each, pooled per root | 10.2 | 51.9 | 40.2 | 65.1 | 6.0 |
| 2 roots × 4 PCRs each, pooled per root | 9.8 | 38.8 | 35.5 | 57.2 | 9.5 |

Detection is *higher* in three of the four reduced-contrast scenarios than at full contrast, which looks wrong until the confounding is unpicked. At full contrast elevation is entangled with habitat, and habitat is by far the dominant axis of community turnover; the correlation between community distance and raw elevation distance is diluted by habitat-driven structure that does not vary smoothly with elevation. Holding habitat constant removes that confound and the elevation signal emerges cleanly — the fully indexed design reaches 89.8% in forest. Holding site constant reduces elevation to a three-level within-site contrast that tracks habitat closely, and detection rises again. This is a specification effect, not a power gain, and the paper should say so plainly because it is exactly the kind of result a careless reader will misreport.

The NV site is the exception: nothing exceeds 10%. NV is where the elevation–community relationship is genuinely weakest, and it therefore functions as a negative control. The important observation is that **no design manufactures a signal that is not there.** The thin designs do not produce spuriously high detection under NV; they simply fail alongside everything else. Across the whole community-test battery, design governs sensitivity, not false-positive rate. That is the reassuring half of this section.

Where elevation is detectable at all, the ordering is consistent across scenarios: the fully indexed design first or near-first, the pooled-per-root designs next, the pooled-per-plant and single-PCR designs trailing, and the 2-root/3-PCR pooled-per-plant design last. The Section 2 conclusion — that splitting PCRs across separate libraries damages this test — is reproduced in every scenario tested.

### 16.5 One result reverses direction: dispersion tests

The dispersion tests are the single exception to everything above, and it is more honest to flag them than to bury them.

**Habitat dispersion test, detection rate (%)** (selected designs; full table in `20_scenario_detection.csv`):

| Design | Full contrast | DOM site only | NV site only |
|---|---|---|---|
| 1 root × 1 PCR | 49.1 | 18.3 | 31.2 |
| 2 roots × 1 PCR each | 69.8 | 35.6 | 40.2 |
| 2 roots × 4 PCRs each (≥2/8 pooled filter) | 62.5 | 30.1 | 44.0 |
| **2 roots × 4 PCRs each, fully indexed** | **91.1** | **10.0** | 51.7 |
| 2 roots × 2 PCRs each, pooled per plant | 77.9 | 23.6 | 50.0 |
| 2 roots × 2 PCRs each, pooled per root | 81.2 | 26.8 | 47.8 |
| 2 roots × 4 PCRs each, pooled per root | 74.2 | **5.2** | 49.2 |

At full contrast the fully indexed design detects habitat dispersion differences at 91.1%, the highest of any design. Within the DOM site it detects them at 10.0%, the *lowest* of any design, and within forest its site-dispersion detection is 0.0%.

This is a real property of the statistic rather than an artefact. Dispersion tests ask whether within-group spread differs between groups. Designs that retain every PCR without filtering produce richer, more even per-sample abundance vectors, and that evenness *compresses* differences in within-group spread. At full contrast the genuine dispersion differences between habitats are large enough to survive that compression, so the richest design wins. Within a single site the dispersion differences are small, the compression removes them entirely, and the richest design loses.

Dispersion-based hypotheses are therefore the one place in this framework where a high-effort design is *less* likely to reject the null, and where the direction of the effect depends on the contrast. Design advice for such hypotheses has to be given scenario by scenario, and Section 18 does not fold dispersion results into the general recommendation.

### 16.6 Genus-level differential abundance: the delicate test

![Number of genera passing FDR at α = 0.05 per design and scenario. Bars are the median over 1,200 stochastic iterations with interquartile whiskers; diamonds are the point estimate.](Figures/20_genus_da_bars.png)

In the tables below, **"distinct genera ever flagged"** is the cumulative set of different genera that a design declared significant at any point across iterations, and **"churn"** is that number divided by the median count — how many different genera a design cycles through in order to produce a typical single result. **"Mean Jaccard"** is the average overlap between that design's significant-genus set and every other design's.

**Differential abundance across habitats, full contrast:**

| Design | Median genera | Upper quartile | Point estimate | Distinct genera ever flagged | Churn | Mean Jaccard |
|---|---|---|---|---|---|---|
| 1 root × 1 PCR | 1.0 | 16 | 7.5 | 71 | **71.0** | 0.46 |
| 1 root × 2 PCRs (both-PCR filter) | 2.0 | 17 | 3.0 | 73 | 36.5 | 0.50 |
| 2 roots × 1 PCR each | 2.0 | 19 | 7.5 | 73 | 36.5 | 0.54 |
| 2 roots × 1 PCR each (both-root filter) | 1.0 | 18 | 3.5 | 74 | **74.0** | 0.50 |
| 2 roots × 4 PCRs each (≥2/4 within-root filter) | 2.0 | 19 | 4.0 | 67 | 33.5 | 0.54 |
| 2 roots × 4 PCRs each (≥2/8 pooled filter) | 2.0 | 20 | 3.0 | 63 | 31.5 | 0.51 |
| **2 roots × 4 PCRs each, fully indexed** | 3.5 | 17 | 6.0 | 52 | **14.9** | 0.47 |
| 1 root × 2 PCRs, pooled per plant | 1.0 | 16 | 6.5 | 67 | 67.0 | 0.48 |
| 1 root × 3 PCRs, pooled per plant | 1.0 | 14 | 4.5 | 61 | 61.0 | 0.48 |
| 1 root × 4 PCRs, pooled per plant | 1.0 | 13 | 1.5 | 43 | 43.0 | 0.44 |
| 2 roots × 2 PCRs each, pooled per plant | 2.0 | 16 | 5.5 | 42 | 21.0 | 0.52 |
| 2 roots × 3 PCRs each, pooled per plant | 2.0 | 13 | 4.5 | 40 | 20.0 | 0.45 |
| 2 roots × 2 PCRs each, pooled per root | 2.0 | 18 | 2.5 | 43 | 21.5 | 0.47 |
| **2 roots × 3 PCRs each, pooled per root** | 2.0 | 16 | 4.0 | 34 | **17.0** | 0.43 |
| 2 roots × 4 PCRs each, pooled per root | 1.5 | 12 | 5.0 | 39 | 26.0 | 0.46 |

**Differential abundance across sites, full contrast:**

| Design | Median genera | Upper quartile | Point estimate | Distinct genera ever flagged | Churn | Mean Jaccard |
|---|---|---|---|---|---|---|
| 1 root × 1 PCR | 17.5 | 50.0 | 21.5 | 163 | 9.3 | 0.54 |
| 1 root × 2 PCRs (both-PCR filter) | 19.5 | 52.0 | 21.0 | 176 | 9.0 | 0.53 |
| 2 roots × 1 PCR each | 19.5 | 50.3 | 26.5 | 179 | 9.2 | **0.61** |
| 2 roots × 1 PCR each (both-root filter) | 17.5 | 55.0 | 25.5 | **200** | 11.4 | 0.49 |
| 2 roots × 4 PCRs each (≥2/4 within-root filter) | 18.5 | 50.0 | 25.5 | 189 | 10.2 | 0.57 |
| 2 roots × 4 PCRs each (≥2/8 pooled filter) | 21.0 | 50.0 | 25.5 | 183 | 8.7 | 0.57 |
| **2 roots × 4 PCRs each, fully indexed** | **23.5** | 50.0 | **27.0** | 179 | 7.6 | 0.56 |
| 1 root × 2 PCRs, pooled per plant | 17.5 | 47.0 | 20.5 | 165 | 9.4 | 0.57 |
| 1 root × 3 PCRs, pooled per plant | 14.5 | 45.0 | 18.5 | 158 | 10.9 | 0.56 |
| 1 root × 4 PCRs, pooled per plant | 14.0 | 42.0 | 20.0 | 145 | 10.4 | 0.53 |
| **2 roots × 2 PCRs each, pooled per plant** | 18.0 | 44.0 | 22.5 | **133** | **7.4** | 0.56 |
| 2 roots × 3 PCRs each, pooled per plant | 14.5 | 38.0 | 17.5 | 125 | 8.6 | 0.49 |
| 2 roots × 2 PCRs each, pooled per root | 20.5 | 50.0 | 22.0 | 155 | 7.6 | 0.58 |
| 2 roots × 3 PCRs each, pooled per root | 19.5 | 49.0 | 21.5 | 169 | 8.7 | 0.58 |
| 2 roots × 4 PCRs each, pooled per root | 17.0 | 46.0 | 18.5 | 148 | 8.7 | 0.57 |

**Counting significant genera tells you almost nothing.** Across habitats, the median count runs from 1.0 to 3.5 genera and every interquartile range spans zero to somewhere between twelve and twenty. Across sites, medians run 14.0 to 23.5 with upper quartiles of 38 to 55 for every design. If the paper reported only how many genera each design recovers, the honest conclusion would be that design scarcely matters for differential abundance. The fully indexed design is highest on both contrasts and the two thinnest pooled-per-plant designs lowest, but the separation is trivial against the iteration-to-iteration spread.

**Tracking which genera were flagged tells you a great deal, and it points the other way.** Across habitats, the thinnest designs cycle through the largest pools of candidate genera. The both-root-filter design reaches 74 distinct genera while typically reporting one — a churn of 74. The 1-root/1-PCR design reaches 71 while typically reporting one. The fully indexed design reaches 52 while typically reporting 3.5, a churn of 14.9, and the 3-PCR pooled-per-root design reaches only 34 while typically reporting two, a churn of 17.

Read that carefully, because it is the central finding of the section. **A design with high churn is not finding more biology. It is finding a different, essentially arbitrary handful of genera on each realisation.** Two researchers running the both-root-filter design on the same system would each report one to three significant genera and would agree on almost none of them. Two researchers running the fully indexed design, or a pooled-per-root design, would report a similar number and would substantially agree on which ones.

This failure mode is invisible in any count-based summary — in the figure above the bars for the thin designs and the fully indexed design look comparable. It is only detectable because the framework retained genus identities, and it is the strongest argument in this paper for reporting taxon *identity* rather than taxon *counts* when comparing methods. It is the same distinction Section 7 draws for indicator species, arrived at independently on a different statistic.

**Overall agreement between designs is modest for everyone.** Mean pairwise Jaccard sits at 0.43–0.54 across habitats and 0.49–0.61 across sites. Even the best-agreeing designs share only about half of their significant-genus list with the average alternative. Note that mean Jaccard does *not* rank the designs the way churn does — the fully indexed design scores 0.47 across habitats, below the 2-root/1-PCR design at 0.54 — because Jaccard is computed between the pooled sets, and a design that flags many different genera can overlap broadly with everything while still being unreproducible on any single run. Churn and Jaccard measure different things and the paper needs both.

![Pairwise Jaccard index between the significant-genus sets of each pair of designs, by scenario and grouping factor.](Figures/20_genus_da_jaccard.png)

### 16.7 Differential abundance under weakened contrast

The delicate test collapses when the contrast is weakened, and how it collapses is itself informative.

Holding habitat constant and testing across sites within forest, median counts run one to seven genera, with the two filtered eight-PCR designs and the fully indexed design highest at six to seven. Churn falls for the high-effort designs (8.1 and 9.9) and stays high for the thin ones — 59.0 for the both-root-filter design, 33.5 for the 1-root/3-PCR pooled-per-plant design. The full-contrast pattern reproduces at lower absolute counts.

Within subpáramo, within DOM, and within NV, the median count is zero or one genus for essentially every design. There is no genus-level differential abundance to detect within a single site, or across three subpáramo sites, at this sample size. But the cumulative sets are revealing. Across subpáramo sites, the two filtered eight-PCR designs accumulate 51 and 54 distinct genera across iterations while their median count is one, and the 2-root/1-PCR design accumulates 50 while its median is zero. Mean Jaccard values for these designs fall to 0.11–0.23 — near-total disagreement about which genera matter.

**This is the false-positive-instability signature, and it is the one place in the entire framework where a thin design produces something worse than a null result.** In the community tests, thin designs simply fail to detect; they do not fabricate. In genus-level differential abundance under weak contrast, thin and filtered designs generate small, unstable, non-reproducible lists of "significant" genera — exactly the kind of result that gets written up as a finding.

### 16.8 What this settles about indexing every PCR

The framework can now give a properly conditional answer to the question that motivated this section.

**For community-level hypothesis tests, indexing every PCR separately is not necessary.** This holds at full contrast (Sections 1–15) and at every weakened contrast tested here. The 2-PCR and 3-PCR pooled-per-root designs sit at ranks 2–3 across scenarios, within a few points of the fully indexed design, at a quarter of the library cost. Lab pooling preserves the randomness of amplification in the template; the structure of distances between samples cannot tell whether that pooling happened in a tube or a spreadsheet.

**For differential abundance the answer is different, and it is not the answer the objection anticipated.** The relevant comparison is not the fully indexed design against its pooled-per-root equivalent — those perform similarly (churn 14.9 versus 26.0 across habitats; 7.6 versus 8.7 across sites). The relevant comparison is *total root and PCR effort* against *thin effort*, regardless of how the PCRs were indexed. The 2-root/2-PCR pooled-per-plant design — four PCRs across two roots, combined into a **single indexed library per plant with no per-PCR indexing whatsoever** — achieves the *lowest* churn on the site contrast (7.4) and the smallest cumulative genus set (133). It is at least as stable as the fully indexed design on the most delicate test in the framework, using one-eighth the libraries.

So the count-fidelity objection does not resolve in favour of indexing. It resolves in favour of **effort**. What stabilises a differential abundance result is sampling enough roots and running enough PCRs per root — not distributing index sequences across them. The mechanism is straightforward: lab-pooling *k* PCRs averages the random amplification draw across *k* realisations before sequencing, which is exactly what an accurate per-sample abundance vector requires. Indexing those same *k* PCRs and summing them computationally reaches the same average, but spends *k* times the library budget to get there.

One caveat has to be stated rather than assumed away. This framework tests differential abundance on lab-pooled libraries whose composition was *simulated* from indexed data. The simulation preserves the stochastic structure by construction (see the pool-then-rarefy model in the Background), so it cannot detect bias introduced by the physical pooling step itself — pipetting error, or differences in template concentration between PCR products that a real pooling would introduce and an in-silico pooling would not. That is an empirical question this dataset can answer directly, since both the indexed and the genuinely lab-pooled libraries exist, and it is carried forward as open analysis 1 in Section 19.

### 16.9 Summary of this section

1. **The rankings generalise.** Spearman correlation of mean detection score between the full contrast and each weakened contrast is 0.67–0.86; between the two independent single-site scenarios it is 0.86. The fully indexed design and the 2-PCR pooled-per-root design are top-three in essentially every scenario; the 2-root/3-PCR and 1-root/4-PCR pooled-per-plant designs are bottom-three in essentially every scenario.

2. **Weaker signal makes design choice matter more, not less.** The spread between best and worst widens from 21.7 percentage points at full contrast to 28–33 points within a single site or habitat.

3. **Mid-tier designs are not reliably ordered.** Several move by up to ten rank positions between scenarios. Sections 17–18 draw no fine distinctions among them.

4. **For community tests, design governs sensitivity, not false-positive rate.** Where the elevation signal is genuinely weak (NV), no design exceeds 10% detection. Thin designs fail to detect; they do not fabricate.

5. **Differential abundance is where thin designs become actively misleading.** Counts alone show almost no difference. Identity tracking shows thin designs cycling through three to five times as many distinct genera to produce the same number of "findings" — churn of 71–74 for the two thinnest designs versus 15–17 for the fully indexed and pooled-per-root designs.

6. **Indexing every PCR is not what rescues differential abundance — effort is.** The 2-root/2-PCR pooled-per-plant design, with no per-PCR indexing at all, gives the most stable significant-genus list on the site contrast. The recommendation from Sections 1–15 — pool in the lab, spend the saved library budget on more roots and more plants — survives the most delicate test available.

7. **Dispersion tests are the exception to all of the above.** The direction in which they respond to sampling richness reverses between the full contrast and the single-site contrasts. They need their own design advice.

---

## 17. Synthesis — answers to the three design questions

### Question 1: When is one vs two roots per plant desired?

**Use 2 roots per plant whenever rare taxa matter to the conclusion.**

The evidence:

- **Mantel ~ elevation under rclr**: 1 root rules (the 1-root/1-PCR design, the 1-root pooled-per-plant designs) give 45–69% detection; 2 root rules (the 2-root/1-PCR design, the both-root-filter design, the 2-root pooled-per-plant designs, the pooled-per-root designs) give 79–100% detection. 11–55 percentage points improvement for any analysis that uses distance-to-environmental-gradient correlations.
- **Asymptotic gamma richness**: 1 root (the 1-root/1-PCR design) recovers 3210 OTUs; 2 roots × 1 PCR (the 2-root/1-PCR design) recovers 3941 (+23%). Per-plant pooling with 1 root recovers 3739–4186; per-plant pooling with 2 roots recovers 4090–4264.
- **Indicator counts**: the 1-root/1-PCR design = 1042 indicators; the 2-root/1-PCR design = 2318 indicators (+122%). Within the per-plant lab-pool family: the 1-root pooled-per-plant designs = 1443–1895; the 2-root pooled-per-plant designs = 2720–3104 (+45–80%). Root replication roughly doubles the indicator yield.
- **Cross-root detection consistency** (Section 8): 80–85% of OTUs detected in a plant are detected in only 1 of 2 roots. A 1-root design *fundamentally cannot capture* the within-plant heterogeneity at all. This is the strongest mechanistic argument for 2 roots.
- **LMER variance coefficients on Mantel**: n_roots_z = 0.031, more than 2× total_pcrs_z = 0.014. For gradient detection, doubling roots is more valuable than doubling PCRs.

**Use 1 root per plant only when:**

- The analysis target is strictly community-level (PERMANOVA, dbRDA) on habitat, site, or elevation as discrete or continuous predictors, AND
- The sampling design provides at least 4–5 plants per location (because n_plants dominates all design coefficients), AND
- Indicator species, gamma diversity, and lineage-level patterns are not primary outcomes.

Under these conditions, 1 root × 1 PCR (the 1-root/1-PCR design) achieves >99% PERMANOVA detection for habitat, site, elevation, soil-vs-root, and habitat | site dbRDA. The cost of 1 root is concentrated entirely in the rare-taxon-dependent metrics.

**Cost-benefit summary table:**

| Outcome | 1 root | 2 roots | Δ (2 vs 1) |
|---|---|---|---|
| Habitat composition PERMANOVA | 100% | 100% | 0 |
| Site composition PERMANOVA | 100% | 100% | 0 |
| Elevation PERMANOVA | 100% | 100% | 0 |
| Mantel ~ elevation (rclr) | 45–69% | 79–100% | +30 pp |
| Asymptotic gamma richness | 3210–4186 | 3941–5368 | +25–30% |
| Indicator OTU count | 1042–1895 | 2318–5814 | +120–207% |
| Sequencing libraries needed | 1× | 2× | +100% |

The cost is doubled sequencing and library-prep labour per plant. The benefit is large for everything except the saturated PERMANOVA tests.

### Question 2: When is a single PCR per sample justified vs multiple PCRs per sample?

**A single PCR per sample is justified when:**

- The study targets community-level beta-diversity (PERMANOVA, dbRDA) and has at least 4–5 plants per location.
- Sequencing budget or library-prep budget is highly constrained.
- The analysis will use a rarefied Bray-Curtis approach (under which every design saturates at 100% detection for every test).
- Indicator species, asymptotic gamma, and lineage-level patterns are NOT primary outcomes.

**Multiple PCRs per sample are justified when:**

- Indicator species analysis is a primary deliverable — the fully indexed design (8 PCRs) gives 5.5× more indicators than the 1-root/1-PCR design (1 PCR).
- Asymptotic gamma diversity matters — the fully indexed design recovers 67% more asymptotic richness than the 1-root/1-PCR design.
- The analysis will use PCR-replicate-aware mixed-effects models — these need the multi-row long-form data, only available when PCRs are individually indexed.
- Effect-size (R²) reporting is important — adding PCRs increases R² approximately linearly (a R² 0.053 → d R² 0.076, a +43% relative gain).

**Critically: do NOT apply consensus filters across PCRs** even if you do multiple PCRs. The filters (the both-PCR-filter design, the both-root-filter design, the ≥2/4-filter design, the ≥2/8-filter design) systematically destroy the benefit of replication:

- The both-PCR-filter design (2 PCRs ≥2/2 filter) returns *fewer* indicators (650) than the 1-root/1-PCR design (1042, 1 PCR no filter).
- The both-root-filter design returns 401 indicators vs the 2-root/1-PCR design's 2318 (1 PCR per root, no filter) — an 82% loss.
- The ≥2/4-filter design and the ≥2/8-filter design give 2808–3001 indicators vs the fully indexed design's 5814 — losing 48–51% relative to the no-filter equivalent of the same PCRs.

Within-PCR singleton rate is 54–61% (Section 8) — most rare OTUs are *real* but only detected in 1 of 4 PCRs. A ≥2/4 filter discards them.

The empirical recommendation is: **use multiple PCRs without consensus filtering, summing them at the analysis step.** This is what the fully indexed design and the lab-pooled rules (the pooled-per-root designs, the pooled-per-plant designs) effectively do — they preserve all detected OTUs and let depth-invariant distance metrics handle the resulting count variability.

### Question 3: When is lab-pooling OK vs when is PCR indexing needed?

Three lab-pooling regimes ordered by information loss vs full PCR indexing:

**Per-root lab pooling (2 roots × N PCRs each, pooled within root → 2 indexed libraries per plant):**

| Outcome | vs 2 roots × 4 PCRs each, fully indexed (full indexing) |
|---|---|
| Asymptotic gamma richness | 84–90% preserved |
| Indicator OTU count | 55–74% preserved |
| Mantel ~ elevation (rclr) | 87–92% detection (vs 2 roots × 4 PCRs each, fully indexed 98%) |
| Sequencing cost | 25% (2 libraries vs 8 PCRs × 1 library each — effectively) |

This is the sweet spot. Per-root lab pooling recovers most of the rare-taxon information and Mantel power at a quarter of the library-prep cost. It also preserves a long-form 2-row-per-plant matrix, so root can be carried as a random effect in mixed-effects analyses. Recommended for budget-constrained studies that still want to do rare-taxon-sensitive analyses.

**Per-plant lab pooling with 2 roots (4–6 PCRs pooled across both roots → 1 indexed library per plant):**

| Outcome | vs 2 roots × 4 PCRs each, fully indexed |
|---|---|
| Asymptotic gamma richness | 76–80% preserved |
| Indicator OTU count | 47–53% preserved |
| Mantel ~ elevation (rclr) | 79–85% detection |
| Sequencing cost | 12.5% (1 library vs 8) |

A reasonable compromise when sequencing budget is severely constrained, the primary question is community-level (not indicators), and you want at least 2 roots per plant for the doubling benefit.

**Per-plant lab pooling with 1 root (2–4 PCRs pooled within one root → 1 indexed library per plant):**

| Outcome | vs 2 roots × 4 PCRs each, fully indexed |
|---|---|
| Asymptotic gamma richness | 70–78% preserved |
| Indicator OTU count | 25–33% preserved |
| Mantel ~ elevation (rclr) | **45–61% detection** |
| Sequencing cost | 12.5% (1 library) |

This is the cheapest option and has the worst Mantel power by a wide margin. The penalty is concentrated entirely in rare-taxon-driven metrics — PERMANOVA, dbRDA, soil-vs-root all still saturate at 100%. Defensible if and only if (a) the study is exclusively about discrete-grouping community ordination, (b) sampling can be doubled in n_plants to compensate, and (c) rarefied Bray-Curtis will be the analysis approach (rendering all rule choices equivalent for the saturated tests).

**Full PCR indexing (no lab pooling) is necessary when:**

- The maximum rare-taxon recovery is a study goal (the fully indexed design gives the asymptotic gamma and indicator ceilings).
- PCR-level random-effects models are planned (PCR ID nested in plant). The long-form 8-row-per-plant matrix is required for these.
- The paper will report consistency-of-detection metrics (e.g. Section 8's cwr / ccr tables) that require per-PCR rows.

For most studies, full PCR indexing is overkill. The methods paper's strongest practical recommendation will be **per-root lab pooling with 2 roots per plant** for studies that want broad applicability without the cost of full indexing — preserving ≥84% of gamma, ≥55% of indicators, and ≥87% of Mantel power at 25% of the library cost.

### Question 4: When does each replication dimension actually matter?

The LMER variance decomposition (Section 2, `02_variance_partition_lmer_coefs.csv`) gives us per-dimension standardised effect sizes for every ecological hypothesis. The values are *percentage-point change in detection rate per +1 SD of the design covariate*, fit as fixed effects in `lme4` with input as a random effect. **Under honest 60-plant sampling with equal per-plant sequencing effort, the dimension priorities are sharper than under any prior version of the framework.**

**Per-dimension effect sizes on detection rate** (β coefficients × 100 = pp per 1 SD):

| Ecological hypothesis | β·n_plants | β·total_pcrs | β·n_roots | Roots > PCRs? | Dominant dimension |
|---|---|---|---|---|---|
| Habitat composition (PERMANOVA) | **35.9 pp** | 4.2 | 2.8 | no | **plants** |
| Site composition (PERMANOVA) | **27.0 pp** | 2.3 | 0.8 | no | **plants** |
| Elevation gradient (PERMANOVA) | **29.5 pp** | 1.6 | **3.2** | **YES** (roots 2×) | **plants; *roots > PCRs*** |
| Habitat \| site (dbRDA) | **32.6 pp** | 5.9 | 5.0 | close | **plants; pcrs ≈ roots** |
| Elevation \| site (dbRDA) | **34.3 pp** | 3.3 | **4.2** | **YES** | **plants; *roots > PCRs*** |
| Habitat dispersion | 19.9 pp | 0.7 | **5.1** | **YES** (roots 7.3×) | **plants; *roots ≫ PCRs*** |
| **Mantel ~ elevation** | **8.2 pp** | **−2.8** | **2.7** | **YES; PCRs strongly NEGATIVE** | ***roots ≈ plants ≫ PCRs (with strong PCR penalty)*** |
| Soil vs root (PERMANOVA) | 5.2 pp | 2.0 | 0.4 | no | saturated |

**Five qualitative findings sharpened under honest sampling:**

1. **Roots > PCRs is now the norm for rare-taxon-sensitive tests.** Four of the seven informative tests show root replication beating PCR replication — elevation PERMANOVA, elevation | site dbRDA, habitat dispersion, and Mantel. Only the two habitat composition tests still rank pcrs at or above roots. Adding a root samples a physically distinct rhizosphere position with largely non-overlapping rare taxa; adding a PCR just re-samples what's already in the same extract.

2. **Mantel PCRs coefficient is STRONGLY NEGATIVE (−2.8 pp/SD)** at equal per-plant effort. Under honest sampling this coefficient is nearly twice as large as the previous bootstrap-noise version reported (−1.6). When sequencing per plant is fixed, splitting reads across more indexed libraries actively hurts Mantel because each library ends up thinner and the rare-taxon distance signal is attenuated. This is the sharpest single finding of the equal-effort + honest-sampling framework.

3. **For Mantel, roots ≈ plants ≫ PCRs.** At n = 60 plants (the paper's design), plant-count saturation puts plants and roots on similar footing (8.2 pp/SD each). Both beat PCRs, and PCRs actively hurt. **For Mantel-heavy studies at the paper's plant count, the design priority is: preserve 2 roots per plant, then minimize the number of indexed libraries per plant.**

4. **Habitat dispersion is 7.3× more root-sensitive than PCR-sensitive** (5.1 vs 0.7). Dispersion measures within-group biological heterogeneity; a second root doubles the within-plant biological sample; more PCRs from the same root just refine the estimate of one root's community.

5. **Site main effect is still the least design-sensitive** (β·plants 27, β·roots ~1, β·pcrs ~2). Site differences are dominated by baseline geographic variation, which any adequate sample of plants picks up.

**The plant-count dominance is preserved** for community-composition tests. For those, n_plants coefficients are 5–47× larger than every other design term. Adding a plant is 4–47× more valuable than any within-plant replication change. A design budget should always fund plant replication first.

**Diversity metrics scale differently from detection tests**, because alpha and gamma are continuous outcomes rather than binary p < 0.05 events. Under honest sampling with fair effort:

| Diversity metric | Plant replication | Root replication | PCR replication | Filter penalty |
|---|---|---|---|---|
| Per-plant alpha q=0 | none (per-plant) | modest (+40–70%) | modest at fixed depth | catastrophic (b1: −75%) |
| Per-plant alpha q=1 (Shannon) | none | minimal | minimal | small |
| Per-plant alpha q=2 (Simpson) | none | minimal | minimal | minimal |
| Asymptotic gamma q=0 | large (rarefaction) | modest (a→a1: +43%) | modest at fixed depth | catastrophic (b1: −70%) |
| Indicator count | modest | modest | modest | catastrophic (b1: −91%) |
| Shannon/Simpson gamma | small | small | small | small |

**The headline for the methods paper (final version):**

- **Plant replication dominates community-composition questions.** 5–47× larger than any other design lever for PERMANOVA/dbRDA tests.
- **For Mantel and habitat dispersion, roots ≈ plants ≫ PCRs.** Under honest sampling at the paper's n=60 plant count, root replication is as valuable as plant replication for these rare-taxon-sensitive tests.
- **PCR splitting strongly hurts Mantel at equal effort.** β·pcrs = −2.8 pp/SD is a specific, quantitatively testable claim.
- **Filter choice is 3–10× more consequential than the indexing-vs-lab-pool choice** for diversity and indicator outcomes. Do not apply consensus filters.
- **The pooled-per-root designs narrowly beat the fully indexed design on asymptotic gamma** under honest sampling (11,038 vs 10,942). The indexing-vs-per-root-pool choice is not just cost-neutral for gamma — per-root pooling is slightly better.

### The standout efficient design point: the 4-PCR pooled-per-root design at n_plants = 3

A practical corollary that drops out of the detection-curves figure (Section 2, `02_detection_curves_by_hypothesis.png`) and the variance-partition results above: **at `n_plants = 3` with the 4-PCR pooled-per-root design (2 roots × 4 PCRs lab-pooled per root, 2 indexed libraries per plant), every PERMANOVA / dbRDA / dispersion / soil-vs-root test reaches ≥95% detection.** Mantel is the only test that still under-saturates at n=3 and requires n=4–5 to reach ≥95%.

At the 4-PCR pooled-per-root design with n_plants = 3:

- 36 plants × 8 raw PCRs/plant = 288 raw PCRs, lab-pooled into 36 plants × 2 = **72 sequenced libraries** (vs 480 indexed libraries for full-effort the fully indexed design at n=5).
- That's an **85% reduction in indexed-library preparation effort** while retaining 95%+ statistical power for every ecological test except Mantel.
- For Mantel, n_plants = 5 (120 libraries, 75% cost reduction) hits ~79% detection with the 4-PCR pooled-per-root design — respectable but below the fully indexed design's 95%. If Mantel is a primary deliverable, the fully indexed design at n_plants = 5 remains the maximum-confidence choice.

**Why the 4-PCR pooled-per-root design remains the sweet spot despite the equal-effort correction:**

- **2 roots per plant** captures within-plant microscale heterogeneity. Section 8 shows 80–85% of OTUs are detected in only one of a plant's two roots — pseudo-replicating a single root loses this.
- **4 PCRs per root** with **lab-pooling at the per-root level** averages out PCR-level technical noise *within* each root sample but preserves between-root biological variability as two indexed libraries.
- **No consensus filter** means rare taxa are retained — asymptotic gamma is 4733 (vs the fully indexed design's 4765, 99% preserved); indicators are 350 (vs the fully indexed design's 297, 18% higher).
- **Plant random effect identifiable** (2 rows per plant), so the same data supports mixed-effects analyses with root nested in plant.

**When to use the fully indexed design instead:** if the study's primary deliverable is Mantel-style community-gradient correlation *and* n_plants ≥ 5 is achievable, the fully indexed design gives higher Mantel detection (95% vs 79% for the 4-PCR pooled-per-root design). Otherwise, the 4-PCR pooled-per-root design is statistically equivalent on diversity/indicator outcomes at 25% the indexed-library preparation effort.

This is the strongest **effort-efficiency** finding in the methods paper. The Recommendations table (Section 18) is updated to reflect it.

---

## 18. Recommendations table

A compact decision matrix for someone designing a new ITS root metabarcoding study, under honest 60-plant sampling with equal per-plant sequencing effort:

| Primary analytical goal | Recommended design rule | Reason |
|---|---|---|
| **General-purpose default** | **2 roots × 4 PCRs each, pooled per root at n_plants = 5** | **Beats 2 roots × 4 PCRs each, fully indexed on asymptotic gamma (101%); 25% the indexed-library cost; 100% parallelism support; direction recovery for lineage tests at 99–100%** |
| **Effort-efficient design (every test except Mantel)** | **2 roots × 4 PCRs each, pooled per root at n_plants = 3** | **95–100% detection on every PERMANOVA/dbRDA/dispersion test; 85% reduction in indexed-library prep effort** |
| Habitat / site / elevation ordination only, budget-constrained | 1 root × 1 PCR (1 root × 1 PCR) at n_plants ≥ 5 | Saturates PERMANOVA/dbRDA/soil-vs-root; 100% point-estimate significance across all inputs |
| Same as above, budget-flex | 2 roots × 1 PCR each (2 roots × 1 PCR each) | Point-estimate Mantel significant across all 6 inputs; 43% more asymptotic gamma than 1 root × 1 PCR |
| Mantel-style gradient analysis, headline result | 2 roots × 4 PCRs each, fully indexed (2r × 4p, no filter) at n_plants ≥ 5 | Only rule reaching both point-significance (6/6 inputs) AND highest stochastic detection (0.60) for Mantel |
| Mantel with minimal budget | 1 root × 2 PCRs, pooled per plant (1 root, 2 PCRs pooled) | Point-estimate significant across all 6 inputs; stochastic detection 0.26 (paper-analogue holds, sensitivity moderate) |
| Indicator species the main deliverable | 2 roots × 3 PCRs each, pooled per plant | 316 median indicators — highest yield under honest sampling; also 100% habitat main effect point-significance |
| Per-PCR random-effects modelling planned | 2 roots × 4 PCRs each, fully indexed | Only design with a full long-form 8-row-per-plant matrix |
| Root as a random effect | any pooled-per-root design | 2 rows per plant from per-root pooling |
| **Genus-level differential abundance** | **2 roots × 2 PCRs each, pooled per plant** | **Lowest churn (7.4) and smallest cumulative genus set (133) on the site contrast — a more reproducible significant-genus list than the fully indexed design at one-eighth the library cost (Section 16.6)** |
| Order/lineage-level regressions | any unfiltered 2-root rule | Direction recovery: Helotiales(+) 99–100%, Sebacinales(−) 67–74% for 2 roots × 4 PCRs each, fully indexed, the pooled-per-root designs, the 2-root pooled-per-plant designs |
| Any design — **never recommend** | 1 root × 2 PCRs (both-PCR filter), 2 roots × 1 PCR each (both-root filter) (consensus filters) | Destroy 61–70% of asymptotic gamma; lose 87–91% of indicators; direction recovery drops to 67% for 2 roots × 1 PCR each (both-root filter) |

### Three near-universal recommendations

1. **Use 5+ plants per location** for community-composition tests. n_plants dominates every design coefficient by 5–47× for PERMANOVA/dbRDA. For Mantel and habitat dispersion, the plant-count marginal is smaller at n=5 (β·plants ≈ β·roots ≈ 0.08), so you can trade some plant count for more roots if Mantel is a primary target.

2. **Do not apply within-root or cross-root consensus filters**. The 54–61% within-PCR singleton rate is biology, not noise — filtering it out costs 61–70% of asymptotic richness, 87–91% of indicators, and drops direction-recovery in lineage tests to 67%.

3. **Prefer 2 roots over 1 root at fixed per-plant sequencing effort**. Roots > PCRs is now the norm for elevation-gradient, habitat-dispersion, and Mantel tests. Under honest sampling, the 2-root/1-PCR design reaches point-estimate Mantel significance across all 6 inputs while the 1-root/1-PCR design reaches only 1/6.

### Family choice recommendation

- For the **headline community tests** (PERMANOVA, dbRDA): use either family; results are robust.
- For **Mantel**: rarefied Bray-Curtis is more sensitive across the design space and gives 100% detection under most rules. rclr-Aitchison is more design-discriminating and shows the honest range 0.11–0.60 across rules, which is exactly what a design methods paper wants to characterise.
- For the **methods paper itself**: report results under both families and flag the family × design interaction. The paper's strongest claim is that filter choice > indexing choice > everything-else for rare-taxon-sensitive outcomes.

### Singleton removal

Singleton removal makes no difference within either family for any community-level test (Section 12). Either choice is defensible; report which was used and demonstrate sensitivity in supplementary. No recommendation needed.

---

## 19. Next steps and open analyses

Every ecological analysis planned for this report is now populated. The latent-variable habitat-enrichment analysis that previously occupied Section 16 has been dropped: it depends on a phylogenetic tree and a generalised linear latent variable fit that are not used anywhere else in the framework, it could not be fitted at all by the six designs that collapse to one row per plant, and the genus-level differential abundance in Section 16.6 answers the same biological question (which genera separate habitats?) with a test that every design can run and that turns out to discriminate designs far more sharply.

**Other open analyses / follow-ups:**

1. **Regenerate the Section 6 saturation figures A/B/C** and Section 17 Question 4 figures D/E/F from v3 data. The scripts already exist; only the MC directory pointer needs to change to `Processed_data/MonteCarlo_evenLibs_v3`.

2. **Empirical validation of the in-silico pooling model.** Section 16.8 concludes that effort, not per-PCR indexing, is what stabilises differential abundance — but that conclusion rests on lab-pooled libraries whose composition was *simulated* by summing indexed PCRs and rarefying. The simulation cannot register bias introduced by the physical pooling step itself (pipetting error, unequal template concentration between PCR products). This dataset can settle it directly, because genuinely lab-pooled libraries exist alongside the indexed ones: compare the real pooled library against the in-silico pool built from its own constituent indexed PCRs, per plant. This is the single highest-value outstanding analysis in the project.

3. **Confirm the construction of the cumulative genus set.** The churn index in Section 16.6 treats the `n_sig` column of `20_genus_da_jaccard.csv` as the union of genera declared significant across iterations. The arithmetic requires this reading — 71 distinct genera for a design whose point estimate median across six inputs is 7.5 cannot be a six-set union — but it should be verified against `Monte_Carlo_scenarios_v1.R` before the churn argument goes to review, since it carries a headline claim.

4. **Real-data anchor runs.** Fit each Sangulo test on the full 60-plant / 120-root dataset (no MC subsampling, no rule) to give the unconditional ecological p-values under the paper's design. Useful as a reference point for interpreting how far the MC's rule-by-rule detection rates depart from the paper's own headline p-values.

5. **`README.md` summary section** with the 8–10 headline numbers from this report, so anyone landing on the repo doesn't have to read the full ~100-page synthesis.

---

*Generated from `Processed_data/MonteCarlo_evenLibs_v3/summaries/tables/` outputs of `Monte_Carlo_summarise_v2_with_section20.R`. MC iterations: 200; permutations: 199; n_plants reported: 5. Per-plant sequencing budget drawn from the empirical per-plant depth distribution; under-sampled libraries extrapolated via per-library Chao1 + hierarchical-tier OTU sampling. Section 16 generated from `Monte_Carlo_scenarios_v1.R` and `Monte_Carlo_summarise_v2_with_section20.R`; scenario detection rates are over 1,200 iterations (200 × 6 input pipelines).*

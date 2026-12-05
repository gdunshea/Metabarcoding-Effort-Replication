# Signal or Noise? PCR Replication and Sample Number Control Taxonomic Recovery in Root eDNA Studies — Results Synthesis

> Methods and results of a Monte Carlo evaluation of 12 sampling designs on the Andean root mycobiome dataset: 12 designs × 6 bioinformatic variants × 1 to 5 plants per location × 200 random draws, at two read depths, with two distance families and with singletons kept or removed. Unless stated otherwise, numbers are for all plants (5 per location), native read depth, singletons kept, pooled over the six bioinformatic variants.

---

## Background and definitions

### The data

![Study design hierarchy: 12 elevational locations distributed unevenly across 4 sites and 3 habitats; 5 plants per location; 2 roots per plant; 4 PCRs per root.](Figures/schematic_1_data_hierarchy.svg)

The Andean root mycobiome dataset has **12 elevational locations**, each a unique combination of site, habitat and altitudinal level. Locations are unevenly distributed: BEL has no paramo location, MA has no forest location, and forest occurs at two altitudinal levels within BEL and within NV.

| Site | Forest | Subparamo | Paramo | Locations |
|---|---|---|---|---|
| BEL | 2 | 1 | – | 3 |
| DOM | 1 | 1 | 1 | 3 |
| MA | – | 1 | 1 | 2 |
| NV | 2 | 1 | 1 | 4 |
| **Locations per habitat** | **5** | **4** | **3** | **12** |

The analysed inputs hold **60 plants** (25 forest, 20 subparamo, 15 paramo), **2 roots per plant** and **4 PCRs per root**: 480 PCRs. Median reads per PCR are 18,038 (10th percentile 4,067); five PCRs have no reads in the variant without pooling.

### How the libraries were made, and what a PCR tag is

For each root the four PCRs were mixed in equal volume and given one Illumina index: **one library per root, two libraries per plant**. The locus-specific primers carried a different barcode in each PCR, and that barcode is the only thing that lets reads be assigned to a PCR. A study without tagged primers builds exactly the same libraries and simply cannot separate the PCRs afterwards. So "tagged" and "untagged" are not different amounts of sequencing; they are the same libraries with or without the ability to look inside them. Tags can be used in two ways: to apply an occurrence filter (keep an OTU only if it turns up in several PCRs or in both roots), or to model PCRs as replicates nested in root within plant (Section 17).

### The Monte Carlo sampling

The full design (60 plants × 2 roots × 4 PCRs) was sequenced once. Every simulated dataset is a random subsample of it: some of the plants, one or both of their roots, some or all of the PCRs of those roots and, in the equal-depth runs, some of the reads of those PCRs. No read is invented, drawn twice or extrapolated. Each simulated dataset is therefore the data a study would have had if it had been run with fewer plants, one root or fewer PCRs, and the tests run on it show what that study would have concluded.

**Notation.** The sequenced design has $L = 12$ locations, $P = 5$ plants per location, $R = 2$ roots per plant and $M = 4$ PCRs per root, so $L \times P \times R \times M = 480$ PCRs. Within one bioinformatic variant, $y_{prmj}$ is the number of reads of OTU $j$ ($j = 1, \dots, J$) in PCR $m$ of root $r$ of plant $p$, and $N_{prm} = \sum_{j} y_{prmj}$ is the depth of that PCR. A design $d$ is the triple $(R_d, k_d, f_d)$: the number of roots used per plant, $R_d \in \{1, 2\}$; the number of PCRs used per root, $k_d \in \{1, 2, 3, 4\}$; and an occurrence filter $f_d$, which may be absent. Draws are indexed by $i = 1, \dots, I$ with $I = 200$, the number of plants per location by $n \in \{1, \dots, 5\}$, and the variants by $v = 1, \dots, V$ with $V = 6$.

**Starting data.** The six variants are six versions of the same 480 PCRs: DADA2 run with no pooling, with pooling or with pseudo-pooling of samples, each processed with or without the soil samples in the same run. Each variant is a table of the $y_{prmj}$, one row per PCR. Everything below is done separately for each variant.

**How one simulated dataset is built.**

1. **Draw plants.** At each location $\ell$ a simple random sample $S_{i,n,\ell}$ of $n$ of its $P$ plants is taken without replacement, independently among locations, so that

    $$ \Pr\left(S_{i,n,\ell} = s\right) = \binom{P}{n}^{-1} \quad \text{for every subset } s \text{ of } n \text{ plants}. $$

    The plant set of the draw is $S_{i,n} = \bigcup_{\ell=1}^{L} S_{i,n,\ell}$, with $Ln$ plants (12, 24, 36, 48 or 60). For $n = P$ every plant is used: $S_{i,P}$ is the same 60 plants in every draw and there is no plant sampling.

2. **Choose roots and PCRs.** For each plant $p \in S_{i,n}$ the set of roots used is $\mathcal{R}_p$. If $R_d = 1$, one root is chosen with $\Pr(r = 1) = \Pr(r = 2) = 1/2$; if $R_d = 2$, $\mathcal{R}_p = \{1, 2\}$. For each root $r \in \mathcal{R}_p$ a set of PCRs $\mathcal{M}_{pr} \subseteq \{1, 2, 3, 4\}$ of size $k_d$ is chosen, independently among roots and plants, with

    $$ \Pr\left(\mathcal{M}_{pr} = \mu\right) = \binom{M}{k_d}^{-1} \quad \text{for every subset } \mu \text{ of } k_d \text{ PCRs}, $$

    that is 4, 6, 4 or 1 equally likely choices for $k_d = 1, 2, 3, 4$.

3. **Take the reads.** The library of root $r$ holds $N_{pr} = \sum_{m \in \mathcal{M}_{pr}} N_{prm}$ reads. Write $x_{prmj}$ for the reads taken.

    At **native depth** every read is taken, $x_{prmj} = y_{prmj}$. Nothing is thinned, so plants differ in depth as they do in real data and designs with more PCRs have more reads.

    At **$T = 4{,}000$ reads per plant** each root library is thinned to $D_d = T / R_d$ reads (4,000 in one-root designs, 2,000 in each of the two libraries of two-root designs). $D_d$ reads are drawn at random without replacement from the $N_{pr}$ reads of the library, and the PCR and OTU of each drawn read are kept. The thinned counts therefore follow a multivariate hypergeometric distribution over the PCR × OTU cells of the library,

    $$ \Pr\left(\{x_{prmj}\}\right) = \binom{N_{pr}}{D_d}^{-1} \prod_{m \in \mathcal{M}_{pr}} \prod_{j=1}^{J} \binom{y_{prmj}}{x_{prmj}}, \qquad \sum_{m \in \mathcal{M}_{pr}} \sum_{j=1}^{J} x_{prmj} = D_d, $$

    with expectation $\mathrm{E}\left[x_{prmj}\right] = D_d \, y_{prmj} / N_{pr}$. Each PCR thus contributes in proportion to its real yield, as in an equal-volume pool at the bench, and the table of reads per PCR still exists after thinning. If the chosen PCRs hold too few reads ($N_{pr} < D_d$), $\mathcal{M}_{pr}$ is drawn again, uniformly from the choices with $N_{pr} \ge D_d$ (in one-root designs, from such choices in either root of the plant); if there is none, the deepest choice is used with all its reads.

4. **Apply the occurrence filter**, if the design has one. Filters act within each plant, on the PCR-level counts, after the reads are taken, as they would after demultiplexing. Let $a_{prj} = \sum_{m \in \mathcal{M}_{pr}} \mathbf{1}\left[x_{prmj} > 0\right]$ be the number of the root's chosen PCRs in which OTU $j$ occurs. The filtered counts are $\tilde{x}_{prmj} = g_{prj} \, x_{prmj}$, where $g_{prj} \in \{0, 1\}$ is:

    | Filter | OTU $j$ is kept in root $r$ of plant $p$ if | $g_{prj}$ |
    |---|---|---|
    | None | always | $1$ |
    | In both PCRs (1 root × 2 PCRs) | it occurs in both PCRs | $\mathbf{1}\left[a_{prj} = 2\right]$ |
    | In both roots (2 roots × 1 PCR each) | it occurs in both roots | $\mathbf{1}\left[a_{p1j} \ge 1\right] \mathbf{1}\left[a_{p2j} \ge 1\right]$ |
    | In ≥2 of a root's 4 PCRs | it occurs in at least 2 PCRs of that root, whatever happens in the other root | $\mathbf{1}\left[a_{prj} \ge 2\right]$ |
    | In ≥2 of the 8 PCRs | it occurs in at least 2 of the plant's 8 PCRs | $\mathbf{1}\left[a_{p1j} + a_{p2j} \ge 2\right]$ |

    A filter only sets counts to zero; nothing is added, so a filtered design has fewer reads than the same design unfiltered.

5. **Sum to one row per plant.**

    $$ z_{pj} = \sum_{r \in \mathcal{R}_p} \sum_{m \in \mathcal{M}_{pr}} \tilde{x}_{prmj}. $$

    The simulated dataset is the $Ln \times J$ matrix $\mathbf{Z}_{v,d,i,n} = \left[z_{pj}\right]_{p \in S_{i,n}}$, with each plant's site, habitat and elevation. In the three variants processed with soil, the soil samples are added unchanged. All tests are run on $\mathbf{Z}_{v,d,i,n}$.

**What is random in each design.**

| Design | Root | PCRs | Reads (4,000-read runs only) |
|---|---|---|---|
| 1 root × 1, 2 or 3 PCRs (with or without the both-PCR filter) | 1 of 2 at random | 1, 2 or 3 of 4 at random | random |
| 1 root × 4 PCRs | 1 of 2 at random | all | random |
| 2 roots × 1, 2 or 3 PCRs each (with or without the both-root filter) | both | 1, 2 or 3 of 4 at random in each root | random |
| 2 roots × 4 PCRs each (the full design and its two filtered versions) | both | all | random |

For $n < P$ the plant draw is random as well. For $n = P$ at native depth the full design and its two filtered versions ($R_d = 2$, $k_d = 4$) contain no random choice at all: $\mathbf{Z}_{v,d,i,P}$ is the same matrix for every $i$, and the spread among the 200 draws comes only from the randomness inside the tests (permutations, and the rarefaction of rarefied Bray-Curtis). For those three designs a detection rate with all plants at native depth describes six variants, not 1,200 different datasets.

**Number of datasets.** Every combination of variant, design, plants per location, draw and depth is generated:

$$ \underbrace{6}_{\text{variants}} \times \underbrace{12}_{\text{designs}} \times \underbrace{5}_{n} \times \underbrace{200}_{\text{draws}} \times \underbrace{2}_{\text{depths}} = 144{,}000 \text{ datasets}, $$

plus the 144 point estimates described below.

**Pairing.** $S_{i,n}$ does not depend on the design or the depth: within a variant, draw $i$ contains the same plants in all 12 designs and at both depths, so designs are compared on the same plants (Section 4 relies on this). This is achieved through the random seeds. The seed of the plant draw is $s^{\text{plant}}_{v,n,i} = 42 + 10^{6} v + 10^{3} n + i$, and the seed of the root, PCR and read choices is $s^{\text{plant}}_{v,n,i} + 10^{8} q_d$, where $q_d$ is the position of design $d$ in a fixed list. Roots, PCRs and reads are therefore drawn independently among designs, and regenerating the data gives the same datasets.

**Point estimate.** Each design, variant and depth also has one dataset with all 60 plants and a fixed, non-random choice: the first root and the first combination of PCRs in label order. It is one realisation of the design, not an average.

**Why $T = 4{,}000$ reads per plant, and how this differs from rarefaction.** The thinning to $T$ is part of building the datasets, not of analysing them. It exists because at native depth a design with more PCRs also has more reads (about 19,000 reads per plant with 1 root × 1 PCR and 178,000 with the full design), so the effect of adding PCRs or roots cannot be separated from the effect of adding reads. The control gives every design the same number of reads per plant. $T$ has to be a depth that every design can supply from its real reads, and the shallowest plant cannot serve: some PCRs have no reads at all (five in the variant without pooling), so the lowest depth of a 1 root × 1 PCR plant is zero. $T$ was instead set from the real library yields. The reach of design $d$ at depth $T$ is the share of its possible libraries that hold enough reads,

$$ \rho_d(T) = \frac{1}{LPR} \sum_{p, r} \binom{M}{k_d}^{-1} \sum_{\mu \,:\, |\mu| = k_d} \mathbf{1}\left[\, \sum_{m \in \mu} N_{prm} \ge T / R_d \right], $$

taken as the lowest of the six variants. Of the depths examined (2,000, doubling up to 64,000), $T = 4{,}000$ is the largest with $\rho_d(T) \ge 0.90$ in every design; the limiting design is 1 root × 1 PCR, with $\rho = 0.900$ at 4,000 and $0.773$ at 8,000. In a test run on one variant the redraw of step 3 was needed for 10.3% of libraries with 1 root × 1 PCR, 3.8% with 2 roots × 1 PCR each, 0.4% with 1 root × 2 PCRs and for none in the other designs. The 4,000-read runs therefore under-represent weak and failed PCRs in the thinnest designs, which is why plants lost are reported at native depth (Section 10).

The rarefaction used in the analysis is a separate step and does use the shallowest plant. Under rarefied Bray-Curtis every simulated dataset, at native depth and at 4,000 reads alike, is rarefied to the depth of its own shallowest plant, $c = \min_{p \in S_{i,n}} \sum_{j} z_{pj}$ (plants with no reads are dropped first, and no result is produced if $c < 100$): $c$ reads are drawn without replacement from each plant, giving $z^{*}_{pj}$ with $\sum_j z^{*}_{pj} = c$. The dissimilarity between plants $p$ and $q$ is then

$$ \mathrm{BC}_{pq} = 1 - \frac{2 \sum_{j} \min\left(z^{*}_{pj}, z^{*}_{qj}\right)}{\sum_{j} \left(z^{*}_{pj} + z^{*}_{qj}\right)} = 1 - \frac{1}{c} \sum_{j} \min\left(z^{*}_{pj}, z^{*}_{qj}\right). $$

The Sørensen dissimilarity used in Section 8 is the same expression on presence and absence: with $A_p = \{j : z^{*}_{pj} > 0\}$,

$$ \mathrm{SOR}_{pq} = 1 - \frac{2 \left| A_p \cap A_q \right|}{\left| A_p \right| + \left| A_q \right|}. $$

**Tagged and untagged.** A study without PCR tags observes only the library totals $\sum_{m \in \mathcal{M}_{pr}} x_{prmj}$, and a tagged study also observes each $x_{prmj}$. With no filter, both give the same $z_{pj}$, so no test run on $\mathbf{Z}$ can differ between them. Tags change a result only where an analysis uses the $x_{prmj}$ themselves: in the four filtered designs, in the nested models of Section 17, and in measuring PCR-to-PCR variation (Section 8).

**PCR-level tables.** For analyses that treat PCRs as replicates, the table of $\tilde{x}_{prmj}$ with one row per PCR is kept next to $\mathbf{Z}$: for every dataset of the full design, and, for $n = P$, for the first 50 draws and the point estimate of the seven unfiltered designs with more than one PCR per plant.

*Scripts: `Monte_Carlo_Generation_realreads_v2.R` builds the datasets; `Monte_Carlo_diagnostics_realreads_v2.R` runs the tests; `Monte_Carlo_summarise_realreads_v1.R` makes the tables; `Monte_Carlo_scenarios_realreads_v1.R` and `Monte_Carlo_gllvm_realreads_v3.R` produce Sections 16 and 17; `PCR_level_variation_v3.R` produces the PCR-level tables of Section 8; `Monte_Carlo_presence_absence_realreads_v1.R` produces Section 18.*

### The 12 designs

Each design is named by what is done at the bench. The code in the last column is what appears in the output files and is used nowhere else in this document.

| Design | Roots | PCRs per root | Occurrence filter (needs PCR tags) | Code in output files |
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
| 2 roots × 4 PCRs each, OTU kept if in ≥2 of a root's 4 PCRs | 2 | 4 | in at least 2 of the 4 PCRs of a root | `c` |
| 2 roots × 4 PCRs each, OTU kept if in ≥2 of the 8 PCRs | 2 | 4 | in at least 2 of the plant's 8 PCRs | `c2` |

### Two analytical choices that every community test is run under

- **Distance family.** *Rarefied Bray-Curtis*: every plant is randomly subsampled to the read number of the shallowest plant in that dataset, then Bray-Curtis dissimilarity. No result is produced if the shallowest plant has fewer than 100 reads. *rclr* (robust Aitchison): robust centred log-ratio transform, then Euclidean distance, on all reads. A third distance, *rarefied Sørensen* (presence/absence on the same rarefied table as rarefied Bray-Curtis), is used in Section 18.
- **Singletons** kept or removed (OTUs with one read in total in the dataset).

### The tests

| Test | Question |
|---|---|
| PERMANOVA (habitat, site, elevation) | Do group centroids differ, or does composition change along elevation? |
| Conditioned ordination (habitat given site, elevation given site) | Is there a habitat or elevation effect after removing site? |
| Dispersion (habitat) | Do habitats differ in how variable their communities are? |
| Mantel (elevation) | Does community distance track elevation distance? |
| Distance to site centroid ~ habitat × site | The centroid model of the original paper |
| Hill numbers (q0, q1, q2) per plant and per habitat | Richness and diversity |
| Hill number ~ habitat × site | The diversity-decline and parallelism test of the original paper |
| Indicator OTUs per habitat | Which OTUs are associated with a habitat |
| Order relative abundance ~ elevation | The lineage regressions of the original paper |
| Detection consistency (full design only) | In how many PCRs of a root, and how many roots of a plant, is an OTU seen |
| Soil against root (variants with soil only) | Do soil and root communities differ |

**p-values.** The tests are permutation tests with $B = 199$ permutations. With $F_{\text{obs}}$ the statistic of the simulated dataset and $F^{*}_{b}$ the statistic of permutation $b$,

$$ p_{v,d,i,n} = \frac{1 + \#\left\{ b : F^{*}_{b} \ge F_{\text{obs}} \right\}}{B + 1}, $$

so the smallest possible p-value is $1/200 = 0.005$.

**Detection rate** is the share of simulated datasets in which a test gave $p < \alpha$, with $\alpha = 0.05$. For design $d$ and $n$ plants per location,

$$ \mathrm{DR}(d, n) = \frac{1}{\left| \mathcal{I}_{d,n} \right|} \sum_{(v, i) \in \mathcal{I}_{d,n}} \mathbf{1}\left[ p_{v,d,i,n} < \alpha \right], $$

where $\mathcal{I}_{d,n}$ is the set of variant-by-draw combinations in which the test gave a result (at most $V \times I = 1{,}200$).

**Disagreement between two designs** (Section 4) is the share of datasets, built on the same plants, in which a design $d$ and the full design $d^{*}$ fall on different sides of $\alpha$:

$$ \mathrm{FR}(d, d^{*}, n) = \frac{1}{\left| \mathcal{I} \right|} \sum_{(v, i) \in \mathcal{I}} \mathbf{1}\Big[ \mathbf{1}\left[ p_{v,d,i,n} < \alpha \right] \ne \mathbf{1}\left[ p_{v,d^{*},i,n} < \alpha \right] \Big], \qquad \mathcal{I} = \mathcal{I}_{d,n} \cap \mathcal{I}_{d^{*},n}. $$

---

## Executive summary

1. **The number of plants per location decides whether abundance-weighted community tests detect an effect. Roots matter less for that, and the number of PCRs hardly at all.** With rarefied Bray-Curtis the habitat effect is detected in 3 to 4% of datasets with one plant per location, 55 to 87% with two, 96 to 100% with three, and always with four or five, in every design. Plants per location explain 52% of the variation in habitat detection; roots, PCRs and filters together explain under 1% (Section 2).
2. **A second root helps most when plants are few.** With two plants per location and no filter, the habitat effect is detected in 60 to 67% of datasets with one root and 82 to 87% with two. Going from one to four PCRs adds at most 7 percentage points (Section 2).
3. **With all plants and rarefied Bray-Curtis, every design gives the same answer.** Habitat, site, elevation, both conditioned tests and the Mantel test are significant in every dataset that gives a result, in every design, at native depth and at 4,000 reads. (The thinnest designs sometimes give no result because a plant has too few reads to rarefy; Section 10.) In unfiltered designs habitat R² is 0.056 to 0.057 with one root and 0.061 to 0.062 with two, whatever the number of PCRs (Section 1).
4. **rclr distances are not stable on these data.** At native depth the habitat effect is detected in 23 to 94% of datasets depending on design, and in the full design in 0% of datasets for one bioinformatic variant and 97% for another. Site R² climbs from 0.23 to 0.49 as reads per plant go from 19,000 to 178,000. At 4,000 reads the same designs give a habitat R² of 0.11 to 0.16 with one root and 0.28 to 0.30 with two (Sections 1, 3, 5, 12).
5. **Occurrence filters cost a great deal and buy nothing for community tests.** They remove 56 to 83% of the OTUs per plant, leave some plants with no reads, and do not change detection under rarefied Bray-Curtis (Sections 6, 10).
6. **Richness mostly measures effort.** OTUs per plant rise from 101 to 373 across designs at native depth, and still from 85 to 145 when every plant has 4,000 reads. Diversity of common OTUs (q1) is unaffected by the number of PCRs but is 40 to 50% higher with two roots. Asymptotic richness estimates are 2.2 to 3.2 times the observed value and grow with effort, so they are not estimating a fixed total (Section 6).
7. **PCR-to-PCR variation is large in which OTUs are detected and small in where the reads go.** In the full design 56% of a root's OTUs occur in only one of its four PCRs, 44% in at least two and 19% in all four. Across the six variants the single-PCR OTUs hold 0.7 to 1.6% of a root's reads and the OTUs found in at least two PCRs 98.4 to 99.3%. Two PCRs of the same root, at 2,000 reads each, have a Sørensen (presence/absence) dissimilarity of 0.37 to 0.40 and a Bray-Curtis dissimilarity of 0.12 to 0.14; two roots of the same plant 0.62 to 0.69 and 0.69 to 0.74; two plants of the same location 0.82 to 0.89 and 0.93 to 0.96. PCRs within roots carry about 4% of the abundance-weighted variation among PCRs and 13 to 14% of the presence/absence variation; roots within plants carry 24 to 26% and 17 to 20% (Section 8).
8. **So the number of PCRs changes what depends on rare OTUs and not what depends on abundant ones.** From one to four PCRs on one root, at equal depth, OTUs per plant rise from 85 to 111 and the overlap of the indicator list with the full design's from 0.37 to 0.42, while q1 goes only from 14.0 to 14.8 and habitat R² and detection by rarefied Bray-Curtis do not move. With two roots, 7 of the full design's 10.5 habitat-associated genera are recovered with two PCRs per root and 9 with three (Sections 1, 6, 7, 8, 17).
9. **On presence/absence the number of PCRs shows in community tests, but only when plants are few, and mostly through read number.** Rarefied Sørensen detects more than rarefied Bray-Curtis on the same data (habitat, two plants per location, unfiltered designs: 0.98 to 1.00 against 0.60 to 0.87). With one plant per location at native depth, habitat given site is detected in 0.32 of datasets with 1 root × 1 PCR, 0.55 with 1 root × 4 PCRs and 0.77 with the full design; at 4,000 reads per plant the same designs give 0.38, 0.45 and 0.62. With three or more plants per location every unfiltered design detects every compositional effect under Sørensen. Dispersion tests under Sørensen depend strongly on the design (0.38 to 1.00 from the thinnest to the full unfiltered design) (Section 18).
10. **The diversity decline with habitat and its parallelism across sites are robust to design.** The habitat effect on q1 is detected in at least 98% of datasets in every design and the habitat × site interaction in at most 10% (Section 14).
11. **Weakening the contrast does not change the ranking of designs.** Within a single habitat or a single site (15 to 25 plants), site, habitat and elevation effects are still detected in at least 99% of datasets in every design under rarefied Bray-Curtis, with one exception. That exception, elevation within site NV, is detected in 85 to 91% of datasets with one root and always with two, in unfiltered designs (Section 16).
12. **For habitat effects on individual genera, PCR tags only help if the model nests PCR in root within plant for each genus.** That model holds its error rate (0.04 to 0.06 with at least three PCRs per root). The commonly specified joint GLLVM calls 35 genera significant with the real labels and 27 with shuffled labels. A rank test on rclr-transformed genus abundances is unstable and should not be used (Sections 16, 17).

---

## 1. What every design recovers with all plants

Native depth, all 60 plants, six variants pooled (1,200 datasets per design):

| Design | Median reads per plant | Rarefied: datasets with a result (of 1,200) | Rarefied: habitat detected | Rarefied: habitat R² | Rarefied: site R² | rclr: habitat detected | rclr: habitat R² | rclr: site R² |
|---|---|---|---|---|---|---|---|---|
| 1 root × 1 PCR | 19,355 | 344 | 1.00 | 0.056 | 0.107 | 0.37 | 0.068 | 0.230 |
| 1 root × 2 PCRs | 38,583 | 1,200 | 1.00 | 0.057 | 0.110 | 0.44 | 0.073 | 0.302 |
| 1 root × 3 PCRs | 60,263 | 1,200 | 1.00 | 0.057 | 0.110 | 0.39 | 0.069 | 0.340 |
| 1 root × 4 PCRs | 80,036 | 1,200 | 1.00 | 0.057 | 0.110 | 0.32 | 0.064 | 0.373 |
| 1 root × 2 PCRs, OTU kept if in both PCRs | 36,071 | 847 | 1.00 | 0.056 | 0.108 | 0.32 | 0.063 | 0.148 |
| 2 roots × 1 PCR each | 42,515 | 1,116 | 1.00 | 0.061 | 0.119 | 0.65 | 0.099 | 0.347 |
| 2 roots × 2 PCRs each | 87,551 | 1,200 | 1.00 | 0.062 | 0.122 | 0.51 | 0.085 | 0.457 |
| 2 roots × 3 PCRs each | 131,292 | 1,200 | 1.00 | 0.062 | 0.122 | 0.38 | 0.074 | 0.485 |
| 2 roots × 4 PCRs each | 178,034 | 1,200 | 1.00 | 0.062 | 0.122 | 0.36 | 0.078 | 0.494 |
| 2 roots × 1 PCR each, OTU kept if in both roots | 25,912 | 772 | 1.00 | 0.058 | 0.104 | 0.23 | 0.061 | 0.126 |
| 2 roots × 4 PCRs each, OTU kept if in ≥2 of a root's 4 PCRs | 164,284 | 1,200 | 1.00 | 0.062 | 0.123 | 0.94 | 0.166 | 0.282 |
| 2 roots × 4 PCRs each, OTU kept if in ≥2 of the 8 PCRs | 164,752 | 1,200 | 1.00 | 0.063 | 0.123 | 0.87 | 0.142 | 0.344 |

- **Rarefied Bray-Curtis:** habitat is detected in every dataset that gives a result, as are site, elevation, both conditioned tests and the Mantel test. R² depends on the number of roots only (habitat 0.056 to 0.057 with one root, 0.061 to 0.063 with two, the both-roots filter excepted at 0.058) and not on the number of PCRs.
- **Rarefied Bray-Curtis fails to give a result in thin designs.** Rarefying needs every plant to have at least 100 reads. With one root × one PCR only 344 of 1,200 datasets met that, because one weak PCR is enough to stop the analysis. The two thinnest filtered designs lose 29 to 36% of datasets for the same reason.
- **rclr:** detection of habitat ranges from 0.23 to 0.94, R² for site doubles from the thinnest to the deepest design, and the two eight-PCR filter designs behave quite differently from the same data unfiltered (habitat R² 0.142 to 0.166 against 0.078).

rclr detection rates for each test, native depth:

| Design | Habitat | Site | Elevation | Habitat given site | Elevation given site | Habitat dispersion | Mantel, elevation |
|---|---|---|---|---|---|---|---|
| 1 root × 1 PCR | 0.37 | 0.87 | 0.63 | 0.39 | 0.12 | 0.33 | 0.42 |
| 1 root × 2 PCRs | 0.44 | 0.95 | 0.86 | 0.53 | 0.22 | 0.39 | 0.64 |
| 1 root × 3 PCRs | 0.39 | 0.97 | 0.93 | 0.51 | 0.25 | 0.37 | 0.74 |
| 1 root × 4 PCRs | 0.32 | 0.99 | 0.98 | 0.47 | 0.30 | 0.34 | 0.80 |
| 1 root × 2 PCRs, OTU kept if in both PCRs | 0.32 | 0.63 | 0.33 | 0.31 | 0.10 | 0.27 | 0.31 |
| 2 roots × 1 PCR each | 0.65 | 0.95 | 0.82 | 0.80 | 0.44 | 0.40 | 0.46 |
| 2 roots × 2 PCRs each | 0.51 | 1.00 | 0.96 | 0.80 | 0.53 | 0.41 | 0.68 |
| 2 roots × 3 PCRs each | 0.38 | 1.00 | 1.00 | 0.79 | 0.47 | 0.38 | 0.78 |
| 2 roots × 4 PCRs each | 0.36 | 1.00 | 1.00 | 0.89 | 0.35 | 0.08 | 0.74 |
| 2 roots × 1 PCR each, OTU kept if in both roots | 0.23 | 0.51 | 0.24 | 0.28 | 0.15 | 0.17 | 0.23 |
| 2 roots × 4 PCRs each, OTU kept if in ≥2 of a root's 4 PCRs | 0.94 | 1.00 | 0.94 | 1.00 | 0.67 | 0.69 | 0.83 |
| 2 roots × 4 PCRs each, OTU kept if in ≥2 of the 8 PCRs | 0.87 | 1.00 | 0.99 | 1.00 | 0.67 | 0.67 | 0.83 |

The same at 4,000 reads per plant:

| Design | Habitat | Site | Elevation | Habitat given site | Elevation given site | Habitat dispersion | Mantel, elevation |
|---|---|---|---|---|---|---|---|
| 1 root × 1 PCR | 0.67 | 0.95 | 0.66 | 0.68 | 0.42 | 0.47 | 0.29 |
| 1 root × 2 PCRs | 0.79 | 0.96 | 0.78 | 0.83 | 0.56 | 0.38 | 0.34 |
| 1 root × 3 PCRs | 0.82 | 0.98 | 0.85 | 0.87 | 0.59 | 0.36 | 0.32 |
| 1 root × 4 PCRs | 0.82 | 0.99 | 0.88 | 0.88 | 0.60 | 0.31 | 0.34 |
| 1 root × 2 PCRs, OTU kept if in both PCRs | 0.25 | 0.78 | 0.35 | 0.21 | 0.16 | 0.25 | 0.27 |
| 2 roots × 1 PCR each | 1.00 | 1.00 | 0.94 | 1.00 | 0.94 | 0.64 | 0.21 |
| 2 roots × 2 PCRs each | 1.00 | 1.00 | 0.98 | 1.00 | 0.96 | 0.55 | 0.28 |
| 2 roots × 3 PCRs each | 1.00 | 1.00 | 0.99 | 1.00 | 0.98 | 0.52 | 0.31 |
| 2 roots × 4 PCRs each | 1.00 | 1.00 | 1.00 | 1.00 | 0.99 | 0.49 | 0.30 |
| 2 roots × 1 PCR each, OTU kept if in both roots | 0.10 | 0.76 | 0.25 | 0.13 | 0.09 | 0.12 | 0.21 |
| 2 roots × 4 PCRs each, OTU kept if in ≥2 of a root's 4 PCRs | 0.90 | 0.94 | 0.71 | 0.95 | 0.91 | 0.73 | 0.35 |
| 2 roots × 4 PCRs each, OTU kept if in ≥2 of the 8 PCRs | 0.96 | 0.96 | 0.81 | 0.98 | 0.94 | 0.69 | 0.38 |

Effect sizes at 4,000 reads per plant, where every design has the same depth:

| Design | Rarefied: habitat R² | Rarefied: site R² | rclr: habitat detected | rclr: habitat R² | rclr: site R² |
|---|---|---|---|---|---|
| 1 root × 1 PCR | 0.056 | 0.109 | 0.67 | 0.113 | 0.251 |
| 1 root × 2 PCRs | 0.057 | 0.110 | 0.79 | 0.145 | 0.263 |
| 1 root × 3 PCRs | 0.057 | 0.110 | 0.82 | 0.161 | 0.264 |
| 1 root × 4 PCRs | 0.057 | 0.109 | 0.82 | 0.161 | 0.280 |
| 1 root × 2 PCRs, OTU kept if in both PCRs | 0.056 | 0.108 | 0.25 | 0.055 | 0.187 |
| 2 roots × 1 PCR each | 0.065 | 0.129 | 1.00 | 0.279 | 0.255 |
| 2 roots × 2 PCRs each | 0.065 | 0.129 | 1.00 | 0.301 | 0.241 |
| 2 roots × 3 PCRs each | 0.065 | 0.130 | 1.00 | 0.298 | 0.239 |
| 2 roots × 4 PCRs each | 0.065 | 0.129 | 1.00 | 0.287 | 0.247 |
| 2 roots × 1 PCR each, OTU kept if in both roots | 0.058 | 0.112 | 0.10 | 0.037 | 0.187 |
| 2 roots × 4 PCRs each, OTU kept if in ≥2 of a root's 4 PCRs | 0.064 | 0.129 | 0.90 | 0.155 | 0.180 |
| 2 roots × 4 PCRs each, OTU kept if in ≥2 of the 8 PCRs | 0.065 | 0.130 | 0.96 | 0.171 | 0.183 |

With depth equal, rarefied R² is unchanged (it rarefies anyway). In unfiltered designs rclr R² for habitat is two to five times the rarefied value and splits cleanly by number of roots. The data do not say which family is closer to the truth. What they do say is that the rclr answer changes with read depth, with filtering and with the number of roots at equal depth, and the rarefied answer does not.

**Point estimates.** With a fixed choice of roots and PCRs, the share of the six variants giving p < 0.05 under rclr at native depth:

| Design | Habitat | Site | Elevation | Habitat given site | Elevation given site | Habitat dispersion | Mantel, elevation |
|---|---|---|---|---|---|---|---|
| 1 root × 1 PCR | 0.33 | 1.00 | 0.83 | 0.17 | 0.17 | 0.17 | 0.17 |
| 1 root × 2 PCRs | 0.00 | 1.00 | 1.00 | 0.33 | 0.33 | 0.00 | 0.83 |
| 1 root × 3 PCRs | 0.00 | 1.00 | 1.00 | 0.17 | 0.00 | 0.17 | 0.83 |
| 1 root × 4 PCRs | 0.17 | 1.00 | 1.00 | 0.17 | 0.17 | 0.00 | 1.00 |
| 1 root × 2 PCRs, OTU kept if in both PCRs | 0.17 | 0.83 | 0.33 | 0.50 | 0.50 | 0.00 | 0.17 |
| 2 roots × 1 PCR each | 1.00 | 1.00 | 1.00 | 1.00 | 0.17 | 0.50 | 0.50 |
| 2 roots × 2 PCRs each | 0.67 | 1.00 | 1.00 | 1.00 | 0.67 | 0.17 | 0.50 |
| 2 roots × 3 PCRs each | 0.50 | 1.00 | 1.00 | 1.00 | 0.33 | 0.00 | 0.83 |
| 2 roots × 4 PCRs each | 0.33 | 1.00 | 1.00 | 0.83 | 0.33 | 0.00 | 0.50 |
| 2 roots × 1 PCR each, OTU kept if in both roots | 0.17 | 0.50 | 0.17 | 0.67 | 0.50 | 0.33 | 0.00 |
| 2 roots × 4 PCRs each, OTU kept if in ≥2 of a root's 4 PCRs | 1.00 | 1.00 | 1.00 | 1.00 | 0.67 | 0.83 | 0.83 |
| 2 roots × 4 PCRs each, OTU kept if in ≥2 of the 8 PCRs | 0.83 | 1.00 | 1.00 | 1.00 | 0.67 | 0.67 | 0.83 |

Under rarefied Bray-Curtis every point estimate is significant for every test except dispersion (never significant), for all designs that gave a result (one root × one PCR gave none, because a plant fell under 100 reads).

### Figures for this section

*In the figure titles, "depth_native" is native read depth, "depth_004000" is 4,000 reads per plant, "rarefied" is rarefied Bray-Curtis and "dbRDA" is the conditioned ordination test.*

![Detection rate of every test by design, all plants, native depth, rarefied Bray-Curtis.](Figures/realreads_native_rarefied_detection_matrix.png)

![Detection rate of every test by design, all plants, native depth, rclr.](Figures/realreads_native_rclr_detection_matrix.png)

![Detection rate of every test by design, all plants, 4,000 reads per plant, rclr.](Figures/realreads_4000reads_rclr_detection_matrix.png)

---

## 2. Which design dimension matters

Detection of the habitat effect by plants per location, rarefied Bray-Curtis, native depth:

| Design | 1 per location | 2 per location | 3 per location | 4 per location | 5 per location |
|---|---|---|---|---|---|
| 1 root × 1 PCR | 0.04 | 0.60 | 0.98 | 1.00 | 1.00 |
| 1 root × 2 PCRs | 0.03 | 0.65 | 0.98 | 1.00 | 1.00 |
| 1 root × 3 PCRs | 0.04 | 0.66 | 0.99 | 1.00 | 1.00 |
| 1 root × 4 PCRs | 0.04 | 0.67 | 0.99 | 1.00 | 1.00 |
| 1 root × 2 PCRs, OTU kept if in both PCRs | 0.03 | 0.55 | 0.97 | 1.00 | 1.00 |
| 2 roots × 1 PCR each | 0.03 | 0.82 | 1.00 | 1.00 | 1.00 |
| 2 roots × 2 PCRs each | 0.03 | 0.85 | 1.00 | 1.00 | 1.00 |
| 2 roots × 3 PCRs each | 0.04 | 0.85 | 1.00 | 1.00 | 1.00 |
| 2 roots × 4 PCRs each | 0.03 | 0.87 | 1.00 | 1.00 | 1.00 |
| 2 roots × 1 PCR each, OTU kept if in both roots | 0.04 | 0.61 | 0.96 | 1.00 | 1.00 |
| 2 roots × 4 PCRs each, OTU kept if in ≥2 of a root's 4 PCRs | 0.03 | 0.87 | 1.00 | 1.00 | 1.00 |
| 2 roots × 4 PCRs each, OTU kept if in ≥2 of the 8 PCRs | 0.03 | 0.87 | 1.00 | 1.00 | 1.00 |

- One plant per location (12 plants) detects habitat no more often than chance.
- Two per location is where designs differ: 0.60 to 0.67 with one root and 0.82 to 0.87 with two, with the two thin filtered designs lower (0.55 and 0.61).
- Three per location is enough for every design (0.96 or more).
- PCR number moves detection by at most 0.07 (one root: 0.60 with one PCR, 0.67 with four).

The other tests follow the same pattern under rarefied Bray-Curtis. With two plants per location, elevation is detected in 0.79 to 0.98 of datasets, habitat given site in 0.72 to 0.95 and the Mantel test in 0.74 to 0.94; with three, all are at 0.97 or above. Site is the easiest effect: with one plant per location it is already detected in 0.46 to 0.82 of datasets.

The same table under rclr:

| Design | 1 per location | 2 per location | 3 per location | 4 per location | 5 per location |
|---|---|---|---|---|---|
| 1 root × 1 PCR | 0.03 | 0.09 | 0.17 | 0.24 | 0.37 |
| 1 root × 2 PCRs | 0.03 | 0.10 | 0.15 | 0.27 | 0.44 |
| 1 root × 3 PCRs | 0.03 | 0.06 | 0.16 | 0.25 | 0.39 |
| 1 root × 4 PCRs | 0.02 | 0.06 | 0.13 | 0.24 | 0.32 |
| 1 root × 2 PCRs, OTU kept if in both PCRs | 0.03 | 0.09 | 0.14 | 0.21 | 0.32 |
| 2 roots × 1 PCR each | 0.03 | 0.09 | 0.25 | 0.46 | 0.65 |
| 2 roots × 2 PCRs each | 0.01 | 0.09 | 0.25 | 0.41 | 0.51 |
| 2 roots × 3 PCRs each | 0.01 | 0.07 | 0.18 | 0.30 | 0.38 |
| 2 roots × 4 PCRs each | 0.01 | 0.07 | 0.14 | 0.24 | 0.36 |
| 2 roots × 1 PCR each, OTU kept if in both roots | 0.03 | 0.07 | 0.14 | 0.19 | 0.23 |
| 2 roots × 4 PCRs each, OTU kept if in ≥2 of a root's 4 PCRs | 0.02 | 0.10 | 0.38 | 0.76 | 0.94 |
| 2 roots × 4 PCRs each, OTU kept if in ≥2 of the 8 PCRs | 0.01 | 0.06 | 0.28 | 0.67 | 0.87 |

Under rclr the habitat effect is detected in a minority of datasets for most designs even with all plants, and the two eight-PCR filter designs stand apart.

Share of the variation in detection explained by each design dimension (linear model on the per-dataset outcome, terms entered in the order total PCRs, roots, plants, filter):

| Family | Test | Plants per location | Total PCRs per plant | Roots (after PCRs) | Occurrence filter | Unexplained |
|---|---|---|---|---|---|---|
| rarefied | Elevation | 38.9 | 0.4 | 0.0 | 0.0 | 60.7 |
| rarefied | Elevation given site | 45.8 | 0.7 | 0.0 | 0.1 | 53.4 |
| rarefied | Habitat | 51.6 | 0.6 | 0.1 | 0.0 | 47.7 |
| rarefied | Habitat dispersion | 16.5 | 0.8 | 0.2 | 0.1 | 82.4 |
| rarefied | Habitat given site | 44.8 | 0.4 | 0.0 | 0.1 | 54.6 |
| rarefied | Mantel, elevation | 48.8 | 0.3 | 0.0 | 0.0 | 50.8 |
| rarefied | Site | 13.4 | 0.8 | 0.0 | 0.1 | 85.6 |
| rclr | Elevation | 27.2 | 5.4 | 0.1 | 5.5 | 61.9 |
| rclr | Elevation given site | 8.5 | 2.0 | 0.5 | 0.5 | 88.5 |
| rclr | Habitat | 16.2 | 1.5 | 0.2 | 0.3 | 81.8 |
| rclr | Habitat dispersion | 7.7 | 2.2 | 0.0 | 0.0 | 90.1 |
| rclr | Habitat given site | 23.1 | 4.1 | 0.5 | 0.5 | 71.9 |
| rclr | Mantel, elevation | 15.7 | 2.9 | 0.4 | 1.0 | 79.9 |
| rclr | Site | 27.0 | 4.1 | 0.1 | 5.6 | 63.2 |

Because total PCRs is entered before roots, the roots column is what roots add beyond PCR number. Under rarefied Bray-Curtis only plants per location matters for whether an effect is detected. Section 8 shows why the number of PCRs cannot: PCRs of the same root differ little in where their reads go. Under rclr the design terms matter more, for the reasons in Section 5.

### Figures for this section

*In the figure titles, "depth_native" is native read depth, "depth_004000" is 4,000 reads per plant, "rarefied" is rarefied Bray-Curtis and "dbRDA" is the conditioned ordination test.*

![Detection rate by plants per location for every test and design, native depth, rarefied Bray-Curtis.](Figures/realreads_native_rarefied_detection_by_plants.png)

![Detection rate by plants per location for every test and design, native depth, rclr.](Figures/realreads_native_rclr_detection_by_plants.png)

---

## 3. Bioinformatic variant × design

Under rarefied Bray-Curtis the variant makes no difference: DADA2 pooling explains 0.0% of the variation in detection for every community test, and habitat R² differs by at most 0.007 between variants within a design:

| Design | No pooling | Pooled | Pseudo-pooled | No pooling, soil in run | Pooled, soil in run | Pseudo-pooled, soil in run |
|---|---|---|---|---|---|---|
| 1 root × 1 PCR | 0.054 | 0.055 | 0.055 | 0.057 | 0.057 | 0.057 |
| 1 root × 2 PCRs | 0.055 | 0.055 | 0.056 | 0.058 | 0.059 | 0.059 |
| 1 root × 3 PCRs | 0.055 | 0.055 | 0.056 | 0.059 | 0.059 | 0.059 |
| 1 root × 4 PCRs | 0.054 | 0.055 | 0.055 | 0.058 | 0.059 | 0.059 |
| 1 root × 2 PCRs, OTU kept if in both PCRs | 0.055 | 0.055 | 0.056 | 0.058 | 0.058 | 0.057 |
| 2 roots × 1 PCR each | 0.058 | 0.059 | 0.059 | 0.062 | 0.064 | 0.063 |
| 2 roots × 2 PCRs each | 0.059 | 0.060 | 0.060 | 0.063 | 0.065 | 0.064 |
| 2 roots × 3 PCRs each | 0.059 | 0.060 | 0.060 | 0.063 | 0.065 | 0.064 |
| 2 roots × 4 PCRs each | 0.060 | 0.060 | 0.060 | 0.064 | 0.065 | 0.064 |
| 2 roots × 1 PCR each, OTU kept if in both roots | 0.056 | 0.054 | 0.057 | 0.061 | 0.060 | 0.061 |
| 2 roots × 4 PCRs each, OTU kept if in ≥2 of a root's 4 PCRs | 0.060 | 0.061 | 0.061 | 0.064 | 0.066 | 0.065 |
| 2 roots × 4 PCRs each, OTU kept if in ≥2 of the 8 PCRs | 0.060 | 0.061 | 0.061 | 0.065 | 0.066 | 0.065 |

Under rclr the variant can reverse the conclusion. Detection of the habitat effect, native depth, all plants:

| Design | No pooling | Pooled | Pseudo-pooled | No pooling, soil in run | Pooled, soil in run | Pseudo-pooled, soil in run |
|---|---|---|---|---|---|---|
| 1 root × 1 PCR | 0.27 | 0.51 | 0.21 | 0.33 | 0.52 | 0.38 |
| 1 root × 2 PCRs | 0.23 | 0.58 | 0.36 | 0.34 | 0.55 | 0.56 |
| 1 root × 3 PCRs | 0.26 | 0.55 | 0.30 | 0.23 | 0.48 | 0.49 |
| 1 root × 4 PCRs | 0.24 | 0.45 | 0.20 | 0.12 | 0.42 | 0.49 |
| 1 root × 2 PCRs, OTU kept if in both PCRs | 0.23 | 0.39 | 0.18 | 0.33 | 0.60 | 0.18 |
| 2 roots × 1 PCR each | 0.49 | 0.71 | 0.61 | 0.55 | 0.79 | 0.72 |
| 2 roots × 2 PCRs each | 0.32 | 0.69 | 0.46 | 0.47 | 0.59 | 0.56 |
| 2 roots × 3 PCRs each | 0.23 | 0.71 | 0.24 | 0.20 | 0.38 | 0.51 |
| 2 roots × 4 PCRs each | 0.00 | 0.97 | 0.03 | 0.00 | 0.41 | 0.77 |
| 2 roots × 1 PCR each, OTU kept if in both roots | 0.25 | 0.34 | 0.28 | 0.12 | 0.26 | 0.10 |
| 2 roots × 4 PCRs each, OTU kept if in ≥2 of a root's 4 PCRs | 0.63 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 |
| 2 roots × 4 PCRs each, OTU kept if in ≥2 of the 8 PCRs | 0.24 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 |

In the full design the habitat effect is never detected without pooling and almost always with pooling. Since the plants, roots, PCRs and reads are the same, this difference comes from how DADA2 pooling changes the rare OTUs, which rclr is sensitive to.

---

## 4. Do two designs disagree on the same plants?

With all plants and rarefied Bray-Curtis there is nothing to disagree about (every design is significant every time). With two plants per location, each design against the full design on the same plant draw:

| Design | Paired datasets | Both significant | Only this design | Only the full design | Neither | Disagree |
|---|---|---|---|---|---|---|
| 1 root × 1 PCR | 730 | 0.58 | 0.03 | 0.30 | 0.10 | 0.33 |
| 1 root × 2 PCRs | 1,200 | 0.63 | 0.03 | 0.25 | 0.10 | 0.27 |
| 1 root × 3 PCRs | 1,200 | 0.64 | 0.03 | 0.23 | 0.10 | 0.26 |
| 1 root × 4 PCRs | 1,200 | 0.63 | 0.04 | 0.24 | 0.09 | 0.28 |
| 1 root × 2 PCRs, OTU kept if in both PCRs | 1,038 | 0.53 | 0.02 | 0.33 | 0.12 | 0.35 |
| 2 roots × 1 PCR each | 1,171 | 0.80 | 0.02 | 0.07 | 0.10 | 0.10 |
| 2 roots × 2 PCRs each | 1,200 | 0.82 | 0.03 | 0.05 | 0.10 | 0.08 |
| 2 roots × 3 PCRs each | 1,200 | 0.84 | 0.02 | 0.04 | 0.11 | 0.05 |
| 2 roots × 1 PCR each, OTU kept if in both roots | 992 | 0.59 | 0.02 | 0.27 | 0.11 | 0.30 |
| 2 roots × 4 PCRs each, OTU kept if in ≥2 of a root's 4 PCRs | 1,200 | 0.84 | 0.03 | 0.03 | 0.10 | 0.06 |
| 2 roots × 4 PCRs each, OTU kept if in ≥2 of the 8 PCRs | 1,200 | 0.85 | 0.03 | 0.03 | 0.10 | 0.05 |

One-root designs reach a different conclusion from the full design in 26 to 35% of draws, almost always because the full design is significant and the one-root design is not. Two-root unfiltered designs disagree in 5 to 10%.

---

## 5. Effect sizes and read depth

The three tables of Section 1 hold the effect sizes. The pattern that matters:

- **Rarefied Bray-Curtis** gives the same habitat R² at native depth (0.056 to 0.063) and at 4,000 reads (0.056 to 0.065).
- **rclr at native depth** gives a habitat R² of 0.064 to 0.099 in unfiltered designs and a site R² that rises with reads per plant: 0.230 at 19,000 reads (one root × one PCR), 0.373 at 80,000 (one root × four PCRs), 0.494 at 178,000 (the full design).
- **rclr at 4,000 reads** gives a site R² of 0.239 to 0.280 and a habitat R² of 0.113 to 0.161 with one root and 0.279 to 0.301 with two, in unfiltered designs.

Two-dimensional NMDS stress points the same way (Section 11): in unfiltered designs 0.03 to 0.06 under rclr against 0.23 to 0.26 under rarefied Bray-Curtis. A stress that low means the rclr distances are dominated by one or two gradients. A plausible reading is that those gradients are read depth at native depth and the number of OTUs per plant at equal depth, both of which differ among sites and habitats. That has not been tested directly here.

### Figures for this section

*In the figure titles, "depth_native" is native read depth, "depth_004000" is 4,000 reads per plant, "rarefied" is rarefied Bray-Curtis and "dbRDA" is the conditioned ordination test.*

![Habitat R² by design and bioinformatic variant, all plants, native depth, rarefied Bray-Curtis.](Figures/realreads_native_rarefied_habitat_R2.png)

![Habitat R² by design and bioinformatic variant, all plants, native depth, rclr.](Figures/realreads_native_rclr_habitat_R2.png)

![Habitat R² by design and bioinformatic variant, all plants, 4,000 reads per plant, rclr.](Figures/realreads_4000reads_rclr_habitat_R2.png)

---

## 6. Alpha and gamma diversity

Per plant (medians over plants and datasets):

| Design | Native: reads per plant | Native: OTUs (q0) | Native: q1 | Native: q2 | 4,000 reads: OTUs (q0) | 4,000 reads: q1 | 4,000 reads: q2 |
|---|---|---|---|---|---|---|---|
| 1 root × 1 PCR | 19,355 | 101 | 14.0 | 7.3 | 85 | 14.0 | 7.4 |
| 1 root × 2 PCRs | 38,583 | 147 | 14.8 | 7.6 | 99 | 14.5 | 7.6 |
| 1 root × 3 PCRs | 60,263 | 185 | 14.9 | 7.7 | 106 | 14.6 | 7.7 |
| 1 root × 4 PCRs | 80,036 | 218 | 15.1 | 7.8 | 111 | 14.8 | 7.8 |
| 1 root × 2 PCRs, OTU kept if in both PCRs | 36,071 | 55 | 12.1 | 6.8 | 39 | 11.5 | 6.6 |
| 2 roots × 1 PCR each | 42,515 | 178 | 19.5 | 9.5 | 120 | 20.9 | 10.2 |
| 2 roots × 2 PCRs each | 87,551 | 261 | 21.0 | 10.1 | 135 | 21.3 | 10.3 |
| 2 roots × 3 PCRs each | 131,292 | 325 | 21.6 | 10.4 | 141 | 21.7 | 10.4 |
| 2 roots × 4 PCRs each | 178,034 | 373 | 22.4 | 10.5 | 145 | 22.0 | 10.5 |
| 2 roots × 1 PCR each, OTU kept if in both roots | 25,912 | 31 | 8.5 | 5.4 | 23 | 8.0 | 5.3 |
| 2 roots × 4 PCRs each, OTU kept if in ≥2 of a root's 4 PCRs | 164,284 | 156 | 19.1 | 9.8 | 67 | 17.3 | 9.4 |
| 2 roots × 4 PCRs each, OTU kept if in ≥2 of the 8 PCRs | 164,752 | 164 | 19.5 | 9.9 | 70 | 17.8 | 9.7 |

- **Richness (q0) follows reads.** At native depth it rises from 101 to 373 across unfiltered designs as reads rise from 19,000 to 178,000.
- **At equal depth richness still rises with PCRs and roots**: 85 to 111 OTUs from one to four PCRs on one root, 120 to 145 on two roots. More PCRs and a second root sample different molecules, not only more reads.
- **q1 and q2 do not depend on PCR number**, at either depth, and are about 40 to 50% higher with two roots (q1: 14.0 to 15.1 with one root, 19.5 to 22.4 with two, native depth).
- **Filters remove most of the OTUs.** At native depth the both-roots filter leaves 31 OTUs per plant against 178 unfiltered, the both-PCRs filter 55 against 147, and the two eight-PCR filters 156 and 164 against 373. q1 falls much less (for the eight-PCR filters 19.1 and 19.5 against 22.4), because what is removed is rare.

Per habitat, all plants of a habitat pooled (observed richness, and the asymptotic estimate for forest):

| Design | Native: forest | Native: subparamo | Native: paramo | Native: forest, asymptotic estimate | 4,000 reads: forest | 4,000 reads: subparamo | 4,000 reads: paramo | 4,000 reads: forest, asymptotic estimate |
|---|---|---|---|---|---|---|---|---|
| 1 root × 1 PCR | 2,492 | 1,420 | 856 | 6,855 | 1,928 | 1,186 | 729 | 5,489 |
| 1 root × 2 PCRs | 3,511 | 2,042 | 1,244 | 9,675 | 2,158 | 1,407 | 843 | 6,135 |
| 1 root × 3 PCRs | 4,285 | 2,496 | 1,572 | 11,961 | 2,302 | 1,541 | 934 | 6,550 |
| 1 root × 4 PCRs | 5,016 | 2,899 | 1,982 | 14,233 | 2,412 | 1,625 | 1,000 | 6,872 |
| 1 root × 2 PCRs, OTU kept if in both PCRs | 1,258 | 725 | 448 | 3,339 | 871 | 526 | 336 | 2,518 |
| 2 roots × 1 PCR each | 3,892 | 2,286 | 1,408 | 10,145 | 2,432 | 1,608 | 985 | 6,479 |
| 2 roots × 2 PCRs each | 5,486 | 3,234 | 2,216 | 14,710 | 2,663 | 1,826 | 1,125 | 7,047 |
| 2 roots × 3 PCRs each | 6,674 | 3,978 | 2,750 | 19,736 | 2,779 | 1,952 | 1,196 | 7,475 |
| 2 roots × 4 PCRs each | 7,682 | 4,670 | 3,194 | 24,375 | 2,860 | 2,030 | 1,238 | 7,839 |
| 2 roots × 1 PCR each, OTU kept if in both roots | 784 | 412 | 245 | 2,050 | 556 | 317 | 177 | 1,558 |
| 2 roots × 4 PCRs each, OTU kept if in ≥2 of a root's 4 PCRs | 2,808 | 1,772 | 1,034 | 6,427 | 1,298 | 865 | 518 | 3,225 |
| 2 roots × 4 PCRs each, OTU kept if in ≥2 of the 8 PCRs | 2,970 | 1,887 | 1,086 | 6,617 | 1,367 | 906 | 543 | 3,367 |

Habitat richness triples from the thinnest to the full design at native depth and still rises by half at equal depth. The asymptotic estimate is 2.2 to 3.2 times the observed value at native depth and keeps growing with effort, so it does not identify a total that designs could be judged against. The ordering of habitats (forest > subparamo > paramo) is the same in every design.

---

## 7. Indicator OTUs

Median number of OTUs with p < 0.05 as indicators of each habitat, and how far the list overlaps with the full design's (mean Jaccard index over the three habitats, same plant draw):

| Design | Native: forest | Native: subparamo | Native: paramo | Native: share of OTUs tested | Native: overlap with full design | 4,000 reads: forest | 4,000 reads: subparamo | 4,000 reads: paramo | 4,000 reads: share of OTUs tested | 4,000 reads: overlap with full design |
|---|---|---|---|---|---|---|---|---|---|---|
| 1 root × 1 PCR | 50 | 17 | 41 | 0.026 | 0.31 | 37 | 15 | 35 | 0.026 | 0.37 |
| 1 root × 2 PCRs | 81 | 27 | 61 | 0.029 | 0.37 | 44 | 20 | 42 | 0.027 | 0.39 |
| 1 root × 3 PCRs | 102 | 34 | 76 | 0.030 | 0.41 | 45 | 22 | 45 | 0.027 | 0.41 |
| 1 root × 4 PCRs | 119 | 42 | 88 | 0.030 | 0.44 | 46 | 24 | 48 | 0.027 | 0.42 |
| 1 root × 2 PCRs, OTU kept if in both PCRs | 29 | 9 | 25 | 0.029 | 0.26 | 16 | 7 | 16 | 0.025 | 0.30 |
| 2 roots × 1 PCR each | 108 | 39 | 85 | 0.036 | 0.45 | 62 | 28 | 61 | 0.034 | 0.52 |
| 2 roots × 2 PCRs each | 160 | 62 | 120 | 0.038 | 0.56 | 67 | 35 | 69 | 0.035 | 0.56 |
| 2 roots × 3 PCRs each | 204 | 80 | 146 | 0.038 | 0.70 | 69 | 39 | 72 | 0.035 | 0.59 |
| 2 roots × 4 PCRs each | 232 | 96 | 166 | 0.037 | – | 71 | 42 | 74 | 0.035 | – |
| 2 roots × 1 PCR each, OTU kept if in both roots | 16 | 5 | 11 | 0.025 | 0.22 | 11 | 5 | 9 | 0.026 | 0.24 |
| 2 roots × 4 PCRs each, OTU kept if in ≥2 of a root's 4 PCRs | 126 | 38 | 86 | 0.052 | 0.47 | 38 | 18 | 37 | 0.040 | 0.48 |
| 2 roots × 4 PCRs each, OTU kept if in ≥2 of the 8 PCRs | 136 | 42 | 93 | 0.053 | 0.49 | 41 | 19 | 41 | 0.041 | 0.49 |

- The number of indicator OTUs scales with effort: in unfiltered designs 50 to 232 for forest at native depth and 37 to 71 at 4,000 reads.
- The lists overlap only partly with the full design's: 0.31 to 0.70 at native depth for unfiltered designs, rising with roots and PCRs.
- **These counts are not corrected for multiple testing.** The significant OTUs are 2.5 to 5.3% of the OTUs tested, which is at or below the 5% expected with no real association. They should be read as "about as many as chance", not as lists of indicators, until a corrected analysis is run.

---

## 8. PCR-to-PCR and root-to-root variation

### How consistently an OTU is detected

Full design, all OTUs detected in a root (for PCRs) or a plant (for roots), all six variants. The PCR classes are cumulative, as an occurrence filter is: "at least 2" includes the OTUs found in 3 and in all 4.

| Share of a root's OTUs found in | Native depth (%) | 4,000 reads per plant (%) |
|---|---|---|
| Exactly 1 of the root's 4 PCRs | 56.2 | 53.2 |
| At least 2 of 4 | 43.8 | 46.8 |
| At least 3 of 4 | 29.9 | 32.0 |
| All 4 | 18.5 | 20.0 |

| Share of a plant's OTUs found in | Native depth (%) | 4,000 reads per plant (%) |
|---|---|---|
| Exactly 1 of the plant's 2 roots | 81.3 | 79.7 |
| Both roots | 18.7 | 20.3 |

- More than half of the OTUs in a root are found in only one of its four PCRs, 44% in at least two, 30% in at least three and fewer than a fifth in all four.
- Four fifths of a plant's OTUs are found in only one of its two roots.
- The figures barely change when depth is equalised, so this is not a depth effect. Without DADA2 pooling the share of single-PCR OTUs is higher (63% against 52% with pooling, native depth).
- Split into exclusive classes the same figures are 56% in exactly one PCR, 14% in exactly two, 11% in exactly three and 19% in all four. There are more OTUs in all four than in exactly two or exactly three because OTUs fall into two groups: abundant ones that every PCR picks up, and rare ones that a PCR picks up only occasionally. Few OTUs are abundant enough to be found in about half of the PCRs.

### How many reads those OTUs hold

The three tables that follow are calculated on the 480 PCR rows of the full design, one root at a time, separately for each of the six variants. Each cell is the median of the six variants, with the lowest and highest variant in brackets; within a variant the figure is the median over the 120 roots.

| An OTU is found in | Share of the root's OTUs (%) | Share of the root's reads (%) |
|---|---|---|
| Exactly 1 of the root's 4 PCRs | 57.0 (47.4 to 61.4) | 1.4 (0.7 to 1.6) |
| At least 2 of 4 | 43.0 (38.6 to 52.6) | 98.6 (98.4 to 99.3) |
| At least 3 of 4 | 29.1 (26.3 to 35.9) | 97.5 (97.0 to 98.6) |
| All 4 | 20.1 (17.3 to 23.3) | 95.1 (93.6 to 96.8) |

- The OTUs found in a single PCR are 47 to 61% of a root's OTUs, depending on the variant, and hold 0.7 to 1.6% of its reads. The OTUs found in at least two PCRs are 39 to 53% of the OTUs and hold 98.4 to 99.3% of the reads; those found in all four are 17 to 23% and hold 94 to 97%.
- This is what an occurrence filter does: keeping the OTUs found in at least 2 of a root's 4 PCRs removes about half to three fifths of the root's OTUs and 1 to 2% of its reads.
- An OTU found in one PCR of a root has a median of 2 to 6 reads there; 69 to 83% have 10 reads or fewer and 3 to 5% have more than 100. An OTU found in all four has a median of 115 to 451 reads in the root. With DADA2 pooling the single-PCR OTUs are fewer and smaller (median 2 reads, 36 to 39% of them a single read); without pooling they have a median of 6 reads and under 1% are a single read.
- Equal depth does not change this. With every PCR rarefied to 2,000 reads (102 to 103 roots whose four PCRs all reach that depth), single-PCR OTUs are 49 to 55% of a root's OTUs and hold 1.4 to 1.8% of its reads; OTUs in at least two PCRs hold 98.2 to 98.7%.

### How different two PCRs, two roots and two plants are

Pairwise dissimilarity between PCRs, by how the two PCRs are related. The 461 to 463 PCRs with at least 2,000 reads, each rarefied to 2,000 reads; mean of 20 rarefactions; median over pairs. Bray-Curtis is weighted by abundance; Sørensen uses presence and absence only. Median of the six variants (lowest to highest).

| The two PCRs come from | Bray-Curtis | Sørensen |
|---|---|---|
| The same root | 0.13 (0.12 to 0.14) | 0.38 (0.37 to 0.40) |
| The two roots of one plant | 0.71 (0.69 to 0.74) | 0.65 (0.62 to 0.69) |
| Two plants of one location | 0.94 (0.93 to 0.96) | 0.86 (0.82 to 0.89) |
| Two locations of one habitat | 0.99 (0.99 to 1.00) | 0.97 (0.95 to 0.98) |
| Two habitats | 1.00 (0.99 to 1.00) | 0.97 (0.96 to 0.98) |

Share of the total variation among the same PCRs at each level of the design (sequential sums of squares of the distance matrix; habitat, then location, plant and root, with what is left being PCRs within roots). Median of the six variants (lowest to highest).

| Level | Bray-Curtis (%) | Sørensen (%) |
|---|---|---|
| Habitat | 4.7 (4.5 to 4.9) | 5.8 (5.1 to 6.8) |
| Location within habitat | 20.9 (19.8 to 22.0) | 23.7 (20.7 to 26.7) |
| Plant within location | 45.7 (45.2 to 46.3) | 38.7 (36.7 to 40.4) |
| Root within plant | 24.7 (23.7 to 25.5) | 18.4 (16.6 to 20.3) |
| PCR within root | 4.2 (3.9 to 4.5) | 13.3 (12.6 to 14.4) |

### What this means

- **PCR-to-PCR variation is large in the list of OTUs.** Two PCRs from the same root extract, at the same depth, have a Sørensen dissimilarity of 0.37 to 0.40, and PCRs within roots carry 13 to 14% of the presence/absence variation.
- **It is small in abundance.** The same two PCRs have a Bray-Curtis dissimilarity of 0.12 to 0.14, and PCRs within roots carry about 4% of the abundance-weighted variation. The OTUs that come and go between PCRs are the ones with a handful of reads.
- **Under both measures PCRs are the smallest source of variation**, below roots within plants (24 to 26% and 17 to 20%) and far below plants within locations (45 to 46% and 37 to 40%). The PCR shares include the random subsampling to 2,000 reads, so they are upper limits.
- **This is why the number of PCRs does not move abundance-weighted community tests.** Those tests compare plants. Two plants of the same location differ by 0.93 to 0.96 in Bray-Curtis; a plant's profile built from one PCR differs from the profile built from another PCR of the same root by about 0.13. Adding PCRs refines something that is already small against the differences being tested.
- **It is also why a second root matters.** Two roots of the same plant differ by 0.69 to 0.74 in Bray-Curtis, most of the way to two different plants. One root is a poor sample of a plant; one PCR is a fair sample of a root's abundant fungi.
- **Where rare OTUs are counted, PCR number matters**: richness and gamma richness (Section 6), indicator lists (Section 7), how many genera can be tested and which are called (Section 17), what an occurrence filter removes, and community tests on presence/absence when plants are few (Section 18).
- **The six variants agree.** Every figure above has the same ordering in all six; pooling in DADA2 lowers the share of single-PCR OTUs (47 to 50% against 56 to 61%) without changing where the variation sits.

*Source of the three PCR-level tables: `PCR_level_variation_v3.R`, run on the PCR rows of the six input tables.*

---

## 9. Soil against root

This test exists only under rclr and only for the three variants that include soil samples.

| Design | Native, detected: no pooling | Native, detected: pooled | Native, detected: pseudo-pooled | Native, R²: no pooling | Native, R²: pooled | Native, R²: pseudo-pooled | 4,000 reads, R²: no pooling | 4,000 reads, R²: pooled | 4,000 reads, R²: pseudo-pooled |
|---|---|---|---|---|---|---|---|---|---|
| 1 root × 1 PCR | 1.00 | 1.00 | 1.00 | 0.044 | 0.068 | 0.098 | 0.056 | 0.102 | 0.104 |
| 1 root × 2 PCRs | 0.91 | 1.00 | 1.00 | 0.039 | 0.047 | 0.080 | 0.054 | 0.099 | 0.102 |
| 1 root × 3 PCRs | 0.85 | 0.97 | 1.00 | 0.037 | 0.043 | 0.066 | 0.055 | 0.098 | 0.099 |
| 1 root × 4 PCRs | 0.58 | 0.94 | 1.00 | 0.031 | 0.040 | 0.059 | 0.059 | 0.098 | 0.098 |
| 1 root × 2 PCRs, OTU kept if in both PCRs | 1.00 | 1.00 | 1.00 | 0.060 | 0.093 | 0.119 | 0.070 | 0.130 | 0.125 |
| 2 roots × 1 PCR each | 0.79 | 0.98 | 1.00 | 0.034 | 0.038 | 0.072 | 0.053 | 0.094 | 0.104 |
| 2 roots × 2 PCRs each | 0.38 | 0.56 | 0.82 | 0.023 | 0.029 | 0.041 | 0.054 | 0.091 | 0.100 |
| 2 roots × 3 PCRs each | 0.17 | 0.04 | 0.58 | 0.020 | 0.020 | 0.029 | 0.054 | 0.088 | 0.098 |
| 2 roots × 4 PCRs each | 0.09 | 0.00 | 0.90 | 0.025 | 0.016 | 0.032 | 0.055 | 0.087 | 0.097 |
| 2 roots × 1 PCR each, OTU kept if in both roots | 1.00 | 1.00 | 1.00 | 0.065 | 0.109 | 0.123 | 0.074 | 0.133 | 0.135 |
| 2 roots × 4 PCRs each, OTU kept if in ≥2 of a root's 4 PCRs | 1.00 | 0.99 | 1.00 | 0.044 | 0.035 | 0.087 | 0.069 | 0.126 | 0.120 |
| 2 roots × 4 PCRs each, OTU kept if in ≥2 of the 8 PCRs | 1.00 | 0.97 | 1.00 | 0.043 | 0.033 | 0.081 | 0.068 | 0.125 | 0.120 |

At 4,000 reads per plant soil and root communities differ in every dataset of every design (R² 0.053 to 0.135). At native depth detection collapses in exactly the designs with the most root reads (two roots × two to four PCRs) and depends on the variant: for the full design 0.09 without pooling, 0.00 with pooling and 0.90 with pseudo-pooling. Soil libraries have a median of about 64,000 reads, so root plants in the deepest designs have up to nearly three times the soil depth. This is the same depth sensitivity of rclr as in Section 5, and it means the soil-against-root result should be taken from the equal-depth runs.

---

## 10. Plants and datasets lost

Native depth, all plants:

| Design | Plants with no reads (%) | Datasets losing at least one plant (share) | Lowest reads in any plant | Rarefied result obtained, 5 per location (share) | Rarefied result obtained, 2 per location (share) |
|---|---|---|---|---|---|
| 1 root × 1 PCR | 0.57 | 0.30 | 1 | 0.29 | 0.61 |
| 1 root × 2 PCRs | 0.00 | 0.00 | 2,366 | 1.00 | 1.00 |
| 1 root × 3 PCRs | 0.00 | 0.00 | 5,149 | 1.00 | 1.00 |
| 1 root × 4 PCRs | 0.00 | 0.00 | 8,393 | 1.00 | 1.00 |
| 1 root × 2 PCRs, OTU kept if in both PCRs | 2.51 | 0.76 | 2 | 0.71 | 0.86 |
| 2 roots × 1 PCR each | 0.00 | 0.00 | 32 | 0.93 | 0.98 |
| 2 roots × 2 PCRs each | 0.00 | 0.00 | 8,626 | 1.00 | 1.00 |
| 2 roots × 3 PCRs each | 0.00 | 0.00 | 15,648 | 1.00 | 1.00 |
| 2 roots × 4 PCRs each | 0.00 | 0.00 | 29,567 | 1.00 | 1.00 |
| 2 roots × 1 PCR each, OTU kept if in both roots | 3.08 | 0.84 | 2 | 0.64 | 0.83 |
| 2 roots × 4 PCRs each, OTU kept if in ≥2 of a root's 4 PCRs | 0.00 | 0.00 | 27,218 | 1.00 | 1.00 |
| 2 roots × 4 PCRs each, OTU kept if in ≥2 of the 8 PCRs | 0.00 | 0.00 | 28,588 | 1.00 | 1.00 |

- A single PCR can fail outright: with one root × one PCR 0.57% of plants have no reads, so 30% of 60-plant datasets lose at least one plant.
- The two thin filters do worse: 2.5 to 3.1% of plants are left with no OTU that passes, and 76 to 84% of datasets lose at least one plant.
- Rarefied Bray-Curtis needs every plant above 100 reads, so the thinnest designs often give no rarefied result: one was obtained in only 29% of 60-plant datasets with one root × one PCR, 64 to 71% with the two thin filters and 93% with two roots × one PCR each. From two PCRs per root upward, without a filter, nothing is lost.

---

## 11. NMDS stress

Median stress of a two-dimensional NMDS, all plants:

| Design | Rarefied, native | Rarefied, 4,000 reads | rclr, native | rclr, 4,000 reads |
|---|---|---|---|---|
| 1 root × 1 PCR | 0.231 | 0.246 | 0.050 | 0.044 |
| 1 root × 2 PCRs | 0.252 | 0.250 | 0.050 | 0.041 |
| 1 root × 3 PCRs | 0.258 | 0.252 | 0.043 | 0.041 |
| 1 root × 4 PCRs | 0.260 | 0.253 | 0.038 | 0.043 |
| 1 root × 2 PCRs, OTU kept if in both PCRs | 0.205 | 0.172 | 0.041 | 0.032 |
| 2 roots × 1 PCR each | 0.259 | 0.258 | 0.058 | 0.039 |
| 2 roots × 2 PCRs each | 0.264 | 0.260 | 0.042 | 0.038 |
| 2 roots × 3 PCRs each | 0.263 | 0.261 | 0.036 | 0.039 |
| 2 roots × 4 PCRs each | 0.263 | 0.262 | 0.032 | 0.039 |
| 2 roots × 1 PCR each, OTU kept if in both roots | 0.145 | 0.143 | 0.022 | 0.023 |
| 2 roots × 4 PCRs each, OTU kept if in ≥2 of a root's 4 PCRs | 0.260 | 0.247 | 0.076 | 0.052 |
| 2 roots × 4 PCRs each, OTU kept if in ≥2 of the 8 PCRs | 0.263 | 0.250 | 0.078 | 0.053 |

Under rarefied Bray-Curtis stress is above 0.2 in unfiltered designs, which is poor for two dimensions and typical of communities this diverse. Under rclr it is 0.03 to 0.06. That is not a better ordination; it means almost all of the rclr distance lies along one or two axes (Section 5).

---

## 12. Distance family and singletons

Family is the dominant analytical choice; Sections 1, 3 and 5 show it. Singleton removal changes nothing under rarefied Bray-Curtis, and nothing under rclr at native depth. At 4,000 reads it lowers rclr effect sizes and detection in the unfiltered designs:

| Design | Native, rclr habitat R²: singletons kept | Native: removed | 4,000 reads, rclr habitat R²: kept | 4,000 reads: removed | 4,000 reads, rclr elevation detected: kept | 4,000 reads: removed  |
|---|---|---|---|---|---|---|
| 1 root × 1 PCR | 0.068 | 0.069 | 0.113 | 0.108 | 0.66 | 0.56 |
| 1 root × 2 PCRs | 0.073 | 0.075 | 0.145 | 0.135 | 0.78 | 0.69 |
| 1 root × 3 PCRs | 0.069 | 0.069 | 0.161 | 0.147 | 0.85 | 0.74 |
| 1 root × 4 PCRs | 0.064 | 0.064 | 0.161 | 0.150 | 0.88 | 0.77 |
| 1 root × 2 PCRs, OTU kept if in both PCRs | 0.063 | 0.063 | 0.055 | 0.055 | 0.35 | 0.35 |
| 2 roots × 1 PCR each | 0.099 | 0.101 | 0.279 | 0.230 | 0.94 | 0.84 |
| 2 roots × 2 PCRs each | 0.085 | 0.085 | 0.301 | 0.248 | 0.98 | 0.86 |
| 2 roots × 3 PCRs each | 0.074 | 0.074 | 0.298 | 0.246 | 0.99 | 0.88 |
| 2 roots × 4 PCRs each | 0.078 | 0.078 | 0.287 | 0.243 | 1.00 | 0.88 |
| 2 roots × 1 PCR each, OTU kept if in both roots | 0.061 | 0.061 | 0.037 | 0.037 | 0.25 | 0.26 |
| 2 roots × 4 PCRs each, OTU kept if in ≥2 of a root's 4 PCRs | 0.166 | 0.166 | 0.155 | 0.155 | 0.71 | 0.73 |
| 2 roots × 4 PCRs each, OTU kept if in ≥2 of the 8 PCRs | 0.142 | 0.142 | 0.171 | 0.171 | 0.81 | 0.82 |

At equal depth, removing singletons takes about a sixth off the rclr habitat R² of the two-root designs (0.287 to 0.243 in the full design) and cuts detection of the elevation gradient from 1.00 to 0.88. Filtered designs are unaffected because the filters have already removed singletons.

---

## 13. Distance to site centroid ~ habitat × site

The original paper reported habitat F = 14.7 (p < 0.001), site F = 3.6 (p = 0.020) and a non-significant interaction (p = 0.29), read as parallel turnover across sites. Share of datasets with p < 0.05 for each term, native depth, all plants:

| Design | Rarefied: habitat | Rarefied: site | Rarefied: habitat × site | Rarefied: median F, habitat | Rarefied: median F, site | rclr: habitat | rclr: site | rclr: habitat × site |
|---|---|---|---|---|---|---|---|---|
| 1 root × 1 PCR | 0.54 | 0.99 | 0.28 | 3.4 | 9.1 | 0.22 | 0.27 | 0.04 |
| 1 root × 2 PCRs | 0.38 | 1.00 | 0.28 | 2.6 | 8.9 | 0.21 | 0.31 | 0.03 |
| 1 root × 3 PCRs | 0.32 | 1.00 | 0.26 | 2.4 | 8.7 | 0.17 | 0.22 | 0.04 |
| 1 root × 4 PCRs | 0.29 | 1.00 | 0.26 | 2.1 | 8.5 | 0.16 | 0.18 | 0.03 |
| 1 root × 2 PCRs, OTU kept if in both PCRs | 0.41 | 0.93 | 0.17 | 2.7 | 6.4 | 0.23 | 0.21 | 0.06 |
| 2 roots × 1 PCR each | 0.39 | 1.00 | 0.20 | 2.7 | 10.0 | 0.19 | 0.28 | 0.05 |
| 2 roots × 2 PCRs each | 0.31 | 1.00 | 0.17 | 2.4 | 9.6 | 0.10 | 0.20 | 0.10 |
| 2 roots × 3 PCRs each | 0.25 | 1.00 | 0.14 | 2.2 | 9.5 | 0.07 | 0.13 | 0.15 |
| 2 roots × 4 PCRs each | 0.17 | 1.00 | 0.08 | 2.0 | 9.4 | 0.00 | 0.00 | 0.17 |
| 2 roots × 1 PCR each, OTU kept if in both roots | 0.03 | 0.97 | 0.01 | 1.2 | 6.6 | 0.17 | 0.19 | 0.06 |
| 2 roots × 4 PCRs each, OTU kept if in ≥2 of a root's 4 PCRs | 0.20 | 1.00 | 0.33 | 2.3 | 9.9 | 0.17 | 0.17 | 0.00 |
| 2 roots × 4 PCRs each, OTU kept if in ≥2 of the 8 PCRs | 0.17 | 1.00 | 0.33 | 2.3 | 9.9 | 0.00 | 0.17 | 0.00 |

- **The non-significant interaction is mostly reproduced**: it is significant in 1 to 33% of datasets under rarefied Bray-Curtis and 0 to 17% under rclr.
- **The main effects are not reproduced in the paper's form.** Under rarefied Bray-Curtis site is significant almost always (median F 6.4 to 10.0) and habitat in a minority of datasets (median F 1.2 to 3.4), the reverse of the paper's ordering. Under rclr neither is significant in most datasets. Detection of habitat also falls as PCRs and roots are added (0.54 with one root × one PCR, 0.17 in the full design).
- This analysis is sensitive to how the distance to centroid is computed, and it has not been checked here against the paper's own code. It should be before anything is concluded from the difference.

---

## 14. Hill numbers ~ habitat × site

The paper reported a habitat effect on diversity (p = 0.017 for q1) with a non-significant habitat × site interaction (p = 0.21). Share of datasets with p < 0.05, native depth, all plants:

| Design | q1: habitat | q1: site | q1: habitat × site | q1: median F, habitat | q0: habitat | q0: habitat × site | q2: habitat | q2: habitat × site |
|---|---|---|---|---|---|---|---|---|
| 1 root × 1 PCR | 0.98 | 0.02 | 0.06 | 7.6 | 0.88 | 0.02 | 0.84 | 0.06 |
| 1 root × 2 PCRs | 0.99 | 0.03 | 0.08 | 7.8 | 0.90 | 0.01 | 0.89 | 0.07 |
| 1 root × 3 PCRs | 0.99 | 0.05 | 0.10 | 7.3 | 0.96 | 0.01 | 0.89 | 0.08 |
| 1 root × 4 PCRs | 0.98 | 0.06 | 0.10 | 6.6 | 0.99 | 0.01 | 0.88 | 0.11 |
| 1 root × 2 PCRs, OTU kept if in both PCRs | 0.99 | 0.00 | 0.01 | 8.4 | 1.00 | 0.03 | 0.87 | 0.03 |
| 2 roots × 1 PCR each | 1.00 | 0.00 | 0.03 | 9.3 | 0.97 | 0.00 | 0.99 | 0.01 |
| 2 roots × 2 PCRs each | 1.00 | 0.00 | 0.02 | 10.0 | 1.00 | 0.00 | 1.00 | 0.00 |
| 2 roots × 3 PCRs each | 1.00 | 0.00 | 0.01 | 10.3 | 1.00 | 0.00 | 1.00 | 0.00 |
| 2 roots × 4 PCRs each | 1.00 | 0.00 | 0.00 | 10.2 | 1.00 | 0.00 | 1.00 | 0.00 |
| 2 roots × 1 PCR each, OTU kept if in both roots | 1.00 | 0.00 | 0.00 | 9.0 | 1.00 | 0.03 | 0.99 | 0.00 |
| 2 roots × 4 PCRs each, OTU kept if in ≥2 of a root's 4 PCRs | 1.00 | 0.00 | 0.00 | 12.0 | 1.00 | 0.00 | 1.00 | 0.00 |
| 2 roots × 4 PCRs each, OTU kept if in ≥2 of the 8 PCRs | 1.00 | 0.00 | 0.00 | 11.9 | 1.00 | 0.00 | 1.00 | 0.00 |

The habitat effect on q1 is detected in 98 to 100% of datasets in every design and the interaction in at most 10%. Two-root designs give a larger habitat effect (median F 9.0 to 12.0 against 6.6 to 8.4 with one root) and essentially never a significant interaction. This result does not depend on the design. At 4,000 reads the picture is the same for q1 and q2; for richness (q0) a site effect appears in the deeper two-root designs (significant in 58% of datasets for the full design), which native depth does not show.

---

## 15. Order relative abundance ~ elevation

The paper reported Helotiales increasing with elevation (p = 0.016) and Sebacinales decreasing (p = 0.033). Share of datasets in which the slope is significant, and in which it has the paper's direction, native depth, all plants:

| Design | Helotiales: significant | Helotiales: slope positive | Sebacinales: significant | Sebacinales: slope negative |
|---|---|---|---|---|
| 1 root × 1 PCR | 0.043 | 0.85 | 0.027 | 0.70 |
| 1 root × 2 PCRs | 0.041 | 0.86 | 0.017 | 0.74 |
| 1 root × 3 PCRs | 0.033 | 0.85 | 0.011 | 0.73 |
| 1 root × 4 PCRs | 0.030 | 0.86 | 0.013 | 0.75 |
| 1 root × 2 PCRs, OTU kept if in both PCRs | 0.031 | 0.80 | 0.014 | 0.70 |
| 2 roots × 1 PCR each | 0.000 | 0.91 | 0.000 | 0.68 |
| 2 roots × 2 PCRs each | 0.000 | 0.99 | 0.000 | 0.68 |
| 2 roots × 3 PCRs each | 0.000 | 1.00 | 0.000 | 0.67 |
| 2 roots × 4 PCRs each | 0.000 | 1.00 | 0.000 | 0.67 |
| 2 roots × 1 PCR each, OTU kept if in both roots | 0.003 | 0.71 | 0.007 | 0.65 |
| 2 roots × 4 PCRs each, OTU kept if in ≥2 of a root's 4 PCRs | 0.000 | 1.00 | 0.000 | 0.67 |
| 2 roots × 4 PCRs each, OTU kept if in ≥2 of the 8 PCRs | 0.000 | 1.00 | 0.000 | 0.67 |

The direction agrees with the paper: the Helotiales slope is positive in 71 to 100% of datasets and the Sebacinales slope negative in 65 to 75%. But neither is significant in more than 4% of datasets in any design, and never in the two-root unfiltered designs. Either the regression as coded here differs from the paper's, or the paper's significance does not survive this re-analysis. That needs checking against the paper's code before it is reported.

---

## 16. Reduced-contrast scenarios and a genus-level rank test

### What was run

Every simulated dataset with all plants (200 draws × 6 variants per design) was analysed again on four subsets in which one factor is held constant, to see whether the design conclusions depend on the strong habitat contrast of the full dataset. Soil samples were excluded. Each subset gets the tests that still have something to compare. Elevation given site cannot be estimated within subparamo, and elevation given habitat cannot be estimated within site DOM, because there each site (or habitat) has a single elevation.

### Community tests

Lowest and highest detection rate, and lowest and highest median R², across the 12 designs, native depth:

| Subset | Test | Rarefied: detection, lowest to highest design | Rarefied: R², lowest to highest design | rclr: detection, lowest to highest design |
|---|---|---|---|---|
| All plants (60) | Habitat | 1.00 to 1.00 | 0.056 to 0.063 | 0.23 to 0.93 |
| All plants (60) | Site | 1.00 to 1.00 | 0.104 to 0.123 | 0.51 to 1.00 |
| All plants (60) | Elevation | 1.00 to 1.00 | 0.034 to 0.040 | 0.25 to 1.00 |
| All plants (60) | Habitat given site | 1.00 to 1.00 | – | 0.26 to 1.00 |
| All plants (60) | Elevation given site | 1.00 to 1.00 | – | 0.10 to 0.67 |
| All plants (60) | Mantel, elevation | 1.00 to 1.00 | – | 0.22 to 0.83 |
| Forest only (25 plants, 3 sites) | Site | 1.00 to 1.00 | 0.145 to 0.166 | 0.44 to 1.00 |
| Forest only (25 plants, 3 sites) | Elevation | 1.00 to 1.00 | 0.070 to 0.082 | 0.55 to 1.00 |
| Forest only (25 plants, 3 sites) | Elevation given site | 1.00 to 1.00 | – | 0.00 to 0.45 |
| Forest only (25 plants, 3 sites) | Mantel, elevation | 1.00 to 1.00 | – | 0.59 to 1.00 |
| Subparamo only (20 plants, 4 sites) | Site | 1.00 to 1.00 | 0.262 to 0.292 | 0.54 to 1.00 |
| Subparamo only (20 plants, 4 sites) | Elevation | 1.00 to 1.00 | 0.094 to 0.104 | 0.30 to 1.00 |
| Subparamo only (20 plants, 4 sites) | Mantel, elevation | 1.00 to 1.00 | – | 0.34 to 1.00 |
| Site DOM only (15 plants, 3 habitats) | Habitat | 0.99 to 1.00 | 0.226 to 0.257 | 0.48 to 1.00 |
| Site DOM only (15 plants, 3 habitats) | Elevation | 0.99 to 1.00 | 0.126 to 0.150 | 0.36 to 1.00 |
| Site DOM only (15 plants, 3 habitats) | Mantel, elevation | 1.00 to 1.00 | – | 0.41 to 1.00 |
| Site NV only (20 plants, 3 habitats) | Habitat | 1.00 to 1.00 | 0.182 to 0.206 | 0.12 to 0.80 |
| Site NV only (20 plants, 3 habitats) | Elevation | 0.65 to 1.00 | 0.077 to 0.086 | 0.00 to 0.21 |
| Site NV only (20 plants, 3 habitats) | Elevation given habitat | 0.95 to 1.00 | – | 0.34 to 1.00 |
| Site NV only (20 plants, 3 habitats) | Mantel, elevation | 0.98 to 1.00 | – | 0.00 to 0.29 |

- **Under rarefied Bray-Curtis the subsets behave like the full dataset.** With 15 to 25 plants, site, habitat and elevation effects are detected in at least 99% of datasets in every design, in three of the four subsets. Effects are larger within a subset than overall (site R² 0.145 to 0.166 within forest and 0.262 to 0.292 within subparamo, against 0.104 to 0.123 overall; habitat R² 0.226 to 0.257 within DOM and 0.182 to 0.206 within NV, against 0.056 to 0.063 overall).
- **The one weak effect separates designs by number of roots.** Elevation within site NV:

| Design | Elevation detected | Elevation R² | Elevation given habitat detected | Habitat detected |
|---|---|---|---|---|
| 1 root × 1 PCR | 0.85 | 0.078 | 0.99 | 1.00 |
| 1 root × 2 PCRs | 0.89 | 0.078 | 0.99 | 1.00 |
| 1 root × 3 PCRs | 0.90 | 0.079 | 0.99 | 1.00 |
| 1 root × 4 PCRs | 0.91 | 0.078 | 0.99 | 1.00 |
| 1 root × 2 PCRs, OTU kept if in both PCRs | 0.77 | 0.081 | 0.95 | 1.00 |
| 2 roots × 1 PCR each | 1.00 | 0.084 | 1.00 | 1.00 |
| 2 roots × 2 PCRs each | 1.00 | 0.085 | 1.00 | 1.00 |
| 2 roots × 3 PCRs each | 1.00 | 0.086 | 1.00 | 1.00 |
| 2 roots × 4 PCRs each | 1.00 | 0.086 | 1.00 | 1.00 |
| 2 roots × 1 PCR each, OTU kept if in both roots | 0.65 | 0.077 | 0.96 | 1.00 |
| 2 roots × 4 PCRs each, OTU kept if in ≥2 of a root's 4 PCRs | 1.00 | 0.085 | 1.00 | 1.00 |
| 2 roots × 4 PCRs each, OTU kept if in ≥2 of the 8 PCRs | 1.00 | 0.086 | 1.00 | 1.00 |

  One-root designs detect it in 85 to 91% of datasets, two-root unfiltered designs always, and the two thin filtered designs in 65 and 77%. The number of PCRs changes detection by at most 6 points.
- **Under rclr detection varies widely among designs in every subset**, as in the full dataset.

### Genus-level rank test

For each genus occurring in at least 3 plants: Kruskal-Wallis test of rclr-transformed genus abundance among habitats (or sites), one row per plant, Benjamini-Hochberg correction across genera. Full dataset:

| Design | Native: genera tested | Native, habitat: median significant | Native, habitat: middle half of datasets | Native, site: median significant | 4,000 reads: genera tested | 4,000 reads, habitat: median significant | 4,000 reads, habitat: middle half of datasets | 4,000 reads, site: median significant |
|---|---|---|---|---|---|---|---|---|
| 1 root × 1 PCR | 214 | 0.0 | 0 to 42 | 64.0 | 174 | 0.0 | 0 to 60 | 52.0 |
| 1 root × 2 PCRs | 284 | 9.5 | 0 to 87 | 124.0 | 194 | 0.0 | 0 to 80 | 66.0 |
| 1 root × 3 PCRs | 327 | 42.0 | 0 to 117 | 160.0 | 206 | 0.0 | 0 to 91 | 72.0 |
| 1 root × 4 PCRs | 359 | 67.0 | 0 to 147 | 192.0 | 214 | 0.0 | 0 to 86 | 77.0 |
| 1 root × 2 PCRs, OTU kept if in both PCRs | 126 | 0.0 | 0 to 21 | 0.0 | 82 | 0.0 | 0 to 0 | 0.0 |
| 2 roots × 1 PCR each | 311 | 98.0 | 28 to 163 | 168.0 | 226 | 54.0 | 0 to 157 | 113.0 |
| 2 roots × 2 PCRs each | 387 | 131.0 | 60 to 224 | 235.0 | 246 | 67.0 | 0 to 172 | 127.0 |
| 2 roots × 3 PCRs each | 433 | 134.0 | 53 to 234 | 297.0 | 255 | 73.5 | 0 to 176 | 134.0 |
| 2 roots × 4 PCRs each | 466 | 128.5 | 79 to 275 | 333.0 | 261 | 74.0 | 0 to 176 | 138.5 |
| 2 roots × 1 PCR each, OTU kept if in both roots | 72 | 0.0 | 0 to 15 | 0.0 | 46 | 0.0 | 0 to 0 | 0.0 |
| 2 roots × 4 PCRs each, OTU kept if in ≥2 of a root's 4 PCRs | 283 | 39.0 | 20 to 110 | 160.0 | 135 | 0.0 | 0 to 4 | 27.0 |
| 2 roots × 4 PCRs each, OTU kept if in ≥2 of the 8 PCRs | 294 | 56.5 | 0 to 102 | 158.0 | 142 | 0.0 | 0 to 4 | 50.0 |

- **The result is all-or-nothing.** For most designs a quarter of datasets have no significant genus at all while another quarter have a third to two thirds of all tested genera significant (full design, 4,000 reads: median 74 of 261 genera, middle half of datasets 0 to 176).
- **The counts are implausibly high where they are not zero.** In the full design at native depth 333 of 465.5 genera (72%) differ among sites.
- **Within a single site or habitat the median is zero for most designs.** For habitat within DOM it is 0 in nine designs and 40 to 117.5 in the three unfiltered two-root designs with two or more PCRs.

A test that returns nothing or most of the genera, depending on the draw, is not behaving as a genus-by-genus test. The rclr transform centres every plant on its own average, so anything that shifts a whole plant, such as its read depth or its number of OTUs, moves all of its genera together; that would produce exactly this pattern, although it has not been tested directly here. This test should not be used for genus-level inference on data like these. Section 17 gives an alternative that holds its error rate.

---

## 17. Habitat effects on genera when PCRs are tagged: the usual joint model against a correctly nested one

*All 60 plants, native read depth.*

### What was run

- **Data.** All 60 plants, native read depth, six bioinformatic variants (three DADA2 pooling options, each with and without the soil samples in the run). Seven designs that keep PCR-level rows: 2 roots x 4, 3, 2 or 1 PCR each, and 1 root x 4, 3 or 2 PCRs. The full design (2 roots x 4 PCRs) has no random element, so it is fitted once per variant; every other design is fitted on its point estimate and 20 random draws per variant. In total 1,398 datasets-by-tag-use combinations with the real habitat labels and 780 with shuffled labels, each fitted with both models (4,356 fits, none failed).
- **PCR tags used or not used.** The same libraries analysed two ways: one row per PCR (tags used), or the PCR rows summed within each root library (tags not used), which is what an untagged library gives.
- **Joint model.** The GLLVM as it is commonly specified: all genera in one negative binomial model, habitat as predictor, one latent variable, read-depth offset, and random effects for plant and root within plant. In the gllvm package these random effects are one value per plant and per root shared by all genera.
- **Per-genus model.** The same negative binomial model fitted to one genus at a time, so that the plant and root-within-plant effects are estimated for each genus. This is the analysis in which PCR is nested in root within plant for each genus's habitat test. It has no latent variable, so it is not a joint model.
- **Which contrasts are tested.** The 100 most abundant genera are modelled. A genus is tested for a habitat contrast (paramo against forest, subparamo against forest) only if it occurs in at least 3 plants in each of the two habitats. In the full design of one variant (DADA2 without pooling), half of these 100 genera occur in 16 or fewer of the 60 plants and 22 are missing from at least one habitat. Between 44.5 and 68 genera are tested per contrast (medians, by design). Significance is at 0.05 after Benjamini-Hochberg correction within a fit and contrast.
- **Null check.** For every design and variant, the habitat labels were shuffled among whole plants 10 times (each plant keeps all its rows) and both models refitted. No habitat effect exists in those data, so about 5% of tests should have p below 0.05, and the genera called significant are what that design, model and tag use produce by chance.

### Result 1. Only the per-genus model with tags used holds its error rate

Share of tests with p below 0.05 when habitat labels are shuffled (expected 0.05; 60 shuffles and 6,716 to 9,366 tests per cell):

| Design | Joint, tags used | Joint, tags not used | Per genus, tags used | Per genus, tags not used |
|---|---|---|---|---|
| 2 roots x 4 PCRs each | 0.442 | 0.254 | 0.051 | 0.097 |
| 2 roots x 3 PCRs each | 0.410 | 0.243 | 0.058 | 0.096 |
| 2 roots x 2 PCRs each | 0.336 | 0.231 | 0.080 | 0.094 |
| 2 roots x 1 PCR each | 0.195 | (same rows) | 0.089 | (same rows) |
| 1 root x 4 PCRs | 0.376 | 0.163 | 0.039 | 0.234 |
| 1 root x 3 PCRs | 0.326 | 0.158 | 0.041 | 0.218 |
| 1 root x 2 PCRs | 0.246 | 0.140 | 0.046 | 0.195 |

- The joint model is badly miscalibrated everywhere, and worst where there are most PCR rows: 44% of null tests are significant in the full design with tags used. Its plant and root effects do not protect the genus-level tests, because they are shared across genera; each PCR is treated as close to an independent observation of habitat.
- The per-genus model with tags used is at or near 5% whenever each root has at least 3 PCR rows (0.039 to 0.058), and somewhat above it with 2 or 1 PCR per root on two roots (0.080 and 0.089).
- Without tags the per-genus model is about double the nominal rate with two roots (0.094 to 0.097) and four times with one root (0.195 to 0.234). With one root and no tags there is a single row per plant and no random effect can be fitted. An independent check with a standard negative binomial regression (MASS::glm.nb, one root per plant, 40 shuffles, one variant) gave 0.294 among the fits that converged (11% did not), so this is a property of the negative binomial test on one sparse row per plant, not of the fitting code. A quasi-Poisson t-test on the same rows gave 0.077.

### Result 2. Most of what the joint model calls significant is what it produces with no habitat effect

Median number of genera called significant per habitat contrast:

| Design | PCR tags | Joint: real labels | Joint: shuffled | Per genus: real labels | Per genus: shuffled |
|---|---|---|---|---|---|
| 2 roots x 4 PCRs each | used | 35 | 27 | 10.5 | 1 |
| 2 roots x 4 PCRs each | not used | 24 | 9 | 15 | 2 |
| 2 roots x 3 PCRs each | used | 32 | 23 | 11 | 1 |
| 2 roots x 3 PCRs each | not used | 21 | 8 | 15 | 1 |
| 2 roots x 2 PCRs each | used | 23 | 14 | 11 | 1 |
| 2 roots x 2 PCRs each | not used | 16 | 6 | 12 | 1 |
| 2 roots x 1 PCR each | used | 10.5 | 3 | 7 | 1 |
| 1 root x 4 PCRs | used | 24 | 16 | 5 | 0 |
| 1 root x 4 PCRs | not used | 12 | 1 | 18 | 5 |
| 1 root x 3 PCRs | used | 19 | 10 | 5 | 0 |
| 1 root x 3 PCRs | not used | 9 | 1 | 14 | 4 |
| 1 root x 2 PCRs | used | 11 | 5 | 4 | 0 |
| 1 root x 2 PCRs | not used | 6 | 1 | 8.5 | 2 |

- In the full design with tags used the joint model calls 35 genera significant per contrast with the real labels and 27 with shuffled labels. The per-genus model calls 10.5 and 1.
- On identical data the per-genus standard errors are about twice the joint model's with tags used (median ratio 1.99 in the full design) and the joint model has a median of 22 significant genera that the per-genus model does not.
- In the joint model the number of significant genera follows the number of rows, with real and with shuffled labels alike. That is the signature of pseudo-replication, and it means tagging PCRs makes this model worse, not better.

### Result 3. With the correctly nested model, the second root matters more than the number of PCRs

Per-genus model, tags used, compared with the same model on the full design (medians over fits and both contrasts; the full design has a median of 10 to 10.5 significant genera per contrast):

| Design | Genera tested | Significant | Of the full design's significant genera, recovered | Significant but not in the full design | Standard error relative to full design |
|---|---|---|---|---|---|
| 2 roots x 4 PCRs each | 64.5 | 10.5 | 10.5 | 0 | 1.00 |
| 2 roots x 3 PCRs each | 62 | 11 | 9 | 1 | 1.03 |
| 2 roots x 2 PCRs each | 59 | 11 | 7 | 3 | 1.08 |
| 2 roots x 1 PCR each | 51 | 7 | 3.5 | 3 | 1.19 |
| 1 root x 4 PCRs | 54 | 5 | 4 | 0 | 1.27 |
| 1 root x 3 PCRs | 51 | 5 | 4 | 0 | 1.34 |
| 1 root x 2 PCRs | 44.5 | 4 | 3 | 1 | 1.39 |

- Dropping the second root halves the number of significant genera (10.5 to 5) and recovers 4 of the full design's 10, whatever the number of PCRs on the remaining root.
- With two roots, going from 4 to 2 PCRs per root keeps the count (11) but changes which genera are called: 7 of the full design's are recovered and 3 are new. One PCR per root loses about a third of the count and recovers 3.5.
- Fewer PCRs and fewer roots also reduce how many genera can be tested at all (64.5 down to 44.5), because fewer genera reach 3 plants per habitat.
- Where a full-design significant genus is also tested in a reduced design, the direction of the effect agrees (median sign agreement 1.0 in every design).

### What this means for the design questions

- **PCR tags are only useful for genus-level habitat tests if the model nests PCR in root within plant for each genus.** Used that way, with at least 3 PCRs per root, the tests hold their stated error rate. Used in the commonly specified joint model, tags inflate false positives.
- **Without tags the same per-genus analysis is less trustworthy** (about 10% false positives with two roots, about 20% with one), and it calls more genera significant than the tagged analysis does (15 against 10.5 in the full design), so part of that difference is likely to be false positives.
- **A second root buys more than extra PCRs** for detecting habitat-associated genera, as it does for most other analyses in this synthesis.

### Limits

- The per-genus model is not a GLLVM: it has no latent variables and tests each genus on its own. Putting genus-specific plant and root effects into gllvm itself was tried and was not feasible (it estimates one variance per plant rather than per genus, and, in a test on 10 genera with plant and root terms, had not finished after 9 minutes).
- The threshold of 3 plants per habitat was set from shuffled-label fits of a single variant, where it brought the false-positive rate from 0.11 to 0.047. The rates reported above come from all six variants and all designs.
- The number of significant genera in the full design varies widely among the six bioinformatic variants (3 to 20 per contrast, per-genus model, tags used). The medians above hide that.
- The shuffle check treats plants as exchangeable. Plants are grouped in sites, and forest and paramo do not occur at every site, so a habitat effect with the real labels cannot be fully separated from a site effect by any of these models.
- Wald tests are used throughout. The remaining excess in the per-genus model with 1 or 2 PCRs per root (0.080 to 0.089) has not been investigated further.

*Source: `Monte_Carlo_gllvm_realreads_v3.R`, outputs in `Processed_data/MonteCarlo_realreads_v1/gllvm_v3/` (`gllvm_real_vs_shuffled.csv`, `gllvm_null_check.csv`, `gllvm_vs_reference.csv`, `gllvm_joint_vs_per_genus.csv`).*

---

## 18. Community tests on presence/absence

### What was run

The community tests of Sections 1 to 5 use rarefied Bray-Curtis, which is weighted by abundance, and rclr. Section 8 shows that PCR-to-PCR variation is three times larger in presence/absence than in abundance, so the same tests were run on a presence/absence distance. Every simulated dataset (12 designs, 6 variants, 1 to 5 plants per location, 200 draws, both depths; singletons kept) was rarefied once to the depth of its shallowest plant, as in Section 1, and two distances were calculated from that one rarefied table: Bray-Curtis, and Sørensen (the formulas are in "The Monte Carlo sampling"). The two are therefore compared on identical data. The Bray-Curtis results of this run agree with Sections 1 and 2, which used a different rarefaction draw of the same datasets (habitat detection with two plants per location: 0.60 to 0.68 with one root, 0.82 to 0.87 with two).

### Habitat effect by plants per location

Share of datasets in which the habitat effect was detected, with one and with two plants per location:

| Design | Native: Bray-Curtis, 1 per location | Native: Bray-Curtis, 2 | Native: Sørensen, 1 | Native: Sørensen, 2 | 4,000 reads: Bray-Curtis, 1 | 4,000 reads: Bray-Curtis, 2 | 4,000 reads: Sørensen, 1 | 4,000 reads: Sørensen, 2 |
|---|---|---|---|---|---|---|---|---|
| 1 root × 1 PCR | 0.04 | 0.60 | 0.09 | 0.98 | 0.04 | 0.65 | 0.11 | 1.00 |
| 1 root × 2 PCRs | 0.04 | 0.64 | 0.11 | 1.00 | 0.04 | 0.65 | 0.10 | 1.00 |
| 1 root × 3 PCRs | 0.04 | 0.66 | 0.13 | 1.00 | 0.03 | 0.67 | 0.11 | 1.00 |
| 1 root × 4 PCRs | 0.04 | 0.68 | 0.15 | 1.00 | 0.04 | 0.66 | 0.12 | 1.00 |
| 1 root × 2 PCRs, OTU kept if in both PCRs | 0.03 | 0.55 | 0.07 | 0.96 | 0.03 | 0.53 | 0.04 | 0.86 |
| 2 roots × 1 PCR each | 0.03 | 0.82 | 0.13 | 1.00 | 0.02 | 0.85 | 0.11 | 1.00 |
| 2 roots × 2 PCRs each | 0.04 | 0.86 | 0.23 | 1.00 | 0.02 | 0.85 | 0.13 | 1.00 |
| 2 roots × 3 PCRs each | 0.04 | 0.86 | 0.24 | 1.00 | 0.02 | 0.85 | 0.13 | 1.00 |
| 2 roots × 4 PCRs each | 0.03 | 0.87 | 0.25 | 1.00 | 0.02 | 0.86 | 0.14 | 1.00 |
| 2 roots × 1 PCR each, OTU kept if in both roots | 0.04 | 0.61 | 0.04 | 0.87 | 0.04 | 0.65 | 0.03 | 0.80 |
| 2 roots × 4 PCRs each, OTU kept if in ≥2 of a root's 4 PCRs | 0.03 | 0.86 | 0.21 | 1.00 | 0.01 | 0.81 | 0.07 | 1.00 |
| 2 roots × 4 PCRs each, OTU kept if in ≥2 of the 8 PCRs | 0.04 | 0.86 | 0.19 | 1.00 | 0.02 | 0.82 | 0.08 | 1.00 |

- **Sørensen detects more than Bray-Curtis on the same data.** With two plants per location the habitat effect is detected in 0.98 to 1.00 of datasets in unfiltered designs under Sørensen and in 0.60 to 0.87 under Bray-Curtis. In those designs Bray-Curtis detects the effect without Sørensen also detecting it in at most 0.1% of datasets.
- **With three or more plants per location every unfiltered design detects every compositional effect under Sørensen** (habitat, site, elevation, both conditioned tests and the Mantel test: lowest detection 1.00, at either depth; 0.96 with the thin filters included). Under Bray-Curtis the lowest figure for an unfiltered design is 0.90 (elevation given site, three plants per location, one root).
- **With two plants per location and no filter, Sørensen detection is at least 0.95** for all six of those tests, whatever the number of roots and PCRs.
- **With one plant per location the designs separate under Sørensen**, which they do not under Bray-Curtis: at native depth the habitat effect is detected in 0.09, 0.11, 0.13, 0.15 of datasets with one to four PCRs on one root and in 0.13, 0.23, 0.24, 0.25 with one to four PCRs on each of two roots.

### Where the designs separate: one plant per location

Detection with one plant per location (12 plants), for the two tests that remove site first. The second column is the read number each plant is rarefied to at native depth, which is the depth of the shallowest of the 12 plants.

| Design | Reads each plant is rarefied to, native (median) | Habitat given site: Bray-Curtis, native | Habitat given site: Sørensen, native | Habitat given site: Sørensen, 4,000 reads | Elevation given site: Sørensen, native | Elevation given site: Sørensen, 4,000 reads |
|---|---|---|---|---|---|---|
| 1 root × 1 PCR | 3,600 | 0.09 | 0.32 | 0.38 | 0.34 | 0.38 |
| 1 root × 2 PCRs | 10,755 | 0.10 | 0.47 | 0.42 | 0.48 | 0.40 |
| 1 root × 3 PCRs | 18,401 | 0.10 | 0.50 | 0.44 | 0.54 | 0.40 |
| 1 root × 4 PCRs | 27,240 | 0.10 | 0.55 | 0.45 | 0.55 | 0.40 |
| 1 root × 2 PCRs, OTU kept if in both PCRs | 8,533 | 0.08 | 0.23 | 0.14 | 0.27 | 0.14 |
| 2 roots × 1 PCR each | 11,930 | 0.11 | 0.61 | 0.57 | 0.64 | 0.55 |
| 2 roots × 2 PCRs each | 31,154 | 0.12 | 0.74 | 0.61 | 0.71 | 0.53 |
| 2 roots × 3 PCRs each | 52,419 | 0.12 | 0.76 | 0.61 | 0.71 | 0.52 |
| 2 roots × 4 PCRs each | 72,032 | 0.12 | 0.77 | 0.62 | 0.71 | 0.51 |
| 2 roots × 1 PCR each, OTU kept if in both roots | 5,705 | 0.10 | 0.14 | 0.11 | 0.15 | 0.11 |
| 2 roots × 4 PCRs each, OTU kept if in ≥2 of a root's 4 PCRs | 71,240 | 0.13 | 0.73 | 0.40 | 0.79 | 0.43 |
| 2 roots × 4 PCRs each, OTU kept if in ≥2 of the 8 PCRs | 71,511 | 0.13 | 0.73 | 0.43 | 0.80 | 0.46 |

- **At native depth more PCRs raise detection under Sørensen.** Habitat given site is detected in 0.32, 0.47, 0.50, 0.55 of datasets with one to four PCRs on one root, and in 0.61, 0.74, 0.76, 0.77 with one to four PCRs on each of two roots. Under Bray-Curtis the same designs give 0.09 to 0.12.
- **Most of that gain is read number.** With one PCR on one root the plants are rarefied to a median of 3,600 reads; with four PCRs, to 27,240. At 4,000 reads per plant, where every unfiltered design is rarefied to 4,000, the same designs give 0.38, 0.42, 0.44, 0.45 and 0.57, 0.61, 0.61, 0.62.
- **What is left at equal depth is the effect of the PCRs themselves**: for habitat given site, 0.07 from one to four PCRs on one root and 0.05 on two roots. For elevation given site there is none (0.38 to 0.40 on one root, 0.55 to 0.51 on two). At native depth the largest step is from one PCR to two.
- **A second root adds more than extra PCRs**, at equal depth too: 0.38 to 0.45 with one root against 0.57 to 0.62 with two.
- **The six variants agree on the root effect and on the native-depth PCR effect, and not on the equal-depth PCR effect.** At native depth, detection rises from one to four PCRs on one root in all six variants (by 0.09 to 0.34). At 4,000 reads the change from one to four PCRs ranges from 0.02 to 0.16 on one root and from −0.10 to 0.19 on two roots, so the equal-depth figures above average variants that do not all agree. The gain from a second root at 4,000 reads (one PCR each) is 0.15 to 0.23 in every variant.
- **Thin filters lower detection**: at native depth 0.23 for 1 root × 2 PCRs with the both-PCR filter against 0.47 unfiltered, and 0.14 for 2 roots × 1 PCR each with the both-root filter against 0.61 unfiltered. The two eight-PCR filters give 0.73 and 0.73 against 0.77 for the full design at native depth, and 0.40 and 0.43 against 0.62 at 4,000 reads, where filtering leaves the plants with fewer reads to rarefy to.

### Effect size

Median habitat R², all plants:

| Design | Native: Bray-Curtis | Native: Sørensen | 4,000 reads: Bray-Curtis | 4,000 reads: Sørensen |
|---|---|---|---|---|
| 1 root × 1 PCR | 0.056 | 0.065 | 0.056 | 0.069 |
| 1 root × 2 PCRs | 0.057 | 0.071 | 0.057 | 0.071 |
| 1 root × 3 PCRs | 0.057 | 0.072 | 0.057 | 0.071 |
| 1 root × 4 PCRs | 0.057 | 0.072 | 0.057 | 0.071 |
| 1 root × 2 PCRs, OTU kept if in both PCRs | 0.056 | 0.070 | 0.056 | 0.068 |
| 2 roots × 1 PCR each | 0.061 | 0.076 | 0.065 | 0.078 |
| 2 roots × 2 PCRs each | 0.062 | 0.080 | 0.065 | 0.079 |
| 2 roots × 3 PCRs each | 0.062 | 0.081 | 0.065 | 0.080 |
| 2 roots × 4 PCRs each | 0.062 | 0.082 | 0.065 | 0.080 |
| 2 roots × 1 PCR each, OTU kept if in both roots | 0.058 | 0.068 | 0.058 | 0.071 |
| 2 roots × 4 PCRs each, OTU kept if in ≥2 of a root's 4 PCRs | 0.062 | 0.089 | 0.064 | 0.083 |
| 2 roots × 4 PCRs each, OTU kept if in ≥2 of the 8 PCRs | 0.063 | 0.090 | 0.065 | 0.085 |

- Under Bray-Curtis, R² does not respond to the number of PCRs (0.056 to 0.057 with one root, 0.061 to 0.062 with two, native depth).
- Under Sørensen it does: 0.065 to 0.072 from one to four PCRs on one root and 0.076 to 0.082 on two roots at native depth. At 4,000 reads the rise is smaller (0.069 to 0.071 and 0.078 to 0.080), so again most of it is read number.
- The eight-PCR filters raise R² under Sørensen (0.089 and 0.090 against 0.082 at native depth; 0.083 and 0.085 against 0.080 at 4,000 reads). Removing the OTUs seen in a single PCR removes variation that habitat does not explain. It does not raise detection.

### Dispersion

Share of datasets in which habitats differ in dispersion, all plants:

| Design | Native: Bray-Curtis | Native: Sørensen | 4,000 reads: Bray-Curtis | 4,000 reads: Sørensen |
|---|---|---|---|---|
| 1 root × 1 PCR | 0.22 | 0.38 | 0.12 | 0.54 |
| 1 root × 2 PCRs | 0.10 | 0.71 | 0.14 | 0.67 |
| 1 root × 3 PCRs | 0.08 | 0.82 | 0.09 | 0.67 |
| 1 root × 4 PCRs | 0.06 | 0.86 | 0.07 | 0.67 |
| 1 root × 2 PCRs, OTU kept if in both PCRs | 0.22 | 0.27 | 0.25 | 0.17 |
| 2 roots × 1 PCR each | 0.07 | 0.94 | 0.27 | 0.96 |
| 2 roots × 2 PCRs each | 0.01 | 0.99 | 0.08 | 0.95 |
| 2 roots × 3 PCRs each | 0.00 | 1.00 | 0.03 | 0.93 |
| 2 roots × 4 PCRs each | 0.00 | 1.00 | 0.01 | 0.91 |
| 2 roots × 1 PCR each, OTU kept if in both roots | 0.00 | 0.03 | 0.00 | 0.01 |
| 2 roots × 4 PCRs each, OTU kept if in ≥2 of a root's 4 PCRs | 0.00 | 1.00 | 0.03 | 0.54 |
| 2 roots × 4 PCRs each, OTU kept if in ≥2 of the 8 PCRs | 0.00 | 1.00 | 0.02 | 0.61 |

- Under Bray-Curtis a difference in dispersion is rarely detected (0.00 to 0.22 at native depth).
- Under Sørensen it depends on the design: at native depth 0.38 with 1 root × 1 PCR, 0.86 with 1 root × 4 PCRs, 0.94 to 1.00 with two roots, and 0.27 and 0.03 with the two thin filters. At 4,000 reads it is 0.54 to 0.67 with one root and 0.91 to 0.96 with two.
- Two consequences. A dispersion result on presence/absence data is partly a product of how many roots and PCRs were used. And where habitats differ in dispersion, a significant PERMANOVA under Sørensen cannot be read as a difference in composition alone, particularly with unequal group sizes (25, 20 and 15 plants).

### Which design dimension explains detection under Sørensen

Share of the variation in detection (0 or 1) across all datasets, terms entered in the order shown, as in Section 2:

| Depth | Test | Plants per location (%) | Total PCRs (%) | Roots (%) | Filter (%) | Unexplained (%) |
|---|---|---|---|---|---|---|
| Native | Habitat | 41.0 | 0.4 | 0.0 | 0.1 | 58.5 |
| Native | Habitat given site | 19.2 | 1.9 | 0.0 | 0.7 | 78.2 |
| Native | Site | 3.1 | 0.9 | 0.1 | 0.9 | 95.0 |
| Native | Elevation | 11.8 | 1.4 | 0.0 | 0.3 | 86.4 |
| Native | Elevation given site | 18.7 | 2.0 | 0.0 | 0.6 | 78.7 |
| Native | Mantel, elevation | 46.1 | 0.2 | 0.0 | 0.0 | 53.7 |
| Native | Habitat dispersion | 16.6 | 6.9 | 0.0 | 3.0 | 73.5 |
| 4,000 reads | Habitat | 44.4 | 0.1 | 0.0 | 0.2 | 55.3 |
| 4,000 reads | Habitat given site | 25.5 | 0.3 | 0.0 | 1.0 | 73.2 |
| 4,000 reads | Site | 3.7 | 0.9 | 0.1 | 1.5 | 93.9 |
| 4,000 reads | Elevation | 15.0 | 0.6 | 0.0 | 0.9 | 83.5 |
| 4,000 reads | Elevation given site | 27.0 | 0.3 | 0.0 | 0.9 | 71.8 |
| 4,000 reads | Mantel, elevation | 47.4 | 0.1 | 0.0 | 0.1 | 52.4 |
| 4,000 reads | Habitat dispersion | 12.2 | 0.1 | 0.2 | 6.4 | 81.2 |

Plants per location remain the main term for the habitat and Mantel tests. Site is detected so often under Sørensen, even with one plant per location, that little variation is left to explain. The total-PCR term is larger than under Bray-Curtis at native depth (up to 2.0% for a composition test and 6.9% for dispersion) and shrinks at 4,000 reads. Because designs separate only with one plant per location, this partition over all plant numbers understates the differences shown in the table above.

### Turnover and nestedness

Multiple-site Sørensen dissimilarity among plants and its two components (turnover: OTUs replaced between plants; nestedness: OTUs lost from richer to poorer plants), all plants, native depth, median over datasets:

| Design | All plants: Sørensen total | All plants: turnover | All plants: nestedness | Forest plants: Sørensen total | Forest plants: turnover | Forest plants: nestedness |
|---|---|---|---|---|---|---|
| 1 root × 1 PCR | 0.986 | 0.979 | 0.007 | 0.969 | 0.957 | 0.011 |
| 1 root × 2 PCRs | 0.985 | 0.979 | 0.006 | 0.967 | 0.956 | 0.010 |
| 1 root × 3 PCRs | 0.985 | 0.979 | 0.006 | 0.966 | 0.956 | 0.011 |
| 1 root × 4 PCRs | 0.985 | 0.979 | 0.006 | 0.966 | 0.955 | 0.011 |
| 1 root × 2 PCRs, OTU kept if in both PCRs | 0.986 | 0.979 | 0.007 | 0.967 | 0.955 | 0.013 |
| 2 roots × 1 PCR each | 0.984 | 0.978 | 0.006 | 0.964 | 0.953 | 0.010 |
| 2 roots × 2 PCRs each | 0.984 | 0.978 | 0.006 | 0.962 | 0.954 | 0.009 |
| 2 roots × 3 PCRs each | 0.984 | 0.978 | 0.006 | 0.962 | 0.955 | 0.009 |
| 2 roots × 4 PCRs each | 0.984 | 0.978 | 0.006 | 0.962 | 0.954 | 0.008 |
| 2 roots × 1 PCR each, OTU kept if in both roots | 0.986 | 0.979 | 0.008 | 0.968 | 0.953 | 0.015 |
| 2 roots × 4 PCRs each, OTU kept if in ≥2 of a root's 4 PCRs | 0.982 | 0.976 | 0.006 | 0.958 | 0.950 | 0.008 |
| 2 roots × 4 PCRs each, OTU kept if in ≥2 of the 8 PCRs | 0.982 | 0.975 | 0.006 | 0.957 | 0.949 | 0.008 |

- Plants differ almost entirely by turnover in every design: total 0.982 to 0.986, turnover 0.975 to 0.979, nestedness 0.006 to 0.008.
- More roots and PCRs lower the total slightly (0.986 with 1 root × 1 PCR, 0.984 with the full design), because more of the shared OTUs are found. The partition is not altered by design, and the figures at 4,000 reads differ from these by at most 0.007.

### What this means

- **The conclusion of Sections 1 and 2 holds on presence/absence**: with three or more plants per location, the number of roots and PCRs makes no difference to whether a compositional effect is detected.
- **Presence/absence is where the number of PCRs shows, and only when plants are few.** With one plant per location, going from one to four PCRs raises detection of habitat given site from 0.32 to 0.55 on one root at native depth. About two thirds of that is the extra reads; at equal depth the rise is 0.38 to 0.45.
- **A second root is worth more than extra PCRs here too.**
- **Occurrence filters do not raise detection on presence/absence either.** The eight-PCR filters raise R²; the thin filters lower detection.
- **Dispersion tests on presence/absence are design-dependent** and should not be compared between studies that differ in roots or PCRs per plant.

*Source: `Monte_Carlo_presence_absence_realreads_v1.R`, tables in `Processed_data/MonteCarlo_realreads_v1/summaries_presence_absence_v1/`. Turnover and nestedness are from the diagnostics run (`betadiv_baselga.rds`).*

---

## 19. Synthesis: answers to the design questions

**How many plants per location?** This is the decision that matters most for community-level questions. Three plants per location were enough for every design to detect habitat, elevation and site effects in at least 96% of datasets under rarefied Bray-Curtis; two were enough in 55 to 87%; one was not enough for habitat at all. No amount of root or PCR replication compensates for too few plants. With five plants per location the same holds within a single habitat or site (Section 16).

**One root or two per plant?** Two. The second root raises detection by about 20 percentage points when plants are few (two per location), raises habitat R² slightly (0.057 to 0.062), raises the diversity of common OTUs by 40 to 50%, roughly doubles the number of genera with a detectable habitat effect in the correctly nested model (5 to 10.5), and removes the plants lost to a failed PCR. Four fifths of a plant's OTUs are found in only one of its two roots.

**How many PCRs per root?** It depends on what will be analysed. PCR-to-PCR variation is large in which OTUs are detected (56% of a root's OTUs turn up in one of its four PCRs) and small in where the reads go (those OTUs hold about 2% of the reads; Section 8).

- *Abundance-weighted community tests* (PERMANOVA, conditioned ordination and Mantel tests on rarefied Bray-Curtis; q1 and q2): the number of PCRs makes almost no difference. At most 7 percentage points in detection with two plants per location, and no change in R² to three decimals.
- *Anything that counts or lists OTUs or taxa*: it matters. At equal depth OTUs per plant rise from 85 to 111 from one to four PCRs on one root. Indicator lists overlap more with the full design's as PCRs are added. In the nested per-genus model with two roots, 9 of the full design's 10.5 habitat-associated genera are recovered with three PCRs per root, 7 with two and 3.5 with one.
- *Robustness*: one root × one PCR is the only unfiltered design that loses plants outright to a failed PCR. Two PCRs per root is the minimum at which no plant falls below 100 reads.
- *Modelling PCRs as replicates*: the nested per-genus model holds its error rate with three or four PCRs per root and is somewhat liberal with one or two.
- *Presence/absence community tests* (rarefied Sørensen): it matters only when plants are few. With one plant per location, habitat given site is detected in 0.32 of datasets with one PCR on one root and 0.55 with four at native depth, and in 0.38 and 0.45 at equal depth, so most of the gain is read number. A second root adds more (0.57 to 0.62 with two roots at equal depth). With two or more plants per location and no filter, detection is at least 0.95 whatever the number of PCRs (Section 18).

**Are PCR tags worth having?** A tagged and an untagged study of the same design have the same reads per plant, so tags cannot change any test run on plant-level data; they matter only where an analysis uses them. Not for occurrence filters: they remove 56 to 83% of OTUs, lose plants, and change nothing in community tests under rarefied Bray-Curtis. Yes for genus-level tests, but only with a model that nests PCR in root within plant for each genus; the commonly specified joint GLLVM is made worse by tags (Section 17). Tags are also the only way to measure PCR-to-PCR variation in a study (Section 8).

**Which distance?** On these data rarefied Bray-Curtis gave the same answer across designs, depths and bioinformatic variants, and rclr did not. rclr results changed with read depth, with DADA2 pooling, with filtering and with singleton removal. Any conclusion about design drawn under rclr here is partly a conclusion about rclr. Rarefied Sørensen, on the same rarefied tables, detected compositional effects at least as often as rarefied Bray-Curtis in every unfiltered design and more often when plants were few. Its dispersion test is design-dependent, though, and where habitats differ in dispersion its PERMANOVA is not a test of composition alone (Section 18).

**Does read depth matter?** Not for community tests under rarefied Bray-Curtis: 4,000 reads per plant gave the same detection and the same R² as 19,000 to 178,000. It matters for richness, for the number of indicator OTUs and for anything computed under rclr.

---

## 20. Recommendations

| Decision | Recommendation | Basis |
|---|---|---|
| Plants per location | At least 3; more if the expected contrast is weaker than habitat here | Section 2 |
| Roots per plant | 2 | Sections 2, 6, 8, 17 |
| PCRs per root | 2 as a minimum for community comparisons; 3 if PCRs will be modelled as replicates; as many as affordable if the aim is a list of OTUs or taxa, or a presence/absence comparison with very few plants | Sections 2, 6, 8, 10, 17, 18 |
| Tagging PCRs | Only if a nested per-genus analysis is planned | Sections 6, 10, 17 |
| Occurrence filters | Do not use for community-level analysis | Sections 1, 6, 10 |
| Distance for community tests | Rarefied Bray-Curtis as primary; rarefied Sørensen as the presence/absence complement, read together with its dispersion test; report rclr only with an equal-depth check | Sections 1, 3, 5, 12, 18 |
| Richness | Compare only at equal depth; do not use asymptotic estimates as totals | Section 6 |
| Indicator OTUs | Correct for multiple testing before reporting lists | Section 7 |
| Genus-level habitat tests | Per-genus model with plant and root-within-plant effects; test a genus only where it occurs in at least 3 plants per habitat. Not a rank test on rclr-transformed abundances, and not the joint GLLVM with shared plant and root effects | Sections 16, 17 |

---

## 21. Open issues

- **Why rclr behaves this way** has not been tested directly. The evidence (dependence on reads per plant, on roots at equal depth, on DADA2 pooling; very low NMDS stress) points to read depth and OTU number per plant driving the distances, but a direct test, such as regressing the first rclr axis on reads and richness, has not been done.
- **The centroid model and the order-level regressions** (Sections 13 and 15) do not reproduce the paper's significance. Both need checking against the paper's code.
- **Indicator OTUs** need a multiple-testing correction before the counts mean anything.
- **Site and habitat are partly confounded** (forest and paramo do not occur at every site). Habitat effects in every section are tested with plants as independent units.
- **4,000 reads per plant** is the only equal-depth control. It was chosen so that almost every design could supply it; a second, higher depth would show whether the equal-depth results hold.
- **The per-genus model** leaves a false-positive rate of 0.08 to 0.09 with one or two PCRs per root, not yet investigated.
- **Dispersion under presence/absence.** Habitats differ in Sørensen dispersion in most datasets of the deeper designs (Section 18). How much of the PERMANOVA signal under Sørensen is dispersion and how much is composition has not been separated.

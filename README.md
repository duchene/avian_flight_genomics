# avian_flight_genomics

Scripts and data for the analysis in "The impact of transitions in flight habit on genomic evolution in birds".
The manuscript text and figure
code are in the companion repository `auk_ms`.

This repository replaces `avi_family_flight_genomics`. It carries forward the alignment,
dating and sister-pair pipeline unchanged, and replaces the categorical flight predictor,
the gene-set enrichment approach and the Bayesian path analysis. Nothing superseded has
been copied across, so a release from here contains no mixture of old and new material.

`HYPHAEON.md` documents the phylogenetic per-gene screen, its interface and the install
recipe, and `hpc/README.md` the per-site screen on the GenomeDK cluster. The section
"Pitfalls" below lists the silent errors found during the analysis.

## Design

42 sister pairs, 84 taxa, roughly 14,800 protein-coding genes. All analyses are restricted
to these 84 taxa, which are the species with curated flight traits. No analysis uses the
wider 363-taxon B10K set.

The primary flight predictor is **ln(mass / wing length²)**, a wing-loading index,
replacing the four-level flight-habit categories. Published wing areas exist for only 8 of
the 84 taxa, so area cannot be a study-wide variable. Wing length is available for all 84,
from AVONET for 83 and Livezey (1988, Table 1) for *Pinguinus impennis*. Wing area scales
as wing length to the power 1.9 to 2.4 where both are known, so the index has the
dimensions of wing loading and tracks measured loading at R² = 0.93 across 17 g to 4664 g
and six flight styles. The index uses the AVONET mass while the published loading uses each
source's own specimen mass, so part of the scatter in that comparison is a difference in
mass source rather than in the length² approximation.

Two further axes enter as binary phenotypes: a difference in migratory status between the
sisters, and flight loss. The sisters are the closest relatives in the sample, not
necessarily sister species, so the direction and timing of each transition are unknown. The
wing-loading index is statistically orthogonal to migration, so both can be fitted without
collinearity.

All logarithms are natural, matching `masdif` in `genome_flight_age_mass_data.Rdata`.

## Pipeline

Scripts run from `scripts/`, with paths `../data/`, `../functions/`, `../figures/` and
`../output/`. Script 14 writes `output/traits_per_taxon.csv` (84 rows) and
`output/traits_contrasts.csv` (42 rows); every downstream script reads those rather than
the spreadsheet.

### Carried forward unchanged

| | |
|---|---|
| `01_cut_exons` | Extract exons from B10K c123 data |
| `02_align_basic_iq` | MACSE alignment and IQ-TREE |
| `03_clean_fast_tips` | Remove outlier long branches, top 1% |
| `03b_filter_by_phenotype` | Whether that filter removes branches unevenly between sisters, by flight category, and a worst-case bound on the migration contrast |
| `04_dnds_runs` | PAML and EraBLE for dN and dS trees |
| `05_dnds_collect` | Sister-pair rate ratios |
| `06_blast_loci` | BLAST locus identification |
| `07_id_focal_loci` | Locus bookkeeping. Its former role feeding threshold-based enrichment is replaced by GSEA in `21_gsea` |
| `08_prep_dating` | Select 313 clock-like loci, concatenate |
| `09_binomtests` | Per-gene binomial and KS tests |
| `10_aitchison_variance` | Per-gene base-composition heterogeneity |
| `11_base_composition_vs_rates` | Aitchison variance against binomial p-values |
| `12_ks_permutation_envelopes` | Permutation null envelopes for the KS tests |
| `13_genome_size` | Genome metrics and assembly-quality correction |

### New for this submission

| | status | |
|---|---|---|
| `14_traits_assemble` | run, 2 s | Per-taxon and per-pair trait tables, the wing-loading index, its contrasts, the two binary phenotypes |
| `13b_generation_length` | run | Generation length per taxon from Bird et al. (2020) Table S4, to `data/generation_length.csv`. Needs the supplement (`BIRD2020_TABLES4`) |
| `14c_table_s1_generation.py` | run | Writes generation length and its source into Table S2 of `data/Table_S1.xlsx`, after script 14 |
| `15_fig_validation` | run, 1 s | Figure 1, framed as validation. Panel C shows the index recovers measured wing loading at R² = 0.93 |
| `16_rate_contrasts` | run, 1 min | Genome-wide dS, dN and omega contrasts in one multi-response Bayesian regression (MCMCglmm) on the index, migration, flight loss and pair age, without and with mass. See below |
| `16b_mass_vs_loading` | run, 33 min | Exploratory, not reported in the manuscript, and the only script still fitted with brms. Mass in place of the index in the script 16 model, and leave-one-out comparison of the loading, mass and combined models |
| `16c_age_interactions` | run, 2 min | The script 16 model with the interactions of pair age with migration, flight loss and the loading index |
| `16d_age_slopes` | run, 1 min | Slope of each rate contrast with pair age within pairs with and without a difference in migratory status, from the 16c fits |
| `17_power_sim` | run, 28 s | Detection power of the 42-pair design, computed analytically from the non-central t |
| `18_hyphaeon_prep` | run, 33 s | Phenotype table and gene manifest. 14,124 of 14,957 genes retained |
| `19_hyphaeon_run.py` | run, 26 h | The per-gene screen. Python, not R. See below |
| `19b_gc3` | run, 11 min | GC at third codon positions per gene and taxon, and its sister ratios in the format of the rate data. Job script `hpc/brms/gc3.sh` |
| `20_hyphaeon_collect` | run | Parses the JSON, false-discovery control, base-composition check, non-neural comparator |
| `20b_contrast_screen` | run | **Primary per-gene analysis.** Sister-pair rate contrasts against the flight-index contrast. No phylogenetic null, so nothing to misspecify |
| `21_gsea` | run | GSEA on the continuous signed statistic, no threshold cut |
| `22_age_latency` | run, 2 s | Pair age and trait interaction, minimal-change baseline, latency simulation |
| `23_mrpmm` | run, 20 to 30 min per fit | Multi-response phylogenetic mixed model (MCMCglmm). Four specifications, see below |
| `24_fig_genomewide` | run | Figure 3, the genome-wide excess against a permutation null |
| `25_mrpmm_compare` | run | Compares the four MR-PMM fits and labels each correlation |
| `26_pelican_prep` | run, 3 min | Inputs for the per-site PELICAN screen |
| `27_pair_gsea` | run, 4 min | GSEA on omega within each pair, and three tests of whether the shifts recur across pairs sharing a change in flight habit. Null. Job script `hpc/kegg/27_pair_gsea.sh` |
| `28_pair_footprints` | run, 10 s | Describes each transition's KEGG footprint and the pathways shared across pairs (Tier 1, shared pathway; Tier 2, shared genes), with chance and sign-flip references. Drawn as `auk_ms` Figure 4 |
| `hpc/` | run on GenomeDK, ~720 core-hours | PELICAN per-site screen, three phenotypes. Null |

### Not carried forward

Scripts 14 to 16 of the previous repository. The frequentist and Bayesian path analyses are
replaced by `23_mrpmm`, and their outputs are not included.

## The per-gene screen

`19_hyphaeon_run.py` **targets this Intel Mac specifically and says so at the top.**
PyTorch's last macOS x86_64 build is 2.2.2, which predates NumPy 2, so the whole stack must
be pinned to the NumPy 1 era before hyphaeon is installed. The recipe, the reasoning and a
startup environment check are in the script and in `HYPHAEON.md`. On Apple Silicon or Linux
none of this is needed.

It drives the library directly rather than calling the CLI per gene: analysis is 1.5 s but
process startup is 5.3 s, so 45,000 CLI invocations would waste roughly 65 hours.

Measured cost: **5.07 s per gene**, so about 20 hours per phenotype, and about 20 hours wall
for all three run as parallel processes. Permulations are free (0, 100 and 1000 take the
same time), so the default is 1000. `--resume` makes the job restartable.

HyphAeon's gene-level inference is RERconverge-style, but **it is not used for inference
here**. Its permulation null assumes pure Brownian motion and is exactly calibrated only
when the trait is Brownian; our flight index sits at lambda 0.85, which makes the test
conservative (whole-screen median p 0.786, zero genes at q < 0.05). Its gene summaries are
also not null-centred, so they cannot rank genes for GSEA. `HYPHAEON.md` documents the
calibration experiment. The primary per-gene analysis is `20b_contrast_screen`, which uses
sister-pair contrasts and therefore needs no phylogenetic null at all.

The RERconverge package itself is not used. It would supply no new null, only a different
statistic, and that statistic is recovered for free in `20_hyphaeon_collect` by
double-centring the log per-locus per-taxon rates in `dnds_branches.Rdata`, which is the
residual RERconverge models. 13,625 genes in minutes, from our own PAML rates.

## The genome-wide rate contrasts

`16_rate_contrasts` summarises each pair by the median across genes of
ln(rate in the more flight-capable sister / rate in its counterpart), for dS, dN and
omega, and fits the three jointly in MCMCglmm with an unstructured residual covariance.
Sister pairs are independent contrasts, so there is no phylogenetic term. Every fit has the
same mean structure, the loading-index contrast, migration, flight loss and pair age, and
each data set is fitted twice, without and with the ln mass contrast. Mass sits inside the
index, so without it the loading term is the full association of wing loading with rates,
and with it the loading term is the part of loading that mass does not explain. Priors are
vague normals (variance 1e10) on coefficients and an inverse-Wishart (identity, k + 1) on
the residual covariance. The helper is `functions/mcmcglmm_mv.R`, shared with 16c and 16d.

Four data sets: all 42 pairs, 36 without the six pairs where migration coincides with
flight loss or limited flight, 30 "to migratory" against "minimal", and 41 without the
emperor penguin and diving petrel pair, whose loading contrast has a leverage of 0.63.

Migration raises dS (0.172, 95% CrI 0.028 to 0.321) and dN (0.216, 0.073 to 0.363) on all
42 pairs and leaves omega unchanged. Flight loss and pair age have no credible effect. The
loading index is credible only for dS without the emperor penguin pair. Every fit
converges (Rhat <= 1.002, ESS > 6,500).

`ENGINE=brms` reproduces the earlier Stan fits of 16, 16c and 16d under the suffix `_brms`.
Their priors were written without `resp =` and so were never applied, leaving flat priors
on coefficients.

`16b_mass_vs_loading` (exploratory, not reported) fits the same model with mass in place of the index and compares the
three versions by leave-one-out cross-validation on the joint likelihood of the three rates.
The mass-only model predicts best in all four data sets, ahead of the loading-only model by
3.6 to 6.2 elpd (1.1 to 1.9 SE), and adding the index to mass worsens prediction by 2.9 to
3.7 elpd (2 to 4 SE).

## The multi-response model

`23_mrpmm` fits seven per-taxon responses in MCMCglmm, each with a phylogenetic random
effect and a residual term, both with unstructured covariance across responses, so that
covariance among traits is split into phylogenetic and non-phylogenetic parts (Halliwell
et al. 2025). Without the residual term, residual covariance among the traits with low
phylogenetic signal (omega, gene count and intron length) is attributed to the phylogenetic
level. `MRPMM_RESCOR=FALSE` reproduces those fits under the suffix `_norescor`.

The responses are ln dS per Myr, ln omega, the flight axis, ln genome length, ln gene
count, GC content and ln mean intron length, with BUSCO completeness as the only fixed
effect. dS is time-normalised: each gene's terminal dS is divided by the duration of the
terminal branch in the dated tree pruned to that gene's taxa (`MRPMM_DS=length` gives the
raw branch lengths, suffix `_dslen`). Body mass is excluded because it sits inside the
flight index.

### The four specifications

| fit | flight response | taxa | Rhat | min ESS |
|---|---|---|---|---|
| `_rescor` | loading index | 83 | 1.001 | 7,151 |
| `_rescor_rz4` | loading index | 79 | 1.001 | 7,438 |
| `_rescor_mig` | migratory status, threshold model | 83 | 1.011 | 7,394 |
| `_rescor_mig_rz4` | migratory status, threshold model | 79 | 1.006 | 7,244 |

`rz4` drops the four taxa more than four median absolute deviations from the median on any
response. **Neither flight axis correlates with anything** at either level. dS correlates
with genome length at the phylogenetic level in all four (-0.69), and the remaining
consistent correlations among genomic traits are residual. `25_mrpmm_compare` tabulates
both levels across the four fits.

The earlier brms fits (`MRPMM_ENGINE=brms`, suffix `_brms`) did not converge: with
responses at lambda near 1 the phylogenetic and residual variances trade off, and Rhat
reached 1.17 to 1.40 after 12 to 33 h.

*Pinguinus* is excluded from this model only. Its assembly is 19 Mb of reads mapped to the
razorbill, so its genome length and gene count are mapping artefacts.

## Data

`data/Table_S1.xlsx` is the corrected trait table, with three sheets: the pair-level
Table S1 with AviList taxonomy and natural-log columns; **Table S2. Morphometrics**, 84
rows by 44 columns keyed by `Pair ID (analysis)` so it joins directly to `genomecomps`; and
**Table S3. Wing areas**, the 17-taxon validation set.

This replaces the previous repository's copy, which carried a body mass of 3560 g for
*Laterallus rogersi*, about ninety times too high, propagated from the *Pinguinus* cell.
*Pinguinus* body mass is 3561 g following Montgomerie and Birkhead (2025), replacing the
earlier PGLS estimate of 4750 g from Smith (2016).

Expensive intermediates are included rather than regenerated: `dnds_sisdifs_vol.Rdata`,
`dnds_branches.Rdata`, `p_values_per_locus.Rdata` and the Aitchison, genome-size and
permutation outputs.

`functions/` includes `trimCols.R` and `trimCodons.R`, which `02_align_basic_iq` sources
but which were absent from the previous repository.

**Codon alignments and gene trees are not in the repository** (29,914 files, about 14,957
genes, each `*.fasta` with a matching `*.fasta.treefile`). Set `AUK_ALIGNMENTS` to their
location.

### Matching our taxa to `Feng_Table_1.csv`

Two rules are needed, both established by inspection and both implemented in `23_mrpmm`:

1. Feng carries **four trinomials**, including `Aquila chrysaetos canadensis` and
   `Strix occidentalis caurina`. Matching on the full name silently loses those taxa.
   Compare the **first two words only**.
2. Feng's `Nannopterum harrisi` is `Phalacrocorax_harrisi` on our tree.

Together these recover 83 of 84. Only *Pinguinus* is absent, correctly, since it is not a
B10K genome.

## Figure names

The manuscript figures are drawn in `auk_ms/figure_code/` from the outputs of this
repository. `figures/` here holds the diagnostic versions written by the scripts, under
the names used when they were written, which do not follow the final manuscript numbering.
`FigX_` marks working figures that are not in the manuscript.

## Reproducing this

Scripts run from `scripts/`, in numerical order, with the working directory set there.
Paths are relative: `../data/`, `../functions/`, `../figures/`, `../output/`.

Scripts 01 to 08 rebuild the alignments and rate estimates from the B10K data and take
days. They are included for completeness and for the record of how the inputs were made.
**Their expensive outputs are committed**, so scripts 09 onward run from this repository
alone, with the single exception of the codon alignments.

| stage | needs | typical cost |
|---|---|---|
| 01 to 08, alignment and rates | B10K c123 data, external tools below | days |
| 09 to 13, per-gene tests and genome size | committed `.Rdata` only | minutes |
| 14 to 22, traits, contrasts, screens | committed `.Rdata` only | minutes, except 19 |
| 19, the HyphAeon screen | codon alignments, hyphaeon | 26 h |
| 16, 16c, 16d, the rate-contrast regressions | outputs of 14 | minutes (`hpc/brms/regressions.sh`) |
| 23, the MR-PMM | committed `.Rdata` only | 20 to 30 min per specification (`hpc/brms/mrpmm.sh`) |
| 24 to 26, figures and PELICAN inputs | outputs of the above | minutes |
| 27 and 28, GSEA within pairs and footprints | outputs of 14 and the KEGG sets | 4 min and 10 s |

`output/` is not tracked, so every output is regenerated by running the scripts. The
manuscript figures are drawn in `auk_ms/figure_code/` from this folder (set `AFG` to the
repository root) and need scripts 14 to 28 to have been run. Supplementary figure S4 also
needs `output/per_gene_statistics.csv` from script 20, which requires the HyphAeon screen of
script 19. Script 21a rebuilds the KEGG gene sets with DIAMOND on GenomeDK
(`hpc/kegg/21a_kegg_sets.sh`), and its result, `data/kegg_sets.csv`, is committed.

### Sensitivity analyses

Generation length (Bird et al. 2020) and GC content were added as sensitivities. Each is
switched on by an environment variable, writes outputs with its own suffix, and leaves the
primary outputs untouched.

| switch | scripts | effect |
|---|---|---|
| `SENS=gen` | 16, 16b, 16c | ln generation length replaces ln body mass in every model that includes mass (the two contrasts correlate at r = 0.82) |
| `SENS=gc` | 16, 16b, 16c | ln genome GC content (Feng et al. 2020) as a fourth response |
| `MRPMM_COVAR=gen` | 23 | ln generation length as a second fixed effect on all seven responses |
| `GC3=TRUE` | 20b, and `figure_code/fig3_genomewide.R` in `auk_ms` | the per-gene screen and genome-wide excess on GC3 in place of the rates |

Script 14 imputes the great auk's generation length (the Bird et al. value is a
family-level extrapolation) and genome GC with `phytools::phylo.impute`, jointly with ln body
mass. phytools cannot load in the shared R container on GenomeDK, whose igraph lacks GLPK, so
13b and 14 run in the pixi environment of `hpc/impute/`, and script 23 no longer requires
phytools. Job scripts for the Bayesian models are in `hpc/brms/`, a name kept from when they
were fitted with brms.

### Paths outside the repository

| variable | default | used by |
|---|---|---|
| `B10K_C123` | `c123` (scripts 01), `../c123` (script 10) | the B10K coding-region alignments |
| `B10K_TAXONOMY` | `../data/taxonomy_codes.csv` | script 01 |
| `AUK_ALIGNMENTS` | `../hpc/alignments` (from `scripts/`) | the codon alignments, scripts 18, 26 and `hpc/make_transfer.sh` |

### External software

Carried over from the first version of this analysis, and needed only for scripts 01 to 08.

| | used by |
|---|---|
| MACSE v2.03 | 02, codon-aware alignment |
| IQ-TREE v1.7 | 02, gene trees |
| PAML | 04, dN and dS trees |
| EraBLE | 04, branch length estimation |
| BLASTN | 06, locus identification |

### R packages

`ape`, `phangorn`, `phytools`, `readxl`, `MCMCglmm` 2.36, `posterior`, `coda`, `brms` (16b
only), `jsonlite`, `lavaan`, `MASS`, `ggplot2`,
`gridExtra`, `clusterProfiler` 4.18.4, `fgsea` 1.36.2. R 4.5.2.

On GenomeDK the GSEA scripts (21, 27) run in the pixi environment of `hpc/kegg/pixi.toml`
(R 4.4, `clusterProfiler` and `fgsea` 1.32.2 from Bioconductor), and the Bayesian models
(16, 16b, 16c, 16d, 23) in the shared `r-ver_4.4.1` container.

Gene sets are built from `data/goterms.csv` directly, 3,025 GO terms of which 389 fall
within the 10 to 500 size bounds, so no OrgDb is required and the annotation matches the
previous submission exactly.

### Helper functions

`functions/` holds `mcmcglmm_mv.R` (the multi-response regression of scripts 16, 16c
and 16d), `trimCols.R`, `trimCodons.R`, `trimLongTipBrs.R`, `rtt.cov.R`,
`pathnode.R` and `concatenate.R`. The first two were missing from the previous repository
although `02_align_basic_iq` sources them.

## Data provenance

| file | origin |
|---|---|
| `Table_S1.xlsx` | curated flight traits, AVONET morphometrics, AviList taxonomy |
| `dnds_sisdifs_vol.Rdata` | script 05, sister-pair rate ratios |
| `dnds_branches.Rdata` | script 04, per-locus per-taxon terminal branch rates |
| `p_values_per_locus.Rdata` | script 09, 14,785 by 24 per-gene binomial p-values |
| `Feng_Table_1.csv` | Feng et al. 2020, B10K assembly metrics |
| `goterms.csv` | GO annotation of the chicken reference loci |
| `dated.auk.tre` | the dated 84-taxon species tree |
| `OUT-0003_..._greatAuk.fa` | the *Pinguinus impennis* sequence, reads mapped to razorbill |
| `sheard_martin_traits.csv` | Sheard et al. hand-wing index and migration |
| `locus_codes.csv`, `taxonomy_codes.csv` | locus and taxon identifier maps |

**The codon alignments are not in this repository.** They are 29,914 files across roughly
14,957 genes, each `*.fasta` with a matching `*.fasta.treefile`. Set `AUK_ALIGNMENTS` to
their location.

## Deliberately not used

`RERconverge`, superseded by the in-house comparator in `20_hyphaeon_collect`, which adds
no new null. `ggtree`. HyphAeon is installed and the full
screen is retained, but it is not used for inference, for the reasons in `HYPHAEON.md`.

## Per-site screen

`hpc/` runs PELICAN on GenomeDK through Apptainer and Slurm, for flight, migration and the
continuous loading index. **No site and no gene reaches q < 0.10 for any phenotype.** See
`hpc/README.md` for the method, the choices behind it and the numbers.

## Pitfalls

Each of these produced plausible output with no error before it was found.

- **`comparison` in `dnds_sisdifs_vol.Rdata` is a factor.** Indexing a named vector with a
  factor uses its integer codes rather than its labels, which pairs every gene's rate
  contrast with the wrong pair's trait value. Always `as.character()` before indexing.
- **`sp1` in `dnds_sisdifs_vol.Rdata` is not always the sister with less flight ability.**
  In 7 of 42 pairs it is the other one (ANTCAR-CHOACU, AQUCHR-HALALB, STROCC-TYTALB,
  TROMEL-APAVIT, BUCABY-BUCRHI, MENNOV-ATRCLA, TAEGUT-LONSTR), and `moldiff` is sp1/sp2.
  Orient every contrast against the trait table, never by position.
- **Species names differ between sources.** Table S1 uses AviList 2025, the tree and
  `taxonomy_codes.csv` use B10K names. Join through the six-letter taxon code. PINIMP is
  absent from `taxonomy_codes.csv` and is added by script 14.
- **The great auk has no comparable genome length or gene count**, since its sequence is
  reads mapped to the razorbill. It is excluded from those traits only.
- **A one-sample t test across five to seven pairs is badly overconfident.** Script 27 uses
  the exact sign-flip distribution instead, whose resolution is 2 / 2^n.
- **Do not edit an R script while Rscript is executing it.** R parses lazily, and an edit
  lands mid-parse.
- PELICAN traps (lowercase bases read as missing, branch lengths in time units) are in
  `hpc/README.md`.

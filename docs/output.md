# bbglab/deepCSA: Output

## Introduction

This document describes the output produced by the pipeline: what each directory contains and how the pieces fit together.

> **Looking for how to interpret a specific metric?** The [Computed metrics](metrics.md) document explains what each analysis computes, the meaning of its columns, and how to read the results — including a question-by-question [interpretation guide](metrics.md#interpretation-guide-where-to-start). Use this document to find *where* an output lives, and that document to understand *what it means*.

## Pipeline overview 

The pipeline is built using [Nextflow](https://www.nextflow.io/) and processes data using the following steps:

- [Directory Structure](#directory-structure)
- [Input and configuration](#input-and-configuration)
- [Depth analysis](#depth-analysis)
- [Mutation preprocessing](#mutation-preprocessing)
- [Basic analysis](#basic-analysis)
- [Intermediate outputs](#intermediate-outputs)
- [Positive selection](#positive-selection)
- [Site selection metrics](#site-selection-metrics)
- [Additional clonal structure metrics](#additional-clonal-structure-metrics)
- [Mutational signatures](#mutational-signatures)
- [Plotting functionalities](#plotting-functionalities)
- [QC outputs](#qc-outputs)
- [Additional outputs](#additional-outputs)

## How to read the results (quick guide)

A typical analysis workflow over the outputs looks like this:

1. **Check quality first.** Open `depths/summary/` and the `qc/` directory. If a sample has low or uneven depth, or shows up in `qc/contamination/` or `qc/omega_flagged/`, treat its downstream metrics with caution.
2. **Quantify the burden.** Use `mutdensity/individual_vals/` (flat) or `mutdensity_adjusted/individual_vals/` (trinucleotide-adjusted) to compare mutation burden across samples, genes, and region types.
3. **Characterise the processes.** Look at `mutational_profile/` and `signatures/sigprofilerassignment/` to see which mutational processes (e.g. age, smoking) drive the burden.
4. **Call selection.** Start from `selection/omega/` and `selection/omegagloballoc/` (gene-level dN/dS), cross-check with `selection/omega_covariates/` (covariate-aware dN/dS), `selection/dndscv/cv/` and `selection/oncodrivefml/`, and drill down to individual sites with `selection/sitecomparison/`. Genes that are significant in several independent metrics are the most robust selection candidates.
5. **Describe clonal architecture.** Use the mutated-genomes outputs and `plots/needle_plots/` to see how mutations are distributed across clones in each sample.
6. **Relate to covariates.** If you provided a feature groups table, use `regressions/` to test whether sample-level variables (age, sex, smoking, ...) explain variation in the metrics above.

For the meaning of every column and metric, see [Computed metrics](metrics.md).

## Directory Structure

The directory tree below shows the maximum diversity of outputs the pipeline can publish. When only some run options are turned on, only the corresponding subdirectories will be generated. All paths are relative to the top-level results directory.

```{console}
{outdir}
├── depths
│   ├── individual                 # per-sample depth tables
│   ├── plots_per_group            # depth plots split by sample groupings
│   └── summary                    # exons / exons_cons / all_cons depth summaries
├── group_definition
│   ├── genes
│   └── samples
├── mutations
│   ├── germline_somatic           # all calls labelled germline + somatic
│   ├── clean_somatic              # somatic calls after filtering
│   └── clean_germline_somatic     # cleaned germline + somatic
├── mutational_profile             # trinucleotide profiles (all / exons / introns / non-prot / synonymous)
├── mutdensity
│   └── individual_vals            # flat mutation density per sample/group
├── mutdensity_adjusted
│   └── individual_vals            # trinucleotide-adjusted mutation density
├── regions
│   ├── allsites                   # captured positions ready for VEP
│   ├── annotations                # panel annotation tables and plots
│   ├── capturedpanels             # per-region captured panels
│   ├── consensuspanels            # consensus panels (cohort-level)
│   ├── samplepanels               # per-sample panels per region type
│   │   ├── createsamplepanelsall
│   │   ├── createsamplepanelsexons
│   │   ├── createsamplepanelsintrons
│   │   ├── createsamplepanelsnonprotaffect
│   │   ├── createsamplepanelsprotaffect
│   │   └── createsamplepanelssynonymous
│   ├── expandedregions            # subgenic / domain / exon expansions
│   ├── panelannotation
│   └── dndscv                     # biomart filtered by panel BED (dynamic RefCDS input)
├── selection
│   ├── omega
│   │   ├── preprocessing          # syn_muts.<sample>, mutabilities.<sample>
│   │   └── estimator              # all_omegas.tsv, output_mle.<sample>.tsv
│   ├── omega_covariates                   # covariate-aware dN/dS model (one set of files per group)
│   │   ├── data.<group>.tsv       # parsed and augmented sample-gene table (counts, offsets, PC1-PC20)
│   │   ├── omega.<group>.tsv      # per sample-gene dN/dS estimates (unless omega_covariates_all_samples)
│   │   └── omega.<group>.grouped.tsv  # pooled per-gene dN/dS estimates (all samples in the group)
│   ├── omegagloballoc
│   │   ├── preprocessing
│   │   └── estimator
│   ├── sitecomparison             # background × count combinations
│   │   ├── bckg_single_count_single
│   │   ├── bckg_single_count_multi
│   │   ├── bckg_multi_count_single
│   │   ├── bckg_multi_count_multi
│   │   ├── bckg_glocsingle_count_single
│   │   ├── bckg_glocsingle_count_multi
│   │   ├── bckg_glocmulti_count_single
│   │   └── bckg_glocmulti_count_multi
│   ├── oncodrivefml
│   ├── oncodrive3d
│   │   └── run                    # per-sample Oncodrive3D results
│   ├── dndscv                     # dNdScv (R) outputs
│   │   ├── cv                     # *.cv.tsv
│   │   ├── persample              # *.globaldnds.tsv
│   │   └── local                  # *.loc.tsv
│   └── dndsproxy                  # dN/dS proxy from adjusted vs synonymous densities
├── signatures
│   ├── sigprofilerassignment
│   ├── sigprofilerassignment_indels
│   ├── sigprofilermatrixgenerator
│   ├── signatures_hdp
│   └── hdp_decomposition_spa
├── plots
│   ├── mutations_summary          # plot_maf / plot_somatic_maf
│   ├── needle_plots               # per-sample, per-gene needles
│   ├── selection_summary
│   ├── selection
│   │   ├── omega
│   │   ├── omegagloballoc
│   │   └── oncodrive3d
│   │       └── chimerax
│   ├── gene_subgenic_selection
│   ├── saturation_proportions
│   └── interindividual_variability
├── qc
│   ├── trinucleotide_proportions
│   ├── mutational_profiles_comparison
│   ├── mutdensityqc
│   ├── metrics_vs_depth
│   ├── mutationspecific
│   ├── omega_flagged
│   ├── evaluate_omega_globalloc
│   └── contamination
├── processing_files
│   ├── input_vcfs                 # per-sample VCFs (when --input_maf is used)
│   ├── all_possible_sites
│   ├── sumannotation
│   ├── synmutdensity
│   ├── synmutreadsdensity
│   ├── mutations_matrix
│   │   └── per_sample             # SBS matrices for signature analysis
│   ├── relativemutability
│   ├── flagged_positions
│   └── multiqc
├── regressions
├── pipeline_info
└── multiqc
```

## Input and configuration

See [Usage](usage.md) and [Input scenarios](input_scenarios.md) for an explanation of the required inputs, the three supported input modes, and the parameter presets for the four suggested run profiles.

## Depth analysis

### Key role

- Computation of depth per sample for each specific position.
  Most analyses are influenced by sequencing depth, so it is essential to correct for these values.

- Definition of regions to analyse.
  Only genomic areas that have been properly covered across samples will be used.

**Note 1:** There is a depth difference between the depth reported in the files under `depths/individual/` and the values reported per mutation. This difference is because Ns are not counted when computing the depth at the specific mutation position. Therefore VAF values are computed with N-discounted depth while other metrics are not.

### Detailed explanation of `depths/summary/` versions

In this directory you will find different versions of TSVs and PDFs summarising the depths of the samples/genes sequenced.

Each version provides slightly different information, as shown below:

![depths summary slide](images/deepCSA_depths_summary.png)

- `exons` — average depth in all the exonic regions sequenced, regardless of consensus coverage.
- `exons_cons` — average depth in exonic regions reaching the minimum consensus depth threshold (i.e. exons within the well-covered regions).
- `all_cons` — average depth of all well-covered sequenced regions across the cohort, with no exonic/intronic distinction.

In addition to the per-gene and per-sample summaries, the mean depth is also computed per **chromosomal region** (cytoband-like arm regions, e.g. `chr1p3`, `chr1q2`, ...). The regions are defined in a TSV file (columns `CHROM`, `START`, `END`, `REGION`, no header) provided via the `--chromosome_region_file` parameter (an example is bundled at `assets/chromosome_bands/chromosome_arms_region.tsv`). For each region, the mean depth is computed over the covered (sequenced) positions that fall within the region. When no region file is provided, the per-region outputs are skipped. This produces three extra TSVs per version:

- `*.avgdepth_per_region.tsv` — mean depth per region across all samples.
- `*.depth_per_region_per_sample.tsv` — mean depth per region per sample.
- `*.genes_per_region.tsv` — the panel genes that fall in each region (columns `REGION` and
  `GENES`, the latter a comma-separated list). A gene is assigned to a region when any of its
  panel probes overlaps the region on the same chromosome. Use this to know which genes
  contribute to each region's depth and to interpret region-level mutation densities.

The corresponding plots (boxplot/stripplot per region, mean-depth lineplot per region, and a region × sample heatmap) are appended to the `*.depths.pdf` file. In addition, the same set of plots is produced for the **sample-normalized** region depth, i.e. each sample's mean depth per region divided by that sample's overall average depth (values around 1 indicate a region covered at the sample's average depth).

### Outputs

- `depths/` (individual, summary, plots_per_group)
- `regions/allsites/`, `regions/annotations/`, `regions/panelannotation/`
- `regions/capturedpanels/`, `regions/consensuspanels/`, `regions/samplepanels/`

Optional (subgenic / domain expansion):

- `regions/expandedregions/`
- `regions/annotations/` (domain and DNA-to-protein mapping outputs)

![DepthsVariability](images/DepthsPerSampleGene.png)

## Mutation preprocessing

### Key role

- VCF annotation with Ensembl VEP.
- VCF → MAF conversion, VAF computation, merge with annotation.
- Custom region annotation: user-defined consequence types for specific regions.
- Hotspot annotation: add known hotspots to the mutation table.
- Filtering:
  - Sample-level filters (e.g. VAF distortion via `vaf_distortion_threshold`).
  - Cohort-level filters (e.g. `other_sample_SNP`, `repetitive_variant`, `not_covered`, `not_in_exons`).
- Optional blacklist of mutations (see assets for example).
- Optional downsampling of mutations.

### Outputs

- `mutations/germline_somatic/`
- `mutations/clean_somatic/`
- `mutations/clean_germline_somatic/`
- `processing_files/sumannotation/`, `processing_files/flagged_positions/`

## Basic analysis

### Key role

- Mutation density computation — corrects the number of observed mutations by the number of sequenced nucleotides.
- Mutational profile computation — captures the mutation probability of each trinucleotide, in three different normalisation conditions.

### Outputs

- `mutdensity/individual_vals/`
- `mutdensity_adjusted/individual_vals/` (trinucleotide-adjusted; see [Tools — Adjusted mutation density](tools.md#adjusted-mutation-density))
- `mutational_profile/`
- `processing_files/mutations_matrix/` (per-sample SBS matrix)

#### Effective length outputs

The trinucleotide-adjusted mutation density is not a simple count divided by the number of
sequenced nucleotides: each position is weighted by how mutable its trinucleotide context is, so
the denominator is an **effective length** — the number of nucleotides the region would need to
have, at average mutability, to yield the same expected number of mutations. It is computed as

$$\text{effective length} = \hat{\alpha} \cdot \sum_{c} \mu_c \cdot D_c$$

where $\hat{\alpha}$ is the sample's global correction factor, $\mu_c$ the relative mutability of
trinucleotide context $c$, and $D_c$ the summed depth of all positions of that context within the
region and consequence class. The adjusted density is then `n_mutations / effective_length`.

These denominators are written out so that you can recompute densities yourself, compare regions
of different mutability, or pool samples with a common denominator:

- `mutdensity_adjusted/individual_vals/<sample>.effective_length.tsv` — effective length per gene
  and per consequence class, for one sample.
- `mutdensity_adjusted/individual_vals/<sample>.effective_length_flat.tsv` — the same quantity
  computed with a **flat** (context-independent) mutability, i.e. the plain sequenced length. The
  ratio of the two is the mutability correction applied to that gene.
- `mutdensity_adjusted/all_adjusted_mutdensities.effective_length.tsv` — all per-sample effective
  lengths concatenated into a single cohort table.

Rows are genes plus an `ALL_GENES` row (the whole panel pooled); columns are the consequence
classes used for the density computation. A gene/consequence pair with an effective length of
zero (no sequenced positions of that class) is reported as missing rather than as a density.

## Intermediate outputs

### Key role

- Matrix concatenation — combine WGS-renormalised matrices for mutational signature analysis.
- Mutability calculation — compute relative mutabilities using depths and the mutational profile.
- Selection of the synonymous mutation rate used downstream.

### Outputs

- `processing_files/mutations_matrix/` (cohort-level concatenated matrix)
- `processing_files/relativemutability/`
- `processing_files/synmutdensity/`
- `processing_files/synmutreadsdensity/`

## Positive selection

### Key role

- Compute several positive selection metrics at the cohort level and per sample/group:
  - **OncodriveFML** — functional-impact bias.
  - **Oncodrive3D** — 3D protein clustering, optionally on raw VEP annotation.
  - **Omega** — dN/dS-based selection in defined regions (genes, exons, domains, hotspots, ...).
  - **dNdScv** — R implementation, run with a per-run RefCDS built dynamically from the panel BED + a biomart export (`dnds_biomart_ref`) + the genome FASTA. See [Tools — dNdScv](tools.md#dndscv).
  - **dN/dS proxy** — quick ratio of adjusted vs synonymous mutation densities, output as `*.gene_mutdensities_n_dnds.tsv`.
  - **Indels** — indel selection analysis.

### Outputs

- `selection/omega/{preprocessing,estimator}/`
- `selection/omegagloballoc/{preprocessing,estimator}/`
- `selection/oncodrive3d/run/`
- `selection/oncodrivefml/`
- `selection/dndscv/{cv,persample,local}/`
- `selection/dndsproxy/`

## Site selection metrics

### Key role

- Compute absolute mutabilities for each position.
- Compare the observed number of mutations per site to the expected number and estimate a site-selection value.

### Outputs

- The recommended ones to use are:

  - For reporting selection at a cohort-level:

  `selection/sitecomparison/bckg_single_count_single`

  - For estimating selection accounting for the expansions or multiple occurrences of specific mutations:

  `selection/sitecomparison/bckg_single_count_multi`

  `selection/sitecomparison/bckg_multi_count_multi`

- But all possible combinations are available: `selection/sitecomparison/` (8 background × count combinations: `bckg_{single,multi,glocsingle,glocmulti}_count_{single,multi}/`)

## Additional clonal structure metrics

### Key role

- VAF-based definition of the number of mutated genomes.

### Outputs

- Subdirectories of the mutated-cells analyses are published under `selection/` and `mutations/` according to the configured grouping; the corresponding processes are `mutated_cells_from_vaf` and `mutated_genomes_from_vaf` (controlled by `params.mutated_cells_vaf`).

## Mutational signatures

### Key role

- Signature assignment with SigProfilerAssignment (optional custom signatures).
- HDP — Hierarchical Dirichlet Process signature extraction.
- SigProfilerExtractor is supported but must be run externally.

### Outputs

- `signatures/sigprofilerassignment/`
- `signatures/sigprofilerassignment_indels/`
- `signatures/sigprofilermatrixgenerator/`
- `signatures/signatures_hdp/`
- `signatures/hdp_decomposition_spa/`

### Examples

![MutationalSignatures](images/mutational_signatures.png)

## Plotting functionalities

### Key role

- Plot basic statistics on numbers and distribution of mutations in genes.
- Plot selection results (omega, OncodriveFML, Oncodrive3D, gene/subgenic saturation, interindividual variability).

Plotting scope can be controlled with `plot_only_allsamples`: when `true`, only cohort-level plots are generated; when `false`, plots are also produced for each defined subgroup.

### Outputs

- `plots/mutations_summary/`
- `plots/needle_plots/`
- `plots/selection_summary/`
- `plots/selection/{omega,omegagloballoc,oncodrive3d}/`
- `plots/gene_subgenic_selection/`
- `plots/saturation_proportions/`
- `plots/interindividual_variability/`

### Examples

![NeedlePlots](images/needle_plots.png)

![SaturationPlots](images/saturation_plots.png)

![DomainSelection](images/DomainSelection.png)

![SelectionSummary](images/selection_summary.png)

![SaturationProportions](images/saturation_proportions.png)

![MutationsSummary](images/MutatedReads.png)

## QC outputs

### Key role

A `qc/` umbrella collects all the quality-control views; `qc/metrics_vs_depth/` always runs and produces depth-vs-metric scatter plots for raw and adjusted mutation densities and omega-globalloc.

### Outputs

- `qc/trinucleotide_proportions/`
- `qc/mutational_profiles_comparison/`
- `qc/mutdensityqc/`
- `qc/metrics_vs_depth/`
- `qc/mutationspecific/`
- `qc/omega_flagged/`
- `qc/evaluate_omega_globalloc/`
- `qc/contamination/`

### Examples

![TrinucleotideProportionsInPanel](images/TrinucleotideProportions.png)

![MutProfileComparisons](images/ClustermapProfileSimilarity.png)

![MutDensityQCSample](images/MutdensityQCsample.png)

![MutDensityQCGenes](images/MutDensityQCgene.png)

![EvalOmegaGloc](images/EvalOmegaGloc.png)

![MutationDensityVSdepth](images/MutDensityNdepth.png)

![VAFmutationQC](images/VAF_qc.png)

## Mutation filtering outputs

### Key role

Records which positions were flagged as artefact-prone for each sample, and turns those
per-sample flags into a single position × sample mask matrix that is applied to the depths
before any depth-dependent metric is computed.

### Outputs

- `processing_files/flagged_positions/` — one `*.flagged-pos.bed` per sample (BED columns
  `CHROM`, `START`, `END`, `FILTER`). Each row is a position that failed one of the mutation
  filters for that sample only. The `FILTER` column records which criterion flagged it, so
  these files are the audit trail for why a candidate mutation was dropped.
- `processing_files/flagged_positions/flagged_positions.mask.tsv.gz` — the mask matrix built
  from all the per-sample BED files. Rows are positions (`CHROM`, `POS`) and columns are
  samples, with `1` meaning *keep* and `0` meaning *mask*. It is consumed by
  `ANNOTATE_DEPTHS`, which sets the depth of masked positions to `0` for that sample only
  (positions absent from the matrix keep their original depth). Because masked positions end
  up with zero depth, they are automatically excluded from the adjusted mutation density and
  from the other depth-normalised metrics — this is why the mask matters beyond mutation
  calling. If no position is flagged anywhere, the matrix is written with only the `CHROM`
  and `POS` columns and no masking is applied.

### Examples

These are some examples of it:
<!-- TODO add example on how these look like-->

## Additional outputs

### Key role

- Definition of sample/gene groups, expanded regions, regression configs, and pipeline-level reports.

### Outputs

- `group_definition/{samples,genes}/`
- `regions/expandedregions/`
- `regressions/`
- `multiqc/`
- `pipeline_info/`
- `processing_files/input_vcfs/` (when `--input_maf` is used)


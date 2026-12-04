# bbglab/deepCSA: Output

## Introduction

This document is a **map of the results directory**: it lists every folder the pipeline publishes and what you will find inside it.

> **Looking for how to interpret a metric?** The [metrics](metrics.md) document explains what each analysis computes, the meaning of its columns, and how to read the results — including a question-by-question [interpretation guide](metrics.md#interpretation-guide-where-to-start). Use this document to find *where* an output lives, and that document to understand *what it means*.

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
- [Mutational signatures](#mutational-signatures)
- [Plotting functionalities](#plotting-functionalities)
- [QC outputs](#qc-outputs)
- [Mutation filtering outputs](#mutation-filtering-outputs)
- [Additional outputs](#additional-outputs)

## Directory Structure

The directory tree below shows the maximum diversity of outputs the pipeline can publish. When only some run options are turned on, only the corresponding subdirectories will be generated. All paths are relative to the top-level results directory.

```{console}
{outdir}
├── depths
│   ├── all_samples_indv.depths.tsv.gz   # cohort depth matrix (positions × samples)
│   ├── individual                 # per-sample depth tables
│   ├── plots_per_group            # depth plots split by sample groupings
│   └── summary                    # exons / exons_cons / all_cons depth summaries
├── group_definition
│   ├── genes                      # gene-group definitions (JSON)
│   └── samples                    # sample-group definitions (JSON)
├── mutations
│   ├── germline_somatic           # all calls labelled germline + somatic
│   ├── clean_somatic              # somatic calls after filtering
│   └── clean_germline_somatic     # cleaned germline + somatic
├── mutational_profile             # trinucleotide profiles (all / exons / introns / non-prot / synonymous)
├── mutdensity
│   ├── individual_vals            # flat mutation density per sample/group
│   └── individual_vals_wgs        # WGS-renormalised mutation density
├── mutdensity_adjusted
│   └── individual_vals            # trinucleotide-adjusted density + effective lengths
├── regions
│   ├── allsites                   # captured positions ready for VEP
│   ├── annotations                # panel annotation, DNA→protein mapping, domain tables
│   ├── capturedpanels             # per-region captured panels
│   ├── consensuspanels            # consensus panels (cohort-level)
│   ├── expandedregions            # subgenic / domain / exon expansions
│   └── dndscv                     # biomart filtered by panel BED (dynamic RefCDS input)
├── selection
│   ├── omega
│   │   ├── preprocessing          # syn_muts.<sample>, mutabilities.<sample>
│   │   ├── estimator              # all_omegas.tsv, output_mle.<sample>.tsv
│   │   └── omega.flagged_annotated.tsv   # omega table with QC flags annotated
│   ├── omega_covariates           # covariate-aware dN/dS model (one set of files per group)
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
│   │   ├── bckg_glocmulti_count_multi
│   │   └── hotspot_selection      # selection restricted to annotated hotspots
│   │       └── multi              # same, multi-count background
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
│   │   └── vcfs                   # per-sample VCFs used as SigProfiler input
│   ├── signatures_hdp
│   │   ├── input                  # matrices fed to the HDP extraction
│   │   └── signatures_reformatted # extracted signatures in SigProfiler format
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
│   ├── gene_subgenic_selection    # per-gene / per-domain selection and saturation tracks
│   ├── saturation_proportions     # proportion of mutated positions per gene/domain/exon
│   └── interindividual_variability
├── qc
│   ├── trinucleotide_proportions
│   │   └── samples                # per-sample trinucleotide composition plots
│   ├── mutational_profiles_comparison
│   ├── mutdensityqc
│   ├── metrics_vs_depth
│   ├── mutationspecific
│   ├── vafsmoothing
│   │   └── distances              # observed-vs-expected VAF distance tables
│   ├── omegaqc
│   │   ├── compare_dnds_values    # omega vs global-loc vs dNdScv comparison
│   │   └── omega_flagged          # genes/samples with unstable omega estimates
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
│   ├── flagged_positions          # per-sample flagged BEDs + mask matrix
│   └── multiqc                    # MultiQC report and data
├── regressions                    # one subdirectory per regression analysis
└── pipeline_info                  # versions, execution reports, traces
```

## Input and configuration

See [Usage](usage.md) and [Input scenarios](input_scenarios.md) for an explanation of the required inputs, the three supported input modes, and the parameter presets for the four suggested run profiles.

## Depth analysis

Computes per-position depth for every sample, defines the regions to analyse (only genomic areas properly covered across samples are used), and summarises depth per sample, gene and chromosomal region.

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

- `depths/all_samples_indv.depths.tsv.gz` — cohort depth matrix (positions × samples).
- `depths/summary/*.avgdepth_per_sample.tsv` — average depth per sample.
- `depths/summary/*.avgdepth_per_gene.tsv` — average depth per gene.
- `depths/summary/*.depth_per_gene_per_sample.tsv` — average depth per gene and sample (the table used by most downstream QC).
- `depths/summary/*.depths.pdf` — depth plots (per sample, gene, region, and sample-normalised region depth).
- `regions/annotations/` — panel annotation, DNA→protein mapping and domain tables.
- `regions/consensuspanels/` — per-region and cohort-level definitions of the regions that we use for the analysis.

![DepthsVariability](images/DepthsPerSampleGene.png)

## Mutation preprocessing

Annotates the VCFs with Ensembl VEP, converts them to MAF, computes VAFs, merges the annotation, adds custom region and hotspot annotations, and applies the sample-level and cohort-level filters (plus optional blacklist and downsampling).

### Outputs

- `mutations/clean_somatic/` — somatic calls after filtering. **This is the main mutation table used by every downstream analysis.**
- `mutations/clean_germline_somatic/` — cleaned germline + somatic calls, if you also need the germline variants.
- `mutations/germline_somatic/` — all calls with their germline/somatic label, before cleaning.
- `plots/mutations_summary/` — PDFs with per-sample/per-gene mutation counts, filter statistics, and the distribution of mutations per number of mutated reads (overall and per mutation type).

<!-- Once we have it, we should add the filtering reports in this section -->

## Basic analysis

Computes the mutation density (observed mutations corrected by the number of sequenced nucleotides) and the mutational profile (mutation probability of each trinucleotide under three normalisation conditions).

### Outputs

- **`mutdensity/all_mutdensities.tsv`** — the flat cohort table: every sample × gene × region × consequence-type density in one file. **Start here** for any burden comparison.
- `mutdensity/all_mutdensities_wgs.tsv` — flat cohort table: a single value of mutation density rescaled to the whole genome, used when you want WGS-comparable values.
- **`mutdensity_adjusted/all_adjusted_mutdensities.tsv`** — the adjusted cohort table (per sample × gene × region).
- `mutational_profile/` — trinucleotide profiles (all / exons / introns / non-prot / synonymous).

## Positive selection

Runs several positive-selection metrics at the cohort level and per sample/group: **OncodriveFML** (functional-impact bias), **Oncodrive3D** (3D protein clustering), **Omega** (dN/dS-based selection in defined regions), **dNdScv** (R implementation with a per-run RefCDS built from the panel BED + biomart export + genome FASTA, see [Tools — dNdScv](tools.md#dndscv)), a **dN/dS proxy** (ratio of adjusted vs synonymous mutation densities) and an **indel** selection analysis.

### Outputs
<!-- revise which is the best file to recommend here -->

- **`selection/omega/estimator/all_omegas.tsv`** — the corrected cohort table (all samples, all genes and subgenic regions). **Start here.**
- `selection/omega/omega.flagged_annotated.tsv` — omega table with QC flags annotated.
- `selection/omegagloballoc/estimator/all_omegas_global_loc.tsv` — the global-loc cohort table.
- `selection/omega_covariates/omega.<group>.tsv` — per sample–gene dN/dS estimates (skipped when `omega_covariates_all_samples = true`).
- `selection/omega_covariates/omega.<group>.grouped.tsv` — per-gene dN/dS estimates with all samples in the group pooled.
- `selection/oncodrive3d/run/` — per-sample Oncodrive3D results.
- `selection/oncodrivefml/` — contains a folder for each sample and then per-gene scores in a `tsv.gz` file.
- **`selection/dndscv/cv/all_dNdScv.cv.tsv`** — per-gene dN/dS with covariate-adjusted estimates. **Start here.**

## Site selection metrics

Computes absolute mutabilities for each position and compares the observed number of mutations per site to the expected number, yielding a site-selection value.

### Outputs

- The recommended ones to use are:

  - For reporting selection at a cohort-level:

  `selection/sitecomparison/bckg_single_count_single/*.comparison.tsv.gz`

  - For estimating selection accounting for the expansions or multiple occurrences of specific mutations:

  `selection/sitecomparison/bckg_single_count_multi/*.comparison.tsv.gz`

  `selection/sitecomparison/bckg_multi_count_multi/*.comparison.tsv.gz`

## Mutational signatures

Assigns signatures with SigProfilerAssignment (optionally against custom signatures), extracts signatures with HDP (Hierarchical Dirichlet Process), and prepares the matrices and VCFs consumed by both. SigProfilerExtractor is supported but must be run externally.

### Outputs

- `mutational_profile/*.percentage_WGS.pdf` — the 96-context profiles (per sample and cohort) as PDFs.
- `signatures/signatures_hdp/` — de novo extracted signatures; `signatures/signatures_hdp/input/` holds the matrices fed to the extraction and `signatures/signatures_hdp/signatures_reformatted/` the extracted signatures in a reusable format.
- `signatures/hdp_decomposition_spa/` — reassignment of the extracted signatures to samples.

### Examples

![MutationalSignatures](images/mutational_signatures.png)

## Plotting functionalities

Plots basic statistics on the number and distribution of mutations in genes, and the selection results (omega, OncodriveFML, Oncodrive3D, gene/subgenic saturation, interindividual variability).

Plotting scope can be controlled with `plot_only_allsamples`: when `true`, only cohort-level plots are generated; when `false`, plots are also produced for each defined subgroup, not for individual samples.

### Outputs

- `plots/mutations_summary/` — per-sample/per-gene mutation counts, filter statistics and mutated-read distributions.
- `plots/needle_plots/` — per-sample, per-gene VAF-vs-depth needle plots.
- `plots/selection_summary/` — summary of the selection results across genes and groups.
- `plots/selection/omega/` — omega plots.
- `plots/selection/omegagloballoc/` — global-loc omega plots.
- `plots/selection/oncodrive3d/plot/`
- `plots/selection/oncodrive3d/chimerax/` — 3D visualisations of the Oncodrive3D clusters.
- `plots/gene_subgenic_selection/` — per-gene and per-domain selection/saturation tracks (`<gene>.saturation_all.png`, `<gene>.domain_selection.png`, `<gene>.normal.stacked_horizontal.png`, `<gene>.selection_groups.png`, and the per-domain plots under `domains/`).
- `plots/saturation_proportions/` — proportion of mutated positions per gene/domain/exon (columns `GENE_NAME`, `SEGMENT_NAME`, `SEGMENT_TYPE`, `IMPACT`, `TOTAL`, `MUTATED`, `PROPORTION_MUTATED`; the by-frequency variants add `FREQ_BIN`, `MUTATED_IN_FREQ`, `PROPORTION_MUTATED_IN_FREQ` with bins `1`, `2`, `3+`).
- `plots/interindividual_variability/` — regression plots per covariate.

### Examples

![NeedlePlots](images/needle_plots.png)

![SaturationPlots](images/saturation_plots.png)

![DomainSelection](images/DomainSelection.png)

![SelectionSummary](images/selection_summary.png)

![SaturationProportions](images/saturation_proportions.png)

![MutationsSummary](images/MutatedReads.png)

## QC outputs

A `qc/` umbrella collects all the quality-control views; `qc/metrics_vs_depth/` always runs and produces depth-vs-metric scatter plots for raw and adjusted mutation densities and omega-globalloc.

### Outputs
<!-- TODO this section is pending to be improved -->
- `qc/trinucleotide_proportions/`
- `qc/mutational_profiles_comparison/` — similarity of mutational profiles across samples (clustermap).
- `qc/mutdensityqc/` — density distributions per sample and per gene.
- `qc/metrics_vs_depth/` — depth-vs-metric scatter plots for raw and adjusted mutation densities and omega-globalloc.
- `qc/mutationspecific/` — per-mutation QC (VAF distributions, read support).
- `qc/vafsmoothing/mutations_with_smoothed_VAF.tsv.gz` — the mutation table with the corrected VAF used downstream.
- `qc/vafsmoothing/vaf_pre_post_comparison.pdf` — diagnostic plots of the VAF distribution before/after smoothing.
- `qc/omegaqc/compare_dnds_values/` — omega vs global-loc vs dNdScv comparison.
<!-- - `qc/evaluate_omega_globalloc/omega_qc.general_scatter.png` — observed vs global-loc estimated synonymous counts, all samples/genes in one scatter.
- `qc/evaluate_omega_globalloc/omega_qc.samples_grid_results.tsv` and `omega_qc.samples_grid_nonsignificant.tsv` — per-sample agreement statistics, and the subset that does not deviate significantly (plots: `omega_qc.samples_grid.png`).
- `qc/evaluate_omega_globalloc/omega_qc.genes_grid_results.tsv` and `omega_qc.genes_grid_nonsignificant.tsv` — the same per gene (plots: `omega_qc.genes_grid.png`).
- `qc/evaluate_omega_globalloc/omega_qc.progressive_samples.png` and `omega_qc.progressive_genes.png` — how the agreement evolves as samples/genes are added.
- `qc/evaluate_omega_globalloc/omega_qc.per_gene_separated.pdf` and `omega_qc.per_sample_separated.pdf` — one page per gene / per sample. -->
- `qc/contamination/` — cross-sample contamination estimates.

### Examples

![TrinucleotideProportionsInPanel](images/TrinucleotideProportions.png)

![MutProfileComparisons](images/ClustermapProfileSimilarity.png)

![MutDensityQCSample](images/MutdensityQCsample.png)

![MutDensityQCGenes](images/MutDensityQCgene.png)

![EvalOmegaGloc](images/EvalOmegaGloc.png)

![MutationDensityVSdepth](images/MutDensityNdepth.png)

![VAFmutationQC](images/VAF_qc.png)

## Intermediate outputs

Concatenates the WGS-renormalised matrices used for signature analysis, computes relative mutabilities from depths and the mutational profile, and selects the synonymous mutation rate used downstream.

### Outputs

- `processing_files/mutations_matrix/` — cohort-level concatenated matrix.
- `processing_files/relativemutability/` — relative mutability per trinucleotide context.
- `processing_files/synmutdensity/` — synonymous mutation density used downstream.
- `processing_files/synmutreadsdensity/` — synonymous mutated-read density.

## Mutation filtering outputs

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

Definitions of sample/gene groups, expanded regions, regression configurations, and pipeline-level reports.

### Outputs

- `group_definition/samples/` — sample-group definitions (JSON).
- `group_definition/genes/` — gene-group definitions (JSON).
- `regions/expandedregions/` — subgenic / domain / exon expansions.
- `regressions/<analysis>/regressions/` — model tables and plots, one directory per analysis (e.g. `regressions/mutdensity/regressions/`, `regressions/omega/regressions/`).
- `regressions/<analysis>/config/` — the configuration used for each regression run.
- `regressions/<analysis>/input/` — the input tables for each regression run.
- `regressions/<analysis>/plot/` — the regression plots.
- `processing_files/multiqc/` — MultiQC report and data.
- `processing_files/input_vcfs/` — per-sample VCFs (when `--input_maf` is used).
- `pipeline_info/` — versions, execution reports and traces.

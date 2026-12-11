# bbglab/deepCSA: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v1.2.1 - [date]

### `Added`

- **Omega with covariates** (`omega_covariates`): a new omega implementation that models the
  background mutation rate as a function of user-supplied covariates (by default the PC1–PC20
  epigenomic components in `assets/omega-covariates/covariates_hg19_hg38_epigenome_pcawg.tsv`),
  with four estimation methods (`dndscv`, `map`, `posmar`, `loc`). Controlled by
  `omega_covariates`, `omega_covariates_cov_file`, `omega_covariates_samples_as_covariates` and
  `omega_covariates_all_samples`. Requires `omega = true`.
- **Effective length of the adjusted mutation density**: the adjusted density is now normalised
  by the effective length `α̂ · Σ_c μ_c · D_c` instead of the raw panel length, and the effective
  length is reported in `<sample>.effective_length.tsv`,
  `<sample>.effective_length_flat.tsv` and `all_adjusted_mutdensities.effective_length.tsv`.
- **`profile_expanded`**: option to build the mutational profile by weighting each mutation by
  its `ALT_DEPTH` (mutated molecules) instead of counting each mutation once. `ALT_DEPTH` is
  capped at its 99.5th percentile.
- **`selected_genes`**: restrict the analysis to a subset of panel genes. Filters the consensus
  panel (`CREATECONSENSUSPANELS`, except for the `all` version) and the site comparison
  (`SITECOMPARISON`); in `POSTPROCESSVEPPANEL` it only prioritises the listed genes when a
  variant maps to several genes, so other genes are still annotated.
- **`chromosome_region_file`**: define custom genomic regions for the per-region depth and
  mutation-density outputs.
- **Per-region depth outputs**: `*.avgdepth_per_region.tsv`,
  `*.depth_per_region_per_sample.tsv` and `*.genes_per_region.tsv`, plus region-level depth plots.
- **Read counts per trinucleotide context** plot.
- **All-molecules downsampling**: `downsample` now also downsamples `DEPTH_AM` / `ALT_DEPTH_AM`
  and recomputes `VAF_AM`, keeping the all-molecules metrics consistent with the downsampled
  standard counts.
- **VAF smoothing QC** (`qc/vafsmoothing/`): the VAF distortion correction, the selected
  pseudocount weight, observed-vs-expected VAF distances and diagnostic plots are now published.
- **Germline SNP summary** (`GERMLINE_MUTATIONS` step, published to `germline/`): the germline
  calls of each sample (clean calls minus somatic calls) are assigned to VAF-based genotype bins
  and summarised. Produces `{sample}.germline.mutations.tsv`,
  `{sample}.pathogenic_snps.tsv`, `{sample}.pathogenic_snps_summary.tsv`,
  `{sample}.ancestry_inference.tsv` and `{sample}.germline_snps_summary.pdf`. A germline SNP is
  flagged as a candidate pathogenic variant when it is protein-affecting, rare in gnomAD (all
  available `gnomADg_AF` / `gnomADe_AF` columns below `gnomad_af_threshold`, default `1e-3`) and
  has a VAF above `0.25`. The ancestry inference reports the mean gnomAD population AF profile
  per sample and the most likely ethnic group.
- **`omega_multi_eff_alt_depth`**: when `true`, `omega_multi` weights each mutation by
  `EFFECTIVE_ALT_DEPTH` (the `ALT_DEPTH` capped at the cohort-wide percentile computed by the new
  `EFFECTIVE_ALT_DEPTH` step) instead of the raw `ALT_DEPTH`. Defaults to `false`, which restores
  the previous behaviour. The cap percentile is configurable through `ext.percentile`
  (default `0.995`).

### `Fixed`

- Intergenic regions were dropped from the analysis; they are now retained.
- VAF smoothing column selection and the pseudocount weight estimation.
- All-molecules counts are now set to at least the duplex counts.
- Various minor Python fixes.

### `Changed`

- **`remove_chrM` now defaults to `false`** (previously `true`), so mitochondrial variants are
  kept by default. Set `remove_chrM = true` to restore the previous behaviour.
- **Cohort-wide filter flags changed** (`write_mafs.py`, `COHORT_FLAGS`): positions flagged with
  `other_sample_SNP` or `low_mappability` in any sample are now masked for the whole cohort,
  while `not_in_exons` positions are no longer masked cohort-wide. This changes the somatic call
  set: expect fewer calls at positions flagged as shared germline variants or low-mappability
  regions, and more calls in non-exonic regions.
- VAF smoothing now selects a **single global pseudocount weight** for the cohort instead of one
  weight per sample. The low-depth cutoff moved from the 10th to the 20th depth percentile and
  the large-clone cutoff from the 95th to the 90th VAF percentile.
- Depth plots are no longer skipped for cohorts with fewer than 200 samples or genes, and plot
  sizes are now adapted to the number of samples/genes.
- `max_memory` and `max_time` defaults are now written as `256.GB` and `10.d`.

### `Dependencies`

- Added `docker.io/ferriolcalvet/omegacovariates:v0.1.0`.

### `Deprecated`

## v1.0dev - [date]

Initial release of bbglab/deepCSA, created with the [nf-core](https://nf-co.re/) template.

### `Added`

- New output `panel_exons_protein_intervals.tsv` in the `DNA2PROTEINMAPPING` step (published to `regions/annotations/`), reporting for each exon of the panel transcripts the interval of protein coordinates it covers, using the same structure as the domains info file (`Ens_Transcr_ID`, `Begin`, `End`, `NAME`, `GENE`, `DOMAIN_ID`).
- Saturation kinetics curves (`COMPUTE_SATURATION_KINETICS` step, published to `plots/saturation_kinetics/`). For each group and each (resolution, impact) combination — genomic/residue × protein_affecting/nonsense/truncating/missense/synonymous — the step produces:
  - `{group}.curves/{sites}_{impact}_empirical.pdf` — empirical discovery index curves (proportion of mutated sites vs sequencing depth) for all genes, obtained by downsampling the observed mutations with Bernoulli replicates.
  - `{group}.curves/{sites}_{impact}_theoretical_empirical.pdf` — the same empirical curves overlaid with the theoretical neutral saturation curve derived from the per-site relative mutability and the synonymous mutation rate.
  - `{group}.curves/{sites}_{impact}_slopes.pdf` — per-gene comparison of the rate of change (Δ proportion / Δ log10 depth) of the empirical curve against the theoretical neutral curve over identical depth intervals.
  - `{group}_mutations_{sites}_rates.{impact}.tsv` — per-gene/per-site unique-mutation probabilities at each subsampling depth.
  - `{group}_curves_{sites}.{impact}.tsv` — per-gene empirical discovery curves (mean and 2.5/97.5 percentiles of the proportion of mutated sites at each subsampling depth), for cross-run comparison.
  - `{group}_slopes_{sites}.{impact}.tsv` — per-gene interval slopes (empirical, theoretical and their ratio) together with the depth bounds and the proportion of covered positions at the middle of each interval, for cross-run comparison.
  - Requires both `--omega` and one of the mutability-driven analyses (`--oncodrivefml`, `--oncodriveclustl` or `--oncodrive3d`) to be enabled, since it consumes the omega preprocessing mutability table and the relative mutability per site.

### `Fixed`

### `Dependencies`

### `Deprecated`

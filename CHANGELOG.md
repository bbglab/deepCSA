# bbglab/deepCSA: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v1.0dev - [date]

Initial release of bbglab/deepCSA, created with the [nf-core](https://nf-co.re/) template.

### `Added`

- New output `panel_exons_protein_intervals.tsv` in the `DNA2PROTEINMAPPING` step (published to `regions/annotations/`), reporting for each exon of the panel transcripts the interval of protein coordinates it covers, using the same structure as the domains info file (`Ens_Transcr_ID`, `Begin`, `End`, `NAME`, `GENE`, `DOMAIN_ID`).
- Saturation kinetics curves (`COMPUTE_SATURATION_KINETICS` step, published to `plots/saturation_kinetics/`). For each group and each (resolution, impact) combination — genomic/residue × protein_affecting/nonsense/truncating/missense/synonymous — the step produces:
  - `{group}.curves/{sites}_{impact}_empirical.pdf` — empirical discovery index curves (proportion of mutated sites vs sequencing depth) for all genes, obtained by downsampling the observed mutations with Bernoulli replicates.
  - `{group}.curves/{sites}_{impact}_theoretical_empirical.pdf` — the same empirical curves overlaid with the theoretical neutral saturation curve derived from the per-site relative mutability and the synonymous mutation rate.
  - `{group}.curves/{sites}_{impact}_slopes.pdf` — per-gene comparison of the rate of change (Δ proportion / Δ log10 depth) of the empirical curve against the theoretical neutral curve over identical depth intervals.
  - `{group}_mutations_{sites}_rates.{impact}.tsv` — per-gene/per-site unique-mutation probabilities at each subsampling depth.
  - `{group}_slopes_{sites}.{impact}.tsv` — per-gene interval slopes (empirical, theoretical and their ratio) together with the depth bounds and the proportion of covered positions at the middle of each interval, for cross-run comparison.
  - Requires both `--omega` and one of the mutability-driven analyses (`--oncodrivefml`, `--oncodriveclustl` or `--oncodrive3d`) to be enabled, since it consumes the omega preprocessing mutability table and the relative mutability per site.

### `Fixed`

- **Panel building no longer runs out of memory on large panels.** `create_panel_versions.py` and `create_consensus_panel.py` now read their inputs in fixed-size chunks instead of relying on `polars.read_csv_batched`, which materialises the whole file before yielding the first batch (so `batch_size` never bounded memory). A 14 GB panel that previously failed with `OSError: Cannot allocate memory` now completes at ~370 MB peak RSS. See [docs/panel_memory.md](docs/panel_memory.md) for the measurements and the reasoning behind the approach.
- **`failing_consensus.{version}.tsv` now reports the real per-sample failure counts.** The running totals were being overwritten by each chunk (`dict.update`) instead of accumulated, so only the last chunk's failures survived — and when that chunk had none, the file was not written at all.
- **Chromosome filtering is now applied consistently to custom depths tables.** `FILTERDEPTHS` mirrors the `COMPUTEDEPTHS` filtering chain (chrM removal, canonical-chromosome filter, `chr` prefix normalisation) and runs unconditionally, so a user-supplied depths table reaches the consensus panel in the same shape as a computed one.
- **`remove_chrM` is now honoured when building the captured panel.** `CREATECAPTUREDPANELS` forwards `--remove_chrM` to `create_panel_versions.py`; previously the flag was accepted but never passed through.
- **Consensus panel merge no longer stalls on non-lexicographic chromosome order.** The merge cutoff and the within-batch sort now use a natural chromosome rank (chr1..chr22, chrX, chrY, chrM) instead of string comparison, where `chr10` sorts before `chr9`.
- **`SORTPANEL` no longer fills `/tmp`.** The sort temporary directory is now set explicitly.

### `Dependencies`

### `Deprecated`

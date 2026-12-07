#!/usr/bin/env python


import polars as pl
import click

# Columns in the depths file that are not per-sample depth values.
DEPTHS_NON_SAMPLE_COLS = ["CHROM", "POS", "CONTEXT"]


def _passing_positions(depths_path, consensus_min_depth, compliance_threshold, batch_size):
    """
    Stream the depths file in batches and return a DataFrame with the CHROM/POS
    of every position whose fraction of samples reaching `consensus_min_depth`
    is at least `compliance_threshold`.

    Also returns, for the positions that pass the compliance threshold, the
    number of samples failing the minimum depth per sample (as a DataFrame with
    SAMPLE_ID / FAILING_COUNT), or None when there are no failures.

    Only the passing positions and a per-sample counter are retained, so peak
    memory is bounded by one batch plus the (much smaller) passing-position set.
    """
    # Read only the header first to discover the sample columns.
    header = pl.read_csv(depths_path, separator="\t", n_rows=0)
    sample_cols = [c for c in header.columns if c not in DEPTHS_NON_SAMPLE_COLS]
    if not sample_cols:
        raise ValueError(f"No sample depth columns found in {depths_path}")

    n_samples = len(sample_cols)
    passing_chunks = []
    # Running per-sample count of failing cells among passing positions.
    failing_counts = {sample: 0 for sample in sample_cols}

    reader = pl.read_csv_batched(
        depths_path,
        separator="\t",
        batch_size=batch_size,
    )
    while True:
        batches = reader.next_batches(1)
        if not batches:
            break
        batch = batches[0]

        # Cast sample columns to Int64 (depths are integer counts).
        batch = batch.with_columns(
            [pl.col(c).cast(pl.Int64) for c in sample_cols]
        )

        # Fraction of samples meeting the minimum depth, per position.
        row_compliance = (
            (pl.sum_horizontal([pl.col(c) >= consensus_min_depth for c in sample_cols])
             / n_samples)
        )

        passing = batch.filter(row_compliance >= compliance_threshold)
        if passing.height == 0:
            continue

        passing_chunks.append(passing.select(["CHROM", "POS"]))

        # Count, per sample, how many passing positions fall below min depth.
        # This is a single vectorised aggregation per batch instead of a
        # Python-level loop over every cell.
        fail_counts = passing.select(
            [(pl.col(c) < consensus_min_depth).sum().alias(c) for c in sample_cols]
        ).row(0, named=True)
        for sample, count in fail_counts.items():
            if count:
                failing_counts[sample] += count

    if not passing_chunks:
        passing_positions = pl.DataFrame(schema={"CHROM": pl.String, "POS": pl.Int64})
    else:
        passing_positions = pl.concat(passing_chunks)

    failing_df = None
    failing_items = [(s, c) for s, c in failing_counts.items() if c]
    if failing_items:
        failing_df = pl.DataFrame(
            {
                "SAMPLE_ID": [s for s, _ in failing_items],
                "FAILING_COUNT": [c for _, c in failing_items],
            }
        )

    return passing_positions, failing_df


def create_consensus_panel(compact_annot_panel_path, depths_path, version, consensus_min_depth, compliance_threshold, genes=None, batch_size=100_000):
    gene_list = [g.strip() for g in genes.split(",")] if genes else None
    if gene_list and version in ['introns_intergenic', 'non_protein_affecting']:
        gene_list.append('-')

    # Stream the depths file, keeping only positions that pass the compliance
    # threshold. This avoids loading the full (samples x positions) matrix.
    passing_positions, failing_df = _passing_positions(
        depths_path, consensus_min_depth, compliance_threshold, batch_size
    )

    if passing_positions.is_empty():
        raise ValueError("No positions pass the consensus criteria. Adjust parameters or check input data.")

    # Stream the compact annotation panel in batches and write the matching
    # positions incrementally, so the full panel is never held in memory.
    output_path = f"consensus.{version}.tsv"
    header_written = False
    n_written = 0

    reader = pl.read_csv_batched(
        compact_annot_panel_path,
        separator="\t",
        batch_size=batch_size,
    )
    while True:
        batches = reader.next_batches(1)
        if not batches:
            break
        batch = batches[0]

        batch = batch.join(passing_positions, on=["CHROM", "POS"], how="inner")
        if gene_list and version != 'all':
            batch = batch.filter(pl.col("GENE").is_in(gene_list))
        if batch.height == 0:
            continue

        # Sort within the batch only (the full table is never in memory).
        batch = batch.sort(["CHROM", "POS", "REF", "ALT"])

        # Polars' write_csv truncates the file, so append explicitly.
        with open(output_path, "a" if header_written else "w", newline="") as fh:
            batch.write_csv(fh, separator="\t", include_header=not header_written)
        header_written = True
        n_written += batch.height

    if not header_written:
        raise ValueError("No positions pass the consensus criteria. Adjust parameters or check input data.")

    click.echo(f"Consensus panel written: {n_written} positions")

    # Per-sample count of failing cells among the positions that passed the
    # compliance threshold.
    if failing_df is not None:
        failing_df.write_csv(f"failing_consensus.{version}.tsv", separator="\t")
        click.echo(
            f"Failing consensus written: {failing_df.height} samples with failures"
        )


@click.command()
@click.option('--compact_annot_panel_path', type=click.Path(exists=True), required=True, help='Path to the compact annotation panel file.')
@click.option('--depths_path', type=click.Path(exists=True), required=True, help='Path to the depths file.')
@click.option('--version', type=str, required=True, help='Panel version.')
@click.option('--consensus_min_depth', type=int, required=True, help='Minimum depth for consensus.')
@click.option('--compliance_threshold', type=float, default=0.8, show_default=True, help='Compliance threshold (fraction of samples required to meet min depth).')
@click.option('--genes', default=None, help='Comma-separated list of genes to filter (e.g., TP53,KRAS,BRAF).')
@click.option('--batch_size', type=int, default=100_000, show_default=True, help='Number of depth rows processed per batch.')
def main(compact_annot_panel_path, depths_path, version, consensus_min_depth, compliance_threshold, genes, batch_size):
    """
    CLI entry point for creating a consensus panel.
    """
    create_consensus_panel(compact_annot_panel_path, depths_path, version, consensus_min_depth, compliance_threshold, genes, batch_size)

if __name__ == '__main__':
    main()

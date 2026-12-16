#!/usr/bin/env python


import polars as pl
import click

# Columns in the depths file that are not per-sample depth values.
DEPTHS_NON_SAMPLE_COLS = ["CHROM", "POS", "CONTEXT"]


def _chrom_rank(chrom):
    """
    Map a chromosome name to a sortable integer rank.

    The inputs are sorted in NATURAL chromosome order (chr1, chr2, ... chr8,
    chr10, chr11, ... chrX, chrY), not lexicographic order. Comparing the
    names as strings is therefore wrong: 'chr10' < 'chr9' lexicographically,
    which makes the merge cutoff fall on the wrong side of the lagging tail
    and stalls the loop whenever the two files skip different chromosomes.

    Ranks follow the natural order: chr1..chr22, chrX, chrY, chrM, then
    anything unrecognised (kept after the canonical chromosomes).
    """
    name = chrom[3:] if chrom.startswith("chr") else chrom
    if name.isdigit():
        return int(name)
    special = {"X": 23, "Y": 24, "M": 25, "MT": 25}
    if name in special:
        return special[name]
    # Unknown contigs sort after the canonical chromosomes, deterministically.
    return 1000


def _chrom_rank_expr(chrom_col="CHROM"):
    """
    Build a Polars expression mapping chromosome names to their natural rank.

    This is a pure native expression — no lookup table and no pre-pass over
    the input files, so it adds no memory overhead. (Precomputing the map by
    scanning the inputs would load the whole CHROM column, ~120 MB on a
    typical panel, just to produce a handful of distinct names.)
    """
    name = pl.col(chrom_col).str.strip_prefix("chr")
    return (
        pl.when(name.str.contains(r"^\d+$"))
        .then(name.str.extract(r"^(\d+)$").cast(pl.Int64))
        .when(name == "X").then(pl.lit(23))
        .when(name == "Y").then(pl.lit(24))
        .when(name.is_in(["M", "MT"])).then(pl.lit(25))
        .otherwise(pl.lit(1000))
    )


def _is_canonical_chrom_expr(chrom_col="CHROM"):
    """
    Build a Polars expression that is True for canonical chromosomes only.

    Canonical = chr1..chr22, chrX, chrY, chrM (with or without the 'chr'
    prefix). Everything else — unplaced scaffolds (chrUn_*), alternate loci
    (*_alt), random contigs (*_random), and any other non-reference contig —
    is excluded.

    These contigs are junk for a consensus panel: they are not part of the
    primary assembly, they are absent from most annotation panels, and their
    presence in only one of the two streams breaks the merge. Because they
    sort after every canonical chromosome (rank 1000), a tail sitting on such
    a contig can never be consumed by the cutoff, which stalls the loop.
    Dropping them up front removes both the junk and the deadlock.

    chrM is deliberately KEPT here: it is a real assembled chromosome, not a
    scaffold. Dropping it is handled upstream, in the captured panel.
    """
    name = pl.col(chrom_col).str.strip_prefix("chr")
    return name.str.contains(r"^\d+$") | name.is_in(["X", "Y", "M", "MT"])


def _drop_non_canonical(df):
    """
    Drop rows on non-canonical contigs (see `_is_canonical_chrom_expr`).
    """
    if df.height == 0:
        return df
    return df.filter(_is_canonical_chrom_expr())


def _pos_key(chrom, pos):
    """Return a comparable (rank, pos) key for a (CHROM, POS) pair."""
    return (_chrom_rank(chrom), pos)


def _passing_positions(depths_batch, consensus_min_depth, compliance_threshold, sample_cols):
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
    n_samples = len(sample_cols)

    # Cast sample columns to Int64 (depths are integer counts). Only cast the
    # columns that actually need it: `with_columns` materialises a full copy
    # of the batch, so skipping it when the columns are already Int64 avoids
    # doubling peak memory for the (wide) depths batch.
    to_cast = [c for c in sample_cols if depths_batch.schema[c] != pl.Int64]
    if to_cast:
        batch = depths_batch.with_columns(
            [pl.col(c).cast(pl.Int64) for c in to_cast]
        )
    else:
        batch = depths_batch

    # Fraction of samples meeting the minimum depth, per position.
    row_compliance = (
        (pl.sum_horizontal([pl.col(c) >= consensus_min_depth for c in sample_cols])
            / n_samples)
    )

    passing = batch.filter(row_compliance >= compliance_threshold)

    if passing.height == 0:
        return pl.DataFrame(schema={"CHROM": pl.String, "POS": pl.Int64}), {sample: 0 for sample in sample_cols}
    
    # Count, per sample, how many passing positions fall below min depth.
    # This is a single vectorised aggregation per batch instead of a
    # Python-level loop over every cell.
    fail_counts = passing.select(
        [(pl.col(c) < consensus_min_depth).sum().alias(c) for c in sample_cols]
    ).row(0, named=True)

    return passing.select(["CHROM", "POS"]), fail_counts


def _last_position(df):
    """Return the (CHROM, POS) of the last row of a sorted DataFrame, or None."""
    if df.height == 0:
        return None
    row = df.select(["CHROM", "POS"]).row(-1, named=True)
    return (row["CHROM"], row["POS"])


def _split_lagging(df, other_last_pos):
    """
    Split a sorted DataFrame into (matched, lagging) based on the last
    (CHROM, POS) observed in the other stream.

    Rows whose (CHROM, POS) is <= other_last_pos can be matched now; rows
    strictly greater are kept as `lagging` to be joined with the next batch
    of the other stream.

    Comparison uses the natural chromosome rank (see `_chrom_rank`), not the
    lexicographic string order, because the inputs are sorted in natural
    chromosome order (chr1..chr22, chrX, chrY).
    """
    if df.height == 0 or other_last_pos is None:
        return df, df.clear()

    other_chrom, other_pos = other_last_pos
    other_rank = _chrom_rank(other_chrom)

    # Rows strictly before the other stream's last position are fully covered
    # and go only to `matched`. Rows at or after the boundary position are
    # kept as `lagging`: the other stream may still have more contiguous rows
    # at `other_pos` coming in its next batch, so we must not consume this
    # position yet. Keeping the boundary in `lagging` only (never in `matched`)
    # also guarantees each row is written exactly once.
    rank = _chrom_rank_expr()
    before = (rank < other_rank) | (
        (rank == other_rank) & (pl.col("POS") < other_pos)
    )

    matched = df.filter(before)
    lagging = df.filter(~before)
    return matched, lagging


def filter_panel_with_passing(batch, passing_positions,
                              gene_list, version,
                              output_path,
                              written_lines = 0,
                              header_written = True
                              ):
    """
    Join a panel batch against the passing positions and append the matches to
    `output_path`.

    Returns `(written_lines, wrote_any)` so the caller can tell whether the
    output file was actually created/updated — `written_lines` alone cannot
    distinguish "nothing matched" from "matched but already counted".
    """
    batch = batch.join(passing_positions, on=["CHROM", "POS"], how="inner")
    if gene_list and version != 'all':
        batch = batch.filter(pl.col("GENE").is_in(gene_list))

    if batch.height == 0:
        return written_lines, False

    # Sort within the batch only (the full table is never in memory). Sort by
    # the natural chromosome rank so the ordering matches the merge logic in
    # `_split_lagging`; the downstream `sort -k1,1 -k2,2n` re-sorts anyway.
    batch = batch.with_columns(
        _chrom_rank_expr().alias("_CHROM_RANK")
    ).sort(["_CHROM_RANK", "POS", "REF", "ALT"]).drop("_CHROM_RANK")

    # Polars' write_csv truncates the file, so append explicitly.
    with open(output_path, "a" if header_written else "w", newline="") as fh:
        batch.write_csv(fh, separator="\t", include_header=not header_written)
    header_written = True
    written_lines += batch.height

    click.echo(f"Consensus panel written: {written_lines} positions")
    return written_lines, True



def create_consensus_panel(compact_annot_panel_path, depths_path, version, consensus_min_depth, compliance_threshold, genes=None, batch_size=50_000):
    gene_list = [g.strip() for g in genes.split(",")] if genes else None
    if gene_list and version in ['introns_intergenic', 'non_protein_affecting']:
        gene_list.append('-')

    # Stream the compact annotation panel in batches and write the matching
    # positions incrementally, so the full panel is never held in memory.
    output_path = f"consensus.{version}.tsv"
    header_written = False
    n_written = 0

    panel_reader = pl.read_csv_batched(
        compact_annot_panel_path,
        separator="\t",
        batch_size=batch_size * 3, # batch size is 3x of the depths batch size
    )


    ### DEPTHS file
    # Read only the header first to discover the sample columns.
    header = pl.read_csv(depths_path, separator="\t", n_rows=0)
    sample_cols = [c for c in header.columns if c not in DEPTHS_NON_SAMPLE_COLS]
    if not sample_cols:
        raise ValueError(f"No sample depth columns found in {depths_path}")

    # Running per-sample count of failing cells among passing positions.
    failing_counts = {sample: 0 for sample in sample_cols}

    depths_reader = pl.read_csv_batched(
        depths_path,
        separator="\t",
        batch_size=batch_size,
    )

    # Rows carried over from the previous iteration: the tail of each stream
    # whose (CHROM, POS) is beyond the last position seen in the other stream.
    lagging_depths = pl.DataFrame(schema={"CHROM": pl.String, "POS": pl.Int64})
    lagging_panel = pl.DataFrame(schema={'CHROM': pl.String, 'POS': pl.Int64, 'REF': pl.String, 'ALT': pl.String,
                                         'MUT_ID': pl.String, 'GENE': pl.String, 'IMPACT': pl.String, 'CONTEXT_MUT': pl.String, 'CONTEXT': pl.String})

    depths_exhausted = False
    panel_exhausted = False

    # Tail sizes at the end of the previous iteration, used to detect a stall.
    prev_panel_height = -1
    prev_depths_height = -1

    while True:
        # Pull a new depths batch only when the carried-over tail is too small
        # and the reader still has data.
        if not depths_exhausted and lagging_depths.height < batch_size:
            depths_batches = depths_reader.next_batches(1)
            if not depths_batches:
                depths_exhausted = True
        else:
            print("Not loading depths")
            depths_batches = None

        if not panel_exhausted and lagging_panel.height < batch_size * 3:
            panel_batches = panel_reader.next_batches(1)
            if not panel_batches:
                panel_exhausted = True
        else:
            panel_batches = None
            print("Not loading panel")

        if depths_exhausted and panel_exhausted:
            break

        # Remember whether this iteration pulled fresh data, before the raw
        # batches are released below (the stall guard needs it).
        loaded_any = bool(depths_batches) or bool(panel_batches)

        # --- depths side -------------------------------------------------
        if depths_batches:
            # Drop non-canonical contigs (chrUn_*, *_alt, *_random, chrM, ...)
            # before anything else: they are junk for a consensus panel and,
            # because they sort after every canonical chromosome, a tail
            # sitting on one of them can never be consumed by the merge
            # cutoff — which stalls the loop.
            depth_batch = _drop_non_canonical(depths_batches[0])
            depth_passing, failing_batch = _passing_positions(
                depth_batch, consensus_min_depth, compliance_threshold, sample_cols
            )
            failing_counts.update(failing_batch)

            # Release the full-width depths batch as soon as it has been
            # reduced to the (much smaller) passing-position set, so it does
            # not stay alive alongside the join/sort allocations below.
            del depths_batches, depth_batch

            # add lagging depths to the new values
            depth_passing = pl.concat([lagging_depths, depth_passing])
        else:
            depth_passing = lagging_depths

        # --- panel side --------------------------------------------------
        if panel_batches:
            panel_batch = pl.concat([
                lagging_panel, _drop_non_canonical(panel_batches[0])
            ])
            # Release the raw panel batch now that it has been concatenated.
            del panel_batches
        else:
            panel_batch = lagging_panel

        # --- match what can be matched, carry the rest over --------------
        # Both streams must be split at the SAME cutoff, otherwise rows in the
        # gap between the two last positions are consumed on one side but not
        # the other, and are silently dropped. Use the earlier of the two last
        # positions as the cutoff.
        depth_last = _last_position(depth_passing)
        panel_last = _last_position(panel_batch)
        if depth_last is None or panel_last is None:
            cutoff = None
        else:
            # Compare with the natural chromosome rank, not lexicographically:
            # 'chr10' < 'chr9' as strings would pick the wrong cutoff and stall
            # the merge when the two files skip different chromosomes.
            cutoff = min(depth_last, panel_last, key=lambda p: _pos_key(*p))

        panel_matched, lagging_panel = _split_lagging(panel_batch, cutoff)
        depth_matched, lagging_depths = _split_lagging(depth_passing, cutoff)

        if panel_matched.height:
            n_written, wrote = filter_panel_with_passing(
                panel_matched, depth_matched,
                gene_list, version,
                output_path,
                written_lines=n_written,
                header_written=header_written,
            )
            header_written = header_written or wrote

        print("panel:", lagging_panel.height, _last_position(lagging_panel),
              "   depths:", lagging_depths.height, _last_position(lagging_depths))

        # Safety net: if an iteration consumed nothing from either tail and
        # neither reader produced new data, the merge can never make progress
        # (e.g. the two streams are ordered differently). Fail loudly instead
        # of spinning forever.
        if (not loaded_any
                and lagging_panel.height == prev_panel_height
                and lagging_depths.height == prev_depths_height):
            raise ValueError(
                "Merge stalled: no progress in the last iteration "
                f"(panel tail {_last_position(lagging_panel)}, "
                f"depths tail {_last_position(lagging_depths)}). "
                "Check that both inputs are sorted in the same chromosome order."
            )
        prev_panel_height = lagging_panel.height
        prev_depths_height = lagging_depths.height

    # --- final flush ------------------------------------------------------
    # Both readers are exhausted; whatever is still in the lagging tails can
    # now be joined against each other (there is no more data coming).
    if lagging_panel.height and lagging_depths.height:
        n_written, wrote = filter_panel_with_passing(
            lagging_panel, lagging_depths,
            gene_list, version,
            output_path,
            written_lines=n_written,
            header_written=header_written,
        )
        header_written = header_written or wrote

    if not header_written:
        raise ValueError("No positions pass the consensus criteria. Adjust parameters or check input data.")

    # Per-sample count of failing cells among the positions that passed the
    # compliance threshold.
    failing_df = None
    failing_items = [(s, c) for s, c in failing_counts.items() if c]
    if failing_items:
        failing_df = pl.DataFrame(
            {
                "SAMPLE_ID": [s for s, _ in failing_items],
                "FAILING_COUNT": [c for _, c in failing_items],
            }
        )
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
@click.option('--batch_size', type=int, default=50_000, show_default=True, help='Number of depth rows processed per batch.')
def main(compact_annot_panel_path, depths_path, version, consensus_min_depth, compliance_threshold, genes, batch_size):
    """
    CLI entry point for creating a consensus panel.
    """
    create_consensus_panel(compact_annot_panel_path, depths_path, version, consensus_min_depth, compliance_threshold, genes, batch_size)

if __name__ == '__main__':
    main()

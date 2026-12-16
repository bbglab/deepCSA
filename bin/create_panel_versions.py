#!/usr/bin/env python3

"""
create_panel_versions.py

Generates multiple VEP annotation panel subsets based on the 'IMPACT' column
using the high-performance Polars library.

Usage:
    python create_panel_versions.py --compact-annot-panel-path <input_tsv> --output <output_prefix>
"""

import polars as pl
import click
import io
import sys


def _is_canonical_chrom_expr(chrom_col="CHROM"):
    """
    Build a Polars expression that is True for canonical chromosomes only.

    Canonical = chr1..chr22, chrX, chrY, chrM (with or without the 'chr'
    prefix). Everything else — unplaced scaffolds (chrUn_*), alternate loci
    (*_alt), random contigs (*_random), and any other non-reference contig —
    is excluded.

    These contigs are junk for a panel: they are not part of the primary
    assembly, they are absent from most annotation panels, and they inflate
    every downstream file. Dropping them here, at the first panel step, keeps
    them out of every panel version and every file derived from them.

    chrM is deliberately KEPT here: it is a real assembled chromosome, not a
    scaffold. Dropping it is a separate, explicit choice controlled by the
    `remove_chrM` parameter (see `_drop_non_canonical`).
    """
    name = pl.col(chrom_col).str.strip_prefix("chr")
    return name.str.contains(r"^\d+$") | name.is_in(["X", "Y", "M", "MT"])


def _drop_non_canonical(df, remove_chrM=False):
    """
    Drop rows on non-canonical contigs (see `_is_canonical_chrom_expr`).

    `remove_chrM` additionally drops chrM/MT, mirroring the `remove_chrM`
    pipeline parameter. It defaults to False so mitochondrial positions are
    kept unless explicitly asked otherwise.
    """
    if df.height == 0:
        return df
    keep = _is_canonical_chrom_expr()
    if remove_chrM:
        name = pl.col("CHROM").str.strip_prefix("chr")
        keep = keep & ~name.is_in(["M", "MT"])
    return df.filter(keep)


PANEL_IMPACT_DICT = {

    "protein_affecting": ["nonsense", "missense",
                            "essential_splice",
                            "protein_altering_variant",     # probably not appear
                            "transcript_amplification",     # probably not appear
                            # "coding_sequence_variant",       # probably not appear AMBIGUOUS TODO
                            # "splice_region_variant",
                            # "splice_donor_region_variant",
                            # "splice_polypyrimidine_tract_variant",
                            ],

    "non_protein_affecting": ["synonymous", "intron_variant",
                                "non_coding_exon_region",
                                "non_genic_variant", "non_coding_transcript_variant",
                                # "splice_region_variant",
                                # "splice_donor_region_variant",
                                # "splice_polypyrimidine_tract_variant",
                                ],

    "exons_splice_sites": ["nonsense", "missense",
                            "essential_splice",
                            "synonymous",
                            "coding_sequence_variant",
                            "splice_region_variant",
                            "splice_donor_region_variant",
                            "splice_polypyrimidine_tract_variant",
                        #    "protein_altering_variant", # unclear   # probably not appear
                        #    "transcript_amplification",             # probably not appear
                        #    "non_coding_exon_region", # unclear
                        #    "non_coding_transcript_variant"   # unclear
                            ],

    "introns_intergenic": ["intron_variant",
                            "non_genic_variant",
                            # "splice_donor_region_variant",
                            # "splice_polypyrimidine_tract_variant",
                            ],

    "synonymous": ["synonymous"]

## CONTENT of the kidney regions
#       1 IMPACT
#    2787 essential_splice
#    7276 nonsense
#  119061 missense

#   36745 synonymous

#  174240 non_coding_exon_region

#  685875 intron_variant

#   74913 non_coding_transcript_variant
#  436551 non_genic_variant

#   14662 splice_region

}


def create_panel_versions(input_path: str, output_prefix: str, batch_size: int = 200_000, remove_chrM: bool = False) -> None:
    """
    Generates panel subsets from a VEP-annotated file using Polars.

    The input is read in fixed-size chunks with a plain Python file iterator and
    each chunk is handed to Polars separately. This keeps peak memory bounded
    regardless of the input file size: the file handle is the only state that
    persists between chunks, so Polars never holds more than one chunk at a
    time. Each output file is written incrementally (header once, then appended
    chunks) instead of holding the full table in memory.

    Note: `pl.read_csv_batched` is deliberately NOT used here. It materializes
    the entire file before yielding the first batch, so `batch_size` does not
    bound memory — a 14 GB panel fails to open under an 8 GB cap. Reading the
    file ourselves is the only way to keep memory flat.

    Non-canonical contigs are dropped from every output version (see
    `_is_canonical_chrom_expr`), and chrM/MT is dropped as well when
    `remove_chrM` is set.

    INPUT_PATH: Path to the annotated TSV file.
    OUTPUT_PREFIX: Prefix for the output files (e.g., 'output/panel').
    BATCH_SIZE: Number of rows processed per chunk. Memory cost is roughly
        BATCH_SIZE x row width, so lower it for very wide rows.
    REMOVE_CHRM: Also drop chrM/MT positions (default: keep them).
    """
    # Validate the header up front by reading a single line. `pl.read_csv(...,
    # n_rows=0)` is NOT used here: it still materializes the whole file, which
    # defeats the chunked reading below.
    try:
        with open(input_path) as fh:
            header_line = fh.readline()
    except Exception as e:
        click.echo(f"Error reading input file: {e}", err=True)
        sys.exit(1)

    header_columns = header_line.rstrip("\n").split("\t")
    if "IMPACT" not in header_columns:
        click.echo("ERROR: 'IMPACT' column not found in input file.", err=True)
        sys.exit(1)

    # One output file per panel version, plus the full "all" version.
    output_paths = {
        version_name: f"{output_prefix}.{version_name}.tsv"
        for version_name in PANEL_IMPACT_DICT
    }
    output_paths["all"] = f"{output_prefix}.all.tsv"

    # Track which files have had their header written.
    header_written = {name: False for name in output_paths}

    def write_batch(name: str, batch: pl.DataFrame) -> None:
        if batch.height == 0:
            return
        path = output_paths[name]
        # Polars' write_csv always truncates the target file, so subsequent
        # batches must be appended explicitly in append mode.
        with open(path, "a" if header_written[name] else "w", newline="") as fh:
            batch.write_csv(
                fh,
                separator="\t",
                include_header=not header_written[name],
            )
        header_written[name] = True

    try:
        with open(input_path) as fh:
            # Skip the header line; it was already read and validated above.
            fh.readline()
            while True:
                # Pull the next chunk of raw lines. The file handle is the only
                # state carried between chunks, so memory stays flat.
                lines = []
                for _ in range(batch_size):
                    line = fh.readline()
                    if not line:
                        break
                    lines.append(line)
                if not lines:
                    break

                batch = pl.read_csv(
                    io.StringIO(header_line + "".join(lines)),
                    separator="\t",
                    infer_schema_length=0,
                )
                del lines

                # Drop non-canonical contigs (and chrM/MT when requested) before
                # writing anything, so every panel version is already clean.
                batch = _drop_non_canonical(batch, remove_chrM)

                # Full file version.
                write_batch("all", batch)

                # Filtered versions.
                for version_name, impact_values in PANEL_IMPACT_DICT.items():
                    filtered = batch.filter(pl.col("IMPACT").is_in(impact_values))
                    write_batch(version_name, filtered)

                del batch
    except Exception as e:
        click.echo(f"Error processing input file: {e}", err=True)
        sys.exit(1)

    # Ensure every output file exists, even if it ended up empty.
    for name, path in output_paths.items():
        if not header_written[name]:
            with open(path, "w", newline="") as fh:
                fh.write(header_line)

    click.echo("Panel versions generated successfully.")


@click.command()
@click.option('--compact-annot-panel-path', required=True, type=click.Path(exists=True), help='Input compact annotation panel file (TSV)')
@click.option('--output', required=True, type=click.Path(), help='Output path prefix for panel versions')
@click.option('--remove_chrM', 'remove_chrM', is_flag=True, default=False, help='Also drop chrM/MT positions (default: keep them).')
def main(compact_annot_panel_path, output, remove_chrM):
    """
    Create panel versions from a compact annotation panel file.
    """
    create_panel_versions(compact_annot_panel_path, output, remove_chrM=remove_chrM)

if __name__ == '__main__':
    main()

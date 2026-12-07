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
import sys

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


def create_panel_versions(input_path: str, output_prefix: str, batch_size: int = 100_000) -> None:
    """
    Generates panel subsets from a VEP-annotated file using Polars.

    The input is streamed in batches so peak memory stays bounded regardless of
    the input file size. Each output file is written incrementally (header once,
    then appended batches) instead of holding the full table in memory.

    INPUT_PATH: Path to the annotated TSV file.
    OUTPUT_PREFIX: Prefix for the output files (e.g., 'output/panel').
    BATCH_SIZE: Number of rows processed per batch.
    """
    # Validate the header up front without loading the whole file.
    try:
        header = pl.read_csv(input_path, separator="\t", n_rows=0)
    except Exception as e:
        click.echo(f"Error reading input file: {e}", err=True)
        sys.exit(1)

    if "IMPACT" not in header.columns:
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
        reader = pl.read_csv_batched(
            input_path,
            separator="\t",
            batch_size=batch_size,
        )
        while True:
            batches = reader.next_batches(1)
            if not batches:
                break
            batch = batches[0]

            # Full file version.
            write_batch("all", batch)

            # Filtered versions.
            for version_name, impact_values in PANEL_IMPACT_DICT.items():
                filtered = batch.filter(pl.col("IMPACT").is_in(impact_values))
                write_batch(version_name, filtered)
    except Exception as e:
        click.echo(f"Error processing input file: {e}", err=True)
        sys.exit(1)

    # Ensure every output file exists, even if it ended up empty.
    for name, path in output_paths.items():
        if not header_written[name]:
            header.write_csv(path, separator="\t")

    click.echo("Panel versions generated successfully.")


@click.command()
@click.option('--compact-annot-panel-path', required=True, type=click.Path(exists=True), help='Input compact annotation panel file (TSV)')
@click.option('--output', required=True, type=click.Path(), help='Output path prefix for panel versions')
def main(compact_annot_panel_path, output):
    """
    Create panel versions from a compact annotation panel file.
    """
    create_panel_versions(compact_annot_panel_path, output)

if __name__ == '__main__':
    main()

#!/usr/bin/env python

"""
Merge annotation depths - Depth Annotation and Flagging Script

This script processes a depths annotation file to merge and annotate depth information across samples.

Command-line Arguments
----------------------

Authors
-------
Author  : Ferriol Calvet (@FerriolCalvet)
Email   : ferriol.calvet@irbbarcelona.org

Contributors
------------
- Federica Brando - @FedericaBrando (federica.brando@irbbarcelona.org)
- Marta Huertas - @m-huertasp (marta.huertas@irbbarcelona.org)
- Montserrat Palazón - @MontserratPB (montserrat.palazon.balmaseda@irbbarcelona.org)
"""

import click
import gzip
import json
import subprocess
import polars as pl
import logging

# Logging
logging.basicConfig(
    format="%(asctime)s | %(levelname)s | %(name)s - %(message)s", level=logging.DEBUG, datefmt="%m/%d/%Y %I:%M:%S %p"
)
LOG = logging.getLogger("merge_annotation_depths")

# Globals
COLS = ["CHROM", "POS", "CONTEXT"]

# Functions
def preprocess_input(input_csv: str) -> tuple[dict, list]:
    """
    Preprocess the input csv file.

    Parameters
    ----------
    input_csv : str
        Path to the input CSV file.

    Returns
    -------
    dict
        Mapping from depth column names to sample names.
    list
        List of sample column names without suffixes.
    """
    LOG.info("Preprocessing input CSV file...")
    _input = pl.read_csv(input_csv, separator=",", infer_schema_length=0)

    if "bam" in _input.columns:
        bam2sample_dict = dict(
            _input.select(
                pl.col("bam").str.split("/").list.last(),
                pl.col("sample")
            ).rows()
        )
    else:
        bam2sample_dict = dict(zip(_input["sample"], _input["sample"]))

    LOG.info("Samples: %s", list(bam2sample_dict.values()))  # List of samples without the .*.bam suffix

    return bam2sample_dict, list(bam2sample_dict.values())

def open_text(path: str):
    """
    Open a text file for reading, transparently handling gzip-compressed files.
    """
    if path.endswith(".gz"):    # Because of the three files we are opening (depths, annotation, consensus), not all are gzipped
        return gzip.open(path, "rt")
    return open(path, "r")

def read_chunk(file_handle, n_rows: int, columns: list) -> pl.DataFrame:
    """
    Read up to `n_rows` rows from an open TSV file handle and parses them with Polars.

    Parameters
    ----------
    file_handle : file object
        Open file handle positioned at the next row to read.
    n_rows : int
        Maximum number of rows to read.
    columns : list
        Column names of the file.

    Returns
    -------
    pl.DataFrame
        DataFrame with the rows read (empty if the end of file was reached).
    """
    # POS is numeric; the rest of the columns are strings
    schema = {col: (pl.Int64 if col == "POS" else pl.String) for col in columns}

    lines = []
    for _ in range(n_rows):
        line = file_handle.readline()
        if not line:
            break
        lines.append(line)

    if not lines:
        return pl.DataFrame(schema=schema)

    return pl.read_csv(
        "".join(lines).encode(),
        separator="\t",
        has_header=False,
        new_columns=columns,
        schema=schema,
        infer_schema_length=0,
    )

def read_positions_for_chunk(pos_reader, pos_buffer: pl.DataFrame, chunk: pl.DataFrame, chrom_order: dict, columns: list, chunk_size: int) -> tuple[pl.DataFrame, pl.DataFrame]:
    """
    Read enough rows from a positions file to cover the positions of the current depths chunk.

    Both the annotation file and the consensus panel file are sorted subsets of
    the depths file, so we advance the reader until its last position is >= the
    last position of the chunk. After the chunk is covered, rows that can no longer be
    needed by future chunks are dropped from the buffer to keep memory bounded.

    Parameters
    ----------
    pos_reader : file object
        Open file handle for the positions file (annotation or consensus panel).
    pos_buffer : pl.DataFrame
        Rows read so far (CHROM, POS, ...).
    chunk : pl.DataFrame
        Current chunk of the depths file.
    chrom_order : dict
        Mapping chromosome -> index following the natural order of the depths file.
    columns : list
        Column names of the positions file.
    chunk_size : int
        Number of rows read per batch.

    Returns
    -------
    pl.DataFrame
        Updated buffer (trimmed to the rows still needed by future chunks).
    pl.DataFrame
        Rows covering the chunk.
    """
    # Last position of the current chunk (rows are sorted by CHROM, POS)
    last_chrom = chunk["CHROM"][-1]
    last_pos = chunk["POS"][-1]

    # Keep reading batches until we cover the chunk's last position.
    # CHROM is compared using the chromosome order of the depths file
    while True:
        if not pos_buffer.is_empty():
            buf_last_chrom = pos_buffer["CHROM"][-1]
            buf_last_pos = pos_buffer["POS"][-1]
            if _position_ge(buf_last_chrom, buf_last_pos, last_chrom, last_pos, chrom_order):
                break

        batch = read_chunk(pos_reader, chunk_size, columns)
        # If no more rows are available, we have reached the end of the file.
        if batch.is_empty():
            break
        pos_buffer = pl.concat([pos_buffer, batch])

    # Rows covering the current chunk
    positions = pos_buffer

    # Trim the buffer: drop rows with position <= the last position of the chunk,
    # since future chunks only need positions strictly after it. This keeps the
    # buffer bounded to roughly one chunk instead of growing with the whole file.
    pos_buffer = _trim_buffer(pos_buffer, last_chrom, last_pos, chrom_order)

    return pos_buffer, positions

def _trim_buffer(pos_buffer: pl.DataFrame, last_chrom: str, last_pos: int, chrom_order: dict) -> pl.DataFrame:
    """
    Drop from the buffer the rows whose position is <= (last_chrom, last_pos).

    Parameters
    ----------
    pos_buffer : pl.DataFrame
        Buffer of rows read so far (CHROM, POS, ...).
    last_chrom : str
        Chromosome of the last position of the current chunk.
    last_pos : int
        Position of the last position of the current chunk.
    chrom_order : dict
        Mapping chromosome -> index following the natural order of the depths file.

    Returns
    -------
    pl.DataFrame
        Buffer with only the rows strictly after (last_chrom, last_pos).
    """
    if pos_buffer.is_empty():
        return pos_buffer

    # Determine the index of the last chromosome in the natural order
    last_idx = chrom_order.get(last_chrom, len(chrom_order))
    chrom_idx = pl.col("CHROM").replace_strict(chrom_order, default=len(chrom_order))

    keep = (chrom_idx > last_idx) | ((chrom_idx == last_idx) & (pl.col("POS") > last_pos))
    return pos_buffer.filter(keep)

def _position_ge(chrom_a: str, pos_a: int, chrom_b: str, pos_b: int, chrom_order: dict) -> bool:
    """
    Return True if (chrom_a, pos_a) >= (chrom_b, pos_b) using the natural
    chromosome order given by `chrom_order` (chromosome -> index).
    """
    idx_a = chrom_order.get(chrom_a, len(chrom_order))
    idx_b = chrom_order.get(chrom_b, len(chrom_order))
    if idx_a != idx_b:
        return idx_a > idx_b
    return pos_a >= pos_b

def annotate_chunk(chunk: pl.DataFrame, annots: pl.DataFrame, bam2sample_dict: dict) -> pl.DataFrame:
    """
    Merge annotation and depth information for a single chunk.

    Parameters
    ----------
    chunk : pl.DataFrame
        Chunk of the depths file.
    annots : pl.DataFrame
        Annotation DataFrame covering the chunk positions.
    bam2sample_dict : dict
        Mapping from depth column names to sample names.

    Returns
    -------
    pl.DataFrame
        Annotated chunk with COLS first and sample columns renamed.
    """
    # Drop CONTEXT column if it exists
    chunk = chunk.drop("CONTEXT", strict=False)
    annot_depth = chunk.join(annots, on=["CHROM", "POS"], how='left').fill_null(pl.lit('-'))

    sample_columns = [col for col in annot_depth.columns if col not in COLS]

    # Ensure all columns but CHROM and CONTEXT are numeric
    annot_depth = annot_depth.with_columns([
        pl.col(col).cast(pl.Int64) if col not in ["CHROM", "CONTEXT"] else pl.col(col)
        for col in annot_depth.columns
    ])

    # Place COLS=[CHROM, POS, CONTEXT] columns at the beginning then the rest of the columns
    return annot_depth.select(COLS + sample_columns).rename(bam2sample_dict)

def apply_mask_matrix(annotated_depths: pl.DataFrame, mask_matrix_file: str) -> pl.DataFrame:
    """
    Apply position per sample mask matrix to depths.

    Sets depth = 0 where mask value is 0 (position should be masked).
    Keeps depth as-is where mask value is 1 (position should be kept).

    Parameters
    ----------
    annotated_depths : pl.DataFrame
        Depths dataframe with CHROM, POS, CONTEXT, and sample columns
    mask_matrix_file : str
        Path to mask matrix file (TSV, gzipped)

    Returns
    -------
    pl.DataFrame
        Depths with masked positions (where mask=0) set to 0
    """
    LOG.info("Loading mask matrix...")
    mask_df = pl.read_csv(mask_matrix_file, separator="\t")

    if mask_df.is_empty():
        LOG.info("Mask matrix is empty, no masking applied")
        return annotated_depths

    LOG.info(f"Mask matrix loaded: {len(mask_df)} positions")

    # Obtain sample columns present in both annotated_depths and mask_df
    sample_cols = [col for col in mask_df.columns if col in annotated_depths.columns and col not in ["CHROM", "POS"]]

    LOG.info(f"Applying mask to {len(sample_cols)} samples")

    # Join on CHROM and POS. For each sample, multiply depth by mask (0 or 1). If there is no mask, keep original depth (multiply by 1).
    annotated_depths_filtered = (
        annotated_depths.join(
            mask_df.select(["CHROM", "POS", *sample_cols]),
            on=["CHROM", "POS"],
            how="left",
            suffix="_mask"
        )
        .with_columns([
            # If the mask is missing (null), we fill with 1 to keep original depth
            (pl.col(s) * pl.col(f"{s}_mask").fill_null(1)).alias(s)
            for s in sample_cols
        ])
        .drop([f"{col}_mask" for col in sample_cols])
    )

    return annotated_depths_filtered

def filter_consensus_positions(annotated_depths: pl.DataFrame, consensus_positions: pl.DataFrame) -> pl.DataFrame:
    """
    Keep only the positions present in the consensus panel.

    Parameters
    ----------
    annotated_depths : pl.DataFrame
        Annotated depths dataframe with CHROM, POS, CONTEXT and sample columns
    consensus_positions : pl.DataFrame
        DataFrame with CHROM and POS columns representing the consensus panel positions

    Returns
    -------
    pl.DataFrame
        Annotated depths restricted to the consensus panel positions.
    """

    # join to keep only positions present in the consensus panel
    return annotated_depths.join(consensus_positions, on=["CHROM", "POS"], how="inner")

def write_chunk(df: pl.DataFrame, handle, header_written: bool, columns: list) -> bool:
    """
    Append a chunk to an open file handle, writing the header only the first time.

    Parameters
    ----------
    df : pl.DataFrame
        DataFrame to write.
    handle : file object
        Open file handle.
    header_written : bool
        Whether the header was already written.
    columns : list
        Columns to write.

    Returns
    -------
    bool
        True (the header has been written after this call).
    """
    df.select(columns).write_csv(handle, separator="\t", include_header=not header_written)
    return True

def output_annotate_dephts(depths_file: str, annotation_file: str, consensus_panel_file: str, bam2sample_dict: dict,
                          mask_matrix_file: str, json_f: str, samples: list, chunk_size: int):
    """
    Merge and annotate depths in chunks, applying the mask matrix and outputting results.

    Parameters
    ----------
    depth_file: str
        Path to the depths file.
    annotation_file : str
        Path to the annotation file (streamed in chunks together with the depths).
    consensus_panel_file : str
        Path to the consensus panel file (streamed in chunks together with the depths).
        Per-sample and per-group outputs are restricted to these positions.
    bam2sample_dict : dict
        Mapping from depth column names to sample names.
    mask_matrix_file : str
            Path to mask matrix file (TSV, gzipped)
    json_f : str
        JSON file with groups information
    samples : list
        List of samples
    chunk_size : int
        Number of rows processed per chunk
    """
    LOG.info(f"Outputting annotated depths file in chunks of {chunk_size} rows...")

    # Determine the outputS: per group if the JSON exists, otherwise per sample + all_samples
    try:
        with open(json_f, 'r') as file:
            groups_info = json.load(file)
        LOG.info("JSON file found. Outputting annotated depths file for each group.")
        output_keys = list(groups_info.keys())
        per_group = True
    except (TypeError, FileNotFoundError):
        LOG.warning("JSON file not found. Outputting annotated depths file for each sample.")
        output_keys = [str(sample) for sample in samples] + ["all_samples"]
        per_group = False

    # Open all output files once and keep them open while streaming
    handles = {
        "all_samples_indv": open("all_samples_indv.depths.tsv", "w", newline=""),
        "all_samples_indv_consensus": open("all_samples_indv_consensus.depths.tsv", "w", newline=""),
    }
    for key in output_keys:
        handles[key] = open(f"{key}.consensus.depths.annotated.tsv", "w", newline="")
    header_written = {key: False for key in handles}

    # Natural chromosome order (chr1, chr2, ..., chr10, ...) taken from the DEPTHS file (only the CHROM column is read to keep memory low).
    chrom_order = {
        chrom: idx
        for idx, chrom in enumerate(
            pl.read_csv(depths_file, separator="\t", columns=["CHROM"])["CHROM"].unique(maintain_order=True).to_list()
        )
    }

    # Open the depths, annotation and consensus panel files and read them in chunks
    with open_text(depths_file) as depths_handle, \
         open_text(annotation_file) as annot_handle, \
         open_text(consensus_panel_file) as consensus_handle:

        # Skip the header line of each file
        depths_columns = depths_handle.readline().rstrip("\n").split("\t")
        annot_columns = annot_handle.readline().rstrip("\n").split("\t")
        consensus_columns = consensus_handle.readline().rstrip("\n").split("\t")

        # Order the samples following the column order of the depths file
        samples = [bam2sample_dict[col] for col in depths_columns if col in bam2sample_dict]

        # Initialize the buffers for the annotation and consensus panel files
        annot_buffer = pl.DataFrame(schema={col: (pl.Int64 if col == "POS" else pl.String) for col in annot_columns})
        consensus_buffer = pl.DataFrame(schema={col: (pl.Int64 if col == "POS" else pl.String) for col in consensus_columns})

        while True:
            chunk = read_chunk(depths_handle, chunk_size, depths_columns)
            if chunk.is_empty():
                break

            # Read the annotation rows needed to cover this chunk
            annot_buffer, annots = read_positions_for_chunk(annot_handle, annot_buffer, chunk, chrom_order, annot_columns, chunk_size)

            # Read the consensus panel rows needed to cover this chunk
            consensus_buffer, consensus_positions = read_positions_for_chunk(consensus_handle, consensus_buffer, chunk, chrom_order, consensus_columns, chunk_size)

            # Annotate and mask the chunk
            annot_depth = annotate_chunk(chunk, annots, bam2sample_dict)
            annot_depth = apply_mask_matrix(annot_depth, mask_matrix_file)

            # Output annotated depths file for all samples (captured + consensus positions)
            header_written["all_samples_indv"] = write_chunk(
                annot_depth, handles["all_samples_indv"], header_written["all_samples_indv"], COLS + samples
            )

            # Restrict to consensus panel positions for the aggregated consensus output and
            # for all per-sample / per-group outputs
            annot_depth_consensus = filter_consensus_positions(annot_depth, consensus_positions)

            # Output annotated depths file for all samples, consensus positions only
            header_written["all_samples_indv_consensus"] = write_chunk(
                annot_depth_consensus, handles["all_samples_indv_consensus"], header_written["all_samples_indv_consensus"], COLS + samples
            )

            if per_group:
                # Per group
                for group_name, group_samples in groups_info.items():
                    group_df = annot_depth_consensus.with_columns(
                        pl.sum_horizontal([pl.col(sample) for sample in group_samples]).alias(group_name)
                    )
                    header_written[group_name] = write_chunk(
                        group_df, handles[group_name], header_written[group_name], COLS + [group_name]
                    )
            else:
                # Per sample
                for sample in samples:
                    header_written[str(sample)] = write_chunk(
                        annot_depth_consensus, handles[str(sample)], header_written[str(sample)], COLS + [str(sample)]
                    )

                # All the samples
                all_df = annot_depth_consensus.with_columns(
                    pl.sum_horizontal(pl.exclude(COLS)).alias("all_samples"))
                header_written["all_samples"] = write_chunk(
                    all_df, handles["all_samples"], header_written["all_samples"], COLS + ["all_samples"]
                )

            # Release the chunk memory before reading the next one
            del chunk, annot_depth, annot_depth_consensus

    # Close all handles before compressing
    for handle in handles.values():
        handle.close()

    # Polars functionality to write gzipped files is currently not working, so we gzip with subprocess
    for key in handles:
        temp_file = f"{key}.depths.tsv" if key.startswith("all_samples_indv") else f"{key}.consensus.depths.annotated.tsv"
        subprocess.run(["gzip", "-f", temp_file], check=True)


@click.command()
@click.option('--annotation', type=click.Path(exists=True), help='Input annotation file')
@click.option('--depths', type=click.Path(exists=True), help='Input depths file')
@click.option('--input-csv', type=click.Path(exists=True), help='Input CSV file')
@click.option('--json_file', type=click.Path(exists=True), help='JSON groups file')
@click.option('--mask-matrix', type=click.Path(exists=True), help='Position per sample mask matrix file (1=keep, 0=mask)')
@click.option('--consensus-panel', type=click.Path(exists=True), required=True, help='Consensus panel file')
@click.option('--chunk-size', type=int, default=100000, show_default=True, help='Number of depth rows processed per chunk')
def main(annotation, depths, input_csv, json_file, mask_matrix, consensus_panel, chunk_size):
    LOG.info("Annotating depths file...")

    # Preprocess input CSV file
    bam2sample_dict, samples  = preprocess_input(input_csv)

    # Merge and annotate depths in chunks, applying the mask matrix and outputting results
    output_annotate_dephts(depths, annotation, consensus_panel, bam2sample_dict, mask_matrix, json_file, samples, chunk_size)

    LOG.info("Done!")

if __name__ == '__main__':
    main()


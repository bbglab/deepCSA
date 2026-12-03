#!/usr/bin/env python


import click
import pandas as pd

from bgreference import hg38, mm39

assembly_name2function = {"hg38": hg38,
                            "mm39": mm39
                            }

# -- Auxiliary functions -- #
def get_sequence_in_row(chrom, start, length, genome = hg38):
    return genome(chrom, start, size = length)

def get_non_ref(l, letters = {"A", "C", "G", "T"}):
    return letters - set(l)


# -- Main function -- #
def generate_all_sites_4VEP(input_positions, genome, output_prefix, chunk_size=0):

    # Read the positions file in streaming blocks instead of loading the whole table into memory.
    # Each block is processed and written before the next one is read.
    read_block_size = 100000

    genome_func = assembly_name2function[genome]

    # Buffer of processed blocks waiting to be written, plus how many rows it holds
    buffer = []
    buffer_rows = 0
    chunk_index = 0

    # For the non-chunked case (chunk_size = 0) we also stream: each processed
    # block is appended to a single output file instead of building the full table
    output_path = f"{output_prefix}.chunk1.tsv"
    wrote_something = False

    # Iterator over the input file yielding small DataFrames of `read_block_size` rows
    positions_iterator = pd.read_csv(input_positions, sep = "\t", header = 0,
                                     names = ["CHROM", "POS"], dtype = {"CHROM" : str, "POS" : int},
                                     chunksize = read_block_size)

    for positions_df in positions_iterator:
        # skip empty blocks: pandas can yield an empty DataFrame when the input has only a header
        if len(positions_df) == 0:
            continue

        # -- same processing as the original script, but applied block by block -- #
        # assign REF and all possible ALTs to each positions; add MUTATION and STRAND columnS to meet VEP standards
        positions_df["SEQ"] = positions_df.apply(
            lambda x: get_sequence_in_row(x["CHROM"], x["POS"], 1, genome_func), axis = 1)

        positions_df["ALT"] = positions_df["SEQ"].apply(get_non_ref)
        positions_df = positions_df.explode("ALT").reset_index(drop = True)
        positions_df["MUTATION"] = positions_df["SEQ"].astype(str) + "/" + positions_df["ALT"].astype(str)
        positions_df["STRAND"] = "+"

        # add chr prefix to CHROM
        positions_df["CHROM"] = "chr" + positions_df["CHROM"]

        output_df = positions_df[['CHROM', 'POS', 'POS', 'MUTATION', 'STRAND']]

        if chunk_size > 0:
            # accumulate processed rows in the buffer
            buffer.append(output_df)
            buffer_rows += len(output_df)

            # while the buffer holds at least one full chunk, write exactly
            # chunk_size rows to a new chunk file and EMPTY the buffer
            while buffer_rows >= chunk_size:
                pending = pd.concat(buffer, ignore_index=True)
                chunk = pending.iloc[:chunk_size]
                chunk.to_csv(f"{output_prefix}.chunk{chunk_index}.tsv",
                             header=False, index=False, sep="\t")
                chunk_index += 1

                # keep the rows that did not fit in this chunk for the next one
                remainder = pending.iloc[chunk_size:]
                buffer = [remainder] if len(remainder) > 0 else []
                buffer_rows = len(remainder)
                wrote_something = True
        else:
            # no chunking: append each processed block to the single output file
            # (the first block creates/truncates the file, the rest append to it)
            output_df.to_csv(output_path, header=False, index=False, sep="\t",
                             mode="w" if not wrote_something else "a")
            wrote_something = True

    # after the input is exhausted, flush the rows left in the buffer that did
    # not fill a complete chunk (the last, possibly smaller, chunk file)
    if chunk_size > 0 and buffer_rows > 0:
        pd.concat(buffer, ignore_index=True).to_csv(
            f"{output_prefix}.chunk{chunk_index}.tsv",
            header=False, index=False, sep="\t")
        wrote_something = True

    # if the input had no data rows, make sure the single output file still exists to always wrote the file
    if chunk_size <= 0 and not wrote_something:
        open(output_path, "w").close()



@click.command()
@click.option('--input-positions', required=True, type=click.Path(exists=True), help='Input positions file (TSV)')
@click.option('--genome-assembly', required=True, type=click.Choice(['hg38', 'mm39']), help='Genome assembly (hg38, mm39)')
@click.option('--output-prefix', required=True, type=str, help='Output file prefix (produces <prefix>.chunk<N>.tsv)')
@click.option('--chunk-size', default=0, type=int, help='Number of rows per chunk (0 = no chunking)')
def main(input_positions, genome_assembly, output_prefix, chunk_size):
    generate_all_sites_4VEP(input_positions, genome_assembly, output_prefix, chunk_size)

if __name__ == '__main__':
    main()

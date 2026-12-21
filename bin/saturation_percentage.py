#!/usr/bin/env python

# Plotting gene saturation metrics


import logging
import os

import click
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.backends.backend_pdf import PdfPages

from utils_plot import metrics_colors_dictionary, plots_general_config

LOG_FORMAT = "%(asctime)s | %(levelname)s | %(name)s - %(message)s"
LOG_DATEFMT = "%m/%d/%Y %I:%M:%S %p"

logging.basicConfig(level=logging.INFO, format=LOG_FORMAT, datefmt=LOG_DATEFMT)
LOG = logging.getLogger("plot_gene_saturation_percentage")
logging.getLogger("matplotlib").setLevel(logging.WARNING)


mpl.rcParams.update(
    {
        "axes.titlesize": plots_general_config["title_fontsize"],  # Title font size
        "axes.labelsize": plots_general_config["xylabel_fontsize"],  # X and Y axis labels
        "xtick.labelsize": plots_general_config["xyticks_fontsize"],  # X tick labels
        "ytick.labelsize": plots_general_config["xyticks_fontsize"],  # Y tick labels
        "legend.fontsize": plots_general_config["legend_fontsize"],  # Legend text
        "figure.titlesize": plots_general_config["title_fontsize"],  # Figure suptitle (if used)
    }
)

pd.set_option("display.max_columns", None)

# Output directory for plots; set by the CLI entry point
plots_dir = "plot"

# Define consistent order and base colors
consequence_order = ["nonsense", "missense"]
base_colors = {"nonsense": metrics_colors_dictionary["nonsense"], "missense": metrics_colors_dictionary["missense"]}


# Define color gradients for each consequence type, mapped to frequency bins
from matplotlib.colors import to_hex, to_rgb


def make_gradient_dict(color):
    rgb = np.array(to_rgb(color))
    factors = [1.4, 1.0, 0.6]  # lightest to darkest
    freq_bins = ["1", "2", "3+"]
    return {freq: to_hex(tuple(np.clip(rgb * f, 0, 1))) for freq, f in zip(freq_bins, factors)}


color_gradients = {k: make_gradient_dict(v) for k, v in base_colors.items()}


def create_regions_df(rich_panel_file, expanded_panel_file, consensus_panel_file, genes_list=[]):
    consensus_df = pd.read_table(consensus_panel_file)
    if genes_list:
        consensus_df = consensus_df[consensus_df["GENE"].isin(genes_list)]
    rich_panel_df = pd.read_table(rich_panel_file)
    consensus_enriched = consensus_df.merge(rich_panel_df, how="left")
    expanded_panel_df = pd.read_table(expanded_panel_file)

    ## TODO: revise what is this merge based on
    return consensus_enriched.drop(["GENE"], axis=1).merge(expanded_panel_df, how="inner")


# Grouping logic as a function
def group_mutations(df, mode="aminoacid_change", count_mutations=True):
    """
    Group the input DataFrame by the specified mode.
    mode: 'protein_position', 'aminoacid_change', 'nucleotide_change'
    count_mutations: if True, count mutations (for mutation tables); if False, just group (for panel tables)

    define these as different options within a function:
    this should be coupled with a proper processing of the consensus_enriched_expanded table
    so that it is also grouped by in the same way, there is no need for counting in there

    """
    if mode == "aminoacid_change":
        group_cols = ["GENE", "IMPACT", "Protein_position", "Amino_acids"]
    elif mode == "protein_position":
        group_cols = ["GENE", "IMPACT", "Protein_position"]
    elif mode == "nucleotide_change":
        group_cols = ["GENE", "IMPACT", "CHROM", "POS", "REF", "ALT"]
    else:
        raise ValueError(f"Unknown grouping mode: {mode}")

    if count_mutations:
        grouped = df.groupby(by=group_cols)["SAMPLE_ID"].size().to_frame("Count").reset_index()
    else:
        grouped = df[group_cols].drop_duplicates().reset_index(drop=True)

    return grouped


def compute_proportion_per_consequence_type(mutations_info, impacts=[["missense"], ["nonsense"]], regions=None):

    if regions is not None:
        regions_list = regions
    else:
        regions_list = sorted(mutations_info["GENE"].unique())

    regions_results = []
    for region in regions_list:
        region_terms = region.split("--")
        gene_name = region_terms[0]
        segment_name = region_terms[1] if len(region_terms) > 1 else gene_name
        if "_ENSE0" in segment_name:
            region_type = "exon"
            segment_name = int(segment_name.split("_")[1])
        elif segment_name != gene_name:
            region_type = "domain"
            segment_name = segment_name
        else:
            region_type = "gene"

        mutations_info_gene = mutations_info[mutations_info["GENE"] == region]
        for consequence in impacts:
            gene_cnsq_sites = mutations_info_gene[mutations_info_gene["IMPACT"].isin(consequence)]
            total_sites = gene_cnsq_sites.shape[0]
            if total_sites > 0:
                mutated_sites = gene_cnsq_sites[gene_cnsq_sites["Count"] > 0].shape[0]
                regions_results.append(
                    (
                        gene_name,
                        segment_name,
                        region_type,
                        ",".join(consequence),
                        total_sites,
                        mutated_sites,
                        mutated_sites / total_sites,
                    )
                )

    results_df = pd.DataFrame(regions_results)
    results_df.columns = [
        "GENE_NAME",
        "SEGMENT_NAME",
        "SEGMENT_TYPE",
        "IMPACT",
        "TOTAL",
        "MUTATED",
        "PROPORTION_MUTATED",
    ]
    return results_df


# Compute proportion per consequence type, stratified by mutation frequency (1, 2, 3+)
def compute_proportion_per_consequence_type_by_frequency(
    mutations_info, impacts=[["missense"], ["nonsense"]], regions=None
):
    """
    Compute the proportion of mutated positions per consequence type, stratified by mutation frequency (1, 2, 3+).
    Returns a DataFrame with columns:
    [GENE_NAME, SEGMENT_NAME, SEGMENT_TYPE, IMPACT, FREQ_BIN, TOTAL, MUTATED, PROPORTION_MUTATED]
    """
    if regions is not None:
        regions_list = regions
    else:
        regions_list = sorted(mutations_info["GENE"].unique())

    freq_bins = [(1, 1, "1"), (2, 2, "2"), (3, float("inf"), "3+")]
    results = []
    for region in regions_list:
        region_terms = region.split("--")
        gene_name = region_terms[0]
        segment_name = region_terms[1] if len(region_terms) > 1 else gene_name
        if "_ENSE0" in segment_name:
            region_type = "exon"
            segment_name = int(segment_name.split("_")[1])
        elif segment_name != gene_name:
            region_type = "domain"
            segment_name = segment_name
        else:
            region_type = "gene"

        mutations_info_gene = mutations_info[mutations_info["GENE"] == region]
        for consequence in impacts:
            gene_cnsq_sites = mutations_info_gene[mutations_info_gene["IMPACT"].isin(consequence)]
            total_sites = gene_cnsq_sites.shape[0]
            for min_c, max_c, freq_label in freq_bins:
                if total_sites > 0:
                    mutated_sites_in_freq = gene_cnsq_sites[
                        (gene_cnsq_sites["Count"] >= min_c) & (gene_cnsq_sites["Count"] <= max_c)
                    ].shape[0]
                    mutated_sites = gene_cnsq_sites[(gene_cnsq_sites["Count"] >= min_c)].shape[0]
                    results.append(
                        (
                            gene_name,
                            segment_name,
                            region_type,
                            ",".join(consequence),
                            freq_label,
                            total_sites,
                            mutated_sites,
                            mutated_sites / total_sites,
                            mutated_sites_in_freq,
                            mutated_sites_in_freq / total_sites if total_sites > 0 else 0,
                        )
                    )
    results_df = pd.DataFrame(results)
    results_df.columns = [
        "GENE_NAME",
        "SEGMENT_NAME",
        "SEGMENT_TYPE",
        "IMPACT",
        "FREQ_BIN",
        "TOTAL",
        "MUTATED",
        "PROPORTION_MUTATED",
        "MUTATED_IN_FREQ",
        "PROPORTION_MUTATED_IN_FREQ",
    ]
    return results_df


# ---------------------------------------------------------------------------
# Plotting helpers
# ---------------------------------------------------------------------------
# All plots are built with plain matplotlib (no seaborn catplot) so that the
# row order is fully controlled: the top row is always `consequence_order[0]`
# (nonsense) and the bottom row is always `consequence_order[1]` (missense).

FREQ_BIN_ORDER = ["3+", "2", "1"]  # stacking order: highest frequency at the bottom

# Maximum number of categories (genes / segments) drawn on a single page.
# Larger sets are split across multiple pages of the same PDF.
MAX_CATEGORIES_PER_PAGE = 30

# Shared page geometry so that the plain and frequency-stratified plots have
# an identical layout. Width scales with the number of categories, height is
# fixed per consequence row.
PAGE_WIDTH_PER_CATEGORY = 0.28
PAGE_MIN_WIDTH = 6.0
PAGE_ROW_HEIGHT = 2.2
PAGE_EXTRA_HEIGHT = 1.2


def _page_figsize(n_categories, n_impacts):
    """Figure size shared by every saturation plot."""
    width = max(PAGE_MIN_WIDTH, n_categories * PAGE_WIDTH_PER_CATEGORY)
    height = PAGE_ROW_HEIGHT * n_impacts + PAGE_EXTRA_HEIGHT
    return (width, height)


def _chunk(seq, size):
    """Yield successive lists of at most `size` items from `seq`."""
    seq = list(seq)
    for start in range(0, len(seq), size):
        yield seq[start : start + size]


def _page_suffix(page, n_pages):
    """Return a ' (page i/n)' suffix when a plot spans several pages."""
    return f" (page {page}/{n_pages})" if n_pages > 1 else ""


def _ordered_impacts(df):
    """Return the IMPACT values to plot, following `consequence_order`."""
    present = set(df["IMPACT"].unique())
    ordered = [impact for impact in consequence_order if impact in present]
    # keep any unexpected consequence types at the end, deterministically
    ordered += sorted(present - set(ordered))
    return ordered


def _lookup(df, key_col, key, value_col):
    """Return the first value of `value_col` for `key_col == key`, or NaN."""
    row = df.loc[df[key_col] == key, value_col]
    return row.iloc[0] if not row.empty else np.nan


def _style_axis(ax, ylabel, ylim=(0, 1)):
    ax.set_ylabel(ylabel, fontsize=plots_general_config["ylabel_fontsize"])
    ax.set_ylim(*ylim)
    ax.tick_params(axis="y", labelsize=plots_general_config["yticks_fontsize"])
    ax.tick_params(axis="x", labelsize=plots_general_config["xticks_fontsize"])
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


def _annotate_totals(ax, x, totals, fontsize=None, rotation=90):
    """Annotate each bar with its total proportion (as a percentage)."""
    fontsize = fontsize or plots_general_config["annots_fontsize"]
    for xi, total in zip(x, totals):
        if total is None or (isinstance(total, float) and np.isnan(total)) or total <= 0:
            continue
        ax.annotate(
            f"{total * 100:.1f}%",
            xy=(xi, total),
            xytext=(0, 2),
            textcoords="offset points",
            ha="center",
            va="bottom",
            fontsize=fontsize,
            rotation=rotation,
        )


def _plot_simple_panels(df, x_col, xlabel, title, mode, rotation=45, figsize=None, suptitle_y=1.0):
    """
    Build a stacked (one row per consequence) bar chart of PROPORTION_MUTATED.

    Rows follow `consequence_order` (nonsense on top, missense below).
    Returns the matplotlib Figure.
    """
    impacts = _ordered_impacts(df)
    categories = sorted(df[x_col].unique())
    x = np.arange(len(categories))

    figsize = figsize or _page_figsize(len(categories), len(impacts))
    fig, axes = plt.subplots(len(impacts), 1, figsize=figsize, sharex=True, squeeze=False)
    axes = axes.flatten()

    for ax, impact in zip(axes, impacts):
        df_impact = df[df["IMPACT"] == impact]
        values = [_lookup(df_impact, x_col, cat, "PROPORTION_MUTATED") for cat in categories]
        heights = [0 if (v is None or (isinstance(v, float) and np.isnan(v))) else v for v in values]
        ax.bar(x, heights, width=0.8, color=base_colors.get(impact, "gray"))
        _style_axis(ax, f"Proportion mutated\n({impact})")
        _annotate_totals(ax, x, values)

    axes[-1].set_xticks(x)
    axes[-1].set_xticklabels(categories, rotation=rotation)
    axes[-1].set_xlabel(xlabel, fontsize=plots_general_config["xlabel_fontsize"])

    title = f"{title} - {mode}" if mode else title
    fig.suptitle(title, y=suptitle_y, fontsize=plots_general_config["title_fontsize"])
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    return fig


def _plot_stacked_by_freq_panels(df, x_col, xlabel, title, mode, rotation=45, figsize=None):
    """
    Build a frequency-stratified stacked bar chart (one row per consequence).

    Each bar is split into the 1x / 2x / 3+x mutation-frequency bins, using the
    per-consequence colour gradient. Rows follow `consequence_order`
    (nonsense on top, missense below).
    Returns the matplotlib Figure.
    """
    impacts = _ordered_impacts(df)
    categories = sorted(df[x_col].unique())
    x = np.arange(len(categories))

    figsize = figsize or _page_figsize(len(categories), len(impacts))
    fig, axes = plt.subplots(len(impacts), 1, figsize=figsize, sharex=True, squeeze=False)
    axes = axes.flatten()

    legend_handles = []
    for j, (ax, impact) in enumerate(zip(axes, impacts)):
        bottoms = np.zeros(len(categories))
        for freq_label in FREQ_BIN_ORDER:
            df_impact = df[(df["IMPACT"] == impact) & (df["FREQ_BIN"] == freq_label)]
            heights = np.array(
                [_lookup(df_impact, x_col, cat, "PROPORTION_MUTATED_IN_FREQ") for cat in categories], dtype=float
            )
            heights = np.nan_to_num(heights, nan=0.0)
            bars = ax.bar(
                x,
                heights,
                width=0.8,
                color=color_gradients[impact][freq_label],
                label=f"{freq_label}x",
                bottom=bottoms,
            )
            if j == 0:
                legend_handles.append(bars[0])
            bottoms += heights
        _style_axis(ax, f"Proportion mutated\n({impact})")
        _annotate_totals(ax, x, bottoms)

    axes[0].legend(
        legend_handles,
        FREQ_BIN_ORDER,
        title="Frequency",
        frameon=False,
        fontsize=plots_general_config["legend_fontsize"],
        title_fontsize=plots_general_config["legend_fontsize"],
        loc="upper right",
        ncol=len(FREQ_BIN_ORDER),
    )

    axes[-1].set_xticks(x)
    axes[-1].set_xticklabels(categories, rotation=rotation)
    axes[-1].set_xlabel(xlabel, fontsize=plots_general_config["xlabel_fontsize"])

    title = f"{title} - {mode}" if mode else title
    fig.suptitle(title, fontsize=plots_general_config["title_fontsize"])
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    return fig


# ---------------------------------------------------------------------------
# Gene-level plots
# ---------------------------------------------------------------------------
def _plot_categories_pdf(df, x_col, xlabel, title, mode, rotation, by_freq, pdf_path):
    """
    Write one PDF with one page per chunk of at most MAX_CATEGORIES_PER_PAGE
    categories. Both the plain and the frequency-stratified variants share the
    same page geometry and layout.
    """
    categories = sorted(df[x_col].unique())
    pages = list(_chunk(categories, MAX_CATEGORIES_PER_PAGE))
    n_pages = len(pages)

    with PdfPages(pdf_path) as pdf:
        for page_idx, page_categories in enumerate(pages, start=1):
            df_page = df[df[x_col].isin(page_categories)]
            page_title = title + _page_suffix(page_idx, n_pages)
            if by_freq:
                fig = _plot_stacked_by_freq_panels(
                    df_page,
                    x_col,
                    xlabel,
                    page_title,
                    mode,
                    rotation=rotation,
                )
            else:
                fig = _plot_simple_panels(
                    df_page,
                    x_col,
                    xlabel,
                    page_title,
                    mode,
                    rotation=rotation,
                )
            pdf.savefig(fig, bbox_inches="tight", dpi=300)
            plt.close(fig)


def plot_genes(df, mode=None):
    df_genes = df[df["SEGMENT_TYPE"] == "gene"]
    if df_genes.empty:
        return
    suffix = f"_{mode}" if mode else ""
    _plot_categories_pdf(
        df_genes,
        "GENE_NAME",
        "Gene",
        "Genes",
        mode,
        rotation=45,
        by_freq=False,
        pdf_path=f"{plots_dir}/saturation_genes{suffix}.pdf",
    )


def plot_genes_by_freq(df, mode=None):
    df_genes = df[df["SEGMENT_TYPE"] == "gene"]
    if df_genes.empty:
        return
    suffix = f"_{mode}" if mode else ""
    _plot_categories_pdf(
        df_genes,
        "GENE_NAME",
        "Gene",
        "Genes (by mutation frequency)",
        mode,
        rotation=45,
        by_freq=True,
        pdf_path=f"{plots_dir}/saturation_genes_byfreq{suffix}.pdf",
    )


# ---------------------------------------------------------------------------
# Segment-level plots (domains / exons), one page per gene
# ---------------------------------------------------------------------------
def _plot_segments(df, seg_type, genes, mode, by_freq, rotation):
    if genes is None:
        genes = df["GENE_NAME"].unique()

    suffix = f"_{mode}" if mode else ""
    freq_tag = "_byfreq" if by_freq else ""
    pdf_path = f"{plots_dir}/saturation_{seg_type}s{freq_tag}_all{suffix}.pdf"
    xlabel = seg_type.capitalize() + "s"

    with PdfPages(pdf_path) as pdf:
        for gene in genes:
            df_gene = df[(df["GENE_NAME"] == gene) & (df["SEGMENT_TYPE"] == seg_type)]
            if df_gene.empty:
                continue
            title = f"{gene} - {seg_type.capitalize()}"
            if by_freq:
                title += " (by mutation frequency)"
                fig = _plot_stacked_by_freq_panels(
                    df_gene,
                    "SEGMENT_NAME",
                    xlabel,
                    title,
                    mode,
                    rotation=rotation,
                )
            else:
                fig = _plot_simple_panels(
                    df_gene,
                    "SEGMENT_NAME",
                    xlabel,
                    title,
                    mode,
                    rotation=rotation,
                )
            pdf.savefig(fig, bbox_inches="tight", dpi=300)
            plt.close(fig)


def plot_domains(df, genes=None, mode=None):
    _plot_segments(df, "domain", genes, mode, by_freq=False, rotation=45)


def plot_exons(df, genes=None, mode=None):
    _plot_segments(df, "exon", genes, mode, by_freq=False, rotation=0)


def plot_domains_by_freq(df, genes=None, mode=None):
    _plot_segments(df, "domain", genes, mode, by_freq=True, rotation=45)


def plot_exons_by_freq(df, genes=None, mode=None):
    _plot_segments(df, "exon", genes, mode, by_freq=True, rotation=0)


# ---------------------------------------------------------------------------
# Orchestration
# ---------------------------------------------------------------------------
# Maximum number of genes for which the per-domain and per-exon plots are drawn.
# The per-gene plots always cover every gene; this cap only limits the
# domain/exon breakdowns, which would otherwise produce unreadable PDFs.
MAX_GENES_FOR_SEGMENT_PLOTS = 200


def _genes_for_segment_plots(df):
    """Return the gene list used for the domain/exon plots, logging any truncation."""
    all_genes = df["GENE_NAME"].unique()
    if len(all_genes) > MAX_GENES_FOR_SEGMENT_PLOTS:
        LOG.warning(
            "%d genes found; the domain/exon plots are limited to the first %d "
            "(per-gene plots still cover all %d genes).",
            len(all_genes),
            MAX_GENES_FOR_SEGMENT_PLOTS,
            len(all_genes),
        )
    return all_genes[:MAX_GENES_FOR_SEGMENT_PLOTS]


def plot_all_saturation_tables(df, mode=None):
    plot_genes(df, mode)

    genes_list = _genes_for_segment_plots(df)
    plot_domains(df, genes=genes_list, mode=mode)
    plot_exons(df, genes=genes_list, mode=mode)


def plot_all_saturation_tables_by_freq(df, mode=None):
    plot_genes_by_freq(df, mode=mode)

    genes_list = _genes_for_segment_plots(df)
    plot_domains_by_freq(df, genes=genes_list, mode=mode)
    plot_exons_by_freq(df, genes=genes_list, mode=mode)


def generate_all_saturation_plots(
    consensus_enriched_expanded,
    somatic_maf_clean,
    grouping_modes=["aminoacid", "protein_position", "nucleotide_change"],
):
    """
    Generate plots for each grouping mode. Accepts pre-loaded consensus regions table and cleaned somatic maf.
    """
    for mode in grouping_modes:
        # merge mutations with panel for this mode
        consensus_with_mutations = consensus_enriched_expanded.merge(
            somatic_maf_clean[["CHROM", "POS", "REF", "ALT", "SAMPLE_ID"]], how="inner"
        )

        # Group mutations
        consensus_with_mutation_counts = group_mutations(consensus_with_mutations, mode=mode, count_mutations=True)
        consensus_enriched_grouped = group_mutations(consensus_enriched_expanded, mode=mode, count_mutations=False)
        consensus_with_mutations_info = consensus_enriched_grouped.merge(consensus_with_mutation_counts, how="left")
        consensus_with_mutations_info["Count"] = consensus_with_mutations_info["Count"].fillna(0).astype(int)

        # Compute proportions
        proportion_results = compute_proportion_per_consequence_type(consensus_with_mutations_info)
        proportion_results.to_csv(f"{plots_dir}/proportion_of_mutated.{mode}.tsv.gz", sep="\t", index=False)

        proportion_results_by_freq = compute_proportion_per_consequence_type_by_frequency(consensus_with_mutations_info)
        proportion_results_by_freq.to_csv(
            f"{plots_dir}/proportion_of_mutated.{mode}.by_freq.tsv.gz", sep="\t", index=False
        )

        # Plot original (non-frequency) plots
        plot_all_saturation_tables(proportion_results, mode)

        # Plot frequency-stratified plots (for exons and domains only)
        plot_all_saturation_tables_by_freq(proportion_results_by_freq, mode)


@click.command()
@click.option("--rich-panel", default="captured_panel.tab.compact_rich.tsv", help="Rich panel TSV")
@click.option("--expanded-panel", default="exons_consensus_panel_with_hotspots.tsv", help="Expanded panel TSV")
@click.option("--consensus-panel", default="consensus.exons_splice_sites.tsv", help="Consensus panel TSV")
@click.option("--maf", default="all_samples.somatic.mutations.tsv", help="Somatic MAF TSV")
@click.option("--plots-dir", default="plot", help="Output directory for plots")
@click.option("--genes", default="", help="Comma-separated list of genes to include (optional)")
@click.option(
    "--grouping-modes",
    default="protein_position,aminoacid_change,nucleotide_change",
    help="Comma-separated grouping modes to run",
)
def cli(rich_panel, expanded_panel, consensus_panel, maf, plots_dir, genes, grouping_modes):
    """CLI entry point to generate saturation plots."""
    os.makedirs(plots_dir, exist_ok=True)
    # update module-level plots_dir so plotting functions write to the requested directory
    globals()["plots_dir"] = plots_dir

    genes_list = [g.strip() for g in genes.split(",")] if genes else []

    consensus_enriched_expanded = create_regions_df(rich_panel, expanded_panel, consensus_panel, genes_list=genes_list)

    somatic_maf = pd.read_table(maf)

    # TODO: revise that we are OK with this filtering of the mutations for this computation,
    # it should match the same operations in the consensus panel
    # and we should be aware of it when reporting it
    somatic_maf_clean = somatic_maf[
        (somatic_maf["TYPE"] == "SNV")
        & (~somatic_maf["FILTER.not_in_exons"])
        & (somatic_maf["canonical_Protein_position"] != "-")
    ].reset_index(drop=True)

    grouping_modes_list = [m.strip() for m in grouping_modes.split(",")]

    try:
        # Run generation
        generate_all_saturation_plots(
            consensus_enriched_expanded, somatic_maf_clean, grouping_modes=grouping_modes_list
        )
    except Exception as e:
        # Re-raise as a ClickException so the process exits non-zero and the
        # Nextflow task is marked as failed instead of silently succeeding.
        LOG.error("Error during plot generation: %s", e, exc_info=LOG.isEnabledFor(logging.DEBUG))
        raise click.ClickException(f"Error during plot generation: {e}") from e


if __name__ == "__main__":
    cli()

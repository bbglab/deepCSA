#!/usr/bin/env python

"""
Compare mutations before and after the filtering steps.

The script takes the pre-filter MAF (``all_samples.filtered.tsv.gz``, produced by
``WRITEMAF``) and the post-filter somatic MAF (``all_samples.somatic.mutations.tsv``,
produced by ``SOMATICMUTATIONS``) and reports:

* the impact of the consensus panel (mutations flagged as ``not_covered``),
* how many mutations survive the filtering, per sample and per gene,
* which mutations are filtered out in some samples but kept in others,
* which hotspot mutations are filtered out,
* how many mutations each filter criterion removes (sequential attrition),
* how many criteria flag the same mutation,
* the VAF distortion of the removed mutations.

All outputs are written to the current working directory, prefixed with the value of
``--output-prefix`` (``prepost`` by default).
"""

import logging

import click
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from matplotlib.backends.backend_pdf import PdfPages
from read_utils import custom_na_values
from utils import contexts_formatted
from utils_filter import load_filter_criteria
from utils_plot import plots_general_config

# Logging
logging.basicConfig(
    format="%(asctime)s | %(levelname)s | %(name)s - %(message)s", level=logging.DEBUG, datefmt="%m/%d/%Y %I:%M:%S %p"
)
LOG = logging.getLogger("compare_pre_post_filtering")

# Default prefix for every file produced by this script (overridable with --output-prefix)
DEFAULT_OUTPUT_PREFIX = "prepost"

# Columns used to describe a mutation in the exported tables
VARIANT_DETAIL_COLUMNS = [
    "SAMPLE_ID",
    "MUT_ID",
    "CHROM",
    "POS",
    "REF",
    "ALT",
    "CONTEXT_MUT",
    "canonical_SYMBOL",
    "canonical_Consequence_broader",
    "canonical_Consequence_single",
    "canonical_Protein_position",
    "canonical_Amino_acids",
    "VAF",
    "VAF_AM",
    "DEPTH",
    "ALT_DEPTH",
    "DEPTH_AM",
    "ALT_DEPTH_AM",
    "FILTER",
]

# Optional columns: only present when the corresponding annotation was requested
OPTIONAL_DETAIL_COLUMNS = ["HOTSPOT_NAME"]

# Column flagging mutations outside the consensus panel
NOT_COVERED_COLUMN = "FILTER.not_covered"

# Column holding the hotspot name (only when --hotspots-annotation is enabled)
HOTSPOT_COLUMN = "HOTSPOT_NAME"


def _output_name(prefix, suffix):
    """Build an output filename from the ``--output-prefix`` value and a suffix."""
    return f"{prefix}.{suffix}" if prefix else suffix


def _existing_columns(df, columns):
    """Return the subset of ``columns`` that are actually present in ``df``."""
    return [column for column in columns if column in df.columns]


def _write_table(df, filename):
    """Write ``df`` as a TSV file in the current working directory."""
    df.to_csv(filename, sep="\t", index=False)
    LOG.info("Written %s (%d rows)", filename, len(df))


def _save_figure(fig, target):
    """
    Save ``fig`` and close it.

    ``target`` can be either a filename (the figure is written as a PDF in the current
    working directory) or a :class:`matplotlib.backends.backend_pdf.PdfPages` object
    (the figure is appended as a new page).
    """
    if isinstance(target, PdfPages):
        target.savefig(fig, bbox_inches="tight")
        plt.close(fig)
        return

    fig.savefig(target, bbox_inches="tight")
    plt.close(fig)
    LOG.info("Written %s", target)


def data_loading(maf_path, somatic_maf_path):
    """
    Load the pre-filter and the post-filter MAF files.

    Parameters
    ----------
    maf_path : str
        Path to the pre-filter MAF (``all_samples.filtered.tsv.gz``).
    somatic_maf_path : str
        Path to the post-filter somatic MAF (``all_samples.somatic.mutations.tsv``).

    Returns
    -------
    tuple of pandas.DataFrame
        The pre-filter and the post-filter dataframes.
    """
    maf_df = pd.read_table(maf_path, na_values=custom_na_values)
    LOG.info("Pre-filter MAF: %s mutations x %s columns", *maf_df.shape)

    somatic_maf_df = pd.read_table(somatic_maf_path, na_values=custom_na_values)
    LOG.info("Post-filter MAF: %s mutations x %s columns", *somatic_maf_df.shape)

    return maf_df, somatic_maf_df


def prepare_pre_filter(maf_df):
    """
    Prepare the pre-filter dataframe.

    Mutations outside the consensus panel (``FILTER.not_covered``) are removed first,
    so that the pre/post comparison only accounts for the filtering criteria and not
    for the panel design. Two helper columns are added:

    * ``MUT``: the nucleotide change (e.g. ``A>C``) extracted from ``CONTEXT_MUT``.
    * ``VAF_AM-VAF``: the difference between the two VAF estimates.

    Parameters
    ----------
    maf_df : pandas.DataFrame
        The pre-filter MAF.

    Returns
    -------
    pandas.DataFrame
        The pre-filter MAF without the mutations outside the consensus panel.
    """
    n_before = len(maf_df)

    if NOT_COVERED_COLUMN in maf_df.columns:
        maf_df = maf_df[~maf_df[NOT_COVERED_COLUMN].fillna(False)].reset_index(drop=True)
        LOG.info(
            "Removed %d mutations outside the consensus panel (%d remaining)",
            n_before - len(maf_df),
            len(maf_df),
        )
    else:
        LOG.warning("Column %s not found, the panel impact cannot be computed", NOT_COVERED_COLUMN)

    if "CONTEXT_MUT" in maf_df.columns:
        maf_df["MUT"] = maf_df["CONTEXT_MUT"].apply(lambda x: f"{x[1]}>{x[-1]}" if isinstance(x, str) and len(x) > 1 else "-")

    if {"VAF", "VAF_AM"}.issubset(maf_df.columns):
        maf_df["VAF_AM-VAF"] = maf_df["VAF_AM"] - maf_df["VAF"]

    return maf_df


def panel_impact(maf_df, prefix=DEFAULT_OUTPUT_PREFIX):
    """
    Report how many mutations are filtered out because they are not in the consensus panel.

    Parameters
    ----------
    maf_df : pandas.DataFrame
        The raw pre-filter MAF.
    prefix : str, optional
        Prefix of the output files, by default ``prepost``.

    Outputs
    -------
    ``<prefix>.panel_impact.tsv``
        Counts of covered / not covered mutations.
    ``<prefix>.panel_impact.pdf``
        Pie chart of the covered / not covered proportions.
    ``<prefix>.not_covered.hotspots.tsv``
        Hotspot mutations outside the consensus panel (only when ``HOTSPOT_NAME`` is available).
    """
    if NOT_COVERED_COLUMN not in maf_df.columns:
        LOG.warning("Skipping the panel impact analysis: %s not found", NOT_COVERED_COLUMN)
        return

    not_covered = maf_df[NOT_COVERED_COLUMN].fillna(False).astype(bool)
    counts = not_covered.map({True: "Not covered", False: "Covered"}).value_counts().rename_axis("PANEL_STATUS").reset_index(name="COUNT")
    counts["PROPORTION"] = counts["COUNT"] / counts["COUNT"].sum()
    _write_table(counts, _output_name(prefix, "panel_impact.tsv"))

    fig, ax = plt.subplots(figsize=(4, 4))
    ax.pie(
        counts["COUNT"],
        labels=counts["PANEL_STATUS"],
        autopct="%1.1f%%",
        colors=["#4C72B0", "#C44E52"],
        textprops={"fontsize": plots_general_config["annots_fontsize"]},
    )
    ax.set_title(f"Mutations outside the consensus panel (n={int(counts['COUNT'].sum())})", fontsize=plots_general_config["title_fontsize"])
    _save_figure(fig, _output_name(prefix, "panel_impact.pdf"))

    if HOTSPOT_COLUMN in maf_df.columns:
        not_covered_hotspots = (
            maf_df.loc[not_covered & maf_df[HOTSPOT_COLUMN].notna(), HOTSPOT_COLUMN]
            .value_counts()
            .rename_axis(HOTSPOT_COLUMN)
            .reset_index(name="COUNT")
        )
        _write_table(not_covered_hotspots.head(40), _output_name(prefix, "not_covered.hotspots.tsv"))
    else:
        LOG.info("Column %s not found, skipping the hotspot report for not covered mutations", HOTSPOT_COLUMN)


def pre_post_overlap(maf_df, somatic_maf_df, prefix=DEFAULT_OUTPUT_PREFIX):
    """
    Compute the overlap between the pre-filter and the post-filter mutations.

    A mutation is identified by the ``(SAMPLE_ID, MUT_ID)`` pair. Each pair is labelled
    as ``pre-filter`` and/or ``post-filter``, and its ``status`` is:

    * ``pass``: present in both the pre-filter and the post-filter sets.
    * ``filtered``: present only in the pre-filter set.

    Parameters
    ----------
    maf_df : pandas.DataFrame
        The pre-filter MAF (already cleaned with :func:`prepare_pre_filter`).
    somatic_maf_df : pandas.DataFrame
        The post-filter somatic MAF.
    prefix : str, optional
        Prefix of the output files, by default ``prepost``.

    Returns
    -------
    tuple of pandas.DataFrame
        ``(overlap_df, mutation_status_df)`` where ``overlap_df`` has one row per
        ``(SAMPLE_ID, MUT_ID)`` pair and ``mutation_status_df`` has one row per ``MUT_ID``
        with the comma-joined statuses observed across samples.
    """
    pre = maf_df[["SAMPLE_ID", "MUT_ID"]].copy()
    pre["group"] = "pre-filter"

    post = somatic_maf_df[["SAMPLE_ID", "MUT_ID"]].copy()
    post["group"] = "post-filter"

    overlap_df = pre.merge(post, on=["SAMPLE_ID", "MUT_ID"], how="outer", suffixes=("pre", "post"))
    overlap_df["status"] = np.where(
        overlap_df["grouppre"].notna() & overlap_df["grouppost"].isna(),
        "filtered",
        "pass",
    )
    overlap_df = (
        overlap_df[["SAMPLE_ID", "MUT_ID", "status"]]
        .sort_values(["MUT_ID", "SAMPLE_ID"])
        .reset_index(drop=True)
    )

    LOG.info(
        "Pre/post overlap: %d mutations kept, %d filtered out",
        int((overlap_df["status"] == "pass").sum()),
        int((overlap_df["status"] == "filtered").sum()),
    )

    mutation_status_df = (
        overlap_df.groupby("MUT_ID")["status"]
        .agg(lambda x: ",".join(sorted(set(x))))
        .rename("status")
        .reset_index()
        .sort_values("MUT_ID")
        .reset_index(drop=True)
    )

    _write_table(overlap_df, _output_name(prefix, "overlap.tsv"))
    _write_table(mutation_status_df, _output_name(prefix, "mutation_status.tsv"))

    return overlap_df, mutation_status_df


def inconsistent_filtering(overlap_df, mutation_status_df, maf_df, filter_list, prefix=DEFAULT_OUTPUT_PREFIX):
    """
    Report the mutations that are filtered out in some samples but kept in others.

    A mutation is inconsistent when its ``status`` across samples is ``filtered,pass``.
    For those mutations the function also reports which filter criteria flagged them.

    Parameters
    ----------
    overlap_df : pandas.DataFrame
        Output of :func:`pre_post_overlap` (one row per ``(SAMPLE_ID, MUT_ID)``).
    mutation_status_df : pandas.DataFrame
        Output of :func:`pre_post_overlap` (one row per ``MUT_ID``).
    maf_df : pandas.DataFrame
        The pre-filter MAF, used to retrieve the mutation details and the ``FILTER.*`` flags.
    filter_list : list of str
        The filter criteria, in the order given by ``--filters`` / ``--somatic-filters``.
    prefix : str, optional
        Prefix of the output files, by default ``prepost``.

    Returns
    -------
    pandas.DataFrame
        The inconsistent mutations with their details and the criteria that flagged them.
    """
    inconsistent_ids = mutation_status_df.loc[mutation_status_df["status"] == "filtered,pass", "MUT_ID"]
    LOG.info("Found %d mutations filtered in some samples but kept in others", len(inconsistent_ids))

    detail_columns = _existing_columns(maf_df, VARIANT_DETAIL_COLUMNS + OPTIONAL_DETAIL_COLUMNS)
    inconsistent_df = (
        overlap_df[overlap_df["MUT_ID"].isin(inconsistent_ids)]
        .merge(maf_df[detail_columns].drop_duplicates(), on=["SAMPLE_ID", "MUT_ID"], how="left")
        .sort_values(["MUT_ID", "SAMPLE_ID"])
        .reset_index(drop=True)
    )

    # Which criteria flagged each inconsistent mutation
    flag_columns = [f"FILTER.{criterion}" for criterion in filter_list if f"FILTER.{criterion}" in maf_df.columns]
    if flag_columns:
        flags = maf_df[["SAMPLE_ID", "MUT_ID"] + flag_columns].copy()
        flags["CRITERIA"] = flags[flag_columns].apply(
            lambda row: ",".join(column.replace("FILTER.", "") for column in flag_columns if bool(row[column])),
            axis=1,
        )
        flags = flags[["SAMPLE_ID", "MUT_ID", "CRITERIA"]]
        inconsistent_df = inconsistent_df.merge(flags, on=["SAMPLE_ID", "MUT_ID"], how="left")
    else:
        LOG.warning("No FILTER.<criterion> columns found, the criteria breakdown will be empty")
        inconsistent_df["CRITERIA"] = ""

    _write_table(inconsistent_df, _output_name(prefix, "inconsistent_filtering.tsv"))

    # Breakdown by criteria combination, restricted to the inconsistent mutations
    criteria_breakdown = (
        inconsistent_df.groupby(["MUT_ID", "CRITERIA"])
        .size()
        .rename("COUNT")
        .reset_index()
        .sort_values(["MUT_ID", "COUNT"], ascending=[True, False])
    )
    _write_table(criteria_breakdown, _output_name(prefix, "inconsistent_filtering.criteria.tsv"))

    return inconsistent_df


def counts_per_sample(overlap_df, prefix=DEFAULT_OUTPUT_PREFIX):
    """
    Count the mutations before and after filtering, per sample.

    Parameters
    ----------
    overlap_df : pandas.DataFrame
        Output of :func:`pre_post_overlap` (one row per ``(SAMPLE_ID, MUT_ID)``).
    prefix : str, optional
        Prefix of the output files, by default ``prepost``.

    Returns
    -------
    pandas.DataFrame
        One row per sample with the pre-filter, post-filter and filtered counts.
    """
    counts = (
        overlap_df.assign(
            PRE=1,
            POST=(overlap_df["status"] == "pass").astype(int),
            FILTERED=(overlap_df["status"] == "filtered").astype(int),
        )
        .groupby("SAMPLE_ID")[["PRE", "POST", "FILTERED"]]
        .sum()
        .reset_index()
    )
    counts["PROPORTION_FILTERED"] = counts["FILTERED"] / counts["PRE"].replace(0, np.nan)

    _write_table(counts, _output_name(prefix, "counts_per_sample.tsv"))
    return counts


def counts_per_gene(overlap_df, maf_df, prefix=DEFAULT_OUTPUT_PREFIX):
    """
    Count the mutations before and after filtering, per gene.

    Parameters
    ----------
    overlap_df : pandas.DataFrame
        Output of :func:`pre_post_overlap` (one row per ``(SAMPLE_ID, MUT_ID)``).
    maf_df : pandas.DataFrame
        The pre-filter MAF, used to map each mutation to its gene.
    prefix : str, optional
        Prefix of the output files, by default ``prepost``.

    Returns
    -------
    pandas.DataFrame
        One row per gene with the pre-filter, post-filter and filtered counts.
    """
    if "canonical_SYMBOL" not in maf_df.columns:
        LOG.warning("Column canonical_SYMBOL not found, skipping the per-gene counts")
        return pd.DataFrame()

    gene_map = maf_df[["SAMPLE_ID", "MUT_ID", "canonical_SYMBOL"]].drop_duplicates()
    annotated = overlap_df.merge(gene_map, on=["SAMPLE_ID", "MUT_ID"], how="left")

    counts = (
        annotated.assign(
            PRE=1,
            POST=(annotated["status"] == "pass").astype(int),
            FILTERED=(annotated["status"] == "filtered").astype(int),
        )
        .groupby("canonical_SYMBOL")[["PRE", "POST", "FILTERED"]]
        .sum()
        .reset_index()
        .sort_values("FILTERED", ascending=False)
    )
    counts["PROPORTION_FILTERED"] = counts["FILTERED"] / counts["PRE"].replace(0, np.nan)

    _write_table(counts, _output_name(prefix, "counts_per_gene.tsv"))
    return counts


def filtered_hotspots(overlap_df, maf_df, prefix=DEFAULT_OUTPUT_PREFIX):
    """
    Report the hotspot mutations that are filtered out.

    Only runs when the ``HOTSPOT_NAME`` column is available, i.e. when the hotspot
    annotation was requested (``--hotspots-annotation``).

    Parameters
    ----------
    overlap_df : pandas.DataFrame
        Output of :func:`pre_post_overlap` (one row per ``(SAMPLE_ID, MUT_ID)``).
    maf_df : pandas.DataFrame
        The pre-filter MAF, used to retrieve the hotspot annotation.
    prefix : str, optional
        Prefix of the output files, by default ``prepost``.

    Returns
    -------
    pandas.DataFrame
        The filtered hotspot mutations with their details.
    """
    if HOTSPOT_COLUMN not in maf_df.columns:
        LOG.info("Column %s not found, skipping the filtered hotspot report", HOTSPOT_COLUMN)
        return pd.DataFrame()

    detail_columns = _existing_columns(maf_df, VARIANT_DETAIL_COLUMNS + OPTIONAL_DETAIL_COLUMNS)
    hotspots = maf_df.loc[maf_df[HOTSPOT_COLUMN].notna(), detail_columns].drop_duplicates()

    filtered = (
        overlap_df[overlap_df["status"] == "filtered"]
        .merge(hotspots, on=["SAMPLE_ID", "MUT_ID"], how="inner")
        .sort_values(["MUT_ID", "SAMPLE_ID"])
        .reset_index(drop=True)
    )
    LOG.info("Found %d filtered hotspot mutations", len(filtered))

    _write_table(filtered, _output_name(prefix, "filtered_hotspots.tsv"))

    summary = (
        filtered.groupby(HOTSPOT_COLUMN).size().rename("FILTERED_COUNT").reset_index().sort_values("FILTERED_COUNT", ascending=False)
    )
    _write_table(summary, _output_name(prefix, "filtered_hotspots.summary.tsv"))

    return filtered


def _flag_columns(maf_df, filter_list):
    """Return the ``FILTER.<criterion>`` columns present in ``maf_df``, in ``filter_list`` order."""
    return [f"FILTER.{criterion}" for criterion in filter_list if f"FILTER.{criterion}" in maf_df.columns]


def sequential_filter_attrition(maf_df, filter_list, prefix=DEFAULT_OUTPUT_PREFIX):
    """
    Report how many mutations each filter criterion removes, applied in order.

    The criteria are applied sequentially in the order given by ``--filters`` and
    ``--somatic-filters``: a mutation removed by an earlier criterion is not counted
    again for a later one.

    Parameters
    ----------
    maf_df : pandas.DataFrame
        The pre-filter MAF (already cleaned with :func:`prepare_pre_filter`).
    filter_list : list of str
        The filter criteria, in the order they are applied.
    prefix : str, optional
        Prefix of the output files, by default ``prepost``.

    Returns
    -------
    pandas.DataFrame
        One row per criterion with the number of removed mutations and the remaining count.
    """
    flag_columns = _flag_columns(maf_df, filter_list)
    if not flag_columns:
        LOG.warning("No FILTER.<criterion> columns found, skipping the sequential attrition analysis")
        return pd.DataFrame()

    remaining = maf_df
    records = []
    for order, column in enumerate(flag_columns, start=1):
        flagged = remaining[column].fillna(False).astype(bool)
        removed = int(flagged.sum())
        remaining = remaining[~flagged]
        records.append(
            {
                "ORDER": order,
                "CRITERION": column.replace("FILTER.", ""),
                "REMOVED": removed,
                "REMAINING": len(remaining),
            }
        )
        LOG.info("Criterion %d (%s): %d mutations removed, %d remaining", order, column, removed, len(remaining))

    attrition_df = pd.DataFrame(records)
    attrition_df["PROPORTION_REMOVED"] = attrition_df["REMOVED"] / len(maf_df) if len(maf_df) else np.nan
    _write_table(attrition_df, _output_name(prefix, "sequential_attrition.tsv"))

    fig, ax = plt.subplots(figsize=(max(4, 0.45 * len(attrition_df) + 2), 3))
    bars = ax.bar(
        attrition_df["CRITERION"].astype(str),
        attrition_df["REMOVED"],
        color="#4C72B0",
    )
    ax.set_xlabel("Filter criterion", fontsize=plots_general_config["xlabel_fontsize"])
    ax.set_ylabel("Mutations removed", fontsize=plots_general_config["ylabel_fontsize"])
    ax.set_title(
        f"Sequential filter attrition (n={len(maf_df)} mutations)",
        fontsize=plots_general_config["title_fontsize"],
    )
    ax.tick_params(axis="x", rotation=90, labelsize=plots_general_config["xticks_fontsize"])
    ax.tick_params(axis="y", labelsize=plots_general_config["yticks_fontsize"])
    ax.bar_label(bars, fontsize=plots_general_config["annots_fontsize"], padding=2)
    _save_figure(fig, _output_name(prefix, "sequential_attrition.pdf"))

    return attrition_df


def criteria_overlap(maf_df, filter_list, prefix=DEFAULT_OUTPUT_PREFIX):
    """
    Report how many filter criteria flag the same mutation.

    Parameters
    ----------
    maf_df : pandas.DataFrame
        The pre-filter MAF (already cleaned with :func:`prepare_pre_filter`).
    filter_list : list of str
        The filter criteria, in the order they are applied.
    prefix : str, optional
        Prefix of the output files, by default ``prepost``.

    Returns
    -------
    pandas.DataFrame
        One row per mutation with the number of criteria that flagged it and their names.
    """
    flag_columns = _flag_columns(maf_df, filter_list)
    if not flag_columns:
        LOG.warning("No FILTER.<criterion> columns found, skipping the criteria overlap analysis")
        return pd.DataFrame()

    flags = maf_df[["SAMPLE_ID", "MUT_ID"] + flag_columns].copy()
    flags["N_CRITERIA"] = flags[flag_columns].fillna(False).astype(bool).sum(axis=1)
    flags["CRITERIA"] = flags[flag_columns].apply(
        lambda row: ",".join(column.replace("FILTER.", "") for column in flag_columns if bool(row[column])),
        axis=1,
    )

    flagged = (
        flags[flags["N_CRITERIA"] > 0]
        .sort_values(["MUT_ID", "SAMPLE_ID"])
        .reset_index(drop=True)
    )
    LOG.info(
        "Criteria overlap: %d mutations flagged, %d by more than one criterion",
        len(flagged),
        int((flagged["N_CRITERIA"] > 1).sum()),
    )

    _write_table(flagged, _output_name(prefix, "criteria_overlap.tsv"))

    distribution = (
        flagged["N_CRITERIA"].value_counts().sort_index().rename_axis("N_CRITERIA").reset_index(name="COUNT")
    )
    _write_table(distribution, _output_name(prefix, "criteria_overlap.distribution.tsv"))

    fig, ax = plt.subplots(figsize=(4, 3))
    bars = ax.bar(
        distribution["N_CRITERIA"].astype(str),
        distribution["COUNT"],
        color="#C44E52",
    )
    ax.set_xlabel("Number of criteria flagging the mutation", fontsize=plots_general_config["xlabel_fontsize"])
    ax.set_ylabel("Mutations", fontsize=plots_general_config["ylabel_fontsize"])
    ax.set_title(
        f"Criteria overlap (n={len(flagged)} flagged mutations)",
        fontsize=plots_general_config["title_fontsize"],
    )
    ax.tick_params(labelsize=plots_general_config["xyticks_fontsize"])
    ax.bar_label(bars, fontsize=plots_general_config["annots_fontsize"], padding=2)
    _save_figure(fig, _output_name(prefix, "criteria_overlap.pdf"))

    return flagged


def plot_vaf_distortion(maf_df, title, target, distortion_threshold=3):
    """
    Plot the VAF distortion of a set of mutations.

    Three panels are produced:

    1. ``VAF`` vs ``VAF_AM`` on a log-log scale, with the identity line and the
       ``distortion_threshold`` fold-change boundaries.
    2. Violin + strip plot of ``log_VAF_distortion`` per trinucleotide context.
    3. Box + strip plot of ``VAF_AM-VAF`` per trinucleotide context.

    Parameters
    ----------
    maf_df : pandas.DataFrame
        The mutations to plot. Must contain ``VAF`` and ``VAF_AM``.
    title : str
        Title of the figure.
    target : str or PdfPages
        Either the path of the PDF file to write, or a ``PdfPages`` object to append a page to.
    distortion_threshold : float, optional
        Fold-change used to draw the distortion boundaries, by default 3.
    """
    required = {"VAF", "VAF_AM"}
    if not required.issubset(maf_df.columns):
        LOG.warning("Columns %s not found, skipping the VAF distortion plot", sorted(required))
        return

    plot_df = maf_df.dropna(subset=["VAF", "VAF_AM"]).copy()
    plot_df = plot_df[(plot_df["VAF"] > 0) & (plot_df["VAF_AM"] > 0)]
    if plot_df.empty:
        LOG.warning("No valid VAF/VAF_AM values for '%s', skipping the plot", title)
        return

    plot_df["VAF_distortion"] = plot_df["VAF_AM"] / plot_df["VAF"]
    plot_df["log_VAF_distortion"] = np.log(plot_df["VAF_distortion"])
    plot_df["VAF_AM-VAF"] = plot_df["VAF_AM"] - plot_df["VAF"]

    fig, axes = plt.subplots(1, 3, figsize=(15, 4.5))
    fig.suptitle(f"{title} (n={len(plot_df)})", fontsize=plots_general_config["title_fontsize"])

    # Panel 1: VAF vs VAF_AM
    ax = axes[0]
    ax.scatter(plot_df["VAF"], plot_df["VAF_AM"], s=3, alpha=0.2, color="#4C72B0")
    limits = [
        min(plot_df["VAF"].min(), plot_df["VAF_AM"].min()),
        max(plot_df["VAF"].max(), plot_df["VAF_AM"].max()),
    ]
    ax.plot(limits, limits, color="black", linestyle="--", linewidth=0.7, label="VAF = VAF_AM")
    ax.plot(limits, [value * distortion_threshold for value in limits], color="red", linestyle=":", linewidth=0.7, label=f"{distortion_threshold}x")
    ax.plot(limits, [value / distortion_threshold for value in limits], color="red", linestyle=":", linewidth=0.7)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("VAF", fontsize=plots_general_config["xlabel_fontsize"])
    ax.set_ylabel("VAF_AM", fontsize=plots_general_config["ylabel_fontsize"])
    ax.tick_params(labelsize=plots_general_config["xyticks_fontsize"])
    ax.legend(fontsize=plots_general_config["legend_fontsize"], loc="upper left")

    # Panels 2 and 3: per-context distributions
    if "CONTEXT_MUT" in plot_df.columns:
        present_contexts = [context for context in contexts_formatted if context in set(plot_df["CONTEXT_MUT"])]
        ordered = plot_df[plot_df["CONTEXT_MUT"].isin(present_contexts)]

        ax = axes[1]
        sns.violinplot(
            data=ordered,
            x="CONTEXT_MUT",
            y="log_VAF_distortion",
            order=present_contexts,
            ax=ax,
            color="#4C72B0",
            cut=0,
            linewidth=0.3,
        )
        sns.stripplot(
            data=ordered,
            x="CONTEXT_MUT",
            y="log_VAF_distortion",
            order=present_contexts,
            ax=ax,
            color="black",
            size=1,
            alpha=0.3,
        )
        ax.axhline(0, color="black", linestyle="--", linewidth=0.5)
        ax.set_xlabel("Trinucleotide context", fontsize=plots_general_config["xlabel_fontsize"])
        ax.set_ylabel("log(VAF_AM / VAF)", fontsize=plots_general_config["ylabel_fontsize"])
        ax.set_title("VAF distortion per context", fontsize=plots_general_config["title_fontsize"])
        ax.tick_params(axis="x", rotation=90, labelsize=plots_general_config["xticks_fontsize"])
        ax.tick_params(axis="y", labelsize=plots_general_config["yticks_fontsize"])

        ax = axes[2]
        sns.boxplot(
            data=ordered,
            x="CONTEXT_MUT",
            y="VAF_AM-VAF",
            order=present_contexts,
            ax=ax,
            color="#C44E52",
            linewidth=0.3,
            fliersize=0,
        )
        sns.stripplot(
            data=ordered,
            x="CONTEXT_MUT",
            y="VAF_AM-VAF",
            order=present_contexts,
            ax=ax,
            color="black",
            size=1,
            alpha=0.3,
        )
        ax.axhline(0, color="black", linestyle="--", linewidth=0.5)
        ax.set_xlabel("Trinucleotide context", fontsize=plots_general_config["xlabel_fontsize"])
        ax.set_ylabel("VAF_AM - VAF", fontsize=plots_general_config["ylabel_fontsize"])
        ax.set_title("VAF difference per context", fontsize=plots_general_config["title_fontsize"])
        ax.tick_params(axis="x", rotation=90, labelsize=plots_general_config["xticks_fontsize"])
        ax.tick_params(axis="y", labelsize=plots_general_config["yticks_fontsize"])
    else:
        for ax in axes[1:]:
            ax.axis("off")
        LOG.warning("Column CONTEXT_MUT not found, only the VAF vs VAF_AM panel is plotted")

    fig.tight_layout()
    _save_figure(fig, target)


def vaf_distortion_analysis(overlap_df, maf_df, filter_list, prefix=DEFAULT_OUTPUT_PREFIX):
    """
    Plot the VAF distortion of the removed mutations.

    Two figures are produced:

    * ``<prefix>.vaf_distortion.filtered.pdf``: all the mutations removed by the filtering.
    * ``<prefix>.vaf_distortion.per_criterion.pdf``: one page per filter criterion, showing
      the mutations that criterion removed.

    Parameters
    ----------
    overlap_df : pandas.DataFrame
        Output of :func:`pre_post_overlap` (one row per ``(SAMPLE_ID, MUT_ID)``).
    maf_df : pandas.DataFrame
        The pre-filter MAF, used to retrieve the VAF values.
    filter_list : list of str
        The filter criteria, in the order they are applied.
    prefix : str, optional
        Prefix of the output files, by default ``prepost``.
    """
    detail_columns = _existing_columns(maf_df, ["SAMPLE_ID", "MUT_ID", "CONTEXT_MUT", "VAF", "VAF_AM"])
    if not {"SAMPLE_ID", "MUT_ID", "VAF", "VAF_AM"}.issubset(detail_columns):
        LOG.warning("VAF columns not found, skipping the VAF distortion analysis")
        return

    mutations = maf_df[detail_columns].drop_duplicates()
    filtered = overlap_df[overlap_df["status"] == "filtered"].merge(mutations, on=["SAMPLE_ID", "MUT_ID"], how="left")

    plot_vaf_distortion(filtered, "Filtered mutations", _output_name(prefix, "vaf_distortion.filtered.pdf"))

    flag_columns = _flag_columns(maf_df, filter_list)
    if not flag_columns:
        LOG.warning("No FILTER.<criterion> columns found, skipping the per-criterion VAF distortion plots")
        return

    flags = maf_df[["SAMPLE_ID", "MUT_ID"] + flag_columns].copy()
    per_criterion_pdf = _output_name(prefix, "vaf_distortion.per_criterion.pdf")
    with PdfPages(per_criterion_pdf) as pdf:
        for column in flag_columns:
            criterion = column.replace("FILTER.", "")
            removed = flags.loc[flags[column].fillna(False).astype(bool), ["SAMPLE_ID", "MUT_ID"]]
            removed = removed.merge(mutations, on=["SAMPLE_ID", "MUT_ID"], how="left")
            if removed.empty:
                LOG.info("No mutations removed by %s, skipping its page", criterion)
                continue
            plot_vaf_distortion(removed, f"Removed by {criterion}", pdf)
    LOG.info("Written %s", per_criterion_pdf)


@click.command()
@click.option('--maf_path', type=click.Path(exists=True), required=True, help='Path to the pre-filter MAF file.')
@click.option('--somatic_maf', type=click.Path(exists=True), required=True, help='Path to the filtered somatic mutations file.')
@click.option('--filters', type=str, default='', help='Comma-separated germline filter criteria, in the order they are applied.')
@click.option('--somatic-filters', type=str, default='', help='Comma-separated somatic filter criteria, in the order they are applied.')
@click.option('--output-prefix', type=str, default=DEFAULT_OUTPUT_PREFIX, show_default=True, help='Prefix of the output files.')
def main(maf_path, somatic_maf, filters, somatic_filters, output_prefix):
    """
    Compare the mutations before and after the filtering steps.
    """
    filter_list = load_filter_criteria(filters, somatic_filters)
    LOG.info("Filter criteria: %s", ", ".join(filter_list) if filter_list else "none")
    LOG.info("Output prefix: %s", output_prefix or "(none)")

    maf_df, somatic_maf_df = data_loading(maf_path, somatic_maf)

    # Panel impact must be computed on the raw pre-filter MAF
    panel_impact(maf_df, output_prefix)

    # Everything else is computed after removing the mutations outside the consensus panel
    maf_df = prepare_pre_filter(maf_df)

    overlap_df, mutation_status_df = pre_post_overlap(maf_df, somatic_maf_df, output_prefix)
    inconsistent_filtering(overlap_df, mutation_status_df, maf_df, filter_list, output_prefix)

    counts_per_sample(overlap_df, output_prefix)
    counts_per_gene(overlap_df, maf_df, output_prefix)
    filtered_hotspots(overlap_df, maf_df, output_prefix)

    sequential_filter_attrition(maf_df, filter_list, output_prefix)
    criteria_overlap(maf_df, filter_list, output_prefix)

    vaf_distortion_analysis(overlap_df, maf_df, filter_list, output_prefix)


if __name__ == '__main__':

    main()


#!/usr/bin/env python

"""
Compare the mutations before and after the filtering steps of a deepCSA run.

The pre-filter MAF (`all_samples.filtered.tsv.gz`, from `WRITEMAF`) is compared with the post-filter
somatic MAF (`all_samples.somatic.mutations.tsv`, from `SOMATICMUTATIONS`). Each call is identified by
its (SAMPLE_ID, MUT_ID) pair and gets one STATUS:
-   `pass`: kept, i.e. present in the post-filter MAF.
-   `not_covered`: removed because it is outside the consensus panel.
-   `filtered`: removed and flagged by at least one filter criterion.
-   `removed_other`: removed without any criterion flag (blacklist, downsampling, germline VAF cut, ...).

Authors
-------
Author  : Ferriol Calvet (@FerriolCalvet)
Email   : ferriol.calvet@irbbarcelona.org
Author  : Marta Huertas (@m-huertasp)
Email   : marta.huertas@irbbarcelona.org
"""

import logging
from collections.abc import Callable

import click
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from matplotlib.axes import Axes
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.colors import to_rgb
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from read_utils import custom_na_values
from utils import contexts_formatted
from utils_filter import load_filter_criteria
from utils_plot import plots_general_config

logging.basicConfig(
    format="%(asctime)s | %(levelname)s | %(name)s - %(message)s", level=logging.INFO, datefmt="%m/%d/%Y %I:%M:%S %p"
)
LOG = logging.getLogger("qc_pre_post_mut_filtering")

OUTPUT_PREFIX = "prepost"  # of every output file

KEY = ["SAMPLE_ID", "MUT_ID"]  # identifies a call
NOT_COVERED = "not_covered"  # FILTER tag of the mutations outside the consensus panel
NOT_COVERED_COLUMN = f"FILTER.{NOT_COVERED}"
HOTSPOT_COLUMN = "HOTSPOT_NAME"  # only present with --hotspots_annotation

REQUIRED_COLUMNS = KEY + [
    NOT_COVERED_COLUMN,
    "canonical_SYMBOL",
    "canonical_Consequence_single",
    "CONTEXT_MUT",
    "VAF",
    "VAF_AM",
]

DETAIL_COLUMNS = [
    "CHROM",
    "POS",
    "REF",
    "ALT",
    "CONTEXT_MUT",
    "canonical_SYMBOL",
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
    HOTSPOT_COLUMN,
]

# repetitive text columns, read as categories to keep the 1M+ row MAFs small in memory
CATEGORY_COLUMNS = [
    "SAMPLE_ID",
    "CHROM",
    "REF",
    "ALT",
    "CONTEXT_MUT",
    "canonical_SYMBOL",
    "canonical_Consequence_single",
    "canonical_Protein_position",
    "canonical_Amino_acids",
    "FILTER",
    HOTSPOT_COLUMN,
]

STATUSES = ["pass", "filtered", "removed_other", "not_covered"]
REMOVED = ["filtered", "removed_other"]

# columns of prepost.hotspots_removed.tsv, when present
HOTSPOT_TABLE_COLUMNS = KEY + [
    HOTSPOT_COLUMN,
    "canonical_SYMBOL",
    "STATUS",
    "CRITERIA",
    "INCONSISTENT",
    "VAF",
    "VAF_AM",
    "DEPTH",
    "ALT_DEPTH",
]

# ALT_DEPTH of a kept call: (column, legend label, lowest, highest)
READ_CLASSES = [
    ("KEPT_1", "1", 1, 1),
    ("KEPT_2", "2", 2, 2),
    ("KEPT_3_5", "3–5", 3, 5),
    ("KEPT_6_PLUS", "6+", 6, np.inf),
]
TOP_RECURRENT = 20  # mutations shown in the recurrence figure
MIN_RECURRENT_SAMPLES = 2  # a mutation kept in a single sample does not recur

STATUS_COLORS = {
    "pass": "#8BB185",
    "removed": "#C44E52",
    "removed_other": "#8172B3",
    "not_covered": "#DD8452",
    "total": "#4C72B0",
}


def load_mafs(
    maf_path: str, somatic_maf_path: str, filter_list: list[str]
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """
    Read the columns used by this script from the pre-filter MAF, and the mutations of the post-filter MAF.

    Only the `REQUIRED_COLUMNS`, `DETAIL_COLUMNS` and `FILTER.<criterion>` columns are read: the full
    pre-filter MAF has over 150 columns and does not fit in a few GB for a large cohort.

    Parameters
    ----------
    maf_path : str
        Path to the pre-filter MAF (`all_samples.filtered.tsv.gz`).
    somatic_maf_path : str
        Path to the post-filter somatic MAF (`all_samples.somatic.mutations.tsv`).
    filter_list : list of str
        Filter criteria from `load_filter_criteria`, whose `FILTER.<criterion>` columns are read.
    """
    header = pd.read_table(maf_path, nrows=0).columns
    flag_columns = [f"FILTER.{criterion}" for criterion in filter_list]
    wanted = set(REQUIRED_COLUMNS + DETAIL_COLUMNS + flag_columns)
    usecols = [column for column in header if column in wanted]
    dtype = {column: "category" for column in CATEGORY_COLUMNS if column in usecols}
    dtype |= {column: "boolean" for column in usecols if column.startswith("FILTER.")}
    dtype["MUT_ID"] = str
    na_values = {**custom_na_values, HOTSPOT_COLUMN: ["-"]}  # "-" marks the mutations that are not at a hotspot
    pre = pd.read_table(maf_path, na_values=na_values, usecols=usecols, dtype=dtype)
    post = pd.read_table(somatic_maf_path, na_values=custom_na_values, usecols=KEY, dtype=str)
    LOG.info("Pre-filter MAF: %d mutations, post-filter MAF: %d mutations", len(pre), len(post))
    return pre, post


def criteria_columns(filter_list: list[str]) -> list[str]:
    """
    Get the `FILTER.<criterion>` column of each filter criterion, `not_covered` excluded.

    Parameters
    ----------
    filter_list : list of str
        Filter criteria from `load_filter_criteria`, in the order they are applied.

    Raises
    ------
    ValueError
        If no criterion other than `not_covered` is given.
    """
    criteria = [criterion for criterion in filter_list if criterion != NOT_COVERED]
    if not criteria:
        raise ValueError("No filter criteria given: check --filters / --somatic-filters")
    return [f"FILTER.{criterion}" for criterion in criteria]


def criteria_labels(flags: pd.DataFrame) -> pd.Series:
    """
    Name the criteria that flag each call.

    Parameters
    ----------
    flags : pandas.DataFrame
        Boolean `FILTER.<criterion>` columns, one row per call.
    """
    names = pd.Index([column.removeprefix("FILTER.") for column in flags.columns])
    return flags.dot(names + ",").str.rstrip(",")


def build_mutation_table(pre: pd.DataFrame, post: pd.DataFrame, filter_list: list[str]) -> pd.DataFrame:
    """
    Build the table with one row per call of the pre-filter MAF and its STATUS.

    `pre` is extended in place and returned, so that the 1M+ row table is not copied.

    The STATUS is decided in this order: in the post-filter MAF (`pass`), else flagged `not_covered`
    (`not_covered`), else flagged by a criterion (`filtered`), else `removed_other`. A call is INCONSISTENT
    when, inside the panel, its mutation is kept in some samples and removed in others.

    Parameters
    ----------
    pre : pandas.DataFrame
        Pre-filter MAF.
    post : pandas.DataFrame
        mutations (`SAMPLE_ID`, `MUT_ID`) of the post-filter MAF.
    filter_list : list of str
        Filter criteria from `load_filter_criteria`, in the order they are applied.

    Raises
    ------
    ValueError
        If a `REQUIRED_COLUMNS` column is missing from `pre`, or a call of `post` is not in `pre`.
    """
    missing = [column for column in REQUIRED_COLUMNS if column not in pre.columns]
    if missing:
        raise ValueError(f"Columns missing from the pre-filter MAF: {missing}")

    post_index = pd.MultiIndex.from_frame(post[KEY])
    pre_index = pd.MultiIndex.from_frame(pre[KEY])
    post_only = ~post_index.isin(pre_index)
    if post_only.any():
        raise ValueError(f"{int(post_only.sum())} mutations of the post-filter MAF are not in the pre-filter MAF")

    flag_columns = criteria_columns(filter_list)
    mutations = pre

    # expand_filter_column only creates a column for the tags present in the MAF:
    # a criterion without column flags no call
    for column in flag_columns + [NOT_COVERED_COLUMN]:
        mutations[column] = pre[column].fillna(False).astype(bool) if column in pre.columns else False
    absent = [column for column in flag_columns if column not in pre.columns]
    if absent:
        LOG.info("No call is flagged by %s", ", ".join(absent))

    flags = mutations[flag_columns]
    mutations["N_CRITERIA"] = flags.sum(axis=1)
    mutations["CRITERIA"] = criteria_labels(flags)
    mutations["STATUS"] = np.select(
        [pre_index.isin(post_index), mutations[NOT_COVERED_COLUMN], mutations["N_CRITERIA"] > 0],
        ["pass", "not_covered", "filtered"],
        default="removed_other",
    )

    in_panel = mutations["STATUS"] != "not_covered"
    kept_ids = mutations.loc[mutations["STATUS"] == "pass", "MUT_ID"].unique()
    removed_ids = mutations.loc[mutations["STATUS"].isin(REMOVED), "MUT_ID"].unique()
    mutations["INCONSISTENT"] = in_panel & mutations["MUT_ID"].isin(kept_ids) & mutations["MUT_ID"].isin(removed_ids)

    LOG.info("mutations per status: %s", mutations["STATUS"].value_counts().to_dict())
    return mutations


def count_summary(mutations: pd.DataFrame, level: str, by: str | None = None) -> pd.DataFrame:
    """
    Count the mutations before and after filtering, for the whole cohort or per value of a column.

    PRE counts the mutations inside the consensus panel only: those outside it are counted apart, in NOT_COVERED.

    Parameters
    ----------
    mutations : pandas.DataFrame
        Table from `build_mutation_table`.
    level : str
        Value of the LEVEL column, e.g. `"sample"`.
    by : str, optional
        Column to group by, e.g. `"SAMPLE_ID"`. When omitted, one row `"all"` for the whole cohort.
    """
    keys = mutations[by] if by else pd.Series("all", index=mutations.index)
    counts = pd.crosstab(keys, mutations["STATUS"]).reindex(columns=STATUSES, fill_value=0)
    counts.columns = [status.upper() for status in STATUSES]
    counts = counts.rename(columns={"PASS": "POST"})
    counts.insert(0, "PRE", counts["POST"] + counts["FILTERED"] + counts["REMOVED_OTHER"])

    counts["PROPORTION_REMOVED"] = (counts["FILTERED"] + counts["REMOVED_OTHER"]) / counts["PRE"].replace(0, np.nan)
    return counts.rename_axis("KEY").reset_index().assign(LEVEL=level)


def criteria_summary(mutations: pd.DataFrame, flag_columns: list[str]) -> pd.DataFrame:
    """
    Measure the impact of each filter criterion on the mutations inside the consensus panel.

    Parameters
    ----------
    mutations : pandas.DataFrame
        Table from `build_mutation_table`.
    flag_columns : list of str
        `FILTER.<criterion>` columns from `criteria_columns`, in the order the criteria are applied.
    """
    flags = mutations.loc[mutations["STATUS"] != "not_covered", flag_columns]
    only_one = flags.sum(axis=1) == 1
    remaining = pd.Series(True, index=flags.index)

    records = []
    for order, column in enumerate(flag_columns, start=1):
        removed = remaining & flags[column]
        remaining &= ~flags[column]
        records.append(
            {
                "ORDER": order,
                "CRITERION": column.removeprefix("FILTER."),
                "FLAGGED": int(flags[column].sum()),
                "REMOVED": int(removed.sum()),
                "REMAINING": int(remaining.sum()),
                "PROPORTION_REMOVED": removed.sum() / len(flags) if len(flags) else np.nan,
                "ONLY_THIS": int((flags[column] & only_one).sum()),
            }
        )
    return pd.DataFrame(records)


def build_counts_table(mutations: pd.DataFrame) -> pd.DataFrame:
    """
    Stack the cohort, sample and gene counts in one table.

    Parameters
    ----------
    mutations : pandas.DataFrame
        Table from `build_mutation_table`.
    """
    genes = count_summary(mutations, "gene", "canonical_SYMBOL")
    removed = genes["FILTERED"] + genes["REMOVED_OTHER"]
    genes = genes.loc[removed.sort_values(ascending=False, kind="stable").index]  # ties stay alphabetical

    counts = pd.concat(
        [count_summary(mutations, "cohort"), count_summary(mutations, "sample", "SAMPLE_ID"), genes],
        ignore_index=True,
    )
    columns = ["LEVEL", "KEY", "PRE", "POST", "FILTERED", "REMOVED_OTHER", "NOT_COVERED", "PROPORTION_REMOVED"]
    return counts[columns]


def removed_hotspot_mutations(mutations: pd.DataFrame) -> pd.DataFrame:
    """
    List the mutations at a hotspot that are removed, whatever the reason (criterion, other, outside the panel).

    Parameters
    ----------
    mutations : pandas.DataFrame
        Table from `build_mutation_table`, with a `HOTSPOT_NAME` column.
    """
    mutations = mutations[mutations[HOTSPOT_COLUMN].notna() & (mutations["STATUS"] != "pass")]
    columns = [column for column in HOTSPOT_TABLE_COLUMNS if column in mutations.columns]
    return mutations[columns].sort_values(["SAMPLE_ID", HOTSPOT_COLUMN, "MUT_ID"]).reset_index(drop=True)


def recurrent_kept_mutations(mutations: pd.DataFrame) -> pd.DataFrame:
    """
    Count, for the mutations kept in at least `MIN_RECURRENT_SAMPLES` samples, the samples where each is kept and
    removed, and the kept samples per class of mutant reads; most kept first, then most removed, then by `MUT_ID`.
    Each mutation also gets its gene and consequence (`canonical_SYMBOL`, `canonical_Consequence_single`).

    Only mutations inside the consensus panel are counted: a position outside it is outside it in every sample.
    Each (SAMPLE_ID, MUT_ID) is one call, so counting mutations counts samples.

    Parameters
    ----------
    mutations : pandas.DataFrame
        Table from `build_mutation_table`, with an `ALT_DEPTH` column.
    """
    mutations = mutations.loc[mutations["STATUS"] != NOT_COVERED, ["MUT_ID", "STATUS", "ALT_DEPTH", "canonical_SYMBOL", "canonical_Consequence_single"]]
    kept = mutations["STATUS"] == "pass"
    alt_depth = pd.to_numeric(mutations["ALT_DEPTH"]).where(kept)  # removed mutations do not count in the read classes
    missing = int((kept & alt_depth.isna()).sum())
    if missing:
        LOG.info("%d kept mutations have no ALT_DEPTH: counted as kept, in no read class", missing)

    table = pd.DataFrame(
        {
            "MUT_ID": mutations["MUT_ID"],
            "CONSEQUENCE": mutations["canonical_Consequence_single"].astype(object),
            "GENE": mutations["canonical_SYMBOL"].astype(object),
            "SAMPLES_KEPT": kept,
            "SAMPLES_REMOVED": ~kept,
        }
    )
    for column, _, lowest, highest in READ_CLASSES:
        table[column] = alt_depth.between(lowest, highest)

    counted = ["SAMPLES_KEPT", "SAMPLES_REMOVED"] + [column for column, _, _, _ in READ_CLASSES]
    summary = table.groupby("MUT_ID", sort=False).agg(
        GENE=("GENE", "first"), CONSEQUENCE=("CONSEQUENCE", "first"), **{c: (c, "sum") for c in counted}
    )
    recurrent = summary[summary["SAMPLES_KEPT"] >= MIN_RECURRENT_SAMPLES].reset_index()
    recurrent["GENE"] = recurrent["GENE"].fillna("-")
    recurrent["CONSEQUENCE"] = recurrent["CONSEQUENCE"].fillna("-")
    recurrent[counted] = recurrent[counted].astype(int)
    return recurrent.sort_values(
        ["SAMPLES_KEPT", "SAMPLES_REMOVED", "MUT_ID"], ascending=[False, False, True], kind="stable"
    ).reset_index(drop=True)


def _append(pdf: PdfPages, fig: Figure) -> None:
    """
    Append a figure to the report and close it.

    Parameters
    ----------
    pdf : matplotlib.backends.backend_pdf.PdfPages
        Open report.
    fig : matplotlib.figure.Figure
        Figure to append.
    """
    pdf.savefig(fig, bbox_inches="tight")
    plt.close(fig)


def plot_mutations_per_sample(pdf: PdfPages, counts: pd.DataFrame) -> None:
    """
    Plot the mutations of each sample, stacked by what happens to them: kept, removed by a criterion, removed without
    a criterion, or outside the panel.

    Parameters
    ----------
    pdf : matplotlib.backends.backend_pdf.PdfPages
        Open report.
    counts : pandas.DataFrame
        Table from `build_counts_table`; its sample rows are used.
    """
    samples = counts[counts["LEVEL"] == "sample"].set_index("KEY")
    parts = [
        ("POST", "Kept", STATUS_COLORS["pass"]),
        ("FILTERED", "Removed by a criterion", STATUS_COLORS["removed"]),
        ("REMOVED_OTHER", "Removed (VAF, depth, etc.)", STATUS_COLORS["removed_other"]),
        ("NOT_COVERED", "Outside the panel", STATUS_COLORS["not_covered"]),
    ]

    positions = np.arange(len(samples))
    bottom = np.zeros(len(samples))
    fig, ax = plt.subplots(figsize=(max(6, 0.12 * len(samples) + 2), 4))
    for column, label, color in parts:
        ax.bar(positions, samples[column], bottom=bottom, width=0.8, color=color, label=label)
        bottom += samples[column].to_numpy()
    ax.set_xticks(positions, samples.index, rotation=90)
    ax.set_xlim(-0.6, len(samples) - 0.4)
    ax.set_xlabel("Sample", fontsize=plots_general_config["xlabel_fontsize"])
    ax.set_ylabel("mutations", fontsize=plots_general_config["ylabel_fontsize"])
    ax.set_title("Mutations pre and post filtering per sample",
                 fontsize=plots_general_config["title_fontsize"])
    ax.tick_params(axis="x", labelsize=plots_general_config["xticks_fontsize"])
    ax.tick_params(axis="y", labelsize=plots_general_config["yticks_fontsize"])
    ax.legend(fontsize=plots_general_config["legend_fontsize"])
    _append(pdf, fig)


def plot_call_flow(pdf: PdfPages, counts: pd.DataFrame, criteria: pd.DataFrame) -> None:
    """
    Plot where the mutations go: outside the panel, removed by each criterion in order, removed otherwise, kept.

    Parameters
    ----------
    pdf : matplotlib.backends.backend_pdf.PdfPages
        Open report.
    counts : pandas.DataFrame
        Table from `build_counts_table`; its cohort row is used.
    criteria : pandas.DataFrame
        Table from `criteria_summary`.
    """
    cohort = counts[counts["LEVEL"] == "cohort"].iloc[0]
    criteria = criteria.sort_values("ORDER")

    labels = ["All mutations", "Outside the panel"] + [f"Removed by {name}" for name in criteria["CRITERION"]]
    labels += ["Removed (VAF, depth, etc.)", "Kept"]
    values = [cohort["PRE"] + cohort["NOT_COVERED"], cohort["NOT_COVERED"]] + criteria["REMOVED"].tolist()
    values += [cohort["REMOVED_OTHER"], cohort["POST"]]
    colors = [STATUS_COLORS["total"], STATUS_COLORS["not_covered"]] + [STATUS_COLORS["removed"]] * len(criteria)
    colors += [STATUS_COLORS["removed"], STATUS_COLORS["pass"]]

    fig, ax = plt.subplots(figsize=(6, 0.35 * len(labels) + 1))
    bars = ax.barh(labels, values, color=colors)
    ax.invert_yaxis()
    ax.bar_label(bars, fmt="{:,.0f}", fontsize=plots_general_config["annots_fontsize"], padding=2)
    ax.set_xlabel("mutations", fontsize=plots_general_config["xlabel_fontsize"])
    ax.set_title("Where the mutations go (criteria applied in order)", fontsize=plots_general_config["title_fontsize"])
    ax.tick_params(labelsize=plots_general_config["xyticks_fontsize"])
    _append(pdf, fig)


def plot_outside_panel(pdf: PdfPages, mutations: pd.DataFrame) -> None:
    """
    Plot the consequence types of the mutations outside the consensus panel next to those inside it.

    Parameters
    ----------
    pdf : matplotlib.backends.backend_pdf.PdfPages
        Open report.
    mutations : pandas.DataFrame
        Table from `build_mutation_table`.
    """
    panel = np.where(mutations["STATUS"] == "not_covered", "Outside the panel", "Inside the panel")
    consequences = mutations["canonical_Consequence_single"].astype(object).fillna("unknown")
    proportions = pd.crosstab(panel, consequences, normalize="index")
    totals = pd.Series(panel).value_counts()

    fig, ax = plt.subplots(figsize=(7, 2.5))
    proportions.plot(kind="barh", stacked=True, ax=ax, colormap="tab20", width=0.7)
    ax.set_yticks(range(len(proportions)), [f"{name} (n={totals[name]})" for name in proportions.index])
    ax.set_xlabel("Proportion of mutations", fontsize=plots_general_config["xlabel_fontsize"])
    ax.set_ylabel("")
    ax.set_xlim(0, 1)
    ax.set_title("Consequence of the mutations inside and outside the panel", fontsize=plots_general_config["title_fontsize"])
    ax.legend(fontsize=plots_general_config["legend_fontsize"], bbox_to_anchor=(1.01, 1), loc="upper left")
    ax.tick_params(labelsize=plots_general_config["xyticks_fontsize"])
    _append(pdf, fig)


def plot_removed_hotspots(pdf: PdfPages, mutations: pd.DataFrame, removed_hotspots: pd.DataFrame) -> None:
    """
    Plot the hotspot mutations removed in each sample, stacked by reason; samples with none are shown at 0.

    Parameters
    ----------
    pdf : matplotlib.backends.backend_pdf.PdfPages
        Open report.
    mutations : pandas.DataFrame
        Table from `build_mutation_table`, used for the list of samples.
    removed_hotspots : pandas.DataFrame
        Table from `removed_hotspot_mutations`.
    """
    samples = sorted(set(mutations["SAMPLE_ID"].dropna()))
    reasons = [
        ("filtered", "Removed by a criterion", STATUS_COLORS["removed"]),
        ("removed_other", "Removed (VAF, depth, etc.)", STATUS_COLORS["removed_other"]),
        ("not_covered", "Outside the panel", STATUS_COLORS["not_covered"]),
    ]
    counts = pd.crosstab(removed_hotspots["SAMPLE_ID"].astype(str), removed_hotspots["STATUS"])
    counts = counts.reindex(index=samples, columns=[status for status, _, _ in reasons], fill_value=0)

    positions = np.arange(len(samples))
    bottom = np.zeros(len(samples))
    fig, ax = plt.subplots(figsize=(max(6, 0.12 * len(samples) + 2), 4))
    for status, label, color in reasons:
        ax.bar(positions, counts[status], bottom=bottom, width=0.8, color=color, label=label)
        bottom += counts[status].values
    ax.set_xticks(positions, samples, rotation=90)
    ax.set_xlim(-0.6, len(samples) - 0.4)
    ax.set_xlabel("Sample", fontsize=plots_general_config["xlabel_fontsize"])
    ax.set_ylabel("Hotspot mutations removed", fontsize=plots_general_config["ylabel_fontsize"])
    ax.set_title(f"Hotspot mutations removed per sample (n={int(bottom.sum())})",
                 fontsize=plots_general_config["title_fontsize"])
    ax.tick_params(axis="x", labelsize=plots_general_config["xticks_fontsize"])
    ax.tick_params(axis="y", labelsize=plots_general_config["yticks_fontsize"])
    ax.legend(fontsize=plots_general_config["legend_fontsize"])
    _append(pdf, fig)


def _text_color(color) -> str:
    """
    Pick black or white text, whichever reads better on a background of `color` (by its luminance).

    Parameters
    ----------
    color : matplotlib colour
        Background colour.
    """
    red, green, blue = to_rgb(color)
    return "black" if 0.299 * red + 0.587 * green + 0.114 * blue > 0.5 else "white"


def plot_recurrent_kept(pdf: PdfPages, recurrent: pd.DataFrame) -> None:
    """
    Plot the most recurrent kept mutations: one bar per mutation (the first `TOP_RECURRENT`, first at the top),
    the samples where it is kept split by its mutant reads in the sample, and the samples where it is removed
    on the right. The hue of a bar gives the consequence of the mutation, its shades the mutant reads (darker =
    more reads).

    Parameters
    ----------
    pdf : matplotlib.backends.backend_pdf.PdfPages
        Open report.
    recurrent : pandas.DataFrame
        Table from `recurrent_kept_mutations`.
    """
    if recurrent.empty:
        LOG.info("No mutation kept in %d or more samples, no recurrence figure", MIN_RECURRENT_SAMPLES)
        return
    shown = recurrent.head(TOP_RECURRENT)
    positions = np.arange(len(shown))
    fontsize = plots_general_config["annots_fontsize"]

    # one hue per consequence shown: tab10 colours are all distinct, tab20 pairs similar shades, so it is only
    # used when 10 are not enough
    consequences = sorted(shown["CONSEQUENCE"].unique())
    hues = dict(zip(consequences, sns.color_palette("tab10" if len(consequences) <= 10 else "tab20",
                                                    len(consequences))))

    def shades(color) -> list:
        # light to dark with the reads, towards white only so the hue stays recognisable; the two lightest steps
        # of the ramp are skipped, they are barely visible on white
        return sns.light_palette(color, len(READ_CLASSES) + 2)[2:]

    ramps = {consequence: shades(hue) for consequence, hue in hues.items()}

    fig, ax = plt.subplots(figsize=(7, 0.22 * len(shown) + 1.2))
    left = np.zeros(len(shown))
    segments = []
    for step, (column, _, _, _) in enumerate(READ_CLASSES):
        values = shown[column].to_numpy()
        colors = [ramps[consequence][step] for consequence in shown["CONSEQUENCE"]]
        segments.append((ax.barh(positions, values, left=left, height=0.75, color=colors), values, colors))
        left += values
    # a count is written only where its digits fit in the segment; widths in points, once all bars set the x range
    xmin, xmax = ax.get_xlim()
    points_per_sample = ax.get_window_extent().width * 72 / fig.dpi / (xmax - xmin)
    for bars, values, colors in segments:
        counts = [f"{value:d}" if value * points_per_sample >= 0.6 * fontsize * len(f"{value:d}") + 1 else ""
                  for value in values]
        for text, color in zip(ax.bar_label(bars, labels=counts, label_type="center", fontsize=fontsize), colors):
            text.set_color(_text_color(color))

    # x in axes units, y in data units: a column of text to the right of the bars
    side = ax.get_yaxis_transform()
    ax.text(1.01, -0.8, "removed in", transform=side, ha="left", va="center", fontsize=fontsize, weight="bold")
    for position, removed in enumerate(shown["SAMPLES_REMOVED"]):
        ax.text(1.01, position, f"{removed:d}", transform=side, ha="left", va="center", fontsize=fontsize)

    n = len(recurrent)
    ax.set_yticks(positions, shown["GENE"] + " " + shown["MUT_ID"])
    ax.invert_yaxis()
    ax.set_xlabel("Samples where we keep the mutation", fontsize=plots_general_config["xlabel_fontsize"])
    ax.set_title(f"Most recurrent kept mutations (top {min(TOP_RECURRENT, n)} of {n} kept in "
                 f"≥ {MIN_RECURRENT_SAMPLES} samples).", fontsize=plots_general_config["title_fontsize"])
    ax.tick_params(labelsize=plots_general_config["xyticks_fontsize"])

    # the shades of the reads are shown in grey, as they apply to every hue
    legend_style = {"fontsize": plots_general_config["legend_fontsize"],
                    "title_fontsize": plots_general_config["legend_fontsize"]}
    reads = [Line2D([], [], marker="s", linestyle="", color=color, label=label)
             for (_, label, _, _), color in zip(READ_CLASSES, shades("dimgray"))]
    ax.add_artist(ax.legend(handles=reads, title="ALT_DEPTH in the sample", loc="lower right", **legend_style))
    kinds = [Line2D([], [], marker="s", linestyle="", color=hues[consequence], label=consequence)
             for consequence in consequences]
    ax.legend(handles=kinds, title="Consequence", loc="upper left", bbox_to_anchor=(1.12, 1), **legend_style)
    _append(pdf, fig)


def plot_filter_overlap(
    pdf: PdfPages, mutations: pd.DataFrame, criteria: pd.DataFrame, flag_columns: list[str]
) -> None:
    """
    Plot the mutations flagged by each pair of criteria, and the mutations flagged by one criterion only.

    Criteria that flag no call are left out; nothing is appended when no criterion flags a call.

    Parameters
    ----------
    pdf : matplotlib.backends.backend_pdf.PdfPages
        Open report.
    mutations : pandas.DataFrame
        Table from `build_mutation_table`.
    criteria : pandas.DataFrame
        Table from `criteria_summary`.
    flag_columns : list of str
        `FILTER.<criterion>` columns from `criteria_columns`, in the order the criteria are applied.
    """
    flag_columns = [column for column in flag_columns if mutations[column].any()]
    if not flag_columns:
        return
    flags = mutations.loc[mutations["STATUS"] != "not_covered", flag_columns].astype(int)
    names = [column.removeprefix("FILTER.") for column in flag_columns]
    shared = pd.DataFrame(flags.T.values @ flags.values, index=names, columns=names)
    criteria = criteria.set_index("CRITERION").loc[names]

    fig, (ax_heat, ax_bar) = plt.subplots(
        1, 2, figsize=(0.5 * len(names) + 8, 0.4 * len(names) + 2), gridspec_kw={"width_ratios": [3, 2]}
    )
    sns.heatmap(shared, annot=True, fmt="d", cmap="Blues", cbar=False, ax=ax_heat,
                annot_kws={"fontsize": plots_general_config["annots_fontsize"]})
    ax_heat.set_title("mutations flagged by both criteria", fontsize=plots_general_config["title_fontsize"])
    ax_heat.tick_params(labelsize=plots_general_config["xyticks_fontsize"])

    positions = np.arange(len(names))
    for offset, column, color, label in [
        (-0.2, "FLAGGED", STATUS_COLORS["total"], "Flagged"),
        (0.2, "ONLY_THIS", STATUS_COLORS["removed"], "Only this criterion"),
    ]:
        bars = ax_bar.barh(positions + offset, criteria[column], height=0.4, color=color, label=label)
        # small bars can be invisible next to the largest ones: the count says what they hold
        ax_bar.bar_label(bars, fmt="{:,.0f}", fontsize=plots_general_config["annots_fontsize"], padding=2)
    ax_bar.margins(x=0.15)  # room for the labels of the longest bars
    ax_bar.set_yticks(positions, names)
    ax_bar.invert_yaxis()
    ax_bar.set_xlabel("mutations", fontsize=plots_general_config["xlabel_fontsize"])
    ax_bar.set_title("mutations flagged", fontsize=plots_general_config["title_fontsize"])
    ax_bar.legend(fontsize=plots_general_config["legend_fontsize"])
    ax_bar.tick_params(labelsize=plots_general_config["xyticks_fontsize"])
    fig.tight_layout()
    _append(pdf, fig)


def _valid_vaf(df: pd.DataFrame) -> pd.DataFrame:
    """
    Keep the mutations with a positive VAF and VAF_AM and add the VAF distortion columns.

    Parameters
    ----------
    df : pandas.DataFrame
        mutations with `VAF` and `VAF_AM` columns.
    """
    df = df.dropna(subset=["VAF", "VAF_AM"])
    df = df[(df["VAF"] > 0) & (df["VAF_AM"] > 0)].copy()
    df["log_VAF_distortion"] = np.log(df["VAF_AM"] / df["VAF"])
    df["VAF_AM-VAF"] = df["VAF_AM"] - df["VAF"]
    return df


def _context_panel(ax: Axes, df: pd.DataFrame, y: str, plot: Callable, color: str, ylabel: str, title: str) -> None:
    """
    Draw the distribution of a value per trinucleotide context, with every call as a dot.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        Axes to draw on.
    df : pandas.DataFrame
        mutations from `_valid_vaf`.
    y : str
        Column to plot, e.g. `"log_VAF_distortion"`.
    plot : callable
        `seaborn.violinplot` or `seaborn.boxplot`.
    color : str
        Fill colour of the violins or boxes.
    ylabel : str
        Y-axis label.
    title : str
        Axes title.
    """
    contexts = [context for context in contexts_formatted if context in set(df["CONTEXT_MUT"])]
    df = df[df["CONTEXT_MUT"].isin(contexts)]
    style = {"cut": 0} if plot is sns.violinplot else {"fliersize": 0}
    plot(data=df, x="CONTEXT_MUT", y=y, order=contexts, ax=ax, color=color, linewidth=0.3, **style)
    sns.stripplot(data=df, x="CONTEXT_MUT", y=y, order=contexts, ax=ax, color="black", size=1, alpha=0.3,
                  rasterized=True)
    ax.axhline(0, color="black", linestyle="--", linewidth=0.5)
    ax.set_xlabel("Trinucleotide context", fontsize=plots_general_config["xlabel_fontsize"])
    ax.set_ylabel(ylabel, fontsize=plots_general_config["ylabel_fontsize"])
    ax.set_title(title, fontsize=plots_general_config["title_fontsize"])
    ax.tick_params(axis="x", rotation=90, labelsize=plots_general_config["xticks_fontsize"])
    ax.tick_params(axis="y", labelsize=plots_general_config["yticks_fontsize"])


def plot_vaf_distortion(
    pdf: PdfPages, removed: pd.DataFrame, title: str, kept: pd.DataFrame | None = None, distortion_threshold: float = 3
) -> None:
    """
    Plot the VAF distortion of a set of mutations in three panels.

    1. `VAF` vs `VAF_AM` on log-log axes, over the kept mutations when given, with the identity line and the
       `distortion_threshold` fold-change lines.
    2. log(VAF_AM / VAF) per trinucleotide context (violins).
    3. VAF_AM - VAF per trinucleotide context (boxes).

    Parameters
    ----------
    pdf : matplotlib.backends.backend_pdf.PdfPages
        Open report.
    removed : pandas.DataFrame
        mutations to plot (removed mutations, or mutations flagged by one criterion).
    title : str
        Figure title; the number of plotted mutations is added to it.
    kept : pandas.DataFrame, optional
        Kept mutations, drawn in grey behind `removed` in the first panel.
    distortion_threshold : float, optional
        Fold change of the dotted lines in the first panel.
    """
    removed = _valid_vaf(removed)
    if removed.empty:
        LOG.info("No mutations with valid VAF/VAF_AM for '%s', no figure", title)
        return

    fig, axes = plt.subplots(1, 3, figsize=(15, 4.5))
    fig.suptitle(f"{title} (n={len(removed)})", fontsize=plots_general_config["title_fontsize"])

    ax = axes[0]
    plotted = [removed]
    if kept is not None:
        kept = _valid_vaf(kept)
        plotted.append(kept)
        ax.scatter(kept["VAF"], kept["VAF_AM"], s=3, alpha=0.2, color=STATUS_COLORS["pass"],
                   label=f"Kept (n={len(kept)})", rasterized=True)
    ax.scatter(removed["VAF"], removed["VAF_AM"], s=3, alpha=0.4, color=STATUS_COLORS["removed"],
               label=f"Removed (n={len(removed)})", rasterized=True)
    values = pd.concat([df[["VAF", "VAF_AM"]] for df in plotted])
    limits = [values.min().min(), values.max().max()]
    ax.plot(limits, limits, color="black", linestyle="--", linewidth=0.7, label="VAF = VAF_AM")
    ax.plot(limits, [value * distortion_threshold for value in limits], color="red", linestyle=":", linewidth=0.7,
            label=f"{distortion_threshold}x")
    ax.plot(limits, [value / distortion_threshold for value in limits], color="red", linestyle=":", linewidth=0.7)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("VAF", fontsize=plots_general_config["xlabel_fontsize"])
    ax.set_ylabel("VAF_AM", fontsize=plots_general_config["ylabel_fontsize"])
    ax.tick_params(which="both", labelsize=plots_general_config["xyticks_fontsize"])
    ax.legend(fontsize=plots_general_config["legend_fontsize"], loc="upper left")

    _context_panel(axes[1], removed, "log_VAF_distortion", sns.violinplot, STATUS_COLORS["total"],
                   "log(VAF_AM / VAF)", "VAF distortion per context")
    _context_panel(axes[2], removed, "VAF_AM-VAF", sns.boxplot, STATUS_COLORS["removed"],
                   "VAF_AM - VAF", "VAF difference per context")

    fig.tight_layout()
    _append(pdf, fig)


@click.command()
@click.option("--maf_path", type=click.Path(exists=True), required=True, help="Path to the pre-filter MAF file.")
@click.option("--somatic_maf", type=click.Path(exists=True), required=True,
              help="Path to the filtered somatic mutations file.")
@click.option("--filters", type=str, default="",
              help="Comma-separated germline filter criteria, in the order they are applied.")
@click.option("--somatic-filters", type=str, default="",
              help="Comma-separated somatic filter criteria, in the order they are applied.")
def main(maf_path: str, somatic_maf: str, filters: str, somatic_filters: str) -> None:
    """
    CLI entry point: build the tables and the report, and write them with the `OUTPUT_PREFIX`.
    """
    for library in ["matplotlib", "fontTools"]:  # their INFO messages flood the log when the PDF is written
        logging.getLogger(library).setLevel(logging.WARNING)
    np.random.seed(0)  # stripplot jitter, so the same inputs give the same PDF

    filter_list = load_filter_criteria(filters, somatic_filters)
    pre, post = load_mafs(maf_path, somatic_maf, filter_list)

    mutations = build_mutation_table(pre, post, filter_list)
    del pre, post
    flag_columns = criteria_columns(filter_list)
    counts = build_counts_table(mutations)
    criteria = criteria_summary(mutations, flag_columns)

    table_columns = KEY + ["STATUS", "CRITERIA", "N_CRITERIA", "INCONSISTENT"]
    table_columns += [column for column in DETAIL_COLUMNS if column in mutations.columns]
    # no gzip timestamp, so the same inputs give the same file
    mutations.to_csv(
        f"{OUTPUT_PREFIX}.mutations.tsv.gz", columns=table_columns, sep="\t", index=False,
        compression={"method": "gzip", "mtime": 0},
    )
    counts.to_csv(f"{OUTPUT_PREFIX}.counts.tsv", sep="\t", index=False)
    criteria.to_csv(f"{OUTPUT_PREFIX}.criteria.tsv", sep="\t", index=False)
    has_hotspots = HOTSPOT_COLUMN in mutations.columns
    if has_hotspots:
        removed_hotspots = removed_hotspot_mutations(mutations)
        removed_hotspots.to_csv(f"{OUTPUT_PREFIX}.hotspots_removed.tsv", sep="\t", index=False)
    recurrent_kept = recurrent_kept_mutations(mutations)

    kept = mutations[mutations["STATUS"] == "pass"]
    # no CreationDate, so the same inputs give the same file
    with PdfPages(f"{OUTPUT_PREFIX}.report.pdf", metadata={"CreationDate": None}) as pdf:
        plot_mutations_per_sample(pdf, counts)
        plot_call_flow(pdf, counts, criteria)
        plot_outside_panel(pdf, mutations)
        if has_hotspots:
            plot_removed_hotspots(pdf, mutations, removed_hotspots)
        plot_recurrent_kept(pdf, recurrent_kept)
        plot_filter_overlap(pdf, mutations, criteria, flag_columns)
        plot_vaf_distortion(pdf, mutations[mutations["STATUS"].isin(REMOVED)], "Removed mutations", kept=kept)
        for column in flag_columns:
            flagged = mutations[(mutations["STATUS"] != "not_covered") & mutations[column]]
            if flagged.empty:
                continue
            plot_vaf_distortion(pdf, flagged, f"Flagged by {column.removeprefix('FILTER.')}")


if __name__ == "__main__":
    main()

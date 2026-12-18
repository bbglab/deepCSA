#!/usr/bin/env python

"""
Generate QC summary plots for a deepCSA run.

This summary QC includes as of now:
-   A description of the run: pipeline version, input and mutation filters.
-   Depth distribution of all samples and genes, with outliers highlighted.
-   Mutation density distribution of all samples and genes, with outliers highlighted.
-   Scatter plot of mutation density vs depth for all samples (third page).
-   Mutation filtering (last page): % of mutations removed per sample and per gene, and the hotspots removed.

Authors
-------
Author  : Marta Huertas (@m-huertasp)
Email   : marta.huertas@irbbarcelona.org
"""

import contextlib
import io
import json
import textwrap
from pathlib import Path

import click
import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from adjustText import adjust_text
from matplotlib.axes import Axes
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.ticker import MaxNLocator

from qc_mutation_densities import filter_mutdensities, z_score_log10 

# Published folders, relative to the run outdir. To add them below the plots
DEPTH_SUMMARY_DIR = "depths/summary"
MUTDENSITY_DIR = "mutdensity"
FILTERING_DIR = "qc/mutation_filtering"

# region -> (display label, colour)
CATEGORIES = {
    "all": ("All", "#257de0"),
    "protein_affecting": ("Protein-affecting", "#f47230"),
    "non_protein_affecting": ("Non-protein-affecting", "#00b894"),
    "synonymous": ("Synonymous", "#f2a600"),
}
GENE_REGIONS = ["synonymous", "non_protein_affecting"]

IQR_FACTOR = 1.5
ZSCORE_THRESHOLD = 2
MIN_POINTS = 3
LABEL_CAP = 8  # name labels per violin
SCATTER_LABEL_CAP = 15  # name labels on the density vs depth scatter
LABEL_SIZE = 5  # pt, outlier name labels

TEXT, TEXT2, GRID, POINT, OUTLIER = "#191919", "#666666", "#e6e6e6", "#8a8a8a", "#dc3c3d"
DEPTH_COLOR = CATEGORIES["all"][1]
HEADER_COLOR = "#18263a"
RC = {
    "font.family": "DejaVu Sans",
    "font.size": 8.5,
    "axes.edgecolor": "#bdbdbd",
    "axes.labelcolor": TEXT,
    "xtick.color": TEXT2,
    "ytick.color": TEXT2,
}

A4 = (8.27, 11.69)
LEFT, RIGHT = 0.06, 0.94
CHARS_PER_PAGE_WIDTH = 145  # characters of 7.8 pt text that fit across the full A4 width
MONO_CHARS_PER_PAGE_WIDTH = 130  # same for 7.4 pt DejaVu Sans Mono (measured)
TEXT_LINE = 0.013           # one 7.8 pt line at linespacing 1.55, in figure height units (measured)
NOTE_LINE = 0.013
ROW_LINE = 0.016
VALUE_X = 0.20              # x of the values in the run description
DEPTH_NOTE_LINES = 6
DENSITY_NOTE_LINES = 3
FILTER_NOTE_LINES = 3
FILTER_COLOR = "#8c6bb1"


def read_depth(path: str, id_col: str, value_col: str) -> pd.Series:
    """
    Read a depth summary table as a series of depths indexed by sample or gene.

    Parameters
    ----------
    path : str
        Path to the tab-separated depth summary (`*.avgdepth_per_sample.tsv` or `*.avgdepth_per_gene.tsv`).
    id_col : str
        Column with the sample or gene ids, read as strings.
    value_col : str
        Column with the depth values.

    Returns
    -------
    pandas.Series
        Depth values (float) indexed by the string ids.
    """
    # only empty cells are missing: an id such as "NA" stays a string, an empty value becomes NaN
    df = pd.read_csv(path, sep="\t", dtype={id_col: str}, keep_default_na=False, na_values=[""])
    return pd.Series(df[value_col].astype(float).values, index=df[id_col].astype(str))


def read_samples(groups_json: str) -> list[str]:
    """
    Read the list of samples of the run from the groups JSON file.

    Parameters
    ----------
    groups_json : str
        Path to the groups JSON file (`all_groups.json`).

    Returns
    -------
    list of str
        Sample names of the `all_samples` group, as strings.
    """
    with open(groups_json) as f:
        return [str(s) for s in json.load(f)["all_samples"]]


def read_run_info(path: str) -> dict:
    """
    Read the run description written by the pipeline.

    Parameters
    ----------
    path : str
        Path to `run_info.json`.

    Returns
    -------
    dict
        Run description; see `run_description_rows` for the keys used.
    """
    with open(path) as f:
        return json.load(f)


def read_mutdensities(path: str) -> pd.DataFrame:
    """
    Read the mutation density table.

    Parameters
    ----------
    path : str
        Path to `all_mutdensities.tsv`.

    Returns
    -------
    pandas.DataFrame
        Mutation density table with `SAMPLE_ID` and `GENE` read as strings.
    """
    return pd.read_csv(
        path, sep="\t", dtype={"SAMPLE_ID": str, "GENE": str}, keep_default_na=False, na_values=[""]
    )



def read_filtering_counts(path: str) -> pd.DataFrame:
    """
    Read the counts of mutations before and after filtering from the filtering report.

    Parameters
    ----------
    path : str
        Path to `prepost.counts.tsv` (columns `LEVEL`, `KEY`, `PRE`, `POST`, `FILTERED`, `REMOVED_OTHER`,
        `NOT_COVERED`, `PROPORTION_REMOVED`; `LEVEL` is `cohort`, `sample` or `gene`).
    """
    return pd.read_csv(path, sep="\t", dtype={"LEVEL": str, "KEY": str}, keep_default_na=False, na_values=[""])


def read_hotspots_removed(path: str) -> pd.DataFrame:
    """
    Read the removed mutations at a hotspot from the filtering report.

    Parameters
    ----------
    path : str
        Path to `prepost.hotspots_removed.tsv` (columns `SAMPLE_ID`, `MUT_ID`, `HOTSPOT_NAME`, `STATUS`, ...).
    """
    ids = {"SAMPLE_ID": str, "MUT_ID": str, "HOTSPOT_NAME": str}
    return pd.read_csv(path, sep="\t", dtype=ids, keep_default_na=False, na_values=[""])

def iqr_outliers(values: pd.Series) -> pd.Series:
    """
    Flag values outside [Q1 - 1.5 x IQR, Q3 + 1.5 x IQR], on both sides.

    Parameters
    ----------
    values : pandas.Series
        Values to test.

    Returns
    -------
    pandas.Series
        Boolean flags on the same index as `values`; all False when there are fewer than `MIN_POINTS` values.
    """
    if len(values) < MIN_POINTS:
        return pd.Series(False, index=values.index)
    q1, q3 = values.quantile(0.25), values.quantile(0.75)
    iqr = q3 - q1
    return (values < q1 - IQR_FACTOR * iqr) | (values > q3 + IQR_FACTOR * iqr)


def density_panel(
    mutden: pd.DataFrame, region: str, mode: str, samples: list[str], genes: list[str] | None = None
) -> tuple[pd.Series, pd.Series, list[str]]:
    """
    Get the SNV mutation densities of one category and flag the outliers by the log10 z-score rule.

    Parameters
    ----------
    mutden : pandas.DataFrame
        Mutation density table (`all_mutdensities.tsv`).
    region : str
        Category of positions (`REGIONS` value), e.g. `"all"` or `"synonymous"`.
    mode : str
        `"per_sample"` (one value per sample, all genes) or `"per_gene"` (one value per gene, samples pooled).
    samples : list of str
        Samples of the run, used in `"per_sample"` mode.
    genes : list of str, optional
        If given, keep only these genes (used in `"per_gene"` mode to restrict to the panel genes).

    Returns
    -------
    values : pandas.Series
        Non-zero densities (per Mb) indexed by sample or gene.
    flags : pandas.Series
        Boolean outlier flags (`|zscore| > ZSCORE_THRESHOLD`) on the same index as `values`.
    zero_ids : list of str
        Samples or genes with density 0, left out of the rule (log10 of 0 is undefined) and of the plot.
    """
    id_col = "SAMPLE_ID" if mode == "per_sample" else "GENE"
    mutden = mutden.copy()
    mutden["SAMPLE_ID"] = mutden["SAMPLE_ID"].astype(str)
    rows = filter_mutdensities(mutdensity_df=mutden, region=[region], sample_name="all_samples", mode=mode, samples=samples)
    if genes is not None:
        rows = rows[rows["GENE"].isin(genes)]

    nonzero = rows[rows["MUTDENSITY_MB"] > 0]
    if len(nonzero) < MIN_POINTS or nonzero["MUTDENSITY_MB"].nunique() < 2:
        zero_ids = rows.loc[rows["MUTDENSITY_MB"] == 0, id_col].tolist()
        values = pd.Series(nonzero["MUTDENSITY_MB"].values, index=nonzero[id_col].values, dtype=float)
        return values, pd.Series(False, index=values.index), zero_ids

    zero_ids, scored = z_score_log10(rows, mode)
    values = pd.Series(scored["MUTDENSITY_MB"].values, index=scored[id_col].values, dtype=float)
    flags = pd.Series(scored["zscore"].abs().values > ZSCORE_THRESHOLD, index=values.index)
    return values, flags, zero_ids


def scatter_points(mutden: pd.DataFrame, samples: list[str]) -> pd.DataFrame:
    """
    Get the per-sample points of the mutation density vs depth scatter (category "all", SNVs).

    Parameters
    ----------
    mutden : pandas.DataFrame
        Mutation density table (`all_mutdensities.tsv`).
    samples : list of str
        Samples of the run.

    Returns
    -------
    pandas.DataFrame
        Columns `x` (sequenced Mb, `DEPTH / 1e6`) and `y` (`MUTDENSITY_MB`), indexed by sample.
    """
    df = mutden.copy()
    df["SAMPLE_ID"] = df["SAMPLE_ID"].astype(str)
    rows = filter_mutdensities(mutdensity_df=df, region=["all"], sample_name="", mode="per_sample", samples=samples)
    return pd.DataFrame(
        {"x": (rows["DEPTH"] / 1e6).values, "y": rows["MUTDENSITY_MB"].values},
        index=rows["SAMPLE_ID"].values,
    )



def removed_proportions(counts: pd.DataFrame, genes: list[str]) -> tuple[pd.Series, pd.Series]:
    """
    Get the % of mutations removed by filtering per sample and per panel gene.

    Mutations outside the consensus panel are not in `PRE`, so they count neither as before nor as removed.

    Parameters
    ----------
    counts : pandas.DataFrame
        Table from `read_filtering_counts`.
    genes : list of str
        Panel genes (from the per-gene depth table); other genes are left out.
    """
    percent = counts.assign(PERCENT=100 * counts["PROPORTION_REMOVED"]).dropna(subset=["PERCENT"])
    samples = percent[percent["LEVEL"] == "sample"]
    panel_genes = percent[(percent["LEVEL"] == "gene") & percent["KEY"].isin(genes)]
    return (
        pd.Series(samples["PERCENT"].values, index=samples["KEY"].values, dtype=float),
        pd.Series(panel_genes["PERCENT"].values, index=panel_genes["KEY"].values, dtype=float),
    )


def hotspot_mutations_per_sample(hotspots: pd.DataFrame, samples: list[str]) -> pd.Series:
    """
    Count the hotspot mutations removed in each sample, whatever the reason (a filter, outside the panel, other).

    Parameters
    ----------
    hotspots : pandas.DataFrame
        Table from `read_hotspots_removed`, one row per removed (sample, mutation).
    samples : list of str
        Samples of the run; samples without a removed hotspot mutation get 0, samples not in the list are left out.

    Returns
    -------
    pandas.Series
        Removed hotspot mutations, indexed by `samples`.
    """
    return hotspots["SAMPLE_ID"].value_counts().reindex(samples, fill_value=0).astype(int)


def removal_reasons(hotspots: pd.DataFrame) -> pd.Series:
    """
    Name why each removed hotspot mutation is removed: outside the panel, the first filter that removes it (the
    criteria are listed in the order they are applied), or no filter flag (removed otherwise).

    Parameters
    ----------
    hotspots : pandas.DataFrame
        Table from `read_hotspots_removed`.

    Returns
    -------
    pandas.Series
        One reason per row of `hotspots`.
    """
    first_criterion = hotspots["CRITERIA"].fillna("").str.split(",").str[0].to_numpy(dtype=object)
    reasons = np.select(
        [hotspots["STATUS"] == "not_covered", hotspots["STATUS"] == "removed_other"],
        ["outside the panel", "no filter flag"],
        default=first_criterion,
    )
    return pd.Series(reasons, index=hotspots.index)


def top_removed_hotspot_mutations(
    hotspots: pd.DataFrame, n_samples: int, n: int = 10
) -> list[tuple[str, str, str, str]]:
    """
    Get the hotspot mutations removed in the most samples, with the reason that removes each in most of its samples.

    Parameters
    ----------
    hotspots : pandas.DataFrame
        Table from `read_hotspots_removed`.
    n_samples : int
        Number of samples of the run, the denominator of the counts.
    n : int, optional
        Number of mutations to return.

    Returns
    -------
    list of tuple
        `(MUT_ID, HOTSPOT_NAME, main reason, "k / n_samples")`, most samples first, ties by `MUT_ID`.
    """
    calls = hotspots.assign(REASON=removal_reasons(hotspots))
    per_mutation = calls.groupby("MUT_ID").agg(HOTSPOT=("HOTSPOT_NAME", "first"), SAMPLES=("SAMPLE_ID", "nunique"))
    top = per_mutation.reset_index().sort_values(["SAMPLES", "MUT_ID"], ascending=[False, True], kind="stable")
    rows = []
    for mutation, hotspot, k in top.head(n).itertuples(index=False):
        # most common reason over the mutation's samples, ties by name
        reasons = calls.loc[calls["MUT_ID"] == mutation, "REASON"].value_counts().sort_index()
        rows.append((mutation, hotspot, reasons.idxmax(), f"{k} / {n_samples}"))
    return rows


def run_description_rows(run_info: dict, n_samples: int) -> list[tuple[str, list[str]]]:
    """
    Build the rows of section 1, which describe how the run was set up.

    Parameters
    ----------
    run_info : dict
        Run description from the pipeline: `pipeline_version`, `nextflow_version`, `profile` and `params`,
        of which `input`, `confidence_level`, `no_filter`, `mutation_depth_threshold`, `germline_threshold`,
        `gnomad_af_threshold`, `filter_criteria` and `filter_criteria_somatic` are used.
    n_samples : int
        Number of samples of the run.

    Returns
    -------
    list of tuple
        One `(label, paragraphs)` per row.
    """
    params = run_info["params"]
    if params["no_filter"]:
        thresholds = "FILTER tags only (no depth or VAF filter)"
    else:
        thresholds = (f"depth ≥ {params['mutation_depth_threshold']:g}  ·  "
                      f"somatic VAF ≤ {params['germline_threshold']:g}")
    tags = [c.removeprefix("notcontains ")
            for c in params["filter_criteria"] + params["filter_criteria_somatic"]]
    return [
        ("Pipeline", [f"deepCSA {run_info['pipeline_version']}  ·  Nextflow {run_info['nextflow_version']}  ·  "
                      f"profile: {run_info['profile']}"]),
        ("Input", [f"{Path(params['input']).name}  ·  {n_samples} samples"]),
        ("Mutations", [f"duplex confidence: {params['confidence_level']}  ·  {thresholds}  ·  "
                       f"gnomAD_SNP: gnomAD AF > {params['gnomad_af_threshold']:g}",
                       f"excluded FILTER tags: {', '.join(tags) or 'none'}"]),
    ]


def select_labels(
    values: pd.Series, flags: pd.Series, cap: int = LABEL_CAP, log: bool = False
) -> tuple[list[str], list[str]]:
    """
    Split the outliers into those that get a name label (the `cap` most extreme) and the rest.

    Parameters
    ----------
    values : pandas.Series
        Plotted values, indexed by sample or gene.
    flags : pandas.Series
        Boolean outlier flags on the same index as `values`.
    cap : int, optional
        Maximum number of labels.
    log : bool, optional
        Measure extremeness on log10 values (mutation density, whose outlier rule is on log10).

    Returns
    -------
    labelled : list of str
        Ids to label, most extreme first (largest distance to the median).
    unlabelled : list of str
        The other outlier ids, most extreme first.
    """
    centred = np.log10(values) if log else values
    distance = (centred - centred.median()).abs()[flags.values]
    ordered = [str(i) for i in distance.sort_values(ascending=False, kind="stable").index]
    return ordered[:cap], ordered[cap:]


def panel_notes(
    where: str, values: pd.Series, unlabelled: list[str] | None = None, zero_ids: list[str] | None = None
) -> list[str]:
    """
    Build the note lines drawn under a plot for one violin.

    Parameters
    ----------
    where : str
        Panel description used in the notes, e.g. "per sample, All".
    values : pandas.Series
        Plotted values of the violin.
    unlabelled : list of str, optional
        Outliers drawn without a name label.
    zero_ids : list of str, optional
        Ids with density 0, not drawn.

    Returns
    -------
    list of str
        Note lines, possibly empty.
    """
    notes = []
    if len(values) == 0:
        notes.append(f"No data ({where})")
    elif len(values) < MIN_POINTS:
        notes.append(f"Fewer than {MIN_POINTS} values ({where}): dots only, no outlier rule applied")
    if unlabelled:
        notes.append(f"Outliers not labelled: {', '.join(unlabelled)} ({where})")
    if zero_ids:
        notes.append(f"Density 0 (not shown): {', '.join(zero_ids)} ({where})")
    return notes


def style_axes(ax: Axes) -> None:
    """
    Apply the report axes style: no top/right spines, light horizontal grid behind the data.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        Axes to style.
    """
    ax.spines[["top", "right"]].set_visible(False)
    ax.yaxis.grid(True, color=GRID, linewidth=0.6)
    ax.set_axisbelow(True)


def draw_violins(
    ax: Axes,
    panels: list[tuple[str, pd.Series, pd.Series, str]],
    rng: np.random.Generator,
    ylabel: str = "",
    log_extremes: bool = False,
) -> list[list[str]]:
    """
    Draw one violin per panel with a narrow box, every value as a jittered dot, and red outliers.

    Each violin labels its `LABEL_CAP` most extreme outliers.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        Axes to draw on.
    panels : list of tuple
        One `(tick label, values, outlier flags, colour)` per violin.
    rng : numpy.random.Generator
        Generator for the horizontal jitter (seeded, so the PDF is reproducible).
    ylabel : str, optional
        Y-axis label.
    log_extremes : bool, optional
        Rank outliers for labelling on log10 values (see `select_labels`).

    Returns
    -------
    list of list of str
        Outliers left without a name label, per panel.
    """
    texts, unlabelled, dots_x, dots_y = [], [], [], []
    for i, (label, values, flags, color) in enumerate(panels):
        if len(values) == 0:
            ax.text(i, 0.5, "No data", transform=ax.get_xaxis_transform(), ha="center", color=TEXT2)
            unlabelled.append([])
            continue
        vals = values.values
        if len(vals) >= MIN_POINTS:
            if values.nunique() > 1:  # the violin's kernel density needs some spread
                parts = ax.violinplot(vals, positions=[i], widths=0.75, showextrema=False)
                for body in parts["bodies"]:
                    body.set_facecolor(color)
                    body.set_alpha(0.35)
                    body.set_edgecolor(color)
                    body.set_linewidth(1)
            ax.boxplot(vals, positions=[i], widths=0.12, showfliers=False, patch_artist=True,
                       boxprops=dict(facecolor="white", edgecolor=TEXT, linewidth=0.9),
                       medianprops=dict(color=TEXT, linewidth=1.4),
                       whiskerprops=dict(color=TEXT, linewidth=0.9), capprops=dict(linewidth=0))
        out = flags.values
        x = i + rng.uniform(-0.22, 0.22, len(vals))
        ax.scatter(x[~out], vals[~out], s=9, color=POINT, alpha=0.75, linewidths=0, zorder=3)
        ax.scatter(x[out], vals[out], s=30, color=OUTLIER, edgecolors="white", linewidths=0.8, zorder=4)
        dots_x += list(x)
        dots_y += list(vals)
        labelled, rest = select_labels(values, flags, log=log_extremes)
        positions = dict(zip(values.index.astype(str), zip(x, vals)))
        texts += [ax.text(*positions[name], name, color=OUTLIER, fontsize=LABEL_SIZE, weight="bold")
                  for name in labelled]
        unlabelled.append(rest)
    ax.set_xticks(range(len(panels)), [p[0] for p in panels])
    ax.set_xlim(-0.6, len(panels) - 0.4)
    ax.set_ylabel(ylabel)
    style_axes(ax)
    place_labels(ax, texts, dots_x, dots_y)
    return unlabelled


def place_labels(ax: Axes, texts: list, dots_x: list[float], dots_y: list[float]) -> None:
    """
    Move outlier labels off the dots and off each other, with a thin red line back to their dot when moved far.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        Axes holding the labels.
    texts : list of matplotlib.text.Text
        Labels, each created at the position of its dot.
    dots_x, dots_y : list of float
        Positions of every dot drawn on the axes, which labels should not cover.
    """
    if not texts:
        return
    state = np.random.get_state()
    np.random.seed(0)
    with contextlib.redirect_stdout(io.StringIO()):
        adjust_text(texts, x=dots_x, y=dots_y, ax=ax, only_move={"text": "xy", "static": "xy", "explode": "xy"},
                    expand=(1.2, 1.4), iter_lim=200,
                    arrowprops=dict(arrowstyle="-", color=OUTLIER, linewidth=0.5))
    np.random.set_state(state)


def wrap(lines: list[str], width: float) -> list[str]:
    """
    Wrap text lines to a width given as a fraction of the page width; bullet lines get a hanging indent.

    Parameters
    ----------
    lines : list of str
        Text lines (paragraphs).
    width : float
        Available width, as a fraction of the page width.

    Returns
    -------
    list of str
        Wrapped lines.
    """
    chars = int(width * CHARS_PER_PAGE_WIDTH)
    wrapped = []
    for line in lines:
        wrapped += textwrap.wrap(line, chars, subsequent_indent="  " if line.startswith("•") else "") or [""]
    return wrapped


def draw_source(fig: Figure, x: float, top: float, width: float, source: str, label: str = "Source:") -> float:
    """
    Draw a "Source:" line in black, the label in bold and the published path(s) in monospace.

    Parameters
    ----------
    fig : matplotlib.figure.Figure
        Page to draw on.
    x : float
        Left edge, in figure units.
    top : float
        Top edge, in figure units.
    width : float
        Available width, in figure units.
    source : str
        Published path(s) holding the numbers.
    label : str, optional
        Bold label before the path(s).

    Returns
    -------
    float
        Bottom edge of the line(s), in figure units.
    """
    label = fig.text(x, top, label, fontsize=7.8, weight="bold", color="black", va="top")
    label_width = label.get_window_extent(renderer=fig.canvas.get_renderer()).width / fig.bbox.width
    x_path = x + label_width + 0.006
    y = top
    # paths are only broken at spaces: a slightly long line reads better than a path cut in two
    chars = int((x + width - x_path) * MONO_CHARS_PER_PAGE_WIDTH)
    for line in textwrap.wrap(source, chars, break_long_words=False, break_on_hyphens=False):
        fig.text(x_path, y, line, fontsize=7.4, family="DejaVu Sans Mono", color="black", va="top")
        y -= TEXT_LINE
    return y


def draw_text_block(
    fig: Figure, x: float, top: float, width: float, title: str, lines: list[str], source: str | None = None
) -> float:
    """
    Draw an explanation block: a bold title, wrapped plain text below it and an optional source line.

    Parameters
    ----------
    fig : matplotlib.figure.Figure
        Page to draw on.
    x : float
        Left edge, in figure units.
    top : float
        Top edge, in figure units.
    width : float
        Available width, in figure units.
    title : str
        Block title.
    lines : list of str
        Paragraphs of the block.
    source : str, optional
        Published path(s) holding the numbers, drawn with `draw_source` after the text.

    Returns
    -------
    float
        Bottom edge of the block, in figure units.
    """
    wrapped = wrap(lines, width)
    fig.text(x, top, title, fontsize=9, weight="bold", color=TEXT, va="top")
    fig.text(x, top - 0.02, "\n".join(wrapped), fontsize=7.8, color=TEXT, va="top", linespacing=1.55)
    bottom = top - 0.02 - TEXT_LINE * len(wrapped)
    if source:
        bottom = draw_source(fig, x, bottom, width, source)
    return bottom


def draw_notes(
    fig: Figure, top: float, notes: list[str], max_lines: int | None = None, source: str = ""
) -> float:
    """
    Draw note lines under a plot row: zero densities and unlabelled outliers in red, the rest in grey.

    Parameters
    ----------
    fig : matplotlib.figure.Figure
        Page to draw on.
    top : float
        Top of the first line, in figure units.
    notes : list of str
        Note lines.
    max_lines : int, optional
        Maximum number of wrapped lines to draw. When the notes need more, the first `max_lines - 1` lines are
        drawn and a last line "… truncated: full list in <source>" says where the rest is.
    source : str, optional
        Published file named in the truncation line.

    Returns
    -------
    float
        Bottom of the last line, in figure units.
    """
    lines = []
    for note in notes:
        color = OUTLIER if note.startswith(("Outliers not labelled", "Density 0")) else TEXT2
        lines += [(line, color) for line in wrap([note], RIGHT - LEFT)]
    if max_lines is not None and len(lines) > max_lines:
        lines = lines[: max_lines - 1] + [(f"… truncated: full list in {source}", OUTLIER)]
    y = top
    for line, color in lines:
        fig.text(LEFT, y, line, fontsize=7.6, color=color, va="top")
        y -= NOTE_LINE
    return y


def draw_legend(fig: Figure, y: float) -> None:
    """
    Draw the dot legend line under a plot row.

    Parameters
    ----------
    fig : matplotlib.figure.Figure
        Page to draw on.
    y : float
        Vertical centre of the line, in figure units.
    """
    fig.text(LEFT, y, "●", color=POINT, fontsize=9, va="center")
    fig.text(LEFT + 0.015, y, "sample / gene", fontsize=7.6, color=TEXT2, va="center")
    fig.text(0.18, y, "●", color=OUTLIER, fontsize=9, va="center")
    fig.text(0.195, y, "outlier (labelled)", fontsize=7.6, color=TEXT2, va="center")


def new_page(run_info: dict, title: str, page: int, n_pages: int) -> Figure:
    """
    Create an A4 page with the header band, the first section title and the footer.

    Parameters
    ----------
    run_info : dict
        Run description; its `pipeline_version` goes in the header and footer, its `run_date` in the header.
    title : str
        Title of the first section on the page.
    page : int
        Page number.
    n_pages : int
        Total number of pages.

    Returns
    -------
    matplotlib.figure.Figure
        The new page.
    """
    fig = plt.figure(figsize=A4)
    fig.add_artist(Rectangle((0, 0.955), 1, 0.045, transform=fig.transFigure,
                             facecolor=HEADER_COLOR, edgecolor="none"))
    fig.text(LEFT, 0.972, "deepCSA  ·  Summary QC", color="white", fontsize=13, weight="bold", va="center")
    version = run_info["pipeline_version"]
    fig.text(RIGHT, 0.972, f"{version}  ·  {run_info['run_date']}", color="#dfe6ee", fontsize=8.5,
             va="center", ha="right")
    fig.text(LEFT, 0.925, title, fontsize=14, weight="bold", color=TEXT)
    fig.text(LEFT, 0.02, f"deepCSA summary QC — {version}", fontsize=7, color=TEXT2)
    fig.text(RIGHT, 0.02, f"Page {page} of {n_pages}", fontsize=7, color=TEXT2, ha="right")
    return fig


def draw_run_description(fig: Figure, rows: list[tuple[str, list[str]]], top: float) -> float:
    """
    Draw section 1: one bold label per row and its wrapped value text.

    Parameters
    ----------
    fig : matplotlib.figure.Figure
        Page to draw on.
    rows : list of tuple
        `(label, paragraphs)` rows from `run_description_rows`.
    top : float
        Top of the first row, in figure units.

    Returns
    -------
    float
        Bottom of the separator line under the section, in figure units.
    """
    y = top
    for label, paragraphs in rows:
        fig.text(LEFT, y, label, fontsize=8, weight="bold", color=TEXT, va="top")
        for line in wrap(paragraphs, RIGHT - VALUE_X):
            fig.text(VALUE_X, y, line, fontsize=7.8, color=TEXT, va="top")
            y -= ROW_LINE
        y -= 0.004
    fig.add_artist(Line2D([LEFT, RIGHT], [y, y], transform=fig.transFigure, color=GRID, linewidth=1))
    return y


def draw_depth_section(
    fig: Figure,
    top: float,
    depth_sample: pd.Series,
    depth_gene: pd.Series,
    sources: tuple[str, str],
    rng: np.random.Generator,
) -> tuple[list[str], float]:
    """
    Draw section 2 (depth): per-sample and per-gene depth plots, notes and explanation.

    Parameters
    ----------
    fig : matplotlib.figure.Figure
        Page to draw on.
    top : float
        Baseline of the section title, in figure units.
    depth_sample : pandas.Series
        Mean depth per sample.
    depth_gene : pandas.Series
        Mean depth per gene.
    sources : tuple of str
        Published paths of the per-sample and per-gene depth files.
    rng : numpy.random.Generator
        Generator for the jitter.

    Returns
    -------
    notes : list of str
        Note lines under the plots.
    bottom : float
        Bottom of the last drawn text, in figure units.
    """
    fig.text(LEFT, top, "2  Depth", fontsize=14, weight="bold", color=TEXT)
    fig.text(LEFT, top - 0.02, "Mean depth on exons of the consensus panel (exons_cons)", fontsize=8.5, color=TEXT2)
    notes = []
    for x, title, label, values, where in [
        (0.11, "Per sample", "Samples", depth_sample, "per sample"),
        (0.58, "Per gene", "Genes", depth_gene, "per gene"),
    ]:
        ax = fig.add_axes([x, top - 0.32, 0.36, 0.26])
        ax.set_title(title, fontsize=10, weight="bold", loc="left")
        flags = iqr_outliers(values)
        (unlabelled,) = draw_violins(ax, [(label, values, flags, DEPTH_COLOR)], rng, ylabel="Mean depth")
        notes += panel_notes(where, values, unlabelled)
    draw_legend(fig, top - 0.355)
    y = draw_notes(fig, top - 0.375, notes, max_lines=DEPTH_NOTE_LINES, source=sources[0])
    bottom = draw_text_block(fig, LEFT, y - 0.01, RIGHT - LEFT, "What this shows and what to look for", [
        "Per sample: mean depth of each sample over all exonic positions of the consensus panel. ",
        "Per gene: mean depth of each gene, averaged over samples.\n\n",
        "Outliers: below Q1 - 1.5×IQR or above Q3 + 1.5×IQR of the plotted values.\n\n",
        "• A low-depth sample may have fewer mutations: its density might be noisier and less reliable. Check qc/metrics_vs_depth.",
        "• A low-depth gene has fewer sequenced bases: its density and selection values are less precise, and omega "
        "may be missing when it has no mutations.",
    ], source=f"{sources[0]}, {sources[1]}")
    return notes, bottom


def draw_scatter_page(
    fig: Figure, mutden: pd.DataFrame, samples: list[str], all_values: pd.Series, all_flags: pd.Series
) -> list[str]:
    """
    Draw section 4 (mutation density vs depth) on the third page.

    Parameters
    ----------
    fig : matplotlib.figure.Figure
        Page to draw on.
    mutden : pandas.DataFrame
        Mutation density table (`all_mutdensities.tsv`).
    samples : list of str
        Samples of the run.
    all_values, all_flags : pandas.Series
        Per-sample densities of category "all" and their outlier flags, from `density_panel`.

    Returns
    -------
    list of str
        Note lines (only when there is no data).
    """
    source = f"{MUTDENSITY_DIR}/all_mutdensities.tsv"
    notes = []
    ax = fig.add_axes([0.10, 0.50, RIGHT - 0.10, 0.38])
    pts = scatter_points(mutden, samples)
    out = pts.index.isin(all_flags[all_flags].index)
    ax.scatter(pts.x[~out], pts.y[~out], s=14, color=POINT, alpha=0.8, linewidths=0)
    ax.scatter(pts.x[out], pts.y[out], s=32, color=OUTLIER, edgecolors="white", linewidths=0.8)
    labelled, _ = select_labels(all_values, all_flags, cap=SCATTER_LABEL_CAP, log=True)
    texts = [ax.text(pts.loc[n, "x"], pts.loc[n, "y"], n, color=OUTLIER, fontsize=LABEL_SIZE, weight="bold")
             for n in labelled if n in pts.index]
    place_labels(ax, texts, list(pts.x), list(pts.y))
    if pts.empty:
        ax.text(0.5, 0.5, "No data", transform=ax.transAxes, ha="center", color=TEXT2)
        notes.append("No data (mutation density vs depth)")
    ax.set_xlabel("Sequenced bases (Mb)")
    ax.set_ylabel("Mutation density, All (per Mb)")
    style_axes(ax)
    draw_text_block(fig, LEFT, 0.44, RIGHT - LEFT, "How to read it", [
        "One dot per sample.",
        "Flat cloud: density does not depend on depth (good).",
        "Trend up or down: density is confounded by depth; compare samples of similar depth "
        "(see qc/metrics_vs_depth).",
        "Wider spread at low depth: expected, fewer sequenced bases give noisier densities.",
        "Red: outlier in 'All' mutation density (section 3).",
    ], source=source)
    return notes


def draw_density_page(
    fig: Figure, mutden: pd.DataFrame, samples: list[str], genes: list[str], rng: np.random.Generator
) -> list[str]:
    """
    Draw section 3 (mutation density) on the second page.

    Parameters
    ----------
    fig : matplotlib.figure.Figure
        Page to draw on.
    mutden : pandas.DataFrame
        Mutation density table (`all_mutdensities.tsv`).
    samples : list of str
        Samples of the run.
    genes : list of str
        Panel genes (from the per-gene depth table); the per-gene panel is restricted to them.
    rng : numpy.random.Generator
        Generator for the jitter.

    Returns
    -------
    list of str
        Note lines under the plots.
    """
    source = f"{MUTDENSITY_DIR}/all_mutdensities.tsv"
    fig.text(LEFT, 0.905, "SNVs per Mb sequenced on the consensus panel  ·  colours = mutation category",
             fontsize=8.5, color=TEXT2)
    notes = []
    for rect, title, mode, regions, panel_genes, where in [
        ([0.10, 0.56, RIGHT - 0.10, 0.31], "Per sample", "per_sample", list(CATEGORIES), None, "per sample"),
        ([0.10, 0.145, 0.36, 0.27], "Per gene (samples pooled)", "per_gene", GENE_REGIONS, genes, "per gene"),
    ]:
        ax = fig.add_axes(rect)
        ax.set_title(title, fontsize=10, weight="bold", loc="left")
        panels, zeros = [], []
        for region in regions:
            label, color = CATEGORIES[region]
            values, flags, zero_ids = density_panel(mutden, region, mode, samples, panel_genes)
            tick = label.replace("-", "-\n", 1) if "affecting" in label else label
            panels.append((tick, values, flags, color))
            zeros.append(zero_ids)
        unlabelled = draw_violins(ax, panels, rng, ylabel="Mutations per Mb", log_extremes=True)
        for region, (_, values, _, _), rest, zero_ids in zip(regions, panels, unlabelled, zeros):
            notes += panel_notes(f"{where}, {CATEGORIES[region][0]}", values, rest, zero_ids)
    draw_legend(fig, 0.51)
    draw_notes(fig, 0.492, notes, max_lines=DENSITY_NOTE_LINES, source=source)
    draw_text_block(fig, 0.52, 0.44, RIGHT - 0.52,
                    "What this shows and what to look for", [
        "Mutation density = distinct SNVs / sequenced bases × 10⁶, per category of positions "
        "(all, protein-affecting, non-protein-affecting, synonymous).",
        "Outlier rule: |z-score of log10 density| > 2 within each category. For synonymous and non-protein-affecting "
        "these are the flags in qc/mutdensityqc/compiled_all_flagged_cases.all_samples.tsv.",
        "• High sample: may be hypermutated or contaminated (check qc/contamination, if run). Low sample: may be "
        "under-sequenced or have failed somatic calling (check qc/metrics_vs_depth).",
        "• High gene (synonymous or non-protein-affecting): usually a hypermutable or artefact-prone region, "
        "e.g. a promoter. Low gene: can inflate dN/dS. Read the selection results of either with care.",
    ], source=f"{source} (MUTTYPES = SNV)")
    return notes


def draw_filtering_page(
    fig: Figure, counts: pd.DataFrame, hotspots: pd.DataFrame | None, genes: list[str], rng: np.random.Generator
) -> list[str]:
    """
    Draw the mutation filtering section on the last page: % of mutations removed per sample and per panel gene, then
    the hotspot mutations removed per sample and the hotspot mutations removed in most samples.

    Parameters
    ----------
    fig : matplotlib.figure.Figure
        Page to draw on.
    counts : pandas.DataFrame
        Table from `read_filtering_counts`; its `sample` rows give the samples.
    hotspots : pandas.DataFrame or None
        Table from `read_hotspots_removed`, or None when hotspots were not annotated.
    genes : list of str
        Panel genes (from the per-gene depth table); the per-gene violin is restricted to them.
    rng : numpy.random.Generator
        Generator for the jitter.
    """
    source = f"{FILTERING_DIR}/prepost.counts.tsv"
    fig.text(LEFT, 0.905, "Mutations removed by filtering (FILTER tags, depth and somatic VAF cuts), on the consensus "
             "panel", fontsize=8.5, color=TEXT2)
    notes = []
    per_sample, per_gene = removed_proportions(counts, genes)
    for x, title, label, values, where in [
        (0.11, "Per sample", "Samples", per_sample, "per sample"),
        (0.58, "Per panel gene (samples pooled)", "Genes", per_gene, "per gene"),
    ]:
        ax = fig.add_axes([x, 0.70, 0.36, 0.17])
        ax.set_title(title, fontsize=10, weight="bold", loc="left")
        (unlabelled,) = draw_violins(ax, [(label, values, iqr_outliers(values), FILTER_COLOR)], rng,
                                     ylabel="% of mutations removed")
        ax.set_ylim(0, 100)
        notes += panel_notes(f"{where}, % removed", values, unlabelled)
    draw_legend(fig, 0.672)
    y = draw_notes(fig, 0.655, notes, max_lines=FILTER_NOTE_LINES, source=source)
    y = draw_text_block(fig, LEFT, y - 0.01, RIGHT - LEFT, "What this shows and what to look for", [
        "% removed = mutations removed by filtering / mutations before filtering, counting each (sample, mutation) once. "
        "Mutations outside the consensus panel are left out of both. Per gene: panel genes only.",
        "Outliers: below Q1 - 1.5×IQR or above Q3 + 1.5×IQR of the plotted values.",
    ], source=source)

    top = y - 0.05
    if hotspots is None:
        note = "Hotspots were not annotated in this run (`--hotspots_annotation`)."
        fig.text(LEFT, top, note, fontsize=9, color=TEXT, va="top")
        return notes + [note]

    samples = counts.loc[counts["LEVEL"] == "sample", "KEY"].tolist()
    fig.text(LEFT, top, "Hotspot mutations (--hotspots_definition_file) with a call removed", fontsize=8.5,
             color=TEXT2, va="top")
    ax = fig.add_axes([0.11, top - 0.255, 0.16, 0.20])
    ax.set_title("Per sample", fontsize=10, weight="bold", loc="left")
    per_sample_removed = hotspot_mutations_per_sample(hotspots, samples)
    (unlabelled,) = draw_violins(ax, [("Samples", per_sample_removed, iqr_outliers(per_sample_removed), FILTER_COLOR)],
                                 rng, ylabel="Hotspot mutations removed")
    ax.set_ylim(0, max(1, per_sample_removed.max()) * 1.08)  # counts: from 0, at least 0 to 1
    ax.yaxis.set_major_locator(MaxNLocator(integer=True))
    hotspot_notes = panel_notes("hotspot mutations removed per sample", per_sample_removed, unlabelled)

    # table of the hotspot mutations removed in most samples, right of the violin
    x_table, table_top = 0.36, top - 0.035
    fig.text(x_table, table_top, "Most common mutations in hotspots removed", fontsize=9, weight="bold", color=TEXT,
             va="top")
    rows = top_removed_hotspot_mutations(hotspots, len(samples))
    row_y = table_top - 0.03
    if rows:
        headers = ["Mutation", "Hotspot", "Main reason", "Removed in"]
        cells = [[mutation if len(mutation) <= 22 else mutation[:21] + "…", hotspot, reason, fraction]
                 for mutation, hotspot, reason, fraction in rows]
        ys = [row_y - ROW_LINE * (i + 1) for i in range(len(cells))]
        renderer = fig.canvas.get_renderer()
        # columns placed left to right, each as wide as its widest cell; the counts are right-aligned on RIGHT
        x = x_table
        for column, header in enumerate(headers[:-1]):
            texts = [fig.text(x, row_y, header, fontsize=6.8, weight="bold", color=TEXT, va="top")]
            texts += [fig.text(x, y, cell[column], fontsize=6.4, color=TEXT, va="top") for y, cell in zip(ys, cells)]
            x += max(t.get_window_extent(renderer=renderer).width for t in texts) / fig.bbox.width + 0.01
        fig.text(RIGHT, row_y, headers[-1], fontsize=6.8, weight="bold", color=TEXT, va="top", ha="right")
        for y, cell in zip(ys, cells):
            fig.text(RIGHT, y, cell[-1], fontsize=6.4, color=TEXT, va="top", ha="right")
        fig.add_artist(Line2D([x_table, RIGHT], [row_y - ROW_LINE + 0.003] * 2, transform=fig.transFigure,
                              color=GRID, linewidth=1))
        row_y = ys[-1] - ROW_LINE
        reason_note = ("Main reason: what removes the mutation in most of its samples: outside the panel, the first "
                       "filter that flags it (in the order they are applied), or no filter flag (removed otherwise).")
        # wrap counts 7.8 pt characters: 6.4 pt text fits 7.8 / 6.4 times as many
        for line in wrap([reason_note], (RIGHT - x_table) * 7.8 / 6.4):
            fig.text(x_table, row_y, line, fontsize=6.4, color=TEXT2, va="top")
            row_y -= NOTE_LINE
    else:
        note = "No hotspot mutations were removed."
        fig.text(x_table, row_y, note, fontsize=8, color=TEXT, va="top")
        hotspot_notes.append(note)

    draw_legend(fig, top - 0.302)
    y = draw_notes(fig, top - 0.319, [n for n in hotspot_notes if n != "No hotspot mutations were removed."],
                   max_lines=2, source=f"{FILTERING_DIR}/prepost.hotspots_removed.tsv")
    draw_source(fig, LEFT, min(y, row_y) - 0.01, RIGHT - LEFT, f"{FILTERING_DIR}/prepost.hotspots_removed.tsv", label="More detail:")
    return notes + hotspot_notes


def build_report(
    depth_sample: pd.Series,
    depth_gene: pd.Series,
    samples: list[str],
    mutden: pd.DataFrame | None,
    filtering_counts: pd.DataFrame,
    hotspots: pd.DataFrame | None,
    run_info: dict,
    output: str,
    depth_prefix: str = "all_samples.exons_cons",
) -> dict:
    """
    Write the summary QC PDF: run description and depth QC on page 1; when mutation density was computed,
    mutation density on page 2 and mutation density vs depth on page 3; mutation filtering on the last page.

    Parameters
    ----------
    depth_sample : pandas.Series
        Mean depth per sample (`avg_depth_sample`), indexed by sample.
    depth_gene : pandas.Series
        Mean depth per gene (`MEAN_GENE_DEPTH`), indexed by gene.
    samples : list of str
        Samples of the run (`all_samples` group).
    mutden : pandas.DataFrame or None
        Mutation density table, or None when mutation density was not computed.
    filtering_counts : pandas.DataFrame
        Counts table of the filtering report (`read_filtering_counts`).
    hotspots : pandas.DataFrame or None
        Removed hotspot mutations of the filtering report (`read_hotspots_removed`), or None when hotspots were not
        annotated.
    run_info : dict
        Run description from the pipeline (see `run_description_rows`).
    output : str
        Output PDF path.
    depth_prefix : str, optional
        Prefix of the published depth summary files, used to name them in the text.

    Returns
    -------
    dict
        `{"pages": int, "notes": list of str}`: number of pages written and every note line drawn under a plot.
    """
    rng = np.random.default_rng(0)
    n_pages = 2 if mutden is None else 4
    depth_sources = (
        f"{DEPTH_SUMMARY_DIR}/{depth_prefix}.avgdepth_per_sample.tsv",
        f"{DEPTH_SUMMARY_DIR}/{depth_prefix}.avgdepth_per_gene.tsv",
    )
    # no CreationDate, so the same inputs give the same file
    with plt.rc_context(RC), PdfPages(output, metadata={"CreationDate": None}) as pdf:
        fig = new_page(run_info, "1  Run description", 1, n_pages)
        y = draw_run_description(fig, run_description_rows(run_info, len(samples)), 0.893)
        notes, bottom = draw_depth_section(fig, y - 0.035, depth_sample, depth_gene, depth_sources, rng)
        if mutden is None:
            note = "Mutation density was not computed in this run (enable `--mutationdensity` or `--omega`)."
            fig.text(LEFT, bottom - 0.03, note, fontsize=9, color=TEXT, va="top")
            notes.append(note)
        pdf.savefig(fig)
        plt.close(fig)

        if mutden is not None:
            fig = new_page(run_info, "3  Mutation density", 2, n_pages)
            notes += draw_density_page(fig, mutden, samples, list(depth_gene.index), rng)
            pdf.savefig(fig)
            plt.close(fig)

            fig = new_page(run_info, "4  Mutation density vs depth", 3, n_pages)
            all_values, all_flags, _ = density_panel(mutden, "all", "per_sample", samples)
            notes += draw_scatter_page(fig, mutden, samples, all_values, all_flags)
            pdf.savefig(fig)
            plt.close(fig)

        section = 3 if mutden is None else 5
        fig = new_page(run_info, f"{section}  Mutation filtering", n_pages, n_pages)
        notes += draw_filtering_page(fig, filtering_counts, hotspots, list(depth_gene.index), rng)
        pdf.savefig(fig)
        plt.close(fig)
    return {"pages": n_pages, "notes": notes}


@click.command()
@click.option("--depth-per-sample", required=True, type=click.Path(exists=True),
              help="Depth summary per sample (<prefix>.avgdepth_per_sample.tsv)")
@click.option("--depth-per-gene", required=True, type=click.Path(exists=True),
              help="Depth summary per gene (<prefix>.avgdepth_per_gene.tsv)")
@click.option("--mutdensities", required=False, default=None, type=click.Path(exists=True),
              help="all_mutdensities.tsv; omit it when mutation density was not computed")
@click.option("--groups", required=True, type=click.Path(exists=True),
              help="Groups JSON file; its all_samples key gives the sample list")
@click.option("--filtering-counts", required=True, type=click.Path(exists=True),
              help="prepost.counts.tsv from the filtering report")
@click.option("--hotspots-removed", required=False, default=None, type=click.Path(exists=True),
              help="prepost.hotspots_removed.tsv; omit it when hotspots were not annotated")
@click.option("--run-info", required=True, type=click.Path(exists=True),
              help="Run description JSON written by the pipeline")
@click.option("--output", default="summary_QC.pdf", show_default=True, type=click.Path(), help="Output PDF path")
def main(
    depth_per_sample: str,
    depth_per_gene: str,
    mutdensities: str | None,
    groups: str,
    filtering_counts: str,
    hotspots_removed: str | None,
    run_info: str,
    output: str,
) -> None:
    """
    CLI wrapper for build_report.
    """
    build_report(
        read_depth(depth_per_sample, "SAMPLE_ID", "avg_depth_sample"),
        read_depth(depth_per_gene, "GENE", "MEAN_GENE_DEPTH"),
        read_samples(groups),
        read_mutdensities(mutdensities) if mutdensities else None,
        read_filtering_counts(filtering_counts),
        read_hotspots_removed(hotspots_removed) if hotspots_removed else None,
        read_run_info(run_info),
        output,
        depth_prefix=Path(depth_per_sample).name.removesuffix(".avgdepth_per_sample.tsv"),
    )


if __name__ == "__main__":
    main()
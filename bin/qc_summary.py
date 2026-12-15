#!/usr/bin/env python

"""
Generate QC summary plots for a deepCSA run.

This summary QC includes as of now:
-   Depth distribution of all samples and genes, with outliers highlighted.
-   Mutation density distribution of all samples and genes, with outliers highlighted.
-   Scatter plot of mutation density vs depth for all samples

Command-line Arguments
----------------------
depth-per-sample : str
    Path to the ``<prefix>.avgdepth_per_sample.tsv`` depth summary (columns ``SAMPLE_ID``, ``avg_depth_sample``).
depth-per-gene : str
    Path to the ``<prefix>.avgdepth_per_gene.tsv`` depth summary (columns ``GENE``, ``MEAN_GENE_DEPTH``).
mutdensities : str, optional
    Path to ``all_mutdensities.tsv``. Omit it when mutation density was not computed: the report then has one page.
groups : str
    Path to the groups JSON file; its ``all_samples`` key gives the sample list.
run-name : str
    Run name shown in the header and footer of every page.
run-date : str
    Run date shown in the header of every page.
output : str
    Output PDF path (default: ``summary_QC.pdf``).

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
from matplotlib.ticker import FuncFormatter

from mutation_densities_qc import filter_mutdensities, z_score_log10 

# Published folders, relative to the run outdir.
DEPTH_SUMMARY_DIR = "depths/summary"  # conf/results_outputs.config, DEPTHSSUMMARY
MUTDENSITY_DIR = "mutdensity"         # workflows/deepcsa.nf, collectFile storeDir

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
LABEL_CAP = 15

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
TEXT_LINE = 0.013           # one 7.8 pt line at linespacing 1.55, in figure height units (measured)
NOTE_LINE = 0.013
DENSITY_NOTE_LINES = 4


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
    df = pd.read_csv(path, sep="\t", dtype={id_col: str}, keep_default_na=False)
    return pd.Series(df[value_col].astype(float).values, index=df[id_col].astype(str))


def read_samples(groups_json: str) -> list[str]:
    """
    Read the list of samples of the run from the groups JSON file.

    Parameters
    ----------
    groups_json : str
        Path to the groups JSON file (``all_groups.json``).

    Returns
    -------
    list of str
        Sample names of the ``all_samples`` group, as strings.
    """
    with open(groups_json) as f:
        return [str(s) for s in json.load(f)["all_samples"]]


def read_mutdensities(path: str) -> pd.DataFrame:
    """
    Read the mutation density table.

    Parameters
    ----------
    path : str
        Path to ``all_mutdensities.tsv``.

    Returns
    -------
    pandas.DataFrame
        Mutation density table with ``SAMPLE_ID`` and ``GENE`` read as strings.
    """
    return pd.read_csv(
        path, sep="\t", dtype={"SAMPLE_ID": str, "GENE": str}, keep_default_na=False
    )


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
        Boolean flags on the same index as ``values``; all False when there are fewer than ``MIN_POINTS`` values.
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
        Mutation density table (``all_mutdensities.tsv``).
    region : str
        Category of positions (``REGIONS`` value), e.g. ``"all"`` or ``"synonymous"``.
    mode : str
        ``"per_sample"`` (one value per sample, all genes) or ``"per_gene"`` (one value per gene, samples pooled).
    samples : list of str
        Samples of the run, used in ``"per_sample"`` mode.
    genes : list of str, optional
        If given, keep only these genes (used in ``"per_gene"`` mode to restrict to the panel genes).

    Returns
    -------
    values : pandas.Series
        Non-zero densities (per Mb) indexed by sample or gene.
    flags : pandas.Series
        Boolean outlier flags (``|zscore| > ZSCORE_THRESHOLD``) on the same index as ``values``.
    zero_ids : list of str
        Samples or genes with density 0, which cannot be drawn on a log axis.
    """
    id_col = "SAMPLE_ID" if mode == "per_sample" else "GENE"
    mutden = mutden.copy()
    mutden["SAMPLE_ID"] = mutden["SAMPLE_ID"].astype(str)
    rows = filter_mutdensities(mutden, region, "all_samples", mode, samples)
    if genes is not None:
        rows = rows[rows["GENE"].isin(genes)]

    nonzero = rows[rows["MUTDENSITY_MB"] > 0]
    if len(nonzero) < MIN_POINTS or nonzero["MUTDENSITY_MB"].nunique() < 2:
        # scipy's zscore is undefined (too few points) or degenerate (zero variance,
        # warns); neither can have outliers, so skip it rather than leak NaNs/warnings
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
        Mutation density table (``all_mutdensities.tsv``).
    samples : list of str
        Samples of the run.

    Returns
    -------
    pandas.DataFrame
        Columns ``x`` (sequenced Mb, ``DEPTH / 1e6``) and ``y`` (``MUTDENSITY_MB``), indexed by sample.
    """
    df = mutden.copy()
    df["SAMPLE_ID"] = df["SAMPLE_ID"].astype(str)
    rows = filter_mutdensities(df, "all", "all_samples", "per_sample", samples)
    return pd.DataFrame(
        {"x": (rows["DEPTH"] / 1e6).values, "y": rows["MUTDENSITY_MB"].values},
        index=rows["SAMPLE_ID"].values,
    )


def select_labels(
    values: pd.Series, flags: pd.Series, cap: int = LABEL_CAP, log: bool = False
) -> tuple[list[str], int]:
    """
    Choose which outliers get a name label: the most extreme first, at most ``cap``.

    Parameters
    ----------
    values : pandas.Series
        Plotted values, indexed by sample or gene.
    flags : pandas.Series
        Boolean outlier flags on the same index as ``values``.
    cap : int, optional
        Maximum number of labels.
    log : bool, optional
        Measure extremeness on log10 values (for mutation density panels).

    Returns
    -------
    labels : list of str
        Ids to label, sorted by decreasing distance to the median.
    n_extra : int
        Number of flagged ids left without a label.
    """
    centred = np.log10(values) if log else values
    distance = (centred - centred.median()).abs()[flags.values]
    ordered = distance.sort_values(ascending=False, kind="stable")
    return [str(i) for i in ordered.index[:cap]], max(len(ordered) - cap, 0)


def panel_notes(
    where: str, values: pd.Series, n_extra: int, source: str, zero_ids: list[str] | None = None
) -> list[str]:
    """
    Build the note lines drawn under a plot for one violin.

    Parameters
    ----------
    where : str
        Panel description used in the notes, e.g. "per sample, All".
    values : pandas.Series
        Plotted values of the violin.
    n_extra : int
        Number of outliers left without a label.
    source : str
        Published file that holds the numbers.
    zero_ids : list of str, optional
        Ids with density 0, not drawn on the log axis.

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
    if zero_ids:
        notes.append(f"Density 0 (not shown): {', '.join(zero_ids)} ({where})")
    if n_extra:
        notes.append(f"+ {n_extra} more outliers ({where}): see {source}")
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


def set_log_ticks(ax: Axes) -> None:
    """
    Label a y axis that holds log10 values with ticks in real units (1, 2, 5, 10, ...).

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        Axes whose y values are log10-transformed.
    """
    lo, hi = ax.get_ylim()
    decades = range(int(np.floor(lo)) - 1, int(np.ceil(hi)) + 1)
    for steps in ((1, 2, 5), (1,), range(1, 10)):
        ticks = [m * 10.0 ** d for d in decades for m in steps if lo <= np.log10(m * 10.0 ** d) <= hi]
        if 2 <= len(ticks) <= 12:
            ax.set_yticks(np.log10(ticks), [f"{t:g}" for t in ticks])
            return
    # range too narrow or too wide for round ticks: keep matplotlib's ticks, shown in real units
    ax.yaxis.set_major_formatter(FuncFormatter(lambda y, _: f"{10 ** y:.3g}"))


def draw_violins(
    ax: Axes,
    panels: list[tuple[str, pd.Series, pd.Series, str]],
    rng: np.random.Generator,
    log: bool = False,
    ylabel: str = "",
) -> list[int]:
    """
    Draw one violin per panel with a narrow box, every value as a jittered dot, and labelled red outliers.

    The ``LABEL_CAP`` labels of the axes are split evenly across its violins, most extreme outliers first.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        Axes to draw on.
    panels : list of tuple
        One ``(tick label, values, outlier flags, colour)`` per violin.
    rng : numpy.random.Generator
        Generator for the horizontal jitter (seeded, so the PDF is reproducible).
    log : bool, optional
        Draw log10 values with real-unit tick labels.
    ylabel : str, optional
        Y-axis label.

    Returns
    -------
    list of int
        Number of outliers left without a label, per panel.
    """
    texts, extras, dots_x, dots_y = [], [], [], []
    cap = LABEL_CAP // len(panels)
    for i, (label, values, flags, color) in enumerate(panels):
        if len(values) == 0:
            ax.text(i, 0.5, "No data", transform=ax.get_xaxis_transform(), ha="center", color=TEXT2)
            extras.append(0)
            continue
        vals = np.log10(values.values) if log else values.values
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
        labels, n_extra = select_labels(values, flags, cap=cap, log=log)
        positions = dict(zip(values.index.astype(str), zip(x, vals)))
        texts += [ax.text(*positions[name], name, color=OUTLIER, fontsize=7.5, weight="bold") for name in labels]
        extras.append(n_extra)
    ax.set_xticks(range(len(panels)), [p[0] for p in panels])
    ax.set_xlim(-0.6, len(panels) - 0.4)
    if log:
        set_log_ticks(ax)
    ax.set_ylabel(ylabel)
    style_axes(ax)
    place_labels(ax, texts, dots_x, dots_y)
    return extras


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
    # For a reproducible PDF with adjustText 1.3.0: cap iterations (its default is a 1 s time limit, so the
    # result depends on machine speed) and seed numpy's global RNG, which it uses to move labels that land
    # on the same spot; each such move is also print()ed (leftover debug line), kept out of the logs here.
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


def draw_text_block(fig: Figure, x: float, top: float, width: float, title: str, lines: list[str]) -> float:
    """
    Draw an explanation block: a bold title and wrapped plain text below it.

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

    Returns
    -------
    float
        Bottom edge of the block, in figure units.
    """
    wrapped = wrap(lines, width)
    fig.text(x, top, title, fontsize=9, weight="bold", color=TEXT, va="top")
    fig.text(x, top - 0.02, "\n".join(wrapped), fontsize=7.8, color=TEXT, va="top", linespacing=1.55)
    return top - 0.02 - TEXT_LINE * len(wrapped)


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
        Maximum number of wrapped lines to draw. Notes that do not fit are left out and counted in a last
        line "+ K more notes: see <source>".
    source : str, optional
        Published file named in the "+ K more notes" line.

    Returns
    -------
    float
        Bottom of the last line, in figure units.
    """
    wrapped = [wrap([note], RIGHT - LEFT) for note in notes]
    if max_lines is not None and sum(len(lines) for lines in wrapped) > max_lines:
        kept, used = [], 0
        for note, lines in zip(notes, wrapped):
            if used + len(lines) <= max_lines - 1:
                kept.append((note, lines))
                used += len(lines)
        summary = f"+ {len(notes) - len(kept)} more notes: see {source}"
        kept.append((summary, [summary]))
    else:
        kept = list(zip(notes, wrapped))
    y = top
    for note, lines in kept:
        color = OUTLIER if note.startswith(("Density 0", "+ ")) else TEXT2
        for line in lines:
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


def new_page(run_name: str, run_date: str, title: str, page: int, n_pages: int) -> Figure:
    """
    Create an A4 page with the header band, the first section title and the footer.

    Parameters
    ----------
    run_name : str
        Run name for the header and footer.
    run_date : str
        Run date for the header.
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
    fig.text(RIGHT, 0.972, f"{run_name}  ·  {run_date}", color="#dfe6ee", fontsize=8.5, va="center", ha="right")
    fig.text(LEFT, 0.925, title, fontsize=14, weight="bold", color=TEXT)
    fig.text(LEFT, 0.02, f"deepCSA summary QC — {run_name}", fontsize=7, color=TEXT2)
    fig.text(RIGHT, 0.02, f"Page {page} of {n_pages}", fontsize=7, color=TEXT2, ha="right")
    return fig


def draw_depth_page(
    fig: Figure,
    depth_sample: pd.Series,
    depth_gene: pd.Series,
    samples: list[str],
    sources: tuple[str, str],
    rng: np.random.Generator,
) -> tuple[list[str], float]:
    """
    Draw sections 1 (samples and genes) and 2 (depth QC) on the first page.

    Parameters
    ----------
    fig : matplotlib.figure.Figure
        Page to draw on.
    depth_sample : pandas.Series
        Mean depth per sample.
    depth_gene : pandas.Series
        Mean depth per gene.
    samples : list of str
        Samples of the run.
    sources : tuple of str
        Published paths of the per-sample and per-gene depth files.
    rng : numpy.random.Generator
        Generator for the jitter.

    Returns
    -------
    notes : list of str
        Note lines drawn under the plots.
    bottom : float
        Bottom of the last drawn text, in figure units.
    """
    y = 0.89
    for name, n in [("Samples", len(samples)), ("Genes", len(depth_gene))]:
        fig.text(LEFT, y, name, fontsize=9, weight="bold", color=TEXT, va="top")
        fig.text(0.22, y, str(n), fontsize=9, color=TEXT, va="top")
        y -= 0.022
    fig.add_artist(Line2D([LEFT, RIGHT], [y + 0.005, y + 0.005], transform=fig.transFigure, color=GRID, linewidth=1))

    top = y - 0.025
    fig.text(LEFT, top, "2  Depth QC", fontsize=14, weight="bold", color=TEXT)
    fig.text(LEFT, top - 0.02, "Mean depth on exons of the consensus panel (exons_cons)", fontsize=8.5, color=TEXT2)
    notes = []
    for x, title, label, values, source, where in [
        (0.11, "Per sample", "Samples", depth_sample, sources[0], "per sample"),
        (0.58, "Per gene", "Genes", depth_gene, sources[1], "per gene"),
    ]:
        ax = fig.add_axes([x, top - 0.36, 0.36, 0.30])
        ax.set_title(title, fontsize=10, weight="bold", loc="left")
        flags = iqr_outliers(values)
        (n_extra,) = draw_violins(ax, [(label, values, flags, DEPTH_COLOR)], rng,
                                  ylabel="Mean depth (reads per position)")
        notes += panel_notes(where, values, n_extra, source)
    draw_legend(fig, top - 0.395)
    y = draw_notes(fig, top - 0.415, notes)
    bottom = draw_text_block(fig, LEFT, y - 0.01, RIGHT - LEFT, "What this shows and what to look for", [
        "Per sample: mean depth of each sample over all exonic positions of the consensus panel. "
        "Per gene: mean depth of each gene, averaged over samples. Each dot is one sample or gene; "
        "the violin shows the distribution and the box the middle 50% (line = median).",
        "Outlier rule: below Q1 − 1.5×IQR or above Q3 + 1.5×IQR of the plotted values.",
        "• A low-depth sample has less power to detect mutations: its mutation density may be underestimated.",
        "• A low-depth gene is poorly covered by the panel: results for that gene are less reliable.",
        "• A high-depth outlier is rarely a problem, but can point to a sample sequenced in a different batch.",
        f"Source: {sources[0]} and …avgdepth_per_gene.tsv",
    ])
    return notes, bottom


def draw_density_page(
    fig: Figure, mutden: pd.DataFrame, samples: list[str], genes: list[str], rng: np.random.Generator
) -> list[str]:
    """
    Draw sections 3 (mutation density QC) and 4 (mutation density vs depth) on the second page.

    Parameters
    ----------
    fig : matplotlib.figure.Figure
        Page to draw on.
    mutden : pandas.DataFrame
        Mutation density table (``all_mutdensities.tsv``).
    samples : list of str
        Samples of the run.
    genes : list of str
        Panel genes (from the per-gene depth table); the per-gene panel is restricted to them.
    rng : numpy.random.Generator
        Generator for the jitter.

    Returns
    -------
    list of str
        Note lines drawn under the plots.
    """
    source = f"{MUTDENSITY_DIR}/all_mutdensities.tsv"
    fig.text(LEFT, 0.905, "SNVs per Mb sequenced on the consensus panel  ·  log scale  ·  colours = mutation category",
             fontsize=8.5, color=TEXT2)
    notes = []
    all_values = all_flags = None
    for rect, title, mode, regions, panel_genes, where in [
        ([0.10, 0.60, 0.50, 0.27], "Per sample", "per_sample", list(CATEGORIES), None, "per sample"),
        ([0.68, 0.60, 0.26, 0.27], "Per gene (samples pooled)", "per_gene", GENE_REGIONS, genes, "per gene"),
    ]:
        ax = fig.add_axes(rect)
        ax.set_title(title, fontsize=10, weight="bold", loc="left")
        panels, zeros = [], []
        for region in regions:
            label, color = CATEGORIES[region]
            values, flags, zero_ids = density_panel(mutden, region, mode, samples, panel_genes)
            if mode == "per_sample" and region == "all":
                all_values, all_flags = values, flags
            tick = label.replace("-", "-\n", 1) if "affecting" in label else label
            panels.append((tick, values, flags, color))
            zeros.append(zero_ids)
        extras = draw_violins(ax, panels, rng, log=True, ylabel="Mutations per Mb" if mode == "per_sample" else "")
        for region, (_, values, _, _), n_extra, zero_ids in zip(regions, panels, extras, zeros):
            notes += panel_notes(f"{where}, {CATEGORIES[region][0]}", values, n_extra, source, zero_ids)
    draw_legend(fig, 0.545)
    draw_notes(fig, 0.525, notes, max_lines=DENSITY_NOTE_LINES, source=source)
    draw_text_block(fig, LEFT, 0.525 - DENSITY_NOTE_LINES * NOTE_LINE - 0.01, RIGHT - LEFT,
                    "What this shows and what to look for", [
        "Mutation density = distinct SNVs / sequenced bases × 10⁶, per category of positions "
        "(all, protein-affecting, non-protein-affecting, synonymous).",
        "Outlier rule: |z-score of log10 density| > 2 within each category — the same rule as "
        "qc/mutdensityqc/compiled_all_flagged_cases.all_samples.tsv.",
        "• A sample high in every category often points to contamination or a technical artefact; "
        "high only in protein-affecting can be biology (selection).",
        "• Per gene, synonymous and non-protein-affecting should be close to neutral: "
        "a gene far off may have a mapping or annotation problem.",
        f"Source: {source} (MUTTYPES = SNV).",
    ])

    fig.text(LEFT, 0.30, "4  Mutation density vs depth", fontsize=14, weight="bold", color=TEXT)
    ax_top = 0.27
    ax = fig.add_axes([0.10, 0.085, 0.50, ax_top - 0.085])
    pts = scatter_points(mutden, samples)
    out = pts.index.isin(all_flags[all_flags].index)
    ax.scatter(pts.x[~out], pts.y[~out], s=14, color=POINT, alpha=0.8, linewidths=0)
    ax.scatter(pts.x[out], pts.y[out], s=32, color=OUTLIER, edgecolors="white", linewidths=0.8)
    labels, _ = select_labels(all_values, all_flags, log=True)
    texts = [ax.text(pts.loc[n, "x"], pts.loc[n, "y"], n, color=OUTLIER, fontsize=7.5, weight="bold")
             for n in labels if n in pts.index]
    place_labels(ax, texts, list(pts.x), list(pts.y))
    if pts.empty:
        ax.text(0.5, 0.5, "No data", transform=ax.transAxes, ha="center", color=TEXT2)
        notes.append("No data (mutation density vs depth)")
    ax.set_xlabel("Sequencing depth (Mb sequenced)")
    ax.set_ylabel("Mutation density, all (per Mb)")
    style_axes(ax)
    draw_text_block(fig, 0.64, ax_top, 0.30, "How to read it", [
        "One dot per sample.",
        "Flat cloud: density does not depend on depth (good).",
        "Rising trend: low-depth samples miss mutations.",
        "High density only at low depth: likely noise or artefacts.",
        "Red: outlier in 'All' (rule above).",
        f"Source: {source}",
    ])
    return notes


def build_report(
    depth_sample: pd.Series,
    depth_gene: pd.Series,
    samples: list[str],
    mutden: pd.DataFrame | None,
    run_name: str,
    run_date: str,
    output: str,
    depth_prefix: str = "all_samples.exons_cons",
) -> dict:
    """
    Write the summary QC PDF: depth QC on page 1, mutation density QC on page 2 when it was computed.

    Parameters
    ----------
    depth_sample : pandas.Series
        Mean depth per sample (``avg_depth_sample``), indexed by sample.
    depth_gene : pandas.Series
        Mean depth per gene (``MEAN_GENE_DEPTH``), indexed by gene.
    samples : list of str
        Samples of the run (``all_samples`` group).
    mutden : pandas.DataFrame or None
        Mutation density table, or None when mutation density was not computed.
    run_name : str
        Run name for the header and footer.
    run_date : str
        Run date for the header.
    output : str
        Output PDF path.
    depth_prefix : str, optional
        Prefix of the published depth summary files, used to name them in the text.

    Returns
    -------
    dict
        ``{"pages": int, "notes": list of str}``: number of pages written and every note line drawn under a plot.
    """
    rng = np.random.default_rng(0)
    n_pages = 1 if mutden is None else 2
    depth_sources = (
        f"{DEPTH_SUMMARY_DIR}/{depth_prefix}.avgdepth_per_sample.tsv",
        f"{DEPTH_SUMMARY_DIR}/{depth_prefix}.avgdepth_per_gene.tsv",
    )
    # no CreationDate, so the same inputs give the same file
    with plt.rc_context(RC), PdfPages(output, metadata={"CreationDate": None}) as pdf:
        fig = new_page(run_name, run_date, "1  Samples and genes", 1, n_pages)
        notes, bottom = draw_depth_page(fig, depth_sample, depth_gene, samples, depth_sources, rng)
        if mutden is None:
            note = "Mutation density was not computed in this run (enable `--mutationdensity` or `--omega`)."
            fig.text(LEFT, bottom - 0.03, note, fontsize=9, color=TEXT, va="top")
            notes.append(note)
        pdf.savefig(fig)
        plt.close(fig)

        if mutden is not None:
            fig = new_page(run_name, run_date, "3  Mutation density QC", 2, n_pages)
            notes += draw_density_page(fig, mutden, samples, list(depth_gene.index), rng)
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
@click.option("--run-name", required=True, type=str, help="Run name shown in the header and footer")
@click.option("--run-date", required=True, type=str, help="Run date shown in the header")
@click.option("--output", default="summary_QC.pdf", show_default=True, type=click.Path(), help="Output PDF path")
def main(
    depth_per_sample: str,
    depth_per_gene: str,
    mutdensities: str | None,
    groups: str,
    run_name: str,
    run_date: str,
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
        run_name,
        run_date,
        output,
        depth_prefix=Path(depth_per_sample).name.removesuffix(".avgdepth_per_sample.tsv"),
    )


if __name__ == "__main__":
    main()

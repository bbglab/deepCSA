#!/usr/bin/env python
# -*- coding: utf-8 -*-


import logging
import os
import time

import click
import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")  # headless execution inside containers
import matplotlib.pyplot as plt
import tensorflow_probability as tfp
from matplotlib.backends.backend_pdf import PdfPages

tfd = tfp.distributions


LOG_FORMAT = "%(asctime)s | %(levelname)s | %(name)s - %(message)s"
LOG_DATEFMT = "%m/%d/%Y %I:%M:%S %p"

logging.basicConfig(level=logging.INFO, format=LOG_FORMAT, datefmt=LOG_DATEFMT)
LOG = logging.getLogger("saturation_kinetics_curves")

# keep third-party chatter out of the debug output
logging.getLogger("matplotlib").setLevel(logging.WARNING)
logging.getLogger("tensorflow").setLevel(logging.WARNING)


## FIXME right now, truncating and nonsense contain exactly the same sites as we are filtering
# for the Amino_acids column to be different from "-" which is the case in most essential splice positions
CONSEQUENCES_CATEGORIES = {
    "protein_affecting": {"nonsense", "missense", "essential_splice", "protein_altering_variant"},
    "nonsense": {"nonsense"},
    "truncating": {"nonsense", "essential_splice"},
    "missense": {"missense"},
    "synonymous": {"synonymous"},
}


def prob_min_uniform_sample_below_cut_vec(N, n, cut):
    """
    Probability that the minimum of a sampling of n elements from [N] is lower or equal than cut
    Vectorized version for speed up.
    Computed for arrays of (N, n, cut) triples.
    """
    N = np.asarray(N, dtype=int)  # depth of the site/residue/...
    n = np.asarray(n, dtype=int)  # depth that we want (downsampled depth)
    cut = np.asarray(cut, dtype=int)  # alt depth

    out = np.zeros_like(N, dtype=float)
    out[cut >= N] = 1.0
    valid = (N > 0) & (n > 0) & (cut > 0) & (cut < N)

    for j in np.where(valid)[0]:
        k = np.arange(int(n[j]))

        # compute probability of observing zero reads
        log_terms = np.log(N[j] - cut[j] - k) - np.log(N[j] - k)

        # compute probability of observing the mutation (at least one read)
        out[j] = 1 - np.exp(log_terms.sum())

    return out


def load_mutations(somatic_mutations_file):
    LOG.debug("Reading somatic mutations from %s", somatic_mutations_file)
    somatic_mutations = pd.read_csv(somatic_mutations_file, sep="\t", low_memory=False)
    LOG.debug("Somatic mutations table: %d rows x %d columns", *somatic_mutations.shape)

    mutations = somatic_mutations[(somatic_mutations["TYPE"] == "SNV")]
    LOG.debug(
        "Kept %d/%d SNVs (dropped %d non-SNV records)",
        mutations.shape[0],
        somatic_mutations.shape[0],
        somatic_mutations.shape[0] - mutations.shape[0],
    )

    mutations_lite = mutations[["CHROM", "POS", "REF", "ALT", "SAMPLE_ID", "ALT_DEPTH", "ALT_DEPTH_AM"]]

    # this means we are counting all the mutated reads as sort of independent mutation events
    # ALT_DEPTH_AM is not used
    mutations_lite = (
        mutations_lite.groupby(by=["CHROM", "POS", "REF", "ALT"])
        .agg({"ALT_DEPTH_AM": "sum", "ALT_DEPTH": "sum"})
        .reset_index()
    )
    LOG.debug("Collapsed mutations to %d unique CHROM/POS/REF/ALT sites", mutations_lite.shape[0])
    return mutations_lite


def get_aachange_format(r):

    if r["Protein_position"] == "-":
        return "-"
    elif len(r["Amino_acids"]) == 1:  # synonymous
        return r["Amino_acids"] + r["Protein_position"] + r["Amino_acids"]
    else:
        return r["Amino_acids"].split("/")[0] + r["Protein_position"] + r["Amino_acids"].split("/")[1]


def collect_vep(vep_filename):
    LOG.debug("Reading VEP annotations from %s", vep_filename)
    vep_panel = pd.read_csv(vep_filename, sep="\t")
    LOG.debug("VEP table: %d rows x %d columns", *vep_panel.shape)

    dg = vep_panel[["CHROM", "POS", "REF", "ALT", "Protein_position", "Amino_acids", "GENE"]].copy()
    dg["POS"] = dg["POS"].astype(int)
    dg["AACHANGE"] = dg.apply(get_aachange_format, axis=1)
    LOG.debug("VEP annotations collected for %d variants (%d distinct genes)", dg.shape[0], dg["GENE"].nunique())
    return dg


def load_mutabilities(relative_mutability_file, omega_mutability_file, panel_df, sample):
    # retrieve relative mutability
    LOG.debug("Reading relative mutability from %s", relative_mutability_file)
    mutability_raw = pd.read_csv(
        relative_mutability_file, sep="\t", header=None, names=["CHROM", "POS", "REF", "ALT", "MUTABILITY"]
    )
    LOG.debug("Relative mutability table: %d rows", mutability_raw.shape[0])

    n_before = mutability_raw.shape[0]
    mutability_raw = pd.merge(mutability_raw, panel_df, on=["CHROM", "POS", "REF", "ALT"], how="inner")
    LOG.debug(
        "Relative mutability after merging with the panel: %d rows (%d dropped)",
        mutability_raw.shape[0],
        n_before - mutability_raw.shape[0],
    )
    mutability_raw = mutability_raw.rename(columns={sample: "MUTABILITY"})

    synonymous_mutation_rate = pd.read_csv(omega_mutability_file, sep="\t")

    return mutability_raw, synonymous_mutation_rate


def load_panel(consensus_panel_file, depths_file, samples_group, vep_annotations):

    LOG.debug("Reading consensus panel from %s", consensus_panel_file)
    df_panel = pd.read_csv(consensus_panel_file, sep="\t")
    LOG.debug("Consensus panel: %d rows x %d columns", *df_panel.shape)

    # remove subgenic regions
    n_before = df_panel.shape[0]
    df_panel = df_panel[~df_panel["GENE"].str.contains("--")]
    LOG.debug("Removed %d subgenic-region rows from the panel", n_before - df_panel.shape[0])

    LOG.debug("Reading depths from %s", depths_file)
    df_depth = pd.read_csv(depths_file, sep="\t")
    LOG.debug("Depths table: %d rows x %d columns", *df_depth.shape)

    n_zero_depth = int(sum(df_depth[samples_group] == 0))
    LOG.info("Removing %d genomic positions with depth 0 from the possible sites", n_zero_depth)
    df_depth = df_depth[df_depth[samples_group] != 0]

    n_before = df_panel.shape[0]
    df_panel = df_panel.merge(df_depth[["CHROM", "POS", samples_group]], on=["CHROM", "POS"], how="inner")
    LOG.debug(
        "Panel after merging depths: %d rows (%d dropped by the inner join)",
        df_panel.shape[0],
        n_before - df_panel.shape[0],
    )

    df_panel.rename(columns={samples_group: "DEPTH"}, inplace=True)
    n_before = df_panel.shape[0]
    df_panel = df_panel.merge(
        vep_annotations[["CHROM", "POS", "REF", "ALT", "Protein_position", "AACHANGE", "GENE"]],
        on=["CHROM", "POS", "REF", "ALT", "GENE"],
        how="left",
    )
    LOG.debug(
        "Panel after merging VEP annotations: %d rows (%d added by the left join)",
        df_panel.shape[0],
        df_panel.shape[0] - n_before,
    )

    # FIXME
    # this results in a loss of several sites that could be essential_splice sites,
    # since those are not necessaarily mapped to protein coordinates or residues
    n_before = df_panel.shape[0]
    df_panel = df_panel[df_panel["AACHANGE"] != "-"]
    LOG.debug("Removed %d sites without a protein-level AACHANGE", n_before - df_panel.shape[0])

    # TODO
    # Why should there be any NA?
    n_before = df_panel.shape[0]
    df_panel.dropna(inplace=True)
    LOG.debug("Dropped %d rows containing NA values", n_before - df_panel.shape[0])

    df_panel["RESIDUE"] = df_panel["Protein_position"].astype(str)
    df_panel.drop("Protein_position", axis="columns", inplace=True)
    LOG.debug("Final panel: %d sites across %d genes", df_panel.shape[0], df_panel["GENE"].nunique())
    return df_panel


def empirical_discovery_index_curve(gene, mutations, df_panel, subsampling_rates, replicates=100, sites="genomic"):

    df = mutations
    df = df[df["GENE"] == gene]

    dg = df_panel
    dg = dg[dg["GENE"] == gene]

    size = dg.shape[0]
    mean_depth = df["DEPTH"].mean()

    LOG.debug("Gene %s: %d mutated sites, %d panel sites, mean depth %.2f", gene, df.shape[0], size, mean_depth)

    if size == 0:
        LOG.warning("Gene %s has no sites in the panel; the discovery curve will be empty", gene)

    x, mean, err_low, err_high = [], [], [], []

    for i, p in enumerate(subsampling_rates):
        dist_bernoulli = tfd.Bernoulli(probs=df[f"UNIQUE_RATE_{i}"].values)
        unique_mutations = np.sum(dist_bernoulli.sample(sample_shape=(replicates,)), axis=1)
        y = list(unique_mutations / size)
        mean += [np.mean(y)]
        err_low += [np.percentile(y, 2.5)]
        err_high += [np.percentile(y, 97.5)]
        x += [mean_depth * p]
        # LOG.debug("Gene %s: subsampling rate %.4f -> depth %.2f, mean proportion %.6f",
        #           gene, p, mean_depth * p, mean[-1])
    mean += [df.shape[0] / size]
    err_low += [df.shape[0] / size]
    err_high += [df.shape[0] / size]
    x += [mean_depth]

    LOG.debug("Gene %s: observed proportion %.6f at depth %.2f", gene, mean[-1], x[-1])

    return x, mean, err_low, err_high


def compute_interval_slopes(x, y):
    """
    Rate of change of y across each consecutive interval of x, in log-space:

        slope_i = (y[i+1] - y[i]) / (log10(x[i+1]) - log10(x[i]))

    Returns (midpoints, slopes), where midpoints is the geometric mean of the
    two depth bounds of each interval. Intervals with non-increasing or
    non-finite depths get a NaN slope.
    """
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    d_log = np.diff(np.log10(x))
    d_y = np.diff(y)
    slopes = np.full(d_y.shape, np.nan)
    valid = np.isfinite(d_log) & (d_log > 0) & np.isfinite(d_y)
    slopes[valid] = d_y[valid] / d_log[valid]
    midpoints = interval_midpoints(x)
    LOG.debug(
        "Computed %d interval slopes (%d valid, %d NaN)", slopes.size, int(valid.sum()), int(slopes.size - valid.sum())
    )
    return midpoints, slopes


def interval_midpoints(x):
    """Geometric mean of the two depth bounds of each consecutive interval."""
    x = np.asarray(x, dtype=float)
    return np.sqrt(x[:-1] * x[1:])


def interval_mid_values(y):
    """Average of the two endpoint values of each consecutive interval."""
    y = np.asarray(y, dtype=float)
    return 0.5 * (y[:-1] + y[1:])


def plot_empirical_discovery(
    gene, mutations, df_panel, subsampling_rates, sites="genomic", impact="protein_affecting", pdf=None
):
    LOG.info("\tPlotting empirical discovery")
    x, mean, err_low, err_high = empirical_discovery_index_curve(
        gene, mutations, df_panel, subsampling_rates, sites=sites
    )
    LOG.debug("Gene %s: empirical curve has %d points", gene, len(x))
    fig, ax1 = plt.subplots(figsize=(2, 2))

    ax1.scatter(x, mean, s=50)
    for i, m in enumerate(x):
        ax1.vlines(m, err_low[i], err_high[i])

    ax1.set_xscale("log")
    if sites == "residue":
        ax1.set_ylabel("proportion of\nmutated residues")
    elif sites == "genomic":
        ax1.set_ylabel("proportion of\nmutated nucleotides")

    ax1.set_xlabel("depth per residue")
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.set_ylim(0, max(err_high) * 1.1)
    plt.title(f"{gene} ({impact}, {sites})")
    if pdf is not None:
        pdf.savefig(fig, bbox_inches="tight", dpi=300)
    plt.close(fig)


def plot_slope_comparison(
    gene,
    x_empirical,
    y_empirical,
    y_theoretical,
    slopes_empirical,
    slopes_theoretical,
    sites="genomic",
    impact="protein_affecting",
    pdf=None,
):
    """
    Compare the rate of change (log-space slope) of the empirical curve against
    the theoretical neutral curve, computed over the same intervals.

    Two pages are added to the PDF: the slope against depth (log-scale) and the
    slope against the proportion of positions covered at the middle of each
    interval.
    """
    LOG.info("\tPlotting slope comparison")

    midpoints = interval_midpoints(x_empirical)
    proportions_empirical = interval_mid_values(y_empirical)
    proportions_theoretical = interval_mid_values(y_theoretical)

    if sites == "residue":
        proportion_label = "proportion of\nmutated residues"
    else:
        proportion_label = "proportion of\nmutated nucleotides"

    panels = [
        ("depth per residue", midpoints, midpoints, True),
        (proportion_label, proportions_empirical, proportions_theoretical, False),
    ]

    for xlabel, x_emp, x_theo, logx in panels:
        LOG.debug("Gene %s: slope panel '%s' (%d points)", gene, xlabel.replace("\n", " "), len(x_emp))
        fig, ax1 = plt.subplots(figsize=(3, 2.5))

        ax1.scatter(x_emp, slopes_empirical, color="brown", s=25, label="empirical")
        ax1.plot(x_theo, slopes_theoretical, color="grey", lw=2, alpha=0.5, label="neutral theoretical")

        if logx:
            ax1.set_xscale("log")
        ax1.set_xlabel(xlabel)
        ax1.set_ylabel("rate of change\n(Δ proportion / Δ log10 depth)")
        ax1.spines["top"].set_visible(False)
        ax1.spines["right"].set_visible(False)
        ax1.legend(loc="best", fontsize=6)

        plt.title(f"{gene} ({impact}, {sites})")
        if pdf is not None:
            pdf.savefig(fig, bbox_inches="tight", dpi=300)
        plt.close(fig)


# theoretical neutral vs empirical discovery curves
# Create a PDF to save the plots
def main_empirical(
    sample,
    mutations_df,
    panel_df,
    omega_syn_rates,
    mutability_all,
    subsampling_rates,
    sites="genomic",
    impact="protein_affecting",
    logscale=False,
    genes_list=None,
    empirical_pdf=None,
    combined_pdf=None,
    slope_pdf=None,
    output_folder=".",
):

    if genes_list is None:
        genes_list = sorted(panel_df["GENE"].unique())
    LOG.debug("Processing %d genes for sites=%s, impact=%s", len(genes_list), sites, impact)

    mutations_lite = mutations_df
    mutations_lite = mutations_lite.assign(VAF=mutations_lite["ALT_DEPTH"] / mutations_lite["DEPTH"])
    LOG.debug("Mutations for sites=%s: %d rows", sites, mutations_lite.shape[0])

    all_slope_records = []
    all_curve_records = []
    n_failed = 0

    for gene in genes_list:
        gene_start = time.perf_counter()
        try:
            LOG.info("Plotting for %s:", gene)
            plot_empirical_discovery(
                gene, mutations_df, panel_df, subsampling_rates, sites=sites, impact=impact, pdf=empirical_pdf
            )

            # LOG.debug("Gene %s: reading synonymous mutation rates from %s", gene, )

            synonymous_mutation_rate = omega_syn_rates[omega_syn_rates["GENE"] == gene]
            mutability_gene = mutability_all[mutability_all["GENE"] == gene]
            LOG.debug("Gene %s: %d mutability rows before merging mutation rates", gene, mutability_gene.shape[0])
            mutability_gene = pd.merge(
                mutability_gene, synonymous_mutation_rate[["CONTEXT_MUT", sample]], on=["CONTEXT_MUT"], how="left"
            )
            mutability_gene.rename(columns={sample: "MUTRATE"}, inplace=True)

            # # discard positions in non-CDS regions, probably splicing and intronic
            # n_before = mutability_gene.shape[0]
            # mutability_gene = mutability_gene[(mutability_gene['AACHANGE'] != '-') & (~mutability_gene['AACHANGE'].isnull())]
            # LOG.debug("Gene %s: removed %d non-CDS positions", gene, n_before - mutability_gene.shape[0])

            # # keep only sites of interest
            # n_before = mutability_gene.shape[0]
            # mutability_gene = mutability_gene[mutability_gene["IMPACT"].isin(CONSEQUENCES_CATEGORIES[impact])]
            # LOG.debug("Gene %s: kept %d/%d sites for impact=%s",
            #           gene, mutability_gene.shape[0], n_before, impact)

            if sites == "residue":
                mutability_gene = (
                    mutability_gene.groupby(["GENE", "RESIDUE"]).agg({"MUTRATE": "sum", "DEPTH": "mean"}).reset_index()
                )
            elif sites == "genomic":
                mutability_gene = (
                    mutability_gene.groupby(["GENE", "POS"]).agg({"MUTRATE": "sum", "DEPTH": "mean"}).reset_index()
                )
            elif sites == "aminoacid_change":
                mutability_gene = (
                    mutability_gene.groupby(["GENE", "AACHANGE"]).agg({"MUTRATE": "sum", "DEPTH": "mean"}).reset_index()
                )

            # remove positions with depth == 0
            zero_depth_mask = mutability_gene["DEPTH"] == 0
            if zero_depth_mask.sum() > 0:
                LOG.info("\tRemoving %d positions with 0 depth", int(zero_depth_mask.sum()))
                mutability_gene = mutability_gene[~zero_depth_mask]

            mutability_gene["MUTABILITY"] = mutability_gene.apply(lambda s: s["MUTRATE"] / s["DEPTH"], axis=1)
            LOG.debug(
                "Gene %s: %d sites after depth filtering, mean depth %.2f",
                gene,
                mutability_gene.shape[0],
                mutability_gene["DEPTH"].mean(),
            )

            if sites == "residue":
                mutability_gene = pd.merge(
                    mutability_gene, mutations_lite[["GENE", "RESIDUE", "VAF"]], on=["GENE", "RESIDUE"], how="left"
                )
            elif sites == "genomic":
                mutability_gene = pd.merge(
                    mutability_gene, mutations_lite[["GENE", "POS", "VAF"]], on=["GENE", "POS"], how="left"
                )
            elif sites == "aminoacid_change":
                mutability_gene = pd.merge(
                    mutability_gene, mutations_lite[["GENE", "AACHANGE", "VAF"]], on=["GENE", "AACHANGE"], how="left"
                )

            # neutral rate
            mutability_gene["RATE_NEUTRAL"] = mutability_gene["MUTABILITY"]

            # compute saturation theoretical
            y_unique_neutral = []
            x_theoretical = np.logspace(3, 8, num=100)
            LOG.debug("Gene %s: computing neutral theoretical curve over %d depth points", gene, len(x_theoretical))

            for depth in x_theoretical:
                unique_neutral = (
                    np.sum(1 - np.exp(-mutability_gene["RATE_NEUTRAL"].to_numpy(dtype=float) * depth))
                    / mutability_gene.shape[0]
                )
                y_unique_neutral.append(unique_neutral)

            # compute empirical discovery index curve
            x_empirical, mean, err_low, err_high = empirical_discovery_index_curve(
                gene, mutations_df, panel_df, subsampling_rates, sites=sites
            )

            # rate of change per interval: empirical vs theoretical
            # (theoretical curve interpolated at the empirical depths so both
            # slopes are computed over identical intervals)
            y_theoretical_at_empirical = np.interp(np.log10(x_empirical), np.log10(x_theoretical), y_unique_neutral)
            midpoints, slopes_empirical = compute_interval_slopes(x_empirical, mean)
            _, slopes_theoretical = compute_interval_slopes(x_empirical, y_theoretical_at_empirical)
            mid_proportions = interval_mid_values(mean)

            slope_records = [
                {
                    "GENE": gene,
                    "SITES": sites,
                    "IMPACT": impact,
                    "DEPTH_LOW": x_empirical[i],
                    "DEPTH_HIGH": x_empirical[i + 1],
                    "DEPTH_MID": midpoints[i],
                    "PROPORTION_COVERED": mid_proportions[i],
                    "SLOPE_EMPIRICAL": slopes_empirical[i],
                    "SLOPE_THEORETICAL": slopes_theoretical[i],
                    "SLOPE_RATIO": (
                        slopes_empirical[i] / slopes_theoretical[i]
                        if np.isfinite(slopes_theoretical[i]) and slopes_theoretical[i] != 0
                        else np.nan
                    ),
                }
                for i in range(len(x_empirical) - 1)
            ]
            all_slope_records.extend(slope_records)

            # persist the raw curve points so the combined (theoretical vs
            # empirical) plot can be rebuilt without recomputing anything
            for i in range(len(x_empirical)):
                all_curve_records.append(
                    {
                        "GENE": gene,
                        "SITES": sites,
                        "IMPACT": impact,
                        "CURVE": "empirical",
                        "DEPTH": x_empirical[i],
                        "PROPORTION": mean[i],
                        "PROPORTION_LOW": err_low[i],
                        "PROPORTION_HIGH": err_high[i],
                        "IS_OBSERVED": (i == len(x_empirical) - 1),
                    }
                )
            for depth, prop in zip(x_theoretical, y_unique_neutral):
                all_curve_records.append(
                    {
                        "GENE": gene,
                        "SITES": sites,
                        "IMPACT": impact,
                        "CURVE": "theoretical",
                        "DEPTH": depth,
                        "PROPORTION": prop,
                        "PROPORTION_LOW": np.nan,
                        "PROPORTION_HIGH": np.nan,
                        "IS_OBSERVED": False,
                    }
                )

            LOG.info("\tPlotting empirical and theoretical curves")
            # plot
            fig, ax1 = plt.subplots(figsize=(2, 2))
            ax1.set_xscale("log")
            if logscale:
                ax1.set_yscale("log")

            # empirical
            ax1.scatter(x_empirical[:-1], mean[:-1], label="downsampling", color="brown", s=5)
            ax1.scatter(x_empirical[-1], mean[-1], label="observed", color="white", edgecolors="brown", alpha=1, s=100)
            for i, m in enumerate(x_empirical[:-2]):
                plt.vlines(m, err_low[i], err_high[i], color="brown", lw=1)

            # theoretical

            ax1.plot(
                x_theoretical, y_unique_neutral, color="grey", lw=2, label="neutral theoretical", alpha=0.5
            )  # neutral
            if sites == "residue":
                ax1.set_ylabel("proportion of\nmutated residues")
            elif sites == "genomic":
                ax1.set_ylabel("proportion of\nmutated nucleotides")

            ax1.set_xlabel("depth per residue")

            ax1.spines["top"].set_visible(False)
            ax1.spines["right"].set_visible(False)

            ax1.set_ylim(0, 1)
            ax1.set_xlim(x_theoretical[0], x_theoretical[-1])

            plt.title(f"{gene} ({impact}, {sites})")

            if combined_pdf is not None:
                combined_pdf.savefig(fig, bbox_inches="tight", dpi=300)

            plt.close(fig)

            # slope comparison plot
            plot_slope_comparison(
                gene,
                x_empirical,
                mean,
                y_theoretical_at_empirical,
                slopes_empirical,
                slopes_theoretical,
                sites=sites,
                impact=impact,
                pdf=slope_pdf,
            )

            LOG.debug(
                "Gene %s: %d curve points and %d slope records collected in %.2fs",
                gene,
                len(x_empirical),
                len(slope_records),
                time.perf_counter() - gene_start,
            )

        except Exception as e:
            n_failed += 1
            LOG.error("Error occurred while processing %s: %s", gene, e, exc_info=LOG.isEnabledFor(logging.DEBUG))
            continue

    LOG.debug("Finished %d genes (%d failed)", len(genes_list), n_failed)

    # save the curve table (raw points) for all genes
    if all_curve_records:
        df_curves = pd.DataFrame(all_curve_records)
        curve_table_file = f"{sample}_curves_{sites}.{impact}.tsv"
        df_curves.to_csv(f"{output_folder}/{curve_table_file}", sep="\t", index=False)
        LOG.info("Curve table saved to %s (%d rows)", curve_table_file, df_curves.shape[0])

    # save the slope table for all genes
    if all_slope_records:
        df_slopes = pd.DataFrame(all_slope_records)
        slope_table_file = f"{sample}_slopes_{sites}.{impact}.tsv"
        df_slopes.to_csv(f"{output_folder}/{slope_table_file}", sep="\t", index=False)
        LOG.info("Slope table saved to %s (%d rows)", slope_table_file, df_slopes.shape[0])
        return df_slopes

    return None


def compute_mutation_rates(mutations, name, impact, subsampling_rates_list, regions, groupby_keys, output_folder="."):
    """Compute mutation rates for a given set of mutations."""

    mutations_lite = mutations.groupby(groupby_keys).agg({"ALT_DEPTH": "sum", "DEPTH": "mean"}).reset_index()

    depth = mutations_lite["DEPTH"].to_numpy()
    alt_depth = mutations_lite["ALT_DEPTH"].to_numpy()

    LOG.info("Computing mutation rates for %s", name)
    LOG.debug(
        "%s/%s: %d sites grouped by %s (mean depth %.2f, %d sites with depth 0)",
        name,
        regions,
        mutations_lite.shape[0],
        groupby_keys,
        float(np.mean(depth)) if depth.size else float("nan"),
        int(np.sum(depth == 0)),
    )

    for i, p in enumerate(subsampling_rates_list):
        n = np.floor(p * depth).astype(int)
        mutations_lite[f"UNIQUE_RATE_{i}"] = prob_min_uniform_sample_below_cut_vec(depth, n, alt_depth)
        # LOG.debug("%s/%s: subsampling rate %.4f -> %d sites with a non-zero unique rate",
        #           name, regions, p, int(np.sum(mutations_lite[f"UNIQUE_RATE_{i}"] > 0)))

    out_file = f"{name}_mutations_{regions}_rates.{impact}.tsv"

    LOG.info("Saving mutation rates to %s", out_file)
    mutations_lite.to_csv(f"{output_folder}/{out_file}", sep="\t", index=False)

    return mutations_lite


@click.command()
@click.option(
    "--somatic-mutations-file", required=True, type=click.Path(exists=True), help="Path to the somatic mutations file"
)
@click.option("--vep-file", required=True, type=click.Path(exists=True), help="Path to the VEP annotation file")
@click.option(
    "--consensus-panel-file", required=True, type=click.Path(exists=True), help="Path to the exons consensus panel file"
)
@click.option("--depths-file", required=True, type=click.Path(exists=True), help="Path to the depths file")
@click.option(
    "--omega-mutability-file", required=True, type=click.Path(exists=True), help="Path to the omega mutability file"
)
@click.option(
    "--relative-mutability-file",
    required=True,
    type=click.Path(exists=True),
    help="Path to the relative mutability file",
)
@click.option(
    "--resolution",
    type=click.Choice(
        ["genomic", "residue", "aminoacid_change", "genomic,residue", "genomic,residue,aminoacid_change"]
    ),
    show_default=True,
    default="genomic,residue",
    help="either genomic or residue based sites",
)
@click.option(
    "--group-name",
    type=str,
    default="all_samples",
    show_default=True,
    help="Name of the group/sample to be used in the code",
)
@click.option(
    "--log-level",
    type=click.Choice(["DEBUG", "INFO", "WARNING", "ERROR"], case_sensitive=False),
    default="INFO",
    show_default=True,
    help="Logging verbosity (DEBUG prints detailed progress information).",
)
def cli(
    somatic_mutations_file,
    vep_file,
    consensus_panel_file,
    omega_mutability_file,
    relative_mutability_file,
    depths_file,
    resolution,
    group_name,
    log_level,
):
    logging.getLogger().setLevel(log_level.upper())
    LOG.debug("Log level set to %s", log_level.upper())

    subsampling_rates = np.logspace(-2, np.log10(0.9), num=20)

    LOG.info("Analyzing %s", group_name)
    LOG.debug(
        "Input files: mutations=%s, vep=%s, panel=%s, depths=%s, omega_mutability=%s, relative_mutability=%s",
        somatic_mutations_file,
        vep_file,
        consensus_panel_file,
        depths_file,
        omega_mutability_file,
        relative_mutability_file,
    )
    LOG.debug(
        "Resolution=%s, group_name=%s, subsampling rates=%s",
        resolution,
        group_name,
        np.array2string(subsampling_rates, precision=4),
    )

    mutations = load_mutations(somatic_mutations_file)
    LOG.info("Mutations loaded")

    vep = collect_vep(vep_file)
    LOG.info("VEP data collected")

    df_panel_orig = load_panel(consensus_panel_file, depths_file, group_name, vep)
    LOG.info("Panel loaded with %d sites", df_panel_orig.shape[0])

    relative_mutability, omega_gene_mutabilities = load_mutabilities(
        relative_mutability_file, omega_mutability_file, df_panel_orig, group_name
    )

    curves_folder = f"{group_name}.curves"
    os.makedirs(curves_folder, exist_ok=True)
    LOG.debug("Curves will be written to %s", curves_folder)

    # df_panel represents the total number of mutable sites,
    # either genomic or residue sites
    for impact in CONSEQUENCES_CATEGORIES.keys():
        LOG.debug("Processing impact category '%s'", impact)
        df_panel = df_panel_orig[df_panel_orig["IMPACT"].isin(CONSEQUENCES_CATEGORIES[impact])]

        relative_mutability_panel = relative_mutability[
            relative_mutability["IMPACT"].isin(CONSEQUENCES_CATEGORIES[impact])
        ]

        LOG.info("Panel filtered with %d sites for %s mutations", df_panel.shape[0], impact)
        mutations_lite = pd.merge(
            mutations,
            df_panel[["CHROM", "POS", "REF", "ALT", "DEPTH", "GENE", "AACHANGE", "RESIDUE"]],
            on=["CHROM", "POS", "REF", "ALT"],
            how="inner",
        )
        LOG.debug("Impact '%s': %d mutations matched to panel sites", impact, mutations_lite.shape[0])

        if "genomic" in resolution:
            mutations_genomic = compute_mutation_rates(
                mutations_lite,
                group_name,
                impact,
                subsampling_rates,
                regions="genomic",
                groupby_keys=["GENE", "POS"],
                output_folder=curves_folder,
            )
        if "aminoacid_change" in resolution:
            mutations_aminoacid_change = compute_mutation_rates(
                mutations_lite,
                group_name,
                impact,
                subsampling_rates,
                regions="aminoacid_change",
                groupby_keys=["GENE", "AACHANGE"],
                output_folder=curves_folder,
            )
        if "residue" in resolution:
            mutations_residue = compute_mutation_rates(
                mutations_lite,
                group_name,
                impact,
                subsampling_rates,
                regions="residue",
                groupby_keys=["GENE", "RESIDUE"],
                output_folder=curves_folder,
            )
        LOG.info("Mutation rates computed")

        # load mutations
        mutations_dict = {
            "genomic": mutations_genomic if "genomic" in resolution else None,
            "aminoacid_change": mutations_aminoacid_change if "aminoacid_change" in resolution else None,
            "residue": mutations_residue if "residue" in resolution else None,
        }

        # load panel
        df_panel_dict = {
            "genomic": df_panel.groupby(["POS", "GENE"]).agg({"DEPTH": "mean"}).reset_index()
            if "genomic" in resolution
            else None,
            "aminoacid_change": df_panel.groupby(["AACHANGE", "GENE"]).agg({"DEPTH": "mean"}).reset_index()
            if "aminoacid_change" in resolution
            else None,
            "residue": df_panel.groupby(["RESIDUE", "GENE"]).agg({"DEPTH": "mean"}).reset_index()
            if "residue" in resolution
            else None,
        }
        LOG.debug(
            "Impact '%s': panel grouped per resolution -> %s",
            impact,
            {k: (v.shape[0] if v is not None else None) for k, v in df_panel_dict.items()},
        )

        for specific_resolution in resolution.split(","):
            LOG.info("Plotting empirical discovery for %s sites", specific_resolution)
            LOG.debug("Writing PDFs to %s/%s_%s_*.pdf", curves_folder, specific_resolution, impact)
            with (
                PdfPages(f"{curves_folder}/{specific_resolution}_{impact}_empirical.pdf") as empirical_pdf,
                PdfPages(f"{curves_folder}/{specific_resolution}_{impact}_theoretical_empirical.pdf") as combined_pdf,
                PdfPages(f"{curves_folder}/{specific_resolution}_{impact}_slopes.pdf") as slope_pdf,
            ):
                main_empirical(
                    group_name,
                    mutations_dict[specific_resolution],
                    df_panel_dict[specific_resolution],
                    omega_gene_mutabilities,
                    relative_mutability_panel,
                    subsampling_rates,
                    sites=specific_resolution,
                    impact=impact,
                    logscale=False,
                    empirical_pdf=empirical_pdf,
                    combined_pdf=combined_pdf,
                    slope_pdf=slope_pdf,
                    output_folder=curves_folder,
                )
    # no per-gene files are written anymore; PDFs are closed by their context managers


if __name__ == "__main__":
    cli()

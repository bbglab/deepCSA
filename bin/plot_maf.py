#!/usr/bin/env python


import json

import click
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from matplotlib.backends.backend_pdf import PdfPages

from read_utils import custom_na_values
from utils import contexts_formatted
from utils_filter import filter_maf
from utils_plot import snv_color


def subset_mutation_dataframe(mutations_file, json_filters):
    """
    INFO
    """
    # Load your MAF DataFrame (raw_annotated_maf)
    raw_annotated_maf = pd.read_csv(mutations_file, sep="\t", header=0, na_values=custom_na_values)

    data_tuples = []

    # Load the filter criteria from the JSON file
    with open(json_filters, "r") as file:
        filter_criteria = json.load(file)

        # Convert the dictionary into a list of tuples
        for key, value in filter_criteria.items():
            if isinstance(value, list):
                for item in value:
                    data_tuples.append((key, item))
            else:
                data_tuples.append((key, value))
        print(data_tuples)

    if len(data_tuples) > 0:
        # Filter the annotated maf using the described filters
        print("MAF subset")
        return filter_maf(raw_annotated_maf, data_tuples)

    return raw_annotated_maf


def plot_mutations_per_sample(sample_name, maf, sample_column_name="SAMPLE_ID"):
    muts_per_sample = maf.groupby(sample_column_name).size().to_frame("NUM_MUTS").reset_index()

    # Calculate the length of the longest sample name
    max_label_length = muts_per_sample[sample_column_name].astype(str).str.len().max()

    # Determine the rotation angle and adjust figure size accordingly
    rotation_angle = 90 if max_label_length > 7 else 30  # Adjust threshold as needed
    # fig_height = 4 + (max_label_length / 10) * 2  # Adjust multiplier as needed
    # # Calculate the figure width based on the number of samples
    # fig_width = min(18, max(2, len(muts_per_sample) * 0.5))

    # # Create the figure and axis
    # fig, ax = plt.subplots(figsize=(fig_width, fig_height))

    fig, ax = plt.subplots(figsize=(18, 4))
    sns.barplot(data=muts_per_sample, x=sample_column_name, y="NUM_MUTS", ax=ax, palette=["salmon"], dodge=False)
    plt.xticks(rotation=rotation_angle)
    plt.xlabel("")
    plt.ylabel("Number of mutations", fontsize=14)
    ax.set_title(f"Somatic mutations in {sample_name}")
    plt.tight_layout()

    return fig


def plot_mutations_per_gene(sample_name, maf, parameters={}):
    default_vals = {"gene_column_name": "SYMBOL", "minimum_muts": 5, "annotation": True}
    default_vals.update(parameters)

    muts_per_gene = maf.groupby(default_vals["gene_column_name"]).size().to_frame("NUM_MUTS")
    muts_per_gene = muts_per_gene[muts_per_gene["NUM_MUTS"] >= default_vals["minimum_muts"]].reset_index()

    # # Calculate the length of the longest sample name
    # max_label_length = muts_per_gene[default_vals['gene_column_name']].str.len().max()

    # # Determine the rotation angle and adjust figure size accordingly
    # rotation_angle = 30 if max_label_length > 10 else 0  # Adjust threshold as needed
    # fig_height = 4 + (max_label_length / 10) * 2  # Adjust multiplier as needed
    # # Calculate the figure width based on the number of samples
    # fig_width = min(18, max(2, len(muts_per_gene) * 0.5))

    # # Create the figure and axis
    # fig, ax = plt.subplots(figsize=(fig_width, fig_height))
    fig, ax = plt.subplots(figsize=(18, 4))

    muts_per_gene = muts_per_gene.sort_values(by="NUM_MUTS", ascending=False).reset_index(drop=True)

    # Plot the barplot
    sns.barplot(data=muts_per_gene, x=default_vals["gene_column_name"], y="NUM_MUTS", ax=ax, color="salmon")
    if default_vals["annotation"]:
        # Calculate the maximum height of the bars
        max_height = max(bar.get_height() for bar in ax.patches)

        # Set the spacing above the bars for annotations
        annotation_spacing = max_height * 0.05  # Adjust this value as needed

        # Increase y-axis limits to accommodate annotations
        y_min, y_max = ax.get_ylim()
        ax.set_ylim(y_min, y_max + annotation_spacing)

        # Add annotations above each bar
        for bar in ax.patches:
            height = bar.get_height()
            ax.annotate(
                format(height, ".0f"),
                (bar.get_x() + bar.get_width() / 2, height),
                ha="center",
                va="bottom",
                fontsize=12,
                xytext=(0, 3),
                textcoords="offset points",
            )

    ax.set_xlabel("Genes", fontsize=14)
    ax.set_ylabel("Number mutations", fontsize=14)

    plt.xticks(fontsize=10, rotation=90)
    plt.yticks(fontsize=12)
    plt.tick_params(axis="x", which="major", labelsize=14)
    ax.set_title(f"Mutations per gene in {sample_name}")
    plt.tight_layout()

    return fig


def plot_filter_stats(
    df, x_axis_group, hue_group, logy=False, stacked=True, fig_width=20, fig_height=5, max_groups_per_plot=30
):
    """
    Only admits two variables to combine, ideally
    the x_axis_group variable should be sample or
    gene symbol
    """

    # Get the unique values of x_axis_group
    unique_x_values = sorted(df[x_axis_group].unique())

    print(f"Unique values for {x_axis_group}: {len(unique_x_values)}")

    # Check if the number of unique values exceeds the maximum
    num_unique_x_values = len(unique_x_values)
    if num_unique_x_values > max_groups_per_plot:
        # Calculate the number of plots needed
        num_plots = int(np.ceil(num_unique_x_values / max_groups_per_plot))

        # Split the unique x values into chunks for each plot
        x_chunks = np.array_split(unique_x_values, num_plots)

        # Iterate over the x chunks and create separate plots
        fig_list = []
        for i, x_chunk in enumerate(x_chunks):
            # Filter the dataframe to include only the rows with x values in the current chunk
            subset_df = df[df[x_axis_group].isin(x_chunk)]

            # Plot the data for the current chunk
            if stacked:
                gp_df = (
                    subset_df.groupby([x_axis_group, hue_group], dropna=False)
                    .size()
                    .to_frame("number_mutations")
                    .reset_index()
                    .pivot(columns=hue_group, index=x_axis_group, values="number_mutations")
                )

                if hue_group == "MUTTYPE":
                    gp_df = gp_df.drop("-", axis="columns", errors="ignore")
                    print("Using custom colors for MUTTYPE")
                    # Create a new figure for each plot
                    fig, ax = plt.subplots(1, 1)
                    fig.set_size_inches(fig_width, fig_height)
                    plt.xticks(rotation=90)
                    plt.title(
                        f"Plotting mutations per {x_axis_group} colored by {hue_group} (Plot {i + 1}/{num_plots})"
                    )
                    gp_df.plot(
                        kind="bar", stacked=True, ax=ax, color=[snv_color.get(col, "grey") for col in gp_df.columns]
                    )
                    plt.tight_layout()
                    fig_list.append(fig)
                    plt.close()

                    # Create a new figure for each plot
                    fig, ax = plt.subplots(1, 1)
                    fig.set_size_inches(fig_width, fig_height)
                    plt.xticks(rotation=90)
                    plt.title(
                        f"Plotting mutations per {x_axis_group} colored by {hue_group} (Plot {i + 1}/{num_plots})"
                    )
                    # normalize stacked bars to proportions
                    gp_df_normalized = gp_df.div(gp_df.sum(axis=1), axis=0)
                    gp_df_normalized.plot(
                        kind="bar", stacked=True, ax=ax, color=[snv_color.get(col, "grey") for col in gp_df.columns]
                    )
                    plt.tight_layout()
                    fig_list.append(fig)
                    plt.close()

                else:
                    # Create a new figure for each plot
                    fig, ax = plt.subplots(1, 1)
                    fig.set_size_inches(fig_width, fig_height)
                    plt.xticks(rotation=90)
                    plt.title(
                        f"Plotting mutations per {x_axis_group} colored by {hue_group} (Plot {i + 1}/{num_plots})"
                    )
                    gp_df.plot(kind="bar", stacked=True, ax=ax)
                    plt.tight_layout()
                    fig_list.append(fig)
                    plt.close()

                    # Create a new figure for each plot
                    fig, ax = plt.subplots(1, 1)
                    fig.set_size_inches(fig_width, fig_height)
                    plt.xticks(rotation=90)
                    plt.title(
                        f"Plotting mutations per {x_axis_group} colored by {hue_group} (Plot {i + 1}/{num_plots})"
                    )
                    # normalize stacked bars to proportions
                    gp_df_normalized = gp_df.div(gp_df.sum(axis=1), axis=0)
                    gp_df_normalized.plot(kind="bar", stacked=True, ax=ax)
                    plt.tight_layout()
                    fig_list.append(fig)
                    plt.close()

            else:
                # Create a new figure for each plot
                fig, ax = plt.subplots(1, 1)
                fig.set_size_inches(fig_width, fig_height)
                plt.xticks(rotation=90)
                plt.title(f"Plotting mutations per {x_axis_group} colored by {hue_group} (Plot {i + 1}/{num_plots})")
                gp_df = (
                    subset_df.groupby([x_axis_group, hue_group], dropna=False)
                    .size()
                    .to_frame("number_mutations")
                    .reset_index()
                )
                gp_df = gp_df.fillna("FALSE")
                sns.barplot(data=gp_df, x=x_axis_group, y="number_mutations", hue=hue_group, ax=ax)
                if logy:
                    ax.set_yscale("log")
                plt.tight_layout()
                fig_list.append(fig)
                plt.close()

        return fig_list

    else:
        fig_list = []
        if stacked:
            gp_df = (
                df.groupby([x_axis_group, hue_group], dropna=False)
                .size()
                .to_frame("number_mutations")
                .reset_index()
                .pivot(columns=hue_group, index=x_axis_group, values="number_mutations")
            )
            if hue_group == "MUTTYPE":
                # Plot all x values in a single plot
                fig, ax = plt.subplots(1, 1)
                fig.set_size_inches(fig_width, fig_height)
                plt.xticks(rotation=90)
                plt.title(f"Plotting mutations per {x_axis_group} colored by {hue_group}")
                gp_df = gp_df.drop("-", axis="columns", errors="ignore")
                print("Using custom colors for MUTTYPE")
                gp_df.plot(kind="bar", stacked=True, ax=ax, color=[snv_color.get(col, "grey") for col in gp_df.columns])
                plt.tight_layout()
                fig_list.append(fig)
                plt.close()

                # Plot all x values in a single plot
                fig, ax = plt.subplots(1, 1)
                fig.set_size_inches(fig_width, fig_height)
                plt.xticks(rotation=90)
                plt.title(f"Plotting mutations per {x_axis_group} colored by {hue_group}")
                # normalize stacked bars to proportions
                gp_df_normalized = gp_df.div(gp_df.sum(axis=1), axis=0)
                gp_df_normalized.plot(
                    kind="bar", stacked=True, ax=ax, color=[snv_color.get(col, "grey") for col in gp_df.columns]
                )
                plt.tight_layout()
                fig_list.append(fig)
                plt.close()
            else:
                # Plot all x values in a single plot
                fig, ax = plt.subplots(1, 1)
                fig.set_size_inches(fig_width, fig_height)
                plt.xticks(rotation=90)
                plt.title(f"Plotting mutations per {x_axis_group} colored by {hue_group}")
                gp_df.plot(kind="bar", stacked=True, ax=ax)
                plt.tight_layout()
                fig_list.append(fig)
                plt.close()

                # Plot all x values in a single plot
                fig, ax = plt.subplots(1, 1)
                fig.set_size_inches(fig_width, fig_height)
                plt.xticks(rotation=90)
                plt.title(f"Plotting mutations per {x_axis_group} colored by {hue_group}")
                # normalize stacked bars to proportions
                gp_df_normalized = gp_df.div(gp_df.sum(axis=1), axis=0)
                gp_df_normalized.plot(kind="bar", stacked=True, ax=ax)
                plt.tight_layout()
                fig_list.append(fig)
                plt.close()

        else:
            # Plot all x values in a single plot
            fig, ax = plt.subplots(1, 1)
            fig.set_size_inches(fig_width, fig_height)
            plt.xticks(rotation=90)
            plt.title(f"Plotting mutations per {x_axis_group} colored by {hue_group}")
            gp_df = (
                df.groupby([x_axis_group, hue_group], dropna=False).size().to_frame("number_mutations").reset_index()
            )
            gp_df = gp_df.fillna("FALSE")
            sns.barplot(data=gp_df, x=x_axis_group, y="number_mutations", hue=hue_group, ax=ax)
            if logy:
                ax.set_yscale("log")
            plt.tight_layout()
            fig_list.append(fig)
            plt.close()

        return fig_list


def filter_wrapper(sample_name, maf, parameters={}):
    var_to_plot = parameters.get("variable", "SAMPLE_ID")
    filters_to_plot = parameters.get("filter_list", ["no_pileup_support", "n_rich"])

    fig_list = []

    for filt in filters_to_plot:
        if f"FILTER.{filt}" not in maf.columns:
            continue
        fig = plot_filter_stats(maf, var_to_plot, f"FILTER.{filt}")
        if type(fig) == list:
            for subfig in fig:
                fig_list.append(subfig)
        else:
            fig_list.append(fig)

    return fig_list


def variable_plot_wrapper(sample_name, maf, parameters={}):
    var_to_plot = parameters.get("variable", "SAMPLE_ID")
    vars_to_plot = parameters.get("columns_list", ["canonical_Consequence_broader", "TYPE"])

    fig_list = []

    for varp in vars_to_plot:
        print(f"Plotting {varp} for {var_to_plot}")
        fig = plot_filter_stats(maf, var_to_plot, f"{varp}")
        if type(fig) == list:
            for subfig in fig:
                fig_list.append(subfig)
        else:
            fig_list.append(fig)

    return fig_list


def plot_mutation_counts(maf, count_column):

    hue_order = ["1", "2", "3", "4", "5", "6", "7", "8", "9", "10+"]

    # Convert 'ALT_DEPTH' values to '10+'
    maf["ALT_DEPTH_cat"] = maf[count_column].apply(lambda x: "10+" if x >= 10 else str(x))

    maf["SAMPLE_ID"] = maf["SAMPLE_ID"].astype(str)
    maf = maf.sort_values(by="SAMPLE_ID")
    sample_order = sorted(maf["SAMPLE_ID"].unique())

    fig, ax = plt.subplots(figsize=(max(5, len(sample_order) * 0.15), 5))

    # Plot stacked barplot
    sns.histplot(
        data=maf,
        x="SAMPLE_ID",
        hue="ALT_DEPTH_cat",
        multiple="fill",
        stat="proportion",
        color=None,
        discrete=True,
        hue_order=hue_order,
        shrink=0.8,
        legend=True,
        ax=ax,
    )

    ax.set_xlabel("")
    ax.set_ylabel(f"Proportion of mutations with\nalternate reads count of N\n{count_column}")
    ax.set_xticklabels(ax.get_xticklabels(), rotation=90)

    sns.move_legend(ax, "upper left", bbox_to_anchor=(1, 1), title="Number of\nalternate\nreads")
    sns.despine()

    plt.tight_layout()

    return fig


def plot_mutation_counts_by_muttype(maf, count_column, per_sample=False):
    """
    Additional version of plot_mutation_counts: shows the proportion of
    mutations per number of mutated reads (count_column), broken down by
    mutation type (CONTEXT_MUT).

    per_sample=False : all samples combined into a single plot
                       (x = number of mutated reads, hue = CONTEXT_MUT)
    per_sample=True  : one subplot per sample, each showing
                       (x = number of mutated reads, hue = CONTEXT_MUT)
    """
    # Work on a copy to avoid modifying the original dataframe
    maf = maf.copy()
    cat_col = f"{count_column}_cat"

    # Convert count values to '10+'
    maf[cat_col] = maf[count_column].apply(lambda x: "10+" if x >= 10 else str(x))

    maf["SAMPLE_ID"] = maf["SAMPLE_ID"].astype(str)
    maf = maf.sort_values(by=["MUTTYPE", "CONTEXT_MUT", "SAMPLE_ID"])
    sample_order = sorted(maf["SAMPLE_ID"].unique())

    # Mutation type order and colors (consistent with snv_color)
    muttype_order = contexts_formatted

    # Count order: 1, 2, ..., 9, 10+
    count_order = [str(i) for i in range(1, 10)] + ["10+"]
    # Use categorical dtype to enforce the correct x-axis order
    maf[cat_col] = pd.Categorical(maf[cat_col], categories=count_order, ordered=True)

    if not per_sample:
        # Combined samples: x = number of mutated reads, hue = MUTTYPE
        fig, ax = plt.subplots(figsize=(13, 5))

        sns.histplot(
            data=maf,
            x="CONTEXT_MUT",
            hue=cat_col,
            multiple="fill",
            stat="proportion",
            discrete=True,
            shrink=0.8,
            legend=True,
            ax=ax,
        )

        ax.set_xlabel("Mutation type")
        ax.set_ylabel("Proportion of mutations")
        ax.set_title("Proportion of mutations per number of mutated reads per mutation type\n(all samples combined)")
        ax.set_xticklabels(ax.get_xticklabels(), rotation=45, fontsize=5)

        sns.move_legend(ax, "upper left", bbox_to_anchor=(1, 1), title=f"Number of\nmutated\nreads\n({count_column})")
        sns.despine()

        plt.tight_layout()

        return fig
    else:
        # Per-sample: grid of subplots, one per sample
        n_samples = len(sample_order)
        n_cols = min(3, n_samples)
        n_rows = int(np.ceil(n_samples / n_cols))
        fig, axes = plt.subplots(n_rows, n_cols, figsize=(5 * n_cols, 4 * n_rows), squeeze=False)

        for i, sample in enumerate(sample_order):
            ax = axes[i // n_cols][i % n_cols]
            sample_maf = maf[maf["SAMPLE_ID"] == sample]

            sns.histplot(
                data=sample_maf,
                x=cat_col,
                hue="CONTEXT_MUT",
                multiple="fill",
                stat="proportion",
                discrete=True,
                hue_order=muttype_order,
                shrink=0.8,
                legend=True,
                ax=ax,
            )

            ax.set_xlabel(f"Number of mutated reads ({count_column})")
            ax.set_ylabel("Proportion of mutations")
            ax.set_title(sample)
            ax.set_xticklabels(ax.get_xticklabels(), rotation=45, fontsize=5)

            sns.move_legend(ax, "upper left", bbox_to_anchor=(1, 1), title="Mutation type")
            sns.despine()

        # Hide unused subplots
        for j in range(n_samples, n_rows * n_cols):
            axes[j // n_cols][j % n_cols].set_visible(False)

        plt.tight_layout()

        return fig


dict_plotname2func = {
    "per_gene": plot_mutations_per_gene,
    "per_sample": plot_mutations_per_sample,
    "filter_stats": filter_wrapper,
    "plot_stats": variable_plot_wrapper,
}


def plot_manager(sample_name, maf, out_maf, plotting_criteria_file):
    # Load the filter criteria from the JSON file
    with open(plotting_criteria_file, "r") as file:
        plotting_criteria = json.load(file)

    for suffix, criteria_list in plotting_criteria.items():
        suffix = suffix.strip(".")

        with PdfPages(f"{out_maf}.{suffix}.pdf") as pdf:
            for criterion in criteria_list:
                if criterion.startswith("filter_stats"):
                    main_criterion = criterion.split(" ")[0]
                    gene_or_sample = criterion.split(" ")[1]
                    filters = criterion.split(" ")[2].split(",")
                    fig_lisst = dict_plotname2func[main_criterion](
                        sample_name, maf, parameters={"variable": gene_or_sample, "filter_list": filters}
                    )
                    for ff in fig_lisst:
                        pdf.savefig(ff)

                elif criterion.startswith("plot_stats"):
                    main_criterion = criterion.split(" ")[0]
                    gene_or_sample = criterion.split(" ")[1]
                    cols = criterion.split(" ")[2].split(",")
                    print(f"Plotting : {main_criterion} {gene_or_sample} {cols}")
                    fig_lisst = dict_plotname2func[main_criterion](
                        sample_name, maf, parameters={"variable": gene_or_sample, "columns_list": cols}
                    )
                    for ff in fig_lisst:
                        pdf.savefig(ff)

                elif " " in criterion:
                    main_criterion = criterion.split(" ")[0]
                    additional_params = {x.split(":")[0]: x.split(":")[1] for x in criterion.split(" ")[1:]}
                    fig1 = dict_plotname2func[main_criterion](sample_name, maf, parameters=additional_params)
                    pdf.savefig(fig1)
                    plt.close()

                else:
                    dict_plotname2func[criterion](sample_name, maf)
                    pdf.savefig()
                    plt.close()

            # add mutation counts plot
            fig = plot_mutation_counts(maf, "ALT_DEPTH")
            pdf.savefig(fig)
            plt.close()

            fig = plot_mutation_counts(maf, "ALT_DEPTH_AM")
            pdf.savefig(fig)
            plt.close()

            # add mutation counts per mutation type plots
            for count_column in ["ALT_DEPTH", "ALT_DEPTH_AM"]:
                # all samples combined
                fig = plot_mutation_counts_by_muttype(maf, count_column, per_sample=False)
                pdf.savefig(fig)
                plt.close()

                # # per sample
                # fig = plot_mutation_counts_by_muttype(maf, count_column, per_sample=True)
                # pdf.savefig(fig)
                # plt.close()


# TODO add VAF distribution plot
# if plottingDist:
#     fig, (ax1, ax2) = plt.subplots(1, 2, figsize = [14, 4])
#     fig.suptitle(f"Sample {sample}")

#     sns.histplot(dat_full, x="VAF", bins = n_bins,
#                     ax = ax1
#                 )
#     sns.histplot(dat_full[dat_full["VAF"] < subset_val], x="VAF", bins= n_bins,
#                     ax = ax2
#                 )

#     # ax1.axvline(0, color = 'r', linestyle = '--')
#     # ax1.axvline(subset_val, color = 'r', linestyle = '--')

#     ax1.set_xlabel("VAF")
#     ax2.set_xlabel("VAF")
#     plt.show()


@click.command()
@click.option("--sample_name", type=str, required=True, help="Name of the sample being processed.")
@click.option("--mut_file", type=click.Path(exists=True), required=True, help="Input mutation file")
@click.option("--out_maf", type=click.Path(), required=False, help="Output MAF file")
@click.option(
    "--json_filters", type=click.Path(exists=True), required=True, help="Input mutation filtering criteria file"
)
@click.option("--req_plots", type=click.Path(exists=True), required=True, help="Plotting criteria file")
def main(sample_name, mut_file, out_maf, json_filters, req_plots):
    """
    CLI entry point for processing MAF and generating plots.
    """
    maf = subset_mutation_dataframe(mut_file, json_filters)
    plot_manager(sample_name, maf, out_maf, req_plots)


if __name__ == "__main__":
    main()

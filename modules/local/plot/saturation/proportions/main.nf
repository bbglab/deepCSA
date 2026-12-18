process PLOT_SATURATION_PROPORTIONS {

    tag "$meta.id"
    label 'cpu_low'

    label 'deepcsa_core'

    input:
    tuple val(meta) , path(mutations)
    tuple val(meta1), path(panel_file)
    tuple val(meta2), path(captured_panel_rich)
    tuple val(meta3), path(expanded_panel, stageAs: "expanded_panel.tsv")

    output:
    tuple val(meta), path("**.pdf")   , optional : true ,  emit: plots
    tuple val(meta), path("**.tsv.gz"), optional : true ,  emit: saturation_tables
    path "versions.yml"                                 , topic: versions


    script:
    def prefix = task.ext.prefix ?: ""
    prefix = "${meta.id}${prefix}"
    """
    mkdir ${prefix}.plots
    plot_gene_saturation_percentage.py \\
                    --rich-panel ${captured_panel_rich} \\
                    --expanded-panel ${expanded_panel} \\
                    --consensus-panel ${panel_file} \\
                    --maf ${mutations} \\
                    --plots-dir ${prefix}.plots
    ##                    --genes
    ##                    --grouping-modes

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //g')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: ""
    prefix = "${meta.id}${prefix}"
    """
    mkdir ${prefix}.plots
    touch ${prefix}.plots/saturation_genes.pdf
    touch ${prefix}.plots/saturation_genes_byfreq.pdf
    touch ${prefix}.plots/proportion_of_mutated.protein_position.tsv.gz
    touch ${prefix}.plots/proportion_of_mutated.protein_position.by_freq.tsv.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //g')
    END_VERSIONS
    """
}

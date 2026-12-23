process ANNOTATE_DEPTHS {
    tag "${meta.id}"

    label 'deepcsa_core'

    input:
    tuple val(meta) , path(depths)
    tuple val(meta2), path(panel_all)
    tuple val(meta3), path(consensus_panel)
    path (json_groups)
    path (mask_matrix)
    path (input_csv)

    output:
    path("*.depths.annotated.tsv.gz")                           , emit: annotated_depths
    tuple val(meta), path("all_samples_indv.depths.tsv.gz")     , emit: all_samples_depths
    tuple val(meta), path("all_samples_indv_consensus.depths.tsv.gz"), emit: all_samples_consensus_depths
    path "versions.yml"                                         , topic: versions


    script:
    def chunk_size = task.ext.chunk_size ?: 100000
    """
    cut -f 1,2,9 ${panel_all} | uniq > ${panel_all}.contexts
    cut -f 1,2 ${consensus_panel} | uniq > ${consensus_panel}.contexts
    depths_merge_annotation.py \\
        --annotation ${panel_all}.contexts \\
        --depths ${depths} \\
        --json_file ${json_groups} \\
        --mask-matrix ${mask_matrix} \\
        --consensus-panel ${consensus_panel}.contexts \\
        --chunk-size ${chunk_size} \\
        --input-csv ${input_csv}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //g')
    END_VERSIONS
    """

    stub:
    """
    touch all_samples_indv.depths.tsv.gz
    touch all_samples_indv_consensus.depths.tsv.gz
    touch all_samples.consensus.depths.annotated.tsv.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //g')
    END_VERSIONS
    """
}

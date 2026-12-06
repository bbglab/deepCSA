process FILTERING_REPORT {

    tag "$meta.id"
    label 'process_high'

    label 'deepcsa_core'

    input:
    tuple val(meta) , path(maf)
    tuple val(meta2), path(somatic_maf)


    output:
    tuple val(meta) , path("*.tsv") ,                   emit: comparison_tables
    tuple val(meta2), path("*.pdf") ,   optional:true,  emit: comparison_plots
    path "versions.yml" ,                               topic: versions

    script:
    def prefix = task.ext.prefix ?: "filtering_report"
    def filters = task.ext.filters ? "--filters \"${task.ext.filters}\"" : ""
    def somatic_filters = task.ext.somatic_filters ? "--somatic-filters \"${task.ext.somatic_filters}\"" : ""
    """
    compare_pre_post_filtering.py \\
                        --maf_path ${maf} \\
                        --somatic_maf ${somatic_maf} \\
                        --output-prefix ${prefix} \\
                        ${filters} \\
                        ${somatic_filters}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //g')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "prepost"
    """
    touch ${prefix}.tsv
    touch ${prefix}.pdf

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //g')
    END_VERSIONS
    """
}

process CREATE_MASK_MATRIX {
    tag "mask_matrix"

    label 'cpu_low'
    label 'mem_low'
    label 'deepcsa_core'

    input:
    path(bed_files)  // List of sample-specific flagged position BED files
    path(cohort_bed_file)  // Single BED file with cohort-wide flagged positions

    output:
    path("flagged_positions.mask.tsv.gz")          , emit: mask_matrix
    path "versions.yml"                            , topic: versions

    script:
    def bed_args = bed_files.collect { "\"${it}\"" }.join(' --bed-files ')
    """
    create_mask_matrix.py \\
        --cohort-bed-file ${cohort_bed_file} \\
        --bed-files ${bed_args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //g')
    END_VERSIONS
    """

    stub:
    """
    touch flagged_positions.mask.tsv.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //g')
    END_VERSIONS
    """
}

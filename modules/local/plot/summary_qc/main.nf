process SUMMARY_QC {

    label 'cpu_low'
    label 'deepcsa_core'

    input:
    path (depth_per_sample)
    path (depth_per_gene)
    path (mutdensities)
    val (has_mutdensities)
    path (groups_json)
    val (run_name)
    val (run_date)

    output:
    path "summary_QC.pdf"   , emit: pdf
    path "versions.yml"     , topic: versions

    script:
    // Only pass the mutation densities when they were computed (a placeholder is staged otherwise)
    def mutdensities_arg = has_mutdensities ? "--mutdensities ${mutdensities}" : ""
    """
    qc_summary.py \\
                --depth-per-sample ${depth_per_sample} \\
                --depth-per-gene ${depth_per_gene} \\
                ${mutdensities_arg} \\
                --groups ${groups_json} \\
                --run-name "${run_name}" \\
                --run-date "${run_date}" \\
                --output summary_QC.pdf

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //g')
    END_VERSIONS
    """

    stub:
    """
    touch summary_QC.pdf

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //g')
    END_VERSIONS
    """
}

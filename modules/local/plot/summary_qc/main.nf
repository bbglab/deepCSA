process SUMMARY_QC {

    label 'cpu_low'
    label 'deepcsa_core'

    input:
    path (depth_per_sample)
    path (depth_per_gene)
    path (mutdensities)
    val (has_mutdensities)
    path (groups_json)
    path (run_info)
    path (filtering_counts)
    // staged apart: when absent it is the same placeholder file as `mutdensities`
    path (hotspots_removed, stageAs: 'hotspots/*')
    val (has_hotspots)

    output:
    path "summary_QC.pdf"   , emit: pdf
    path "versions.yml"     , topic: versions

    script:
    // Only pass the mutation densities when they were computed (a placeholder is staged otherwise)
    def mutdensities_arg = has_mutdensities ? "--mutdensities ${mutdensities}" : ""
    def hotspots_arg = has_hotspots ? "--hotspots-removed ${hotspots_removed}" : ""
    """
    qc_summary.py \\
                --depth-per-sample ${depth_per_sample} \\
                --depth-per-gene ${depth_per_gene} \\
                ${mutdensities_arg} \\
                --groups ${groups_json} \\
                --run-info ${run_info} \\
                --filtering-counts ${filtering_counts} \\
                ${hotspots_arg} \\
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

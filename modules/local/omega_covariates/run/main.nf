process OMEGA_COVARIATES_RUN {
    tag "all_samples"
    label 'cpu_medium'
    label 'process_high_memory'

    container 'docker.io/ferriolcalvet/omegacovariates:v0.1.0'

    input:
    path(mutability_tables)
    path(mutations_tables)
    path(depths_tables)
    tuple val (meta2), path(consensus_panel)
    path(context_counts)
    path(covariates)
    path(grouping_files)
    val(group)
    


    output:
    path("data.${group}.tsv")           , emit: data_grouped
    path("omega.${group}.tsv")          , emit: omega, optional: true
    path("omega.${group}.grouped.tsv")  , emit: omega_grouped
    path "versions.yml"                 , topic: versions

    script:
    def args = task.ext.args ?: ""
    """
    mkdir -p ./depths/individual
    mkdir -p ./selection/omega/preprocessing
    mkdir -p ./regions/consensuspanels

    mv ${consensus_panel} ./regions/consensuspanels/consensus.all.tsv

    for f in ${depths_tables}; do
        mv "\$f" "./depths/individual/."
    done

    for f in ${mutability_tables}; do
        mv "\$f" "./selection/omega/preprocessing/."
    done

    for f in ${mutations_tables}; do
        mv "\$f" "./selection/omega/preprocessing/."
    done

    cat > omega_covariates_config.json << EOF
    {
      "path": {
        "deepcsa_output_path": ".",
        "context_counts_path": "${context_counts}",
        "covariates_path": "${covariates}",
        "samples_path": "groups.json"
      }
    }
    EOF

    omega_covariates_run.py \\
        --config omega_covariates_config.json \\
        --outfolder . \\
        --group ${group} \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //g')
    END_VERSIONS
    """

    stub:
    """
    touch data.${group}.tsv
    touch omega.${group}.tsv
    touch omega.${group}.grouped.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //g')
    END_VERSIONS
    """
}

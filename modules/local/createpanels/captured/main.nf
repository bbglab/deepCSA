process CREATECAPTUREDPANELS {
    tag "$meta.id"

    conda "python=3.10.17 bioconda::pybedtools=0.12.0 conda-forge::polars=1.30.0 conda-forge::click=8.2.1 conda-forge::gcc_linux-64=15.1.0 conda-forge::gxx_linux-64=15.1.0"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://bbglab/deepcsa_bed:latest' :
        'bbglab/deepcsa_bed:latest' }"
        
    input:
    tuple val(meta), path(compact_captured_panel_annotation)

    output:
    path("*.all.tsv")                      , emit: captured_panel_all
    path("*.protein_affecting.tsv")        , emit: captured_panel_protein_affecting
    path("*.non_protein_affecting.tsv")    , emit: captured_panel_non_protein_affecting
    path("*.exons_splice_sites.tsv")       , emit: captured_panel_exons_splice_sites
    path("*.introns_intergenic.tsv")       , emit: captured_panel_introns_intergenic
    path("*.synonymous.tsv")               , emit: captured_panel_synonymous
    path("*.all.bed")                      , emit: captured_panel_all_bed
    path("*.protein_affecting.bed")        , emit: captured_panel_protein_affecting_bed
    path("*.non_protein_affecting.bed")    , emit: captured_panel_non_protein_affecting_bed
    path("*.exons_splice_sites.bed")       , emit: captured_panel_exons_splice_sites_bed
    path("*.introns_intergenic.bed")       , emit: captured_panel_introns_intergenic_bed
    path("*.synonymous.bed")               , emit: captured_panel_synonymous_bed
    path "versions.yml"                    , topic: versions


    script:
    def prefix = task.ext.prefix ?: ""
    prefix = "${meta.id}${prefix}"
    def remove_chrM = task.ext.remove_chrM ? "--remove_chrM" : ""
    """
    create_panel_versions.py \\
        --compact-annot-panel-path ${compact_captured_panel_annotation} \\
        --output ${prefix} \\
        ${remove_chrM};
    
    mkdir temp_sort_directory;

    for captured_panel in \$(ls -l *.tsv | grep -v '^l' | awk '{print \$NF}'); do
        bedtools merge \\
            -i <(
                tail -n +2 \$captured_panel | \\
                awk -F'\\t' '{print \$1, \$2-1, \$2}' OFS='\\t' | \\
                sort -k1,1 -k2,2n -T temp_sort_directory | uniq
            ) > \${captured_panel%.tsv}.bed;
    done

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //g')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: ""
    prefix = "${meta.id}${prefix}"
    """
    touch ${prefix}.all.tsv
    touch ${prefix}.protein_affecting.tsv
    touch ${prefix}.non_protein_affecting.tsv
    touch ${prefix}.exons_splice_sites.tsv
    touch ${prefix}.introns_intergenic.tsv
    touch ${prefix}.all.bed
    touch ${prefix}.protein_affecting.bed
    touch ${prefix}.non_protein_affecting.bed
    touch ${prefix}.exons_splice_sites.bed
    touch ${prefix}.introns_intergenic.bed

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //g')
    END_VERSIONS
    """
}

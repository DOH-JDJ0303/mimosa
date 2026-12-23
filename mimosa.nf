process MIMOSA {
    tag "$meta.id"
    container 'mimosa:1.0.0'
    cpus 2
    memory '4 GB'

    input:
    tuple val(meta), path(contigs), path(refs)

    output:
    tuple val(meta), path("out/*.fa.gz"),        emit: fasta, optional: true
    tuple val(meta), path("out/*.jsonl.gz"),     emit: jsonl, optional: true
    tuple val(meta), path("out/*-summary.csv"), emit: summary

    script:
    def args = task.ext.args ?: ''
    """
    export PYTHON_CPU_COUNT=${task.cpus}
    mimosa $refs $contigs --outdir out --prefix ${meta.id} $args
    """
}

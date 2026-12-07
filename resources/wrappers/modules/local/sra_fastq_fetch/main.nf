process SRA_FASTQ_FETCH {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/f6/f6a69a81750a1808471528b20358f5f03b555d0333d622e2f3e47e33700a6718/data' :
        'community.wave.seqera.io/library/fastq-dl:4.0.1--fd5420f75c055a44' }"

    input:
    tuple val(meta), path(accessions_file), path(existing_dir)
    val accessions
    val source_priority
    val max_concurrent
    val threads
    val include_technical
    val verify_gzip
    val max_retries

    output:
    tuple val(meta), path("*.fastq.gz")             , emit: reads, optional: true
    tuple val(meta), path("samplesheet.csv")        , emit: samplesheet
    tuple val(meta), path("run_metadata.tsv")       , emit: run_metadata
    tuple val(meta), path("download_manifest.json") , emit: manifest
    path "versions.yml"                             , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args           = task.ext.args ?: ''
    def acc_opt        = accessions ? "--accessions '${accessions}'" : ''
    def acc_file_opt   = accessions_file ? "--accessions_file '${accessions_file}'" : ''
    def existing_opt   = existing_dir ? "--existing_dir '${existing_dir}'" : ''
    def eff_threads    = threads ?: task.cpus
    def tech_flag      = include_technical ? 'true' : 'false'
    def verify_flag    = verify_gzip ? 'true' : 'false'
    """
    python3 "${moduleDir}/bin/fetch_sra_fastq.py" \\
        --outdir . \\
        ${acc_opt} \\
        ${acc_file_opt} \\
        ${existing_opt} \\
        --source_priority '${source_priority}' \\
        --max_concurrent '${max_concurrent}' \\
        --threads '${eff_threads}' \\
        --include_technical '${tech_flag}' \\
        --verify_gzip '${verify_flag}' \\
        --max_retries '${max_retries}' \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version 2>&1 | sed 's/Python //g')
        sra_fastq_fetch: 1.0.0
    END_VERSIONS
    """

    stub:
    """
    python3 - <<'PY'
import gzip, json
from pathlib import Path

r1 = b"@read1/1\\nACGTACGT\\n+\\nIIIIIIII\\n"
r2 = b"@read1/2\\nTGCATGCA\\n+\\nIIIIIIII\\n"
with gzip.open("SRR000001_1.fastq.gz", "wb") as fh:
    fh.write(r1)
with gzip.open("SRR000001_2.fastq.gz", "wb") as fh:
    fh.write(r2)
Path("samplesheet.csv").write_text(
    "sample,fastq_1,fastq_2\\nSRR000001,SRR000001_1.fastq.gz,SRR000001_2.fastq.gz\\n",
    encoding="utf-8",
)
Path("run_metadata.tsv").write_text(
    "run_accession\\texperiment_accession\\tstudy_accession\\tsample_accession\\tsample_name\\tlibrary_layout\\tlibrary_strategy\\tsource_used\\tstatus\\tfastq_files\\ttotal_bytes\\n"
    "SRR000001\\tSRX000001\\tSRP000001\\tSRS000001\\tstub_sample\\tPAIRED\\tRNA-Seq\\tstub\\tsucceeded\\tSRR000001_1.fastq.gz;SRR000001_2.fastq.gz\\t100\\n",
    encoding="utf-8",
)
Path("download_manifest.json").write_text(
    json.dumps(
        {
            "schema_version": 1,
            "source_priority": "ena_first",
            "max_concurrent": 2,
            "threads": 1,
            "include_technical": True,
            "verify_gzip": True,
            "succeeded": 1,
            "reused": 0,
            "failed": 0,
            "runs": [
                {
                    "run_accession": "SRR000001",
                    "status": "succeeded",
                    "source_used": "stub",
                    "fastq_files": ["SRR000001_1.fastq.gz", "SRR000001_2.fastq.gz"],
                    "files": [],
                    "total_bytes": 100,
                    "mirror_attempts": [],
                    "duration_s": 0.0,
                    "error": None,
                }
            ],
        },
        indent=2,
    ) + "\\n",
    encoding="utf-8",
)
PY

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version 2>&1 | sed 's/Python //g')
        sra_fastq_fetch: 1.0.0
    END_VERSIONS
    """
}

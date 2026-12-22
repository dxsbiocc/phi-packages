def sq(s) {
    return s == null ? '' : s.toString().replace("'", "'\"'\"'")
}

process SRA_FASTQ_FETCH {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/f6/f6a69a81750a1808471528b20358f5f03b555d0333d622e2f3e47e33700a6718/data' :
        'community.wave.seqera.io/library/fastq-dl:4.0.1--fd5420f75c055a44' }"

    input:
    tuple val(meta), path(accessions_file, stageAs: 'inputs_acc/*'), path(existing_dir, stageAs: 'inputs_existing_dir')
    val accessions
    val source_priority
    val max_concurrent
    val threads
    val include_technical
    val verify_gzip
    val max_retries
    val target_pipeline
    val strandedness
    val sample_id_by
    val path_mode
    val samplesheet_fastq_dir

    output:
    tuple val(meta), path("*.fastq.gz")             , emit: reads, optional: true
    tuple val(meta), path("samplesheet.csv")        , emit: samplesheet
    tuple val(meta), path("samplesheet.tsv")        , emit: samplesheet_tsv, optional: true
    tuple val(meta), path("run_metadata.tsv")       , emit: run_metadata
    tuple val(meta), path("download_manifest.json") , emit: manifest
    path "versions.yml"                             , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args           = task.ext.args ?: ''
    def acc_opt        = accessions ? "--accessions '${sq(accessions)}'" : ''
    def acc_file_opt   = accessions_file ? "--accessions_file '${sq(accessions_file)}'" : ''
    def existing_opt   = existing_dir ? "--existing_dir '${sq(existing_dir)}'" : ''
    def ss_dir_opt     = samplesheet_fastq_dir ? "--samplesheet_fastq_dir '${sq(samplesheet_fastq_dir)}'" : ''
    def eff_priority   = sq(source_priority ?: 'ena_first')
    def eff_threads    = threads ?: task.cpus
    def tech_flag      = include_technical ? 'true' : 'false'
    def verify_flag    = verify_gzip ? 'true' : 'false'
    def eff_pipeline   = sq(target_pipeline ?: 'generic')
    def eff_strand     = sq(strandedness ?: 'auto')
    def eff_sample_by  = sq(sample_id_by ?: 'sample')
    def eff_path_mode  = sq(path_mode ?: 'absolute')
    """
    python3 "${moduleDir}/bin/fetch_sra_fastq.py" \\
        --outdir . \\
        ${acc_opt} \\
        ${acc_file_opt} \\
        ${existing_opt} \\
        ${ss_dir_opt} \\
        --source_priority '${eff_priority}' \\
        --max_concurrent '${sq(max_concurrent)}' \\
        --threads '${sq(eff_threads)}' \\
        --include_technical '${tech_flag}' \\
        --verify_gzip '${verify_flag}' \\
        --max_retries '${sq(max_retries)}' \\
        --target_pipeline '${eff_pipeline}' \\
        --strandedness '${eff_strand}' \\
        --sample_id_by '${eff_sample_by}' \\
        --path_mode '${eff_path_mode}' \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version 2>&1 | sed 's/Python //g')
        sra_fastq_fetch: 1.1.0
    END_VERSIONS
    """

    stub:
    def eff_pipeline   = (target_pipeline ?: 'generic').toString()
    def eff_strand     = (strandedness ?: 'auto').toString()
    def eff_sample_by  = (sample_id_by ?: 'sample').toString()
    def eff_path_mode  = (path_mode ?: 'absolute').toString()
    def eff_ss_dir     = (samplesheet_fastq_dir ?: '').toString()
    """
    STUB_PIPELINE='${sq(eff_pipeline)}' \\
    STUB_STRAND='${sq(eff_strand)}' \\
    STUB_SAMPLE_BY='${sq(eff_sample_by)}' \\
    STUB_PATH_MODE='${sq(eff_path_mode)}' \\
    STUB_SS_DIR='${sq(eff_ss_dir)}' \\
    python3 - <<'PY'
import gzip, importlib.util, os, sys
from pathlib import Path

spec = importlib.util.spec_from_file_location("fetch_sra_fastq", "${moduleDir}/bin/fetch_sra_fastq.py")
mod = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = mod
spec.loader.exec_module(mod)

r1 = b"@read1/1\\nACGTACGTACGTACGTACGT\\n+\\nIIIIIIIIIIIIIIIIIIII\\n"
r2 = b"@read1/2\\nTGCATGCATGCATGCATGCA\\n+\\nIIIIIIIIIIIIIIIIIIII\\n"
with gzip.open("SRR000001_1.fastq.gz", "wb") as fh:
    fh.write(r1)
with gzip.open("SRR000001_2.fastq.gz", "wb") as fh:
    fh.write(r2)

results = [
    {
        "run_accession": "SRR000001",
        "experiment_accession": "SRX000001",
        "study_accession": "SRP000001",
        "sample_accession": "SRS000001",
        "sample_name": "stub_sample",
        "library_layout": "PAIRED",
        "library_strategy": "RNA-Seq",
        "instrument_platform": "ILLUMINA",
        "status": "succeeded",
        "source_used": "stub",
        "fastq_files": ["SRR000001_1.fastq.gz", "SRR000001_2.fastq.gz"],
        "files": [],
        "total_bytes": 100,
        "mirror_attempts": [],
        "duration_s": 0.0,
        "error": None,
    }
]
mod.write_outputs(
    Path(".").resolve(),
    results,
    source_priority="ena_first",
    max_concurrent=2,
    threads=1,
    include_technical=True,
    verify_gzip=True,
    target_pipeline=os.environ["STUB_PIPELINE"],
    strandedness=os.environ["STUB_STRAND"],
    sample_id_by=os.environ["STUB_SAMPLE_BY"],
    path_mode=os.environ["STUB_PATH_MODE"],
    samplesheet_fastq_dir=os.environ["STUB_SS_DIR"] or None,
)
PY

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version 2>&1 | sed 's/Python //g')
        sra_fastq_fetch: 1.1.0
    END_VERSIONS
    """
}

#!/usr/bin/env nextflow
// Agent-facing wrapper adapter for local/subworkflows/seq-fold-eval.
// Follows docs/contracts/wrapper.md.
nextflow.enable.dsl = 2

include { SEQ_FOLD_EVAL } from '../main.nf'

params.structures = null
params.predictor = null
params.mpnn_weights_dir = null
params.boltz_cache_dir = null
params.af3_model_dir = null
params.af3_db_dir = null
params.protenix_cache_dir = null
params.chai1_cache_dir = null
params.reference = null
params.mpnn_model_type = 'ligand_mpnn'
params.num_seq_per_pdb = 8
params.mpnn_batch_size = 4
params.mpnn_temperature = 0.1
params.mpnn_seed = 111
params.mpnn_output_mode = 'sequences'
params.fixed_residues = null
params.chains_to_design = null
params.target_sequence = null
params.ligand_ccd = null
params.ligand_smiles = null
params.predict_affinity = false
params.use_msa_server = false
params.use_potentials = false
params.recycling_steps = 3
params.diffusion_samples = 1
params.boltz_output_format = 'cif'
params.af3_model_seeds = null
params.af3_run_data_pipeline = false
params.protenix_model_name = null
params.protenix_diffusion_steps = 200
params.protenix_dtype = null
params.chai1_use_templates = false
params.binder_chains = null
params.target_chains = null
params.contact_cutoff = 4.5
params.hbond_cutoff = 3.5
params.clash_cutoff = 2.0
params.outdir = null

workflow {
    def meta = [id: 'seq_fold_eval']
    def struct_files = file(params.structures, checkIfExists: true)
    def struct_list = struct_files instanceof List ? struct_files : [struct_files]
    def mpnn_weights = params.mpnn_weights_dir ? file(params.mpnn_weights_dir, checkIfExists: true) : []
    def boltz_cache = params.boltz_cache_dir ? file(params.boltz_cache_dir, checkIfExists: true) : []
    def af3_model = params.af3_model_dir ? file(params.af3_model_dir, checkIfExists: true) : []
    def af3_db = params.af3_db_dir ? file(params.af3_db_dir, checkIfExists: true) : []
    def protenix_cache = params.protenix_cache_dir ? file(params.protenix_cache_dir, checkIfExists: true) : []
    def chai1_cache = params.chai1_cache_dir ? file(params.chai1_cache_dir, checkIfExists: true) : []
    def ref_file = params.reference ? file(params.reference, checkIfExists: true) : []

    if (params.predictor == 'alphafold3' && !params.af3_model_dir) {
        error "seq-fold-eval requires `af3_model_dir` when `predictor` is set to 'alphafold3'."
    }

    SEQ_FOLD_EVAL(
        channel.value([meta, struct_list]),
        channel.value(mpnn_weights),
        channel.value(boltz_cache),
        channel.value(af3_model),
        channel.value(af3_db),
        channel.value(protenix_cache),
        channel.value(chai1_cache),
        channel.value(ref_file),
        params.predictor ?: 'boltz2',
        params.mpnn_model_type,
        params.num_seq_per_pdb,
        params.mpnn_batch_size,
        params.mpnn_temperature,
        params.mpnn_seed,
        params.mpnn_output_mode,
        params.fixed_residues ?: '',
        params.chains_to_design ?: '',
        params.target_sequence ?: '',
        params.ligand_ccd ?: '',
        params.ligand_smiles ?: '',
        params.predict_affinity,
        params.use_msa_server,
        params.use_potentials,
        params.recycling_steps,
        params.diffusion_samples,
        params.boltz_output_format,
        params.af3_model_seeds ?: '1',
        params.af3_run_data_pipeline,
        params.protenix_model_name ?: 'protenix_base_default_v1.0.0',
        params.protenix_diffusion_steps,
        params.protenix_dtype ?: 'bf16',
        params.chai1_use_templates,
        params.binder_chains ?: '',
        params.target_chains ?: '',
        params.contact_cutoff,
        params.hbond_cutoff,
        params.clash_cutoff
    )
}

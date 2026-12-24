#!/usr/bin/env nextflow
// Agent-facing wrapper adapter for local/workflows/protein-binder-design.
// Follows docs/contracts/wrapper.md.

include { PROTEIN_BINDER_DESIGN } from '../main.nf'

params.design_name = null
params.predictor = null
params.inputs_json = null
params.input_structure = null
params.contig = null
params.ligand = null
params.rfd3_weights_dir = null
params.mpnn_weights_dir = null
params.boltz_cache_dir = null
params.af3_model_dir = null
params.af3_db_dir = null
params.protenix_cache_dir = null
params.chai1_cache_dir = null
params.reference = null
params.n_chunks = null
params.n_batches = null
params.diffusion_batch_size = null
params.num_timesteps = null
params.low_memory_mode = null
params.mpnn_model_type = null
params.num_seq_per_pdb = null
params.mpnn_batch_size = null
params.mpnn_temperature = null
params.mpnn_seed = null
params.mpnn_output_mode = null
params.fixed_residues = null
params.chains_to_design = null
params.target_sequence = null
params.ligand_ccd = null
params.ligand_smiles = null
params.predict_affinity = null
params.use_msa_server = null
params.use_potentials = null
params.recycling_steps = null
params.diffusion_samples = null
params.boltz_output_format = null
params.af3_model_seeds = null
params.af3_run_data_pipeline = null
params.protenix_model_name = null
params.protenix_diffusion_steps = null
params.protenix_dtype = null
params.chai1_use_templates = null
params.binder_chains = null
params.target_chains = null
params.contact_cutoff = null
params.hbond_cutoff = null
params.clash_cutoff = null
params.run_foldseek_cluster = null
params.foldseek_coverage = null
params.foldseek_tmscore_threshold = null
params.filter_expr = null
params.rank_by = null
params.rank_direction = null
params.group_by = null
params.max_per_group = null
params.top_n = null
params.outdir = null

workflow {
    def predictor_val = params.predictor ?: 'boltz2'
    if (!(predictor_val in ['boltz2', 'alphafold3', 'protenix', 'chai1'])) {
        error "Invalid --predictor '${predictor_val}'. Must be one of: boltz2, alphafold3, protenix, chai1."
    }
    if (predictor_val == 'alphafold3' && !params.af3_model_dir) {
        error "protein-binder-design requires `af3_model_dir` when `predictor` is set to 'alphafold3'."
    }
    def n_chunks_val = (params.n_chunks != null ? params.n_chunks : 1) as Integer
    if (n_chunks_val < 1) {
        error "Parameter --n_chunks must be >= 1 (got ${n_chunks_val})."
    }

    def json_input = params.inputs_json ? file(params.inputs_json, checkIfExists: true) : []
    def struct_input = params.input_structure ? file(params.input_structure, checkIfExists: true) : []
    def rfd3_weights = params.rfd3_weights_dir ? file(params.rfd3_weights_dir, checkIfExists: true) : []
    def mpnn_weights = params.mpnn_weights_dir ? file(params.mpnn_weights_dir, checkIfExists: true) : []
    def boltz_cache = params.boltz_cache_dir ? file(params.boltz_cache_dir, checkIfExists: true) : []
    def af3_model = params.af3_model_dir ? file(params.af3_model_dir, checkIfExists: true) : []
    def af3_db = params.af3_db_dir ? file(params.af3_db_dir, checkIfExists: true) : []
    def protenix_cache = params.protenix_cache_dir ? file(params.protenix_cache_dir, checkIfExists: true) : []
    def chai1_cache = params.chai1_cache_dir ? file(params.chai1_cache_dir, checkIfExists: true) : []
    def ref_file = params.reference ? file(params.reference, checkIfExists: true) : []

    PROTEIN_BINDER_DESIGN(
        channel.value(json_input),
        channel.value(struct_input),
        channel.value(rfd3_weights),
        channel.value(mpnn_weights),
        channel.value(boltz_cache),
        channel.value(af3_model),
        channel.value(af3_db),
        channel.value(protenix_cache),
        channel.value(chai1_cache),
        channel.value(ref_file),
        predictor_val,
        params.design_name ?: 'binder_campaign',
        params.contig ?: '',
        params.ligand ?: '',
        n_chunks_val,
        params.n_batches != null ? params.n_batches : 1,
        params.diffusion_batch_size != null ? params.diffusion_batch_size : 8,
        params.num_timesteps != null ? params.num_timesteps : 200,
        params.low_memory_mode != null ? params.low_memory_mode : false,
        params.mpnn_model_type ?: 'ligand_mpnn',
        params.num_seq_per_pdb != null ? params.num_seq_per_pdb : 8,
        params.mpnn_batch_size != null ? params.mpnn_batch_size : 8,
        params.mpnn_temperature != null ? params.mpnn_temperature : 0.1,
        params.mpnn_seed != null ? params.mpnn_seed : 111,
        params.mpnn_output_mode ?: 'sequences',
        params.fixed_residues ?: '',
        params.chains_to_design ?: '',
        params.target_sequence ?: '',
        params.ligand_ccd ?: '',
        params.ligand_smiles ?: '',
        params.predict_affinity != null ? params.predict_affinity : false,
        params.use_msa_server != null ? params.use_msa_server : false,
        params.use_potentials != null ? params.use_potentials : true,
        params.recycling_steps != null ? params.recycling_steps : 3,
        params.diffusion_samples != null ? params.diffusion_samples : 1,
        params.boltz_output_format ?: 'mmcif',
        params.af3_model_seeds ?: '1',
        params.af3_run_data_pipeline != null ? params.af3_run_data_pipeline : false,
        params.protenix_model_name ?: 'protenix_base_default_v1.0.0',
        params.protenix_diffusion_steps != null ? params.protenix_diffusion_steps : 200,
        params.protenix_dtype ?: 'bf16',
        params.chai1_use_templates != null ? params.chai1_use_templates : false,
        params.binder_chains ?: '',
        params.target_chains ?: '',
        params.contact_cutoff != null ? params.contact_cutoff : 4.5,
        params.hbond_cutoff != null ? params.hbond_cutoff : 3.5,
        params.clash_cutoff != null ? params.clash_cutoff : 2.0,
        params.run_foldseek_cluster?.toString()?.toLowerCase() == 'true',
        params.foldseek_coverage != null ? params.foldseek_coverage : 0.8,
        params.foldseek_tmscore_threshold != null ? params.foldseek_tmscore_threshold : 0.6,
        params.filter_expr ?: '',
        params.rank_by ?: 'confidence_score',
        params.rank_direction ?: 'max',
        params.group_by ?: 'parent_design_id',
        params.max_per_group != null ? params.max_per_group : 2,
        params.top_n != null ? params.top_n : 50
    )
}

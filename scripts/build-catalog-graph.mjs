#!/usr/bin/env node
/**
 * Static builder for the Phi Packages EDAM-typed workflow transition graph.
 *
 * Scans all composite plugins under resources/plugins/ and core Nextflow
 * wrappers under resources/wrappers/, infers canonical EDAM data types for
 * inputs and outputs, constructs directed transition edges, and writes
 * docs/catalog-graph.json.
 *
 * Usage:
 *   node scripts/build-catalog-graph.mjs [--out docs/catalog-graph.json]
 */

import { existsSync, readdirSync, readFileSync, statSync, writeFileSync } from 'node:fs'
import { join, resolve } from 'node:path'
import { fileURLToPath } from 'node:url'

const ROOT = fileURLToPath(new URL('..', import.meta.url))

// Canonical EDAM-aligned data type vocabulary used for deterministic handoffs
const EDAM_TYPES = {
  ACCESSION_LIST: {
    edam: 'data:2091',
    label: 'Public repository accession identifiers (SRA/ENA/GEO/DDBJ/PRIDE)',
  },
  FASTQ: { edam: 'format:1930', label: 'FASTQ sequencing reads' },
  MS_RAW: { edam: 'format:3245', label: 'Mass spectrometry raw/peak files & SDRF metadata' },
  WSI_IMAGE: { edam: 'format:3547', label: 'Whole-slide pathology image (DICOM/OME-TIFF/SVS)' },
  BAM: { edam: 'format:2572', label: 'BAM/CRAM aligned reads' },
  VCF: { edam: 'format:3016', label: 'VCF variant calls' },
  GDC_MAF: { edam: 'format:3016+maf', label: 'Somatic MAF mutation table' },
  COUNTS_MATRIX: { edam: 'data:2603', label: 'Gene/feature expression count matrix' },
  DE_TABLE: { edam: 'data:2603+de', label: 'Differential expression statistics table' },
  SINGLE_CELL_OBJ: { edam: 'data:3112+sc', label: 'Single-cell object (.rds / .h5ad)' },
  CLINICAL_TABLE: { edam: 'data:3671', label: 'Clinical cohort & survival table' },
  GWAS_SUMSTATS: { edam: 'data:3914', label: 'Harmonized GWAS summary statistics' },
  PROTEIN_FASTA: { edam: 'format:1929', label: 'Protein sequence FASTA / PDB structure' },
  GENBANK_CONSTRUCT: { edam: 'format:1936', label: 'GenBank / cloning construct' },
  CLONALITY_TABLE: { edam: 'data:3498+ccf', label: 'Somatic CCF clonality table' },
  HLA_CALLS: { edam: 'data:2976+hla', label: 'HLA allele typing calls (Class I/II)' },
  NEOANTIGEN_TABLE: { edam: 'data:2976+neo', label: 'Prioritized neoantigen candidates' },
  KINETICS_TABLE: { edam: 'data:2024+spr', label: 'Wet-lab binding kinetics / assay table' },
  LITERATURE_BIB: { edam: 'format:2848', label: 'BibTeX / RIS / literature corpus' },
  FIGURE_ARTIFACT: { edam: 'data:2968', label: 'Publication-grade figure artifact' },
}

// Authoritative plugin I/O capability signatures (aligned with actual plugin toolchains)
const PLUGIN_SIGNATURES = {
  'bulk-rna-seq': { inputs: ['COUNTS_MATRIX', 'DE_TABLE'], outputs: ['COUNTS_MATRIX', 'DE_TABLE', 'FIGURE_ARTIFACT'] },
  'single-cell': { inputs: ['COUNTS_MATRIX', 'SINGLE_CELL_OBJ'], outputs: ['SINGLE_CELL_OBJ', 'COUNTS_MATRIX', 'DE_TABLE', 'FIGURE_ARTIFACT'] },
  'single-cell-atac': { inputs: ['SINGLE_CELL_OBJ', 'COUNTS_MATRIX'], outputs: ['SINGLE_CELL_OBJ', 'DE_TABLE', 'FIGURE_ARTIFACT'] },
  'spatial-transcriptomics': { inputs: ['SINGLE_CELL_OBJ', 'COUNTS_MATRIX'], outputs: ['SINGLE_CELL_OBJ', 'DE_TABLE', 'FIGURE_ARTIFACT'] },
  'computational-pathology': { inputs: ['WSI_IMAGE', 'SINGLE_CELL_OBJ'], outputs: ['SINGLE_CELL_OBJ', 'CLINICAL_TABLE', 'FIGURE_ARTIFACT'] },
  'chromatin-profiling': { inputs: ['BAM', 'COUNTS_MATRIX'], outputs: ['COUNTS_MATRIX', 'DE_TABLE', 'FIGURE_ARTIFACT'] },
  'methylation': { inputs: ['COUNTS_MATRIX'], outputs: ['DE_TABLE', 'FIGURE_ARTIFACT'] },
  'genomics': { inputs: ['VCF', 'GDC_MAF', 'BAM'], outputs: ['GDC_MAF', 'CLONALITY_TABLE', 'FIGURE_ARTIFACT'] },
  'clinical-germline': { inputs: ['VCF'], outputs: ['CLINICAL_TABLE', 'FIGURE_ARTIFACT'] },
  'immunoinformatics': { inputs: ['CLONALITY_TABLE', 'GDC_MAF', 'VCF', 'HLA_CALLS', 'NEOANTIGEN_TABLE'], outputs: ['NEOANTIGEN_TABLE', 'FIGURE_ARTIFACT'] },
  'statistical-genetics': { inputs: ['GWAS_SUMSTATS', 'VCF'], outputs: ['GWAS_SUMSTATS', 'FIGURE_ARTIFACT'] },
  'mendelian-randomization': { inputs: ['GWAS_SUMSTATS'], outputs: ['CLINICAL_TABLE', 'FIGURE_ARTIFACT'] },
  'clinical': { inputs: ['CLINICAL_TABLE', 'COUNTS_MATRIX', 'DE_TABLE'], outputs: ['CLINICAL_TABLE', 'FIGURE_ARTIFACT'] },
  'proteomics': { inputs: ['COUNTS_MATRIX'], outputs: ['DE_TABLE', 'FIGURE_ARTIFACT'] },
  'metabolomics': { inputs: ['COUNTS_MATRIX'], outputs: ['DE_TABLE', 'FIGURE_ARTIFACT'] },
  'metagenomics': { inputs: ['FASTQ', 'COUNTS_MATRIX'], outputs: ['COUNTS_MATRIX', 'DE_TABLE', 'FIGURE_ARTIFACT'] },
  'multi-omics': { inputs: ['COUNTS_MATRIX', 'DE_TABLE', 'CLINICAL_TABLE'], outputs: ['CLINICAL_TABLE', 'FIGURE_ARTIFACT'] },
  'pharmacogenomics': { inputs: ['VCF', 'COUNTS_MATRIX', 'CLINICAL_TABLE'], outputs: ['CLINICAL_TABLE', 'FIGURE_ARTIFACT'] },
  'crispr': { inputs: ['FASTQ', 'COUNTS_MATRIX'], outputs: ['DE_TABLE', 'FIGURE_ARTIFACT'] },
  'protein-design': { inputs: ['PROTEIN_FASTA'], outputs: ['PROTEIN_FASTA', 'FIGURE_ARTIFACT'] },
  'molecular-cloning': { inputs: ['PROTEIN_FASTA', 'GENBANK_CONSTRUCT'], outputs: ['GENBANK_CONSTRUCT', 'FIGURE_ARTIFACT'] },
  'wetlab-assay': { inputs: ['GENBANK_CONSTRUCT', 'KINETICS_TABLE'], outputs: ['KINETICS_TABLE', 'FIGURE_ARTIFACT'] },
  'drug-discovery': { inputs: ['PROTEIN_FASTA', 'COUNTS_MATRIX'], outputs: ['KINETICS_TABLE', 'FIGURE_ARTIFACT'] },
  'literature-library': { inputs: ['LITERATURE_BIB'], outputs: ['LITERATURE_BIB'] },
  'visualization': { inputs: ['DE_TABLE', 'CLINICAL_TABLE', 'COUNTS_MATRIX', 'GWAS_SUMSTATS'], outputs: ['FIGURE_ARTIFACT'] },
}

// Core Stage 0 data-ingestion and Stage 1 upstream Nextflow wrapper bridges
const CORE_WRAPPERS = [
  { id: 'wrapper:nf-core/fetchngs', kind: 'wrapper', inputs: ['ACCESSION_LIST'], outputs: ['FASTQ', 'MS_RAW'] },
  { id: 'wrapper:local/sra-fastq-fetch', kind: 'wrapper', inputs: ['ACCESSION_LIST'], outputs: ['FASTQ'] },
  { id: 'wrapper:nf-core/rnaseq', kind: 'wrapper', inputs: ['FASTQ'], outputs: ['BAM', 'COUNTS_MATRIX'] },
  { id: 'wrapper:nf-core/smrnaseq', kind: 'wrapper', inputs: ['FASTQ'], outputs: ['BAM', 'COUNTS_MATRIX'] },
  { id: 'wrapper:nf-core/nanoseq', kind: 'wrapper', inputs: ['FASTQ', 'BAM'], outputs: ['BAM', 'VCF', 'COUNTS_MATRIX'] },
  { id: 'wrapper:nf-core/rnafusion', kind: 'wrapper', inputs: ['FASTQ', 'BAM'], outputs: ['VCF', 'COUNTS_MATRIX'] },
  { id: 'wrapper:nf-core/sarek', kind: 'wrapper', inputs: ['FASTQ', 'BAM'], outputs: ['BAM', 'VCF'] },
  { id: 'wrapper:nf-core/oncoanalyser', kind: 'wrapper', inputs: ['FASTQ', 'BAM'], outputs: ['BAM', 'VCF', 'CLONALITY_TABLE', 'NEOANTIGEN_TABLE'] },
  { id: 'wrapper:nf-core/raredisease', kind: 'wrapper', inputs: ['FASTQ', 'BAM', 'VCF'], outputs: ['BAM', 'VCF'] },
  { id: 'wrapper:nf-core/airrflow', kind: 'wrapper', inputs: ['FASTQ'], outputs: ['CLONALITY_TABLE'] },
  { id: 'wrapper:nf-core/hlatyping', kind: 'wrapper', inputs: ['FASTQ', 'BAM'], outputs: ['HLA_CALLS', 'CLONALITY_TABLE', 'NEOANTIGEN_TABLE'] },
  { id: 'wrapper:nf-core/epitopeprediction', kind: 'wrapper', inputs: ['VCF', 'PROTEIN_FASTA', 'HLA_CALLS'], outputs: ['NEOANTIGEN_TABLE'] },
  { id: 'wrapper:nf-core/crisprseq', kind: 'wrapper', inputs: ['FASTQ'], outputs: ['COUNTS_MATRIX'] },
  { id: 'wrapper:local/differential-expression', kind: 'wrapper', inputs: ['COUNTS_MATRIX'], outputs: ['DE_TABLE'] },
  { id: 'wrapper:nf-core/scrnaseq', kind: 'wrapper', inputs: ['FASTQ'], outputs: ['COUNTS_MATRIX', 'SINGLE_CELL_OBJ'] },
  { id: 'wrapper:nf-core/atacseq', kind: 'wrapper', inputs: ['FASTQ'], outputs: ['BAM', 'COUNTS_MATRIX'] },
  { id: 'wrapper:nf-core/chipseq', kind: 'wrapper', inputs: ['FASTQ'], outputs: ['BAM', 'COUNTS_MATRIX'] },
  { id: 'wrapper:nf-core/cutandrun', kind: 'wrapper', inputs: ['FASTQ'], outputs: ['BAM', 'COUNTS_MATRIX'] },
  { id: 'wrapper:nf-core/hic', kind: 'wrapper', inputs: ['FASTQ'], outputs: ['BAM', 'COUNTS_MATRIX'] },
  { id: 'wrapper:nf-core/methylseq', kind: 'wrapper', inputs: ['FASTQ'], outputs: ['BAM', 'COUNTS_MATRIX'] },
  { id: 'wrapper:nf-core/ampliseq', kind: 'wrapper', inputs: ['FASTQ'], outputs: ['COUNTS_MATRIX'] },
  { id: 'wrapper:nf-core/mag', kind: 'wrapper', inputs: ['FASTQ'], outputs: ['COUNTS_MATRIX'] },
  { id: 'wrapper:nf-core/funcscan', kind: 'wrapper', inputs: ['COUNTS_MATRIX', 'PROTEIN_FASTA'], outputs: ['COUNTS_MATRIX'] },
  { id: 'wrapper:nf-core/taxprofiler', kind: 'wrapper', inputs: ['FASTQ'], outputs: ['COUNTS_MATRIX'] },
  { id: 'wrapper:nf-core/viralrecon', kind: 'wrapper', inputs: ['FASTQ'], outputs: ['BAM', 'VCF', 'COUNTS_MATRIX'] },
  { id: 'wrapper:nf-core/quantms', kind: 'wrapper', inputs: ['MS_RAW'], outputs: ['COUNTS_MATRIX'] },
  { id: 'wrapper:nf-core/metaboigniter', kind: 'wrapper', inputs: ['MS_RAW'], outputs: ['COUNTS_MATRIX'] },
  { id: 'wrapper:nf-core/sopa', kind: 'wrapper', inputs: ['WSI_IMAGE', 'FASTQ'], outputs: ['SINGLE_CELL_OBJ', 'COUNTS_MATRIX'] },
  { id: 'wrapper:local/wsi-tiling', kind: 'wrapper', inputs: ['WSI_IMAGE'], outputs: ['WSI_IMAGE'] },
]

function yamlScalar(text, key) {
  const m = text.match(new RegExp(`^${key}:\\s*(.*)$`, 'm'))
  return m ? m[1].trim().replace(/^["']|["']$/g, '') : ''
}

export function buildCatalogGraph(repoRoot = ROOT) {
  const pluginsDir = join(repoRoot, 'resources/plugins')
  const pluginIds = readdirSync(pluginsDir)
    .filter(n => n !== '.DS_Store' && statSync(join(pluginsDir, n)).isDirectory())
    .sort()

  const nodes = []
  for (const pid of pluginIds) {
    const manifestPath = join(pluginsDir, pid, 'phi-package.yaml')
    const manifest = existsSync(manifestPath) ? readFileSync(manifestPath, 'utf8') : ''
    const sig = PLUGIN_SIGNATURES[pid] ?? { inputs: [], outputs: [] }
    nodes.push({
      id: `plugin:${pid}`,
      kind: 'plugin',
      pluginId: pid,
      version: yamlScalar(manifest, 'version') || '0.0.0',
      toolPrefix: yamlScalar(manifest, 'toolPrefix') || '',
      inputs: sig.inputs,
      outputs: sig.outputs,
    })
  }
  for (const w of CORE_WRAPPERS) {
    nodes.push(w)
  }

  // Build directed EDAM-compatible transition edges (excluding self-loops and terminal FIGURE_ARTIFACT hops)
  const edges = []
  for (const src of nodes) {
    for (const dst of nodes) {
      if (src.id === dst.id) continue
      const shared = src.outputs.filter(t => t !== 'FIGURE_ARTIFACT' && dst.inputs.includes(t))
      if (shared.length > 0) {
        edges.push({
          from: src.id,
          to: dst.id,
          types: shared,
          edam: shared.map(t => EDAM_TYPES[t]?.edam ?? t),
        })
      }
    }
  }

  return {
    schemaVersion: '1.0.0',
    generatedBy: 'scripts/build-catalog-graph.mjs',
    edamVocabulary: EDAM_TYPES,
    stats: {
      totalNodes: nodes.length,
      pluginNodes: pluginIds.length,
      wrapperNodes: CORE_WRAPPERS.length,
      totalEdges: edges.length,
    },
    nodes,
    edges,
  }
}

export function findShortestPath(graph, fromId, toId) {
  if (fromId === toId) return [fromId]
  const adj = new Map()
  for (const e of graph.edges) {
    if (!adj.has(e.from)) adj.set(e.from, [])
    adj.get(e.from).push(e.to)
  }
  const queue = [[fromId]]
  const visited = new Set([fromId])
  while (queue.length > 0) {
    const path = queue.shift()
    const cur = path[path.length - 1]
    for (const nxt of adj.get(cur) ?? []) {
      if (nxt === toId) return [...path, nxt]
      if (!visited.has(nxt)) {
        visited.add(nxt)
        queue.push([...path, nxt])
      }
    }
  }
  return null
}

if (process.argv[1] && resolve(process.argv[1]) === resolve(fileURLToPath(import.meta.url))) {
  const outIdx = process.argv.indexOf('--out')
  const outRel = outIdx !== -1 && process.argv[outIdx + 1] ? process.argv[outIdx + 1] : 'docs/catalog-graph.json'
  const outPath = resolve(ROOT, outRel)
  const graph = buildCatalogGraph(ROOT)
  writeFileSync(outPath, JSON.stringify(graph, null, 2) + '\n', 'utf8')
  console.log(
    JSON.stringify({
      ok: true,
      output: outPath,
      stats: graph.stats,
    })
  )
}

import assert from "node:assert/strict";
import test from "node:test";
import { ToolResultSchema } from "phi-omics-schemas";
import type { JsonClient } from "phi-omics-runtime";
import { tools } from "../server.js";

const experiment = { accession: "ENCSR818VNL", assay_title: "Control ChIP-seq", status: "released", description: "chip", biosample_summary: "ovary", biosample_ontology: { term_id: "UBERON:0000992", term_name: "ovary", classification: "tissue" }, award: { rfa: "Roadmap" } };
const encFile = { accession: "ENCFF372VWB", file_format: "tar", file_size: 10, href: "/files/ENCFF372VWB/@@download/ENCFF372VWB.tar.gz", status: "released", output_type: "peaks", restricted: true, dataset: "/experiments/ENCSR818VNL/" };
const biosample = { accession: "ENCBS997DQU", summary: "HEK293", biosample_ontology: { term_id: "EFO:0001184", term_name: "HEK293", classification: "cell line" }, organism: { scientific_name: "Homo sapiens" } };

const ccreResponse = {
  encodeCcreCombined: [
    { name: "EH38E1843210", chrom: "chr17", chromStart: 7687000, chromEnd: 7687600, ucscLabel: "prom", encodeLabel: "PLS", zscore: 3.21, dnase_maxz: 2.9, h3k4me3_maxz: 3.1, h3k27ac_maxz: 2.5, ctcf_maxz: 0.4 },
    { name: "EH38E1843211", chrom: "chr17", chromStart: 7688000, chromEnd: 7688500, ucscLabel: "enhD", encodeLabel: "dELS", zscore: 2.15, dnase_maxz: 2.0, h3k4me3_maxz: 0.2, h3k27ac_maxz: 2.4, ctcf_maxz: 0.3 },
  ],
};

const conservationResponse = {
  chr17: [
    { start: 7687400, end: 7687401, value: 4.5 },
    { start: 7687401, end: 7687403, value: 2.5 },
    { start: 7687403, end: 7687404, value: 6.0 },
  ],
};

const jasparEntry = {
  matrix_id: "MA0106.3",
  base_id: "MA0106",
  version: 3,
  name: "TP53",
  collection: "CORE",
  tax_group: "vertebrates",
  family: ["p53 domain factors"],
  class: ["p53 domain factors"],
};

function client(): JsonClient {
  return {
    async getJson(url: string) {
      if (url.includes("api.genome.ucsc.edu") && url.includes("encodeCcreCombined")) return ccreResponse;
      if (url.includes("api.genome.ucsc.edu") && url.includes("phyloP100way")) return conservationResponse;
      if (url.includes("jaspar.elixir.no/api/v1/matrix/MA0106.3/")) return jasparEntry;
      if (url.includes("jaspar.elixir.no/api/v1/matrix/")) return { count: 1, results: [jasparEntry] };
      if (url.includes("/files/ENCFF")) return encFile;
      if (url.includes("/biosamples/ENCBS")) return biosample;
      if (url.includes("/experiments/ENCSR")) return experiment;
      if (url.includes("type=File")) return { "@graph": [encFile], total: 1 };
      if (url.includes("type=Biosample")) return { "@graph": [biosample], total: 1 };
      return { "@graph": [experiment], total: 1 };
    },
    async postJson() { return {}; },
  };
}

const args: Record<string, Record<string, unknown>> = {
  usage_terms: {},
  encode_search_experiments: { limit: 5 },
  encode_get_experiment: { accession: "ENCSR818VNL" },
  encode_search_roadmap: { limit: 5 },
  encode_search_files: { limit: 5 },
  encode_get_file: { accession: "ENCFF372VWB" },
  encode_search_biosamples: { limit: 5 },
  encode_get_biosample: { accession: "ENCBS997DQU" },
  regulatory_query_ccre: { genome: "hg38", chrom: "chr17", start: 7687000, end: 7689000 },
  regulatory_query_conservation: { genome: "hg38", track: "phyloP100way", chrom: "chr17", start: 7687400, end: 7687404, include_per_base: true },
  jaspar_search_motifs: { query: "TP53" },
};

test("every epigenomics tool returns the shared schema", async () => {
  const http = client();
  assert.equal(tools.length, 11);
  for (const tool of tools) {
    const result = ToolResultSchema.parse(await tool.call(http, args[tool.name] ?? {}));
    assert.equal(result.entity_type, "page", tool.name);
  }
});

test("restricted ENCODE files omit the download URL", async () => {
  const result = ToolResultSchema.parse(await tools.find((tool) => tool.name === "encode_get_file")!.call(client(), args.encode_get_file));
  assert.equal(result.entity_type, "page");
  if (result.entity_type === "page" && result.items[0]?.entity_type === "file") {
    assert.equal(result.items[0].url, null);
    assert.equal(result.items[0].access, "controlled");
  }
});

test("regulatory_query_ccre validates chrom, span, class filter, count_only, and fields", async () => {
  const tool = tools.find((t) => t.name === "regulatory_query_ccre")!;
  const badChrom = ToolResultSchema.parse(await tool.call(client(), { genome: "hg38", chrom: "chr99", start: 100, end: 500 }));
  assert.equal(badChrom.entity_type, "error");
  assert.equal(badChrom.code, "invalid_input");

  const tooWide = ToolResultSchema.parse(await tool.call(client(), { genome: "hg38", chrom: "chr17", start: 0, end: 2_000_000 }));
  assert.equal(tooWide.entity_type, "error");
  assert.equal(tooWide.code, "invalid_input");

  const filtered = ToolResultSchema.parse(await tool.call(client(), {
    genome: "hg38",
    chrom: "chr17",
    start: 7687000,
    end: 7689000,
    ccre_class: "enhD",
    fields: ["title", "ccre_class"],
  }));
  assert.equal(filtered.entity_type, "page");
  if (filtered.entity_type === "page") {
    assert.equal(filtered.page.total, 1);
    assert.equal(filtered.items[0]?.id, "encode.ccre:EH38E1843211");
    assert.equal(filtered.source_extra.interpretation_scope, "molecular_regulatory_research_only");
  }

  const countOnly = ToolResultSchema.parse(await tool.call(client(), {
    genome: "hg38",
    chrom: "chr17",
    start: 7687000,
    end: 7689000,
    count_only: true,
  }));
  assert.equal(countOnly.entity_type, "page");
  if (countOnly.entity_type === "page") {
    assert.equal(countOnly.items.length, 0);
    assert.equal(countOnly.page.total, 2);
  }
});

test("regulatory_query_conservation enforces genome-track compatibility and computes stats", async () => {
  const tool = tools.find((t) => t.name === "regulatory_query_conservation")!;
  const mismatch = ToolResultSchema.parse(await tool.call(client(), {
    genome: "mm10",
    track: "phyloP100way",
    chrom: "chr1",
    start: 100,
    end: 200,
  }));
  assert.equal(mismatch.entity_type, "error");
  assert.equal(mismatch.code, "invalid_input");

  const ok = ToolResultSchema.parse(await tool.call(client(), args.regulatory_query_conservation));
  assert.equal(ok.entity_type, "page");
  if (ok.entity_type === "page") {
    const extra = ok.items[0]?.source_extra as Record<string, unknown>;
    assert.equal(extra.point_count, 3);
    assert.equal(extra.covered_bases, 4);
    assert.equal(extra.min, 2.5);
    assert.equal(extra.max, 6);
    assert.equal(extra.mean, 3.875);
    assert.equal(extra.median, 3.5);
    assert.equal(extra.covered_fraction, 1);
  }
});

test("jaspar_search_motifs supports exact matrix_id and rejects empty query or misaligned offset", async () => {
  const tool = tools.find((t) => t.name === "jaspar_search_motifs")!;
  const empty = ToolResultSchema.parse(await tool.call(client(), {}));
  assert.equal(empty.entity_type, "error");
  assert.equal(empty.code, "invalid_input");

  const misaligned = ToolResultSchema.parse(await tool.call(client(), { query: "TP53", offset: 3, limit: 10 }));
  assert.equal(misaligned.entity_type, "error");
  assert.equal(misaligned.code, "invalid_input");

  const byId = ToolResultSchema.parse(await tool.call(client(), { matrix_id: "MA0106.3" }));
  assert.equal(byId.entity_type, "page");
  if (byId.entity_type === "page") {
    assert.equal(byId.items[0]?.id, "jaspar:MA0106.3");
  }
});

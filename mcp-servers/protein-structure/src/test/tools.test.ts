import assert from "node:assert/strict";
import test from "node:test";
import { ToolResultSchema } from "phi-omics-schemas";
import type { JsonClient } from "phi-omics-runtime";
import { tools } from "../server.js";

function uniprotEntry() {
  return {
    primaryAccession: "P04637",
    uniProtkbId: "P53_HUMAN",
    entryType: "UniProtKB reviewed (Swiss-Prot)",
    organism: { scientificName: "Homo sapiens", taxonId: 9606 },
    proteinDescription: { recommendedName: { fullName: { value: "Cellular tumor antigen p53" } } },
    genes: [{ geneName: { value: "TP53" } }],
    sequence: { length: 393, value: "MEEPQSDPSV" },
    comments: [
      { commentType: "FUNCTION", texts: [{ value: "Acts as a tumor suppressor in many tumor types." }] },
      { commentType: "DISEASE", disease: { diseaseId: "Li-Fraumeni syndrome", acronym: "LFS1", description: "Cancer predisposition." } },
    ],
    features: [
      { type: "Domain", description: "p53 DNA-binding", location: { start: { value: 102 }, end: { value: 292 } } },
      { type: "Binding site", description: "DNA", location: { start: { value: 248 }, end: { value: 248 } } },
    ],
    uniProtKBCrossReferences: [
      { database: "PDB", id: "1TUP" },
      { database: "Ensembl", id: "ENST00000269305", properties: [{ key: "GeneId", value: "ENSG00000141510.18" }] },
    ],
  };
}

function alphafoldEntry() {
  return [{
    entryId: "AF-P04637-F1",
    gene: "TP53",
    taxId: 9606,
    uniprotAccession: "P04637",
    uniprotDescription: "Cellular tumor antigen p53",
    modelEntityId: "AF-P04637-F1",
    globalMetricValue: 81.4,
    fractionPlddtVeryHigh: 0.61,
    fractionPlddtConfident: 0.14,
    fractionPlddtLow: 0.11,
    fractionPlddtVeryLow: 0.14,
    uniprotStart: 1,
    uniprotEnd: 393,
    latestVersion: 4,
    cifUrl: "https://alphafold.ebi.ac.uk/files/AF-P04637-F1-model_v4.cif",
    pdbUrl: "https://alphafold.ebi.ac.uk/files/AF-P04637-F1-model_v4.pdb",
    bcifUrl: "https://alphafold.ebi.ac.uk/files/AF-P04637-F1-model_v4.bcif",
    paeDocUrl: "https://alphafold.ebi.ac.uk/files/AF-P04637-F1-predicted_aligned_error_v4.json",
    paeImageUrl: "https://alphafold.ebi.ac.uk/files/AF-P04637-F1-predicted_aligned_error_v4.png",
  }];
}

const SAMPLE_PDB = "ATOM      1  N   MET A   1      11.104  13.207   2.100  1.00 85.00           N\nATOM      2  CA  MET A   1      12.560  13.000   2.000  1.00 88.00           C";

const FOLDSEEK_RESULT = {
  results: [
    {
      db: "pdb100",
      alignments: [
        [
          { target: "1tup_A", tDesc: "Tumor suppressor p53", prob: 0.998, eval: 1.2e-30, score: 620, seqId: 99.1, alnLength: 195, qStartPos: 1, qEndPos: 195, dbStartPos: 1, dbEndPos: 195, taxId: 9606, taxName: "Homo sapiens" },
        ],
      ],
    },
  ],
};

function client(options: { ticketStatus?: string } = {}): JsonClient {
  const ticketStatus = options.ticketStatus ?? "COMPLETE";
  return {
    async getJson(url: string) {
      if (url.includes("rest.uniprot.org/uniprotkb/search")) return { results: [uniprotEntry()] };
      if (url.includes("rest.uniprot.org/uniprotkb/P04637.json")) return uniprotEntry();
      if (url.includes("alphafold.ebi.ac.uk/api/prediction/P04637")) return alphafoldEntry();
      if (url.includes("alphafold.ebi.ac.uk/api/uniprot/summary/P04637.json")) {
        return {
          uniprot_entry: { ac: "P04637", id: "P53_HUMAN", sequence_length: 393 },
          structures: [{ summary: { model_identifier: "AF-P04637-F1", confidence_type: "pLDDT", confidence_avg_local_score: 81.4, coverage: 1 } }],
        };
      }
      if (url.includes("/api/ticket/TICKET123")) return { id: "TICKET123", status: ticketStatus };
      if (url.includes("/api/result/TICKET123/0")) return FOLDSEEK_RESULT;
      throw new Error(`unmocked ${url}`);
    },
    async postJson() { return {}; },
    async postForm(url: string) {
      if (url.includes("/api/ticket")) return { id: "TICKET123", status: "PENDING" };
      throw new Error(`unmocked form ${url}`);
    },
    async getText(url: string) {
      if (url.includes("AF-P04637-F1-model_v4.pdb")) return SAMPLE_PDB;
      throw new Error(`unmocked text ${url}`);
    },
  };
}

const args: Record<string, Record<string, unknown>> = {
  usage_terms: {},
  uniprot_search_proteins: { query: "TP53", reviewed_only: true, organism_id: 9606, limit: 5 },
  uniprot_get_protein: { accession: "uniprot:P04637", include_sequence: true },
  alphafold_get_prediction: { uniprot_accession: "P04637" },
  alphafold_list_files: { uniprot_accession: "P04637", limit: 5 },
  alphafold_get_summary: { uniprot_accession: "P04637" },
  foldseek_list_databases: {},
  foldseek_structural_search: { structure_text: SAMPLE_PDB, databases: ["pdb100"], max_wait_seconds: 1 },
  foldseek_get_result: { ticket_id: "TICKET123" },
};

test("every protein-structure tool returns the shared schema", async () => {
  const http = client();
  assert.equal(tools.length, 9);
  for (const tool of tools) {
    const result = ToolResultSchema.parse(await tool.call(http, args[tool.name] ?? {}));
    assert.equal(result.entity_type, "page", `${tool.name} ${JSON.stringify(result).slice(0, 200)}`);
    if (result.entity_type === "page" && tool.name !== "usage_terms") {
      assert.ok(result.items.length > 0, tool.name);
    }
  }
});

test("uniprot_get_protein includes sequence only when requested and alphafold_list_files emits open files", async () => {
  const http = client();
  const withoutSeq = ToolResultSchema.parse(await tools.find((t) => t.name === "uniprot_get_protein")!.call(http, { accession: "P04637" }));
  assert.equal(withoutSeq.entity_type, "page");
  if (withoutSeq.entity_type === "page") {
    assert.equal(withoutSeq.items[0]?.id, "uniprot:P04637");
    assert.equal(withoutSeq.items[0]?.source_extra.sequence, undefined);
  }
  const filesRes = ToolResultSchema.parse(await tools.find((t) => t.name === "alphafold_list_files")!.call(http, { uniprot_accession: "P04637", limit: 5 }));
  assert.equal(filesRes.entity_type, "page");
  if (filesRes.entity_type === "page") {
    assert.equal(filesRes.item_type, "file");
    assert.equal(filesRes.items.length, 5);
    assert.equal(filesRes.items[0]?.entity_type === "file" && filesRes.items[0].access, "open");
  }
});

test("foldseek_structural_search enforces 3D coordinate gate, 9-DB allowlist, AlphaFold lookup, and async handoff", async () => {
  const searchTool = tools.find((t) => t.name === "foldseek_structural_search")!;
  const rawSeq = ToolResultSchema.parse(await searchTool.call(client(), { structure_text: ">Q1\nACDEFGHIK" }));
  assert.equal(rawSeq.entity_type, "error");
  assert.equal(rawSeq.code, "invalid_input");

  const badDb = ToolResultSchema.parse(await searchTool.call(client(), { structure_text: SAMPLE_PDB, databases: ["nonexistent_db"] }));
  assert.equal(badDb.entity_type, "error");
  assert.equal(badDb.code, "invalid_input");

  const byUniprot = ToolResultSchema.parse(await searchTool.call(client(), { uniprot_accession: "P04637", databases: ["pdb100"], max_wait_seconds: 1 }));
  assert.equal(byUniprot.entity_type, "page");
  if (byUniprot.entity_type === "page") {
    assert.equal(byUniprot.items[0]?.id, "foldseek.hit:pdb100:1tup_A");
    assert.equal(byUniprot.source_extra.input_format, "pdb");
  }

  const pending = ToolResultSchema.parse(await searchTool.call(client({ ticketStatus: "RUNNING" }), { structure_text: SAMPLE_PDB, max_wait_seconds: 0 }));
  assert.equal(pending.entity_type, "page");
  if (pending.entity_type === "page") {
    assert.equal(pending.items.length, 0);
    assert.equal(pending.source_extra.ticket_id, "TICKET123");
    assert.equal(pending.source_extra.status, "RUNNING");
  }

  const bothInputs = ToolResultSchema.parse(await searchTool.call(client(), { structure_text: SAMPLE_PDB, uniprot_accession: "P04637" }));
  assert.equal(bothInputs.entity_type, "error");
  assert.equal(bothInputs.code, "invalid_input");

  const rateLimited = ToolResultSchema.parse(await searchTool.call(client({ ticketStatus: "RATELIMIT" }), { structure_text: SAMPLE_PDB, max_wait_seconds: 0 }));
  assert.equal(rateLimited.entity_type, "error");
  assert.equal(rateLimited.code, "upstream_http");
  assert.equal(rateLimited.retryable, true);
});

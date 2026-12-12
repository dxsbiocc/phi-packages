import { curie } from "phi-omics-schemas";
import {
  applyPageProjection,
  asArray,
  asRecord,
  dataset,
  failure,
  guard,
  type JsonClient,
  makePage,
  numberOrNull,
  type OmicsTool,
  paging,
  protein,
  safeMap,
  sourceOf,
  text,
} from "phi-omics-runtime";
import { z } from "zod";

const FOLDSEEK_BASE = "https://search.foldseek.com";
const foldseekSource = sourceOf("foldseek", "Foldseek Search Server", `${FOLDSEEK_BASE}/`);
const foldseekUsage = {
  summary: "Foldseek Search Server structural alignment across 9 official databases. Accepts 3D coordinates (PDB/mmCIF) or AlphaFold DB UniProt accession.",
  url: `${FOLDSEEK_BASE}/docs`,
};

export interface FoldseekDatabase {
  id: string;
  name: string;
  description: string;
}

export const FOLDSEEK_DATABASES: readonly FoldseekDatabase[] = [
  { id: "afdb50", name: "AlphaFold DB 50", description: "AlphaFold DB clustered at 50% sequence identity" },
  { id: "afdb-swissprot", name: "AlphaFold/Swiss-Prot", description: "AlphaFold DB models for reviewed UniProtKB/Swiss-Prot entries" },
  { id: "afdb-proteome", name: "AlphaFold/Proteome", description: "AlphaFold DB reference model organism proteomes" },
  { id: "cath50", name: "CATH50", description: "CATH structural domain representatives clustered at 50% identity" },
  { id: "mgnify_esm30", name: "MGnify-ESM30", description: "ESMAtlas metagenomic predicted structures clustered at 30%" },
  { id: "pdb100", name: "PDB100", description: "RCSB PDB experimental structures clustered at 100% identity" },
  { id: "gmgcl_id", name: "GMGCL", description: "Global Microbial Gene Catalog predicted protein structures" },
  { id: "bfmd", name: "BFMD", description: "Big Fantastic Model Database of predicted structures" },
  { id: "bfvd", name: "BFVD", description: "Big Fantastic Database of predicted structural clusters" },
] as const;

const ALLOWED_DATABASES = new Set(FOLDSEEK_DATABASES.map((d) => d.id));
const DEFAULT_DATABASES = ["afdb-swissprot", "pdb100"];
const MAX_STRUCTURE_BYTES = 2_000_000;
const POLL_INTERVAL_MS = 1_500;

const pageArgs = {
  offset: z.number().int().nonnegative().optional(),
  limit: z.number().int().min(1).max(50).optional(),
};

function detectStructureFormat(raw: string): "pdb" | "mmcif" | null {
  const trimmed = raw.trim();
  if (!trimmed) return null;
  if (/^data_\S+/m.test(trimmed) && /_atom_site\./m.test(trimmed)) return "mmcif";
  if (/^(?:ATOM\s+\d+|HETATM\s*\d+)/m.test(trimmed)) return "pdb";
  return null;
}

function cleanAccession(raw: string): string {
  return raw.trim().replace(/^uniprot:/i, "").toUpperCase();
}

async function resolveStructureFromAlphaFold(client: JsonClient, accession: string): Promise<{ text: string; format: "pdb" | "mmcif"; url: string } | null> {
  if (!client.getText) return null;
  const rows = asArray(await client.getJson(`https://alphafold.ebi.ac.uk/api/prediction/${encodeURIComponent(accession)}`)).map(asRecord);
  const first = rows[0];
  if (!first) return null;
  const targetUrl = text(first.pdbUrl) ?? text(first.cifUrl);
  if (!targetUrl) return null;
  try {
    const parsed = new URL(targetUrl);
    if (parsed.protocol !== "https:" || parsed.hostname !== "alphafold.ebi.ac.uk" || parsed.username || parsed.password) return null;
  } catch {
    return null;
  }
  const body = await client.getText(targetUrl, { accept: "text/plain, */*" });
  const format = detectStructureFormat(body);
  return format ? { text: body, format, url: targetUrl } : null;
}

function extractHits(payload: unknown): Array<Record<string, unknown>> {
  const root = asRecord(payload);
  const results = asArray(root.results).map(asRecord);
  const hits: Array<Record<string, unknown>> = [];
  for (const res of results) {
    const db = text(res.db) ?? "unknown";
    for (const group of asArray(res.alignments)) {
      if (Array.isArray(group)) {
        for (const item of group) hits.push({ ...asRecord(item), _db: db });
      } else if (group && typeof group === "object") {
        hits.push({ ...asRecord(group), _db: db });
      }
    }
  }
  return hits;
}

function mapHit(hit: Record<string, unknown>, index: number) {
  const target = text(hit.target) ?? `hit_${index + 1}`;
  const safeTarget = target.trim().split(/\s+/)[0] || `hit_${index + 1}`;
  const db = (text(hit._db) ?? "foldseek").trim();
  const safeDb = db.replace(/\s+/g, "_") || "foldseek";
  return protein({
    id: curie("foldseek.hit", `${safeDb}:${safeTarget}`),
    name: text(hit.tDesc) ?? target,
    xrefs: [curie("foldseek.db", safeDb)],
    source_extra: {
      database: db,
      target,
      prob: numberOrNull(hit.prob),
      evalue: numberOrNull(hit.eval),
      score: numberOrNull(hit.score),
      seq_id: numberOrNull(hit.seqId),
      aln_length: numberOrNull(hit.alnLength),
      q_start: numberOrNull(hit.qStartPos),
      q_end: numberOrNull(hit.qEndPos),
      t_start: numberOrNull(hit.dbStartPos),
      t_end: numberOrNull(hit.dbEndPos),
      tax_id: numberOrNull(hit.taxId),
      tax_name: text(hit.taxName),
    },
  });
}

async function fetchResultPage(
  client: JsonClient,
  ticketId: string,
  entryIdx: number,
  offset: number,
  limit: number,
  countOnly: boolean,
  fields: string[] | undefined,
  extra: Record<string, unknown> = {},
) {
  const payload = await client.getJson(
    `${FOLDSEEK_BASE}/api/result/${encodeURIComponent(ticketId)}/${entryIdx}`,
    { noCache: true },
  );
  const hits = extractHits(payload);
  const total = hits.length;
  const items = countOnly ? [] : safeMap(hits.slice(offset, offset + limit), mapHit);
  const page = makePage("protein", items, offset, limit, total, foldseekSource, foldseekUsage, {
    ticket_id: ticketId,
    status: "COMPLETE",
    ...extra,
  });
  return applyPageProjection(page, { countOnly, fields });
}

export const foldseekTools: OmicsTool[] = [
  {
    name: "foldseek_list_databases",
    title: "List official Foldseek databases",
    description: "List the 9 official allowlisted Foldseek Search Server target databases.",
    inputSchema: z.object({}),
    call: async () => makePage(
      "dataset",
      FOLDSEEK_DATABASES.map((db) => dataset({
        id: curie("foldseek.db", db.id),
        title: db.name,
        description: db.description,
        assay: "3D_structural_homology",
        access: "open",
        url: `${FOLDSEEK_BASE}/`,
        source_extra: { database_id: db.id, default_selected: DEFAULT_DATABASES.includes(db.id) },
      })),
      0,
      FOLDSEEK_DATABASES.length,
      FOLDSEEK_DATABASES.length,
      foldseekSource,
      foldseekUsage,
    ),
  },
  {
    name: "foldseek_structural_search",
    title: "Run Foldseek 3D structural homology search",
    description: "Submit a 3D protein structure (PDB/mmCIF coordinates or AlphaFold DB UniProt accession) to Foldseek Search Server with bounded polling. Rejects raw amino-acid sequences.",
    inputSchema: z.object({
      structure_text: z.string().optional().describe("3D coordinates in PDB (ATOM/HETATM) or mmCIF (data_ + _atom_site.) format."),
      uniprot_accession: z.string().optional().describe("Alternative to structure_text: UniProt accession resolved via AlphaFold DB."),
      databases: z.array(z.string().min(1)).optional().describe("Allowlisted Foldseek database IDs (default: afdb-swissprot, pdb100)."),
      mode: z.enum(["3diaa", "tmalign"]).optional().describe("Search mode: 3diaa (default, fast) or tmalign."),
      max_wait_seconds: z.number().int().min(0).max(30).optional().describe("Bounded poll window in seconds (0-30, default 15). Returns ticket_id if still running."),
      count_only: z.boolean().optional().describe("Return only hit count without alignment items."),
      fields: z.array(z.string().min(1)).optional().describe("Optional field projection allowlist."),
      ...pageArgs,
    }),
    call: (client, args) => guard(foldseekSource, async () => {
      if (!client.postForm) {
        return failure(foldseekSource, "unavailable", "runtime client does not support form submission (postForm)", false);
      }
      const { offset, limit } = paging(args);
      const countOnly = args.count_only === true;
      const fields = Array.isArray(args.fields) ? args.fields.filter((f): f is string => typeof f === "string") : undefined;

      const dbs = [...new Set(
        Array.isArray(args.databases) && args.databases.length > 0
          ? args.databases.map((d) => String(d).trim()).filter(Boolean)
          : DEFAULT_DATABASES,
      )];
      if (dbs.length === 0) {
        return failure(foldseekSource, "invalid_input", "databases must contain at least one allowlisted database id", false);
      }
      const invalidDbs = dbs.filter((d) => !ALLOWED_DATABASES.has(d));
      if (invalidDbs.length > 0) {
        return failure(
          foldseekSource,
          "invalid_input",
          `unsupported Foldseek database(s): ${invalidDbs.join(", ")}. Allowed: ${FOLDSEEK_DATABASES.map((d) => d.id).join(", ")}`,
          false,
        );
      }

      let coordinateText = text(args.structure_text);
      const uniprotArg = text(args.uniprot_accession);
      if (coordinateText && uniprotArg) {
        return failure(foldseekSource, "invalid_input", "provide either structure_text or uniprot_accession, not both", false);
      }
      let inputFormat: "pdb" | "mmcif" | null = coordinateText ? detectStructureFormat(coordinateText) : null;
      let resolvedSourceUrl: string | null = null;

      if (coordinateText) {
        if (!inputFormat) {
          return failure(
            foldseekSource,
            "invalid_input",
            "structure_text must contain 3D PDB (ATOM/HETATM) or mmCIF (data_ + _atom_site.) coordinates; raw amino-acid sequences are not accepted",
            false,
          );
        }
      } else if (uniprotArg) {
        const acc = cleanAccession(uniprotArg);
        if (!/^[A-Z0-9]{6,10}$/.test(acc)) {
          return failure(foldseekSource, "invalid_input", "uniprot_accession must be a valid UniProt accession like P04637", false);
        }
        const resolved = await resolveStructureFromAlphaFold(client, acc);
        if (!resolved) {
          return failure(foldseekSource, "not_found", `could not fetch 3D coordinates from AlphaFold DB for ${acc}`, false);
        }
        coordinateText = resolved.text;
        inputFormat = resolved.format;
        resolvedSourceUrl = resolved.url;
      } else {
        return failure(foldseekSource, "invalid_input", "provide structure_text (PDB/mmCIF) or uniprot_accession", false);
      }
      if (Buffer.byteLength(coordinateText, "utf8") > MAX_STRUCTURE_BYTES) {
        return failure(foldseekSource, "invalid_input", `3D structure payload exceeds ${MAX_STRUCTURE_BYTES} bytes`, false);
      }

      const mode = (args.mode as "3diaa" | "tmalign" | undefined) ?? "3diaa";
      const form = new URLSearchParams();
      form.set("q", coordinateText);
      form.set("mode", mode);
      for (const db of dbs) form.append("database[]", db);

      const ticketResp = asRecord(await client.postForm(`${FOLDSEEK_BASE}/api/ticket`, form, { noCache: true }));
      const initialStatus = text(ticketResp.status);
      if (initialStatus === "RATELIMIT" || initialStatus === "MAINTENANCE") {
        return failure(foldseekSource, "upstream_http", `Foldseek server returned transient status ${initialStatus}`, true);
      }
      const ticketId = text(ticketResp.id);
      if (!ticketId) {
        return failure(foldseekSource, "upstream_http", "Foldseek did not return a ticket id", true);
      }

      const waitSeconds = typeof args.max_wait_seconds === "number" && Number.isFinite(args.max_wait_seconds)
        ? Math.max(0, Math.min(30, args.max_wait_seconds))
        : 15;
      const deadline = Date.now() + waitSeconds * 1000;
      let status = text(ticketResp.status) ?? "PENDING";

      while (status === "PENDING" || status === "RUNNING") {
        const check = asRecord(await client.getJson(`${FOLDSEEK_BASE}/api/ticket/${encodeURIComponent(ticketId)}`, { noCache: true }));
        status = text(check.status) ?? status;
        if (status !== "PENDING" && status !== "RUNNING") break;
        if (Date.now() >= deadline) break;
        await new Promise((resolve) => setTimeout(resolve, Math.min(POLL_INTERVAL_MS, Math.max(0, deadline - Date.now()))));
      }

      if (status === "RATELIMIT" || status === "MAINTENANCE") {
        return failure(foldseekSource, "upstream_http", `Foldseek server returned transient status ${status}`, true);
      }
      if (status === "ERROR" || status === "UNKNOWN") {
        return failure(foldseekSource, "upstream_http", `Foldseek job ${ticketId} failed with status ${status}`, false);
      }
      if (status !== "COMPLETE") {
        return makePage("protein", [], 0, limit, null, foldseekSource, foldseekUsage, {
          ticket_id: ticketId,
          status,
          mode,
          databases: dbs,
          input_format: inputFormat,
          ...(resolvedSourceUrl ? { resolved_structure_url: resolvedSourceUrl } : {}),
          next_action: "Call foldseek_get_result with this ticket_id to retrieve alignments once complete.",
        });
      }

      return fetchResultPage(client, ticketId, 0, offset, limit, countOnly, fields, {
        mode,
        databases: dbs,
        input_format: inputFormat,
        ...(resolvedSourceUrl ? { resolved_structure_url: resolvedSourceUrl } : {}),
      });
    }),
  },
  {
    name: "foldseek_get_result",
    title: "Get Foldseek structural search result",
    description: "Check status or fetch structural alignment hits for an existing Foldseek ticket_id.",
    inputSchema: z.object({
      ticket_id: z.string().min(1).describe("Foldseek ticket ID returned by foldseek_structural_search."),
      entry_index: z.number().int().nonnegative().optional().describe("Default 0."),
      count_only: z.boolean().optional().describe("Return only hit count without alignment items."),
      fields: z.array(z.string().min(1)).optional().describe("Optional field projection allowlist."),
      ...pageArgs,
    }),
    call: (client, args) => guard(foldseekSource, async () => {
      const ticketId = text(args.ticket_id)?.trim() ?? null;
      if (!ticketId || !/^[A-Za-z0-9_-]{4,128}$/.test(ticketId)) {
        return failure(foldseekSource, "invalid_input", "ticket_id must be an alphanumeric Foldseek ticket identifier", false);
      }
      const { offset, limit } = paging(args);
      const countOnly = args.count_only === true;
      const fields = Array.isArray(args.fields) ? args.fields.filter((f): f is string => typeof f === "string") : undefined;

      const check = asRecord(await client.getJson(`${FOLDSEEK_BASE}/api/ticket/${encodeURIComponent(ticketId)}`, { noCache: true }));
      const status = text(check.status) ?? "UNKNOWN";
      if (status === "RATELIMIT" || status === "MAINTENANCE") {
        return failure(foldseekSource, "upstream_http", `Foldseek server returned transient status ${status}`, true);
      }
      if (status === "ERROR" || status === "UNKNOWN") {
        return failure(foldseekSource, "upstream_http", `Foldseek job ${ticketId} failed with status ${status}`, false);
      }
      if (status !== "COMPLETE") {
        return makePage("protein", [], 0, limit, null, foldseekSource, foldseekUsage, {
          ticket_id: ticketId,
          status,
          next_action: "Job is still running; retry foldseek_get_result shortly.",
        });
      }
      if (args.entry_index !== undefined && (!Number.isInteger(args.entry_index) || (args.entry_index as number) < 0)) {
        return failure(foldseekSource, "invalid_input", "entry_index must be a non-negative integer", false);
      }
      const entryIdx = typeof args.entry_index === "number" ? args.entry_index : 0;
      return fetchResultPage(client, ticketId, entryIdx, offset, limit, countOnly, fields);
    }),
  },
];

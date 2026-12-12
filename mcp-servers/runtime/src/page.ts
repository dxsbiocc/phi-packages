import { noteSkipped } from "./context.js";
import { UpstreamError } from "./http.js";
import { redactSecrets } from "./redact.js";
import {
  CellTypeSchema,
  CompoundSchema,
  DatasetSchema,
  DrugCombinationSchema,
  DrugResponseSchema,
  DonorSchema,
  EntityTypeSchema,
  ErrorObjectSchema,
  ExpressionSchema,
  FileSchema,
  GeneSchema,
  MetaboliteSchema,
  PageInfoSchema,
  PageSchema,
  ProteinSchema,
  PublicationSchema,
  SampleSchema,
  SourceSchema,
  TissueSchema,
  UsageSchema,
  VariantSchema,
  type Access,
  type CellType,
  type Compound,
  type Dataset,
  type DrugCombination,
  type DrugResponse,
  type Donor,
  type Entity,
  type EntityType,
  type ErrorObject,
  type Expression,
  type ExpressionUnit,
  type Gene,
  type Locus,
  type Metabolite,
  type OmicsFile,
  type Page,
  type Protein,
  type Publication,
  type Sample,
  type Source,
  type Tissue,
  type ToolResult,
  type Usage,
  type Variant,
} from "phi-omics-schemas";

/**
 * Unforgeable weak registries for entities and envelopes already validated by runtime builders.
 * Eliminates redundant 3x recursive Zod validation (entity -> makePage -> toolResult) while
 * preserving full fallback validation for externally constructed objects.
 */
const VALIDATED_ENTITIES = new WeakSet<object>();
const VALIDATED_RESULTS = new WeakSet<object>();

function markEntity<T extends object>(entity: T): T {
  VALIDATED_ENTITIES.add(entity);
  return entity;
}

export function markValidatedResult<T extends object>(result: T): T {
  VALIDATED_RESULTS.add(result);
  return result;
}

export function isValidatedResult(result: unknown): boolean {
  return typeof result === "object" && result !== null && VALIDATED_RESULTS.has(result);
}

export function sourceOf(id: string, name: string, homepage: string, version: string | null = null): Source {
  return { id, name, version, homepage, retrieved_at: new Date().toISOString() };
}

export function pageInfo(offset: number, limit: number, returned: number, total: number | null) {
  const more = total == null ? returned === limit : offset + returned < total;
  return {
    offset,
    limit,
    returned,
    total,
    next_offset: more ? offset + returned : null,
    truncated: more,
  };
}

export function makePage(itemType: EntityType, items: Entity[], offset: number, limit: number, total: number | null, source: Source, usage: Usage, sourceExtra: Record<string, unknown> = {}): Page {
  const info = pageInfo(offset, limit, items.length, total);
  const allTrusted = items.every((item) => VALIDATED_ENTITIES.has(item) && item.entity_type === itemType);
  if (allTrusted) {
    const validType = EntityTypeSchema.parse(itemType);
    const validInfo = PageInfoSchema.parse(info);
    if (validInfo.returned > validInfo.limit) {
      throw new Error("returned exceeds limit");
    }
    const validSource = SourceSchema.parse(source);
    const validUsage = UsageSchema.parse(usage);
    const page: Page = {
      entity_type: "page",
      item_type: validType,
      items,
      page: validInfo,
      source: validSource,
      usage: validUsage,
      source_extra: sourceExtra,
    };
    return markValidatedResult(page);
  }
  return markValidatedResult(PageSchema.parse({
    entity_type: "page",
    item_type: itemType,
    items,
    page: info,
    source,
    usage,
    source_extra: sourceExtra,
  }));
}

export function failure(source: Source, code: ErrorObject["code"], message: string, retryable: boolean, sourceExtra: Record<string, unknown> = {}): ErrorObject {
  return markValidatedResult(ErrorObjectSchema.parse({
    entity_type: "error",
    code,
    message: redactSecrets(message),
    source,
    retryable,
    source_extra: sourceExtra,
  }));
}

export async function guard(source: Source, fn: () => Promise<ToolResult>): Promise<ToolResult> {
  try {
    return await fn();
  } catch (error) {
    if (error instanceof UpstreamError) {
      const code = error.status === 404 ? "not_found" : error.status == null ? "unavailable" : "upstream_http";
      return failure(source, code, error.message, error.retryable, { status: error.status });
    }
    throw error;
  }
}

export function usagePage(source: Source, summary: string, url: string | null = null): Page {
  return makePage("dataset", [], 0, 1, 0, source, { summary, url });
}

export function paging(args: { offset?: number; limit?: number }): { offset: number; limit: number } {
  return { offset: args.offset ?? 0, limit: args.limit ?? 20 };
}

export function sliceList<T>(items: T[], offset: number, limit: number): { rows: T[]; total: number } {
  return { rows: items.slice(offset, offset + limit), total: items.length };
}

export interface PageProjectionOptions {
  countOnly?: boolean;
  fields?: readonly string[];
}

const ENTITY_IMMUTABLE_KEYS = new Set(["entity_type", "id", "access", "dates", "doi"]);

/**
 * Project a single validated entity to keep only requested top-level and `source_extra` fields
 * while preserving schema-required identity and structural keys.
 */
export function projectEntity<T extends Entity>(entity: T, fields: ReadonlySet<string>): T {
  const out: Record<string, unknown> = {};
  for (const [key, value] of Object.entries(entity)) {
    if (ENTITY_IMMUTABLE_KEYS.has(key)) {
      out[key] = value;
      continue;
    }
    if (key === "source_extra") {
      const extra = isRecord(value) ? value : {};
      const projectedExtra: Record<string, unknown> = {};
      for (const [ek, ev] of Object.entries(extra)) {
        if (fields.has(ek) || fields.has(`source_extra.${ek}`) || fields.has("source_extra")) {
          projectedExtra[ek] = ev;
        }
      }
      out[key] = projectedExtra;
      continue;
    }
    if (fields.has(key)) {
      out[key] = value;
    } else if (Array.isArray(value)) {
      out[key] = [];
    } else {
      out[key] = null;
    }
  }
  return markEntity(out as T);
}

/**
 * Apply `count_only` or `fields` projection to a Page while maintaining full PageSchema validity.
 */
export function applyPageProjection(page: Page, options: PageProjectionOptions): Page {
  if (options.countOnly) {
    const more = page.page.total != null ? page.page.offset < page.page.total : page.items.length > 0;
    return markValidatedResult({
      ...page,
      items: [],
      page: {
        ...page.page,
        returned: 0,
        next_offset: more ? page.page.offset : null,
        truncated: more,
      },
      source_extra: { ...page.source_extra, count_only: true },
    });
  }
  const cleanFields = (options.fields ?? []).map((f) => f.trim()).filter(Boolean);
  if (cleanFields.length === 0) return page;
  const fieldSet = new Set(cleanFields);
  return markValidatedResult({
    ...page,
    items: page.items.map((item) => projectEntity(item, fieldSet)),
    source_extra: { ...page.source_extra, projected_fields: cleanFields },
  });
}

/**
 * Enforce a soft UTF-8 byte budget on serialized Page responses by trimming trailing items via
 * binary search (always keeping at least 1 item when `items.length > 0` so single-record detail
 * lookups never collapse to empty). Returns the already-serialized JSON string to avoid double
 * serialization.
 */
export function clipPageToBudget(page: Page, maxBytes: number): { page: Page; json: string; clipped: boolean } {
  const fullJson = JSON.stringify(page);
  if (maxBytes <= 0 || Buffer.byteLength(fullJson, "utf8") <= maxBytes || page.items.length <= 1) {
    return { page, json: fullJson, clipped: false };
  }

  const origReturned = page.items.length;
  const effectiveTotal = page.page.total != null && page.page.total < page.page.offset + origReturned
    ? page.page.offset + origReturned
    : page.page.total;
  const buildCandidate = (count: number): { candidate: Page; json: string; bytes: number } => {
    const candidate: Page = markValidatedResult({
      ...page,
      items: page.items.slice(0, count),
      page: {
        ...page.page,
        returned: count,
        total: effectiveTotal,
        next_offset: page.page.offset + count,
        truncated: true,
      },
      source_extra: {
        ...page.source_extra,
        budget_clipped: true,
        budget_original_returned: origReturned,
      },
    });
    const json = JSON.stringify(candidate);
    return { candidate, json, bytes: Buffer.byteLength(json, "utf8") };
  };

  let lo = 1;
  let hi = origReturned - 1;
  let best = buildCandidate(1);
  while (lo <= hi) {
    const mid = (lo + hi) >> 1;
    const attempt = buildCandidate(mid);
    if (attempt.bytes <= maxBytes) {
      best = attempt;
      lo = mid + 1;
    } else {
      hi = mid - 1;
    }
  }
  return { page: best.candidate, json: best.json, clipped: true };
}

export function locusOf(fields: {
  genomeBuild?: string | null;
  chrom?: string | null;
  start?: number | null;
  end?: number | null;
  strand?: Locus["strand"];
}): Locus | null {
  if (!fields.chrom && fields.start == null && fields.end == null) return null;
  return {
    genome_build: fields.genomeBuild ?? null,
    chrom: fields.chrom ?? null,
    start: fields.start ?? null,
    end: fields.end ?? null,
    strand: fields.strand ?? null,
  };
}

export function gene(fields: Partial<Gene> & Pick<Gene, "id">): Gene {
  return markEntity(GeneSchema.parse({
    entity_type: "gene",
    xrefs: [],
    symbol: null,
    name: null,
    taxon_id: null,
    biotype: null,
    synonyms: [],
    locus: null,
    source_extra: {},
    ...fields,
  }));
}

export function sample(fields: Partial<Sample> & Pick<Sample, "id">): Sample {
  return markEntity(SampleSchema.parse({
    entity_type: "sample",
    xrefs: [],
    name: null,
    donor_id: null,
    tissue_id: null,
    cell_type_id: null,
    disease_ids: [],
    assay: null,
    taxon_id: null,
    source_extra: {},
    ...fields,
  }));
}

export function donor(fields: Partial<Donor> & Pick<Donor, "id">): Donor {
  return markEntity(DonorSchema.parse({
    entity_type: "donor",
    xrefs: [],
    sex: null,
    age_years: null,
    taxon_id: null,
    disease_ids: [],
    source_extra: {},
    ...fields,
  }));
}

export function dataset(fields: Partial<Dataset> & Pick<Dataset, "id">): Dataset {
  const access: Access = fields.access ?? "unknown";
  return markEntity(DatasetSchema.parse({
    entity_type: "dataset",
    xrefs: [],
    title: null,
    description: null,
    assay: null,
    taxon_id: null,
    tissue_ids: [],
    disease_ids: [],
    cell_type_ids: [],
    sample_count: null,
    source_extra: {},
    ...fields,
    access,
    url: access === "controlled" ? null : fields.url ?? null,
  }));
}

export function file(fields: Partial<OmicsFile> & Pick<OmicsFile, "id">): OmicsFile {
  const access: Access = fields.access ?? "unknown";
  return markEntity(FileSchema.parse({
    entity_type: "file",
    xrefs: [],
    name: null,
    format: null,
    data_type: null,
    size_bytes: null,
    dataset_id: null,
    source_extra: {},
    ...fields,
    access,
    url: access === "controlled" ? null : fields.url ?? null,
  }));
}

export function cellType(fields: Partial<CellType> & Pick<CellType, "id">): CellType {
  return markEntity(CellTypeSchema.parse({
    entity_type: "cell_type",
    xrefs: [],
    name: null,
    description: null,
    ontology_id: null,
    parent_ids: [],
    source_extra: {},
    ...fields,
  }));
}

export function tissue(fields: Partial<Tissue> & Pick<Tissue, "id">): Tissue {
  return markEntity(TissueSchema.parse({
    entity_type: "tissue",
    xrefs: [],
    name: null,
    ontology_id: null,
    source_extra: {},
    ...fields,
  }));
}

export function protein(fields: Partial<Protein> & Pick<Protein, "id">): Protein {
  return markEntity(ProteinSchema.parse({
    entity_type: "protein",
    xrefs: [],
    name: null,
    gene_id: null,
    gene_symbol: null,
    taxon_id: null,
    source_extra: {},
    ...fields,
  }));
}

export function compound(fields: Partial<Compound> & Pick<Compound, "id">): Compound {
  return markEntity(CompoundSchema.parse({
    entity_type: "compound",
    xrefs: [],
    name: null,
    pubchem_cid: null,
    chembl_id: null,
    inchikey: null,
    synonyms: [],
    source_extra: {},
    ...fields,
  }));
}

export function drugCombination(fields: Partial<DrugCombination> & Pick<DrugCombination, "id">): DrugCombination {
  return markEntity(DrugCombinationSchema.parse({
    entity_type: "drug_combination",
    xrefs: [],
    name: null,
    components: [],
    source_extra: {},
    ...fields,
  }));
}

export function drugResponse(fields: Partial<DrugResponse> & Pick<DrugResponse, "id">): DrugResponse {
  return markEntity(DrugResponseSchema.parse({
    entity_type: "drug_response",
    xrefs: [],
    compound_id: null,
    combination_id: null,
    sample_id: null,
    dataset_id: null,
    metric: null,
    value: null,
    unit: null,
    source_extra: {},
    ...fields,
  }));
}

export function metabolite(fields: Partial<Metabolite> & Pick<Metabolite, "id">): Metabolite {
  return markEntity(MetaboliteSchema.parse({
    entity_type: "metabolite",
    xrefs: [],
    name: null,
    formula: null,
    inchikey: null,
    source_extra: {},
    ...fields,
  }));
}

export function expression(fields: Partial<Expression> & Pick<Expression, "id"> & { unit?: ExpressionUnit | null }): Expression {
  return markEntity(ExpressionSchema.parse({
    entity_type: "expression",
    xrefs: [],
    gene_id: null,
    tissue_id: null,
    cell_type_id: null,
    sample_id: null,
    value: null,
    unit: null,
    statistic: null,
    source_extra: {},
    ...fields,
  }));
}

export function publication(fields: Partial<Publication> & Pick<Publication, "id">): Publication {
  return markEntity(PublicationSchema.parse({
    entity_type: "publication",
    xrefs: [],
    doi: null,
    title: null,
    authors: [],
    venue: null,
    abstract: null,
    type: null,
    is_oa: null,
    oa_urls: [],
    license: null,
    published_as: null,
    preprint_of: null,
    source_extra: {},
    ...fields,
    dates: { published: null, posted: null, updated: null, ...fields.dates },
  }));
}

export function variant(fields: Partial<Variant> & Pick<Variant, "id">): Variant {
  return markEntity(VariantSchema.parse({
    entity_type: "variant",
    xrefs: [],
    gene_id: null,
    locus: null,
    consequence: null,
    source_extra: {},
    ...fields,
  }));
}

/**
 * Map upstream rows to entities, dropping any row that does not fit the shared schema instead of
 * failing the whole page. Dropped rows are counted in the call context and reported by the MCP
 * wrapper as `source_extra.skipped_rows`.
 */
export function safeMap<T, R>(rows: readonly T[], mapper: (row: T, index: number) => R): R[] {
  const out: R[] = [];
  let skipped = 0;
  rows.forEach((row, index) => {
    try {
      out.push(mapper(row, index));
    } catch (error) {
      if (error instanceof UpstreamError) throw error;
      skipped += 1;
    }
  });
  if (skipped > 0) noteSkipped(skipped);
  return out;
}

export function isRecord(value: unknown): value is Record<string, unknown> {
  return typeof value === "object" && value !== null && !Array.isArray(value);
}

export function asRecord(value: unknown): Record<string, unknown> {
  return isRecord(value) ? value : {};
}

export function asArray(value: unknown): unknown[] {
  return Array.isArray(value) ? value : [];
}

export function text(value: unknown): string | null {
  if (typeof value === "string" && value.trim()) return value;
  if (typeof value === "number" && Number.isFinite(value)) return String(value);
  return null;
}

export function numberOrNull(value: unknown): number | null {
  if (typeof value === "number" && Number.isFinite(value)) return value;
  if (typeof value === "string" && value.trim() && Number.isFinite(Number(value))) return Number(value);
  return null;
}

export function labels(value: unknown): { ids: string[]; names: string[] } {
  const ids: string[] = [];
  const names: string[] = [];
  for (const item of asArray(value)) {
    const record = asRecord(item);
    const name = text(record.label) ?? text(record.term_name) ?? text(item);
    const id = text(record.ontology_term_id) ?? text(record.term_id);
    if (name) names.push(name);
    if (id) ids.push(id);
  }
  return { ids, names };
}

export type { ToolResult };

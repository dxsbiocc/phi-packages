import { curie } from "phi-omics-schemas";
import {
  applyPageProjection,
  asArray,
  asRecord,
  dataset,
  failure,
  guard,
  locusOf,
  makePage,
  numberOrNull,
  type OmicsTool,
  paging,
  safeMap,
  sourceOf,
  text,
} from "phi-omics-runtime";
import { z } from "zod";

const ucscSource = sourceOf("ucsc", "UCSC Genome Browser REST API", "https://api.genome.ucsc.edu/");
const ucscUsage = {
  summary: "ENCODE cCREs and vertebrate conservation scores from UCSC Genome Browser REST API. Research-use molecular regulatory annotation only.",
  url: "https://genome.ucsc.edu/goldenPath/help/api.html",
};

const jasparSource = sourceOf("jaspar", "JASPAR 2024", "https://jaspar.elixir.no/", "2024");
const jasparUsage = {
  summary: "JASPAR 2024 open-access transcription factor binding profiles (CC-BY 4.0). Research-use motif annotation only.",
  url: "https://jaspar.elixir.no/docs/",
};

const RESEARCH_SCOPE = "molecular_regulatory_research_only";
const MAX_CCRE_SPAN = 1_000_000;
const MAX_CONSERVATION_SPAN = 10_000;

const pageArgs = {
  offset: z.number().int().nonnegative().optional(),
  limit: z.number().int().min(1).max(50).optional(),
};

const GENOME_TRACKS: Record<"hg38" | "mm10", readonly string[]> = {
  hg38: ["phyloP100way", "phastCons100way"],
  mm10: ["phyloP60way", "phastCons60way"],
};

function isValidChrom(genome: "hg38" | "mm10", chrom: string): boolean {
  return genome === "hg38"
    ? /^chr([1-9]|1[0-9]|2[0-2]|X|Y|M)$/.test(chrom)
    : /^chr([1-9]|1[0-9]|X|Y|M)$/.test(chrom);
}

function validateRegion(genome: "hg38" | "mm10", chrom: string, start: number, end: number, maxSpan: number): string | null {
  if (!isValidChrom(genome, chrom)) {
    return `chrom '${chrom}' is not a canonical ${genome} chromosome (e.g. chr1, chrX)`;
  }
  if (!Number.isInteger(start) || !Number.isInteger(end) || start < 0 || start >= end) {
    return "start and end must be non-negative integers with start < end";
  }
  if (end - start > maxSpan) return `interval span ${end - start} bp exceeds maximum ${maxSpan} bp`;
  return null;
}

function mapCcreRow(row: Record<string, unknown>, genome: "hg38" | "mm10", fallbackChrom: string) {
  const accession = (text(row.name) ?? text(row.encodeLabel) ?? `ccre_${text(row.chromStart) ?? "0"}`).trim();
  const safeAccession = accession.replace(/\s+/g, "_") || "unknown";
  const chrom = text(row.chrom) ?? fallbackChrom;
  const start = numberOrNull(row.chromStart);
  const end = numberOrNull(row.chromEnd);
  const ccreClass = text(row.ucscLabel) ?? text(row.ccre) ?? text(row.encodeLabel);
  return dataset({
    id: curie("encode.ccre", safeAccession),
    title: text(row.encodeLabel) ?? accession,
    description: ccreClass ? `ENCODE cCRE (${ccreClass}) on ${genome} ${chrom}:${start ?? "?"}-${end ?? "?"}` : null,
    assay: "ENCODE_cCRE",
    taxon_id: genome === "hg38" ? "NCBITaxon:9606" : "NCBITaxon:10090",
    access: "open",
    url: `https://screen.encodeproject.org/search/?q=${encodeURIComponent(accession)}`,
    source_extra: {
      genome_build: genome,
      ccre_class: ccreClass,
      ucsc_label: text(row.ucscLabel),
      encode_label: text(row.encodeLabel),
      z_score: numberOrNull(row.zscore),
      dnase_maxz: numberOrNull(row.dnase_maxz),
      h3k4me3_maxz: numberOrNull(row.h3k4me3_maxz),
      h3k27ac_maxz: numberOrNull(row.h3k27ac_maxz),
      ctcf_maxz: numberOrNull(row.ctcf_maxz),
      locus: locusOf({ genomeBuild: genome, chrom, start, end }),
    },
  });
}

export const regulatoryTools: OmicsTool[] = [
  {
    name: "regulatory_query_ccre",
    title: "Query ENCODE cCREs in a genomic interval",
    description: "Query ENCODE Registry of candidate cis-Regulatory Elements (cCREs) via UCSC REST API. Requires explicit genome build (hg38 or mm10) and canonical chromosome.",
    inputSchema: z.object({
      genome: z.enum(["hg38", "mm10"]).describe("Explicit genome build: hg38 or mm10 (no silent default)."),
      chrom: z.string().describe("Canonical chromosome name, e.g. chr17."),
      start: z.number().int().nonnegative().describe("0-based interval start coordinate."),
      end: z.number().int().positive().describe("Interval end coordinate (span <= 1,000,000 bp)."),
      ccre_class: z.string().optional().describe("Optional case-insensitive filter on cCRE class (e.g. prom, enhP, enhD, CTCF)."),
      count_only: z.boolean().optional().describe("Return only total matching count without cCRE records."),
      fields: z.array(z.string().min(1)).optional().describe("Optional field projection allowlist."),
      ...pageArgs,
    }),
    call: (client, args) => guard(ucscSource, async () => {
      const { offset, limit } = paging(args);
      const genome = args.genome as "hg38" | "mm10";
      if (genome !== "hg38" && genome !== "mm10") {
        return failure(ucscSource, "invalid_input", "genome must be hg38 or mm10", false);
      }
      const chrom = String(args.chrom).trim();
      const start = Number(args.start);
      const end = Number(args.end);
      const err = validateRegion(genome, chrom, start, end, MAX_CCRE_SPAN);
      if (err) return failure(ucscSource, "invalid_input", err, false);

      const url = new URL("https://api.genome.ucsc.edu/getData/track");
      url.searchParams.set("genome", genome);
      url.searchParams.set("track", "encodeCcreCombined");
      url.searchParams.set("chrom", chrom);
      url.searchParams.set("start", String(start));
      url.searchParams.set("end", String(end));

      const body = asRecord(await client.getJson(url.toString()));
      if (text(body.error)) return failure(ucscSource, "upstream_http", text(body.error)!, false);
      let rows = asArray(body.encodeCcreCombined).map(asRecord);
      const cls = text(args.ccre_class)?.toLowerCase();
      if (cls) {
        rows = rows.filter((r) => {
          const hay = [text(r.ucscLabel), text(r.ccre), text(r.encodeLabel)].filter(Boolean).join(" ").toLowerCase();
          return hay.includes(cls);
        });
      }
      const total = rows.length;
      const countOnly = args.count_only === true;
      const fields = Array.isArray(args.fields) ? args.fields.filter((f): f is string => typeof f === "string") : undefined;
      const sliced = countOnly ? [] : safeMap(rows.slice(offset, offset + limit), (r) => mapCcreRow(r, genome, chrom));
      const page = makePage("dataset", sliced, offset, limit, total, ucscSource, ucscUsage, {
        genome_build: genome,
        region: `${chrom}:${start}-${end}`,
        interpretation_scope: RESEARCH_SCOPE,
      });
      return applyPageProjection(page, { countOnly, fields });
    }),
  },
  {
    name: "regulatory_query_conservation",
    title: "Query phyloP/phastCons conservation scores",
    description: "Summarize vertebrate evolutionary conservation (phyloP or phastCons) across a genomic interval via UCSC REST API. Enforces explicit genome-track compatibility.",
    inputSchema: z.object({
      genome: z.enum(["hg38", "mm10"]).describe("Explicit genome build: hg38 or mm10."),
      track: z.enum(["phyloP100way", "phastCons100way", "phyloP60way", "phastCons60way"]).describe("Conservation track matching the genome build."),
      chrom: z.string().describe("Canonical chromosome name, e.g. chr17."),
      start: z.number().int().nonnegative().describe("0-based interval start coordinate."),
      end: z.number().int().positive().describe("Interval end coordinate (span <= 10,000 bp)."),
      include_per_base: z.boolean().optional().describe("Default false. Include up to 200 per-base/interval points when true."),
    }),
    call: (client, args) => guard(ucscSource, async () => {
      const genome = args.genome as "hg38" | "mm10";
      const allowedTracks = GENOME_TRACKS[genome];
      if (!allowedTracks) {
        return failure(ucscSource, "invalid_input", "genome must be hg38 or mm10", false);
      }
      const track = String(args.track);
      if (!allowedTracks.includes(track)) {
        return failure(
          ucscSource,
          "invalid_input",
          `track '${track}' is incompatible with genome '${genome}'; use one of: ${allowedTracks.join(", ")}`,
          false,
        );
      }
      const chrom = String(args.chrom).trim();
      const start = Number(args.start);
      const end = Number(args.end);
      const err = validateRegion(genome, chrom, start, end, MAX_CONSERVATION_SPAN);
      if (err) return failure(ucscSource, "invalid_input", err, false);

      const url = new URL("https://api.genome.ucsc.edu/getData/track");
      url.searchParams.set("genome", genome);
      url.searchParams.set("track", track);
      url.searchParams.set("chrom", chrom);
      url.searchParams.set("start", String(start));
      url.searchParams.set("end", String(end));

      const body = asRecord(await client.getJson(url.toString()));
      if (text(body.error)) return failure(ucscSource, "upstream_http", text(body.error)!, false);
      const rawPoints = asArray(body[chrom]).length > 0 ? asArray(body[chrom]) : asArray(body[track]);
      const weighted: Array<{ value: number; weight: number }> = [];
      let coveredBases = 0;
      let weightedSum = 0;
      const samples: Array<{ start: number | null; end: number | null; value: number }> = [];
      for (const item of rawPoints) {
        const rec = asRecord(item);
        const val = numberOrNull(rec.value);
        if (val == null) continue;
        const pStart = numberOrNull(rec.start);
        const pEnd = numberOrNull(rec.end);
        let weight = 1;
        if (pStart != null && pEnd != null) {
          const clippedStart = Math.max(Math.floor(pStart), start);
          const clippedEnd = Math.min(Math.ceil(pEnd), end);
          if (clippedEnd <= clippedStart) continue;
          weight = clippedEnd - clippedStart;
        }
        coveredBases += weight;
        weightedSum += val * weight;
        weighted.push({ value: val, weight });
        if (args.include_per_base === true && samples.length < 200) {
          samples.push({ start: pStart, end: pEnd, value: val });
        }
      }

      const sorted = [...weighted].sort((a, b) => a.value - b.value);
      const count = sorted.length;
      const min = count > 0 ? sorted[0]!.value : null;
      const max = count > 0 ? sorted[count - 1]!.value : null;
      const mean = coveredBases > 0 ? Number((weightedSum / coveredBases).toFixed(4)) : null;
      const valueAtRank = (rank: number): number => {
        let acc = 0;
        for (const entry of sorted) {
          acc += entry.weight;
          if (acc >= rank) return entry.value;
        }
        return sorted[sorted.length - 1]!.value;
      };
      const median = coveredBases > 0
        ? Number((coveredBases % 2 === 1
          ? valueAtRank((coveredBases + 1) / 2)
          : (valueAtRank(coveredBases / 2) + valueAtRank(coveredBases / 2 + 1)) / 2).toFixed(4))
        : null;
      const span = end - start;
      const coveredFraction = Number(Math.min(1, coveredBases / span).toFixed(4));

      const summaryEntity = dataset({
        id: curie("ucsc.conservation", `${genome}:${track}:${chrom}:${start}-${end}`),
        title: `${track} conservation (${genome} ${chrom}:${start}-${end})`,
        description: count > 0
          ? `mean=${mean}, median=${median}, range=[${min}, ${max}], covered=${Math.round(coveredFraction * 100)}%`
          : "No conservation scores returned for this interval",
        assay: track,
        taxon_id: genome === "hg38" ? "NCBITaxon:9606" : "NCBITaxon:10090",
        access: "open",
        url: `https://genome.ucsc.edu/cgi-bin/hgTracks?db=${genome}&position=${encodeURIComponent(`${chrom}:${start + 1}-${end}`)}`,
        source_extra: {
          genome_build: genome,
          track,
          locus: locusOf({ genomeBuild: genome, chrom, start, end }),
          point_count: count,
          covered_bases: coveredBases,
          covered_fraction: coveredFraction,
          min,
          max,
          mean,
          median,
          ...(args.include_per_base === true ? { per_base_sample: samples } : {}),
        },
      });
      return makePage("dataset", [summaryEntity], 0, 1, 1, ucscSource, ucscUsage, {
        genome_build: genome,
        track,
        interpretation_scope: RESEARCH_SCOPE,
      });
    }),
  },
  {
    name: "jaspar_search_motifs",
    title: "Search JASPAR 2024 TF binding motifs",
    description: "Search JASPAR 2024 transcription factor binding profiles by TF name/query, tax_group, or exact matrix_id.",
    inputSchema: z.object({
      query: z.string().optional(),
      matrix_id: z.string().optional(),
      collection: z.enum(["CORE", "UNVALIDATED"]).optional(),
      tax_group: z.string().optional(),
      count_only: z.boolean().optional(),
      fields: z.array(z.string().min(1)).optional(),
      ...pageArgs,
    }),
    call: (client, args) => guard(jasparSource, async () => {
      const { offset, limit } = paging(args);
      const countOnly = args.count_only === true;
      const fields = Array.isArray(args.fields) ? args.fields.filter((f): f is string => typeof f === "string") : undefined;
      const matrixId = text(args.matrix_id)?.trim() ?? null;
      const base = jasparSource.homepage.replace(/\/$/, "");

      const mapRow = (row: Record<string, unknown>) => {
        const id = (text(row.matrix_id) ?? "unknown").trim();
        const safeId = id.replace(/\s+/g, "_") || "unknown";
        const name = text(row.name) ?? id;
        const families = asArray(row.family).map(text).filter((v): v is string => v != null);
        const classes = asArray(row.class).map(text).filter((v): v is string => v != null);
        return dataset({
          id: curie("jaspar", safeId),
          title: name,
          description: families.length > 0 ? `TF motif (${families.join(", ")})` : "JASPAR binding profile",
          assay: "TF_motif",
          access: "open",
          url: `${base}/matrix/${encodeURIComponent(id)}/`,
          source_extra: {
            matrix_id: id,
            base_id: text(row.base_id),
            version: numberOrNull(row.version),
            collection: text(row.collection),
            tax_group: text(row.tax_group),
            family: families,
            tf_class: classes,
          },
        });
      };

      if (matrixId) {
        if (!/^(MA|UN)\d{4,5}\.\d+$/i.test(matrixId)) {
          return failure(jasparSource, "invalid_input", "matrix_id must match JASPAR format like MA0106.3", false);
        }
        const row = asRecord(await client.getJson(`${base}/api/v1/matrix/${encodeURIComponent(matrixId.toUpperCase())}/?format=json`));
        if (!text(row.matrix_id)) return failure(jasparSource, "not_found", `JASPAR matrix ${matrixId} was not found`, false);
        const page = makePage("dataset", countOnly ? [] : [mapRow(row)], 0, 1, 1, jasparSource, jasparUsage, {
          interpretation_scope: RESEARCH_SCOPE,
        });
        return applyPageProjection(page, { countOnly, fields });
      }

      const query = text(args.query);
      const taxGroup = text(args.tax_group);
      if (!query && !taxGroup) {
        return failure(jasparSource, "invalid_input", "provide query, tax_group, or matrix_id", false);
      }

      if (!countOnly && offset % limit !== 0) {
        return failure(jasparSource, "invalid_input", "offset must be a multiple of limit for JASPAR pagination", false);
      }
      const collection = text(args.collection) ?? "CORE";
      const pageNum = countOnly ? 1 : Math.floor(offset / limit) + 1;
      const url = new URL(`${base}/api/v1/matrix/`);
      url.searchParams.set("format", "json");
      url.searchParams.set("collection", collection);
      url.searchParams.set("page", String(pageNum));
      url.searchParams.set("page_size", String(countOnly ? 1 : limit));
      if (query) url.searchParams.set("search", query);
      if (taxGroup) url.searchParams.set("tax_group", taxGroup);

      const body = asRecord(await client.getJson(url.toString()));
      const rows = asArray(body.results).map(asRecord);
      const total = numberOrNull(body.count);
      const items = countOnly ? [] : safeMap(rows.slice(0, limit), mapRow);
      const page = makePage("dataset", items, offset, limit, total, jasparSource, jasparUsage, {
        collection,
        interpretation_scope: RESEARCH_SCOPE,
      });
      return applyPageProjection(page, { countOnly, fields });
    }),
  },
];

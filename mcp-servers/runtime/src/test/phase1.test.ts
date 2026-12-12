import assert from "node:assert/strict";
import test from "node:test";
import { PageSchema, ToolResultSchema } from "phi-omics-schemas";
import {
  applyPageProjection,
  CircuitBreaker,
  clipPageToBudget,
  dataset,
  defaultHostRateLimits,
  failure,
  gene,
  isValidatedResult,
  loadConfig,
  makePage,
  MemoryLruCache,
  pageInfo,
  publication,
  redactSecrets,
  redactUrl,
  sourceOf,
  toolResult,
  withProvenance,
} from "../index.js";

const TEST_SOURCE = sourceOf("test-src", "Test Source", "https://example.org/");
const TEST_USAGE = { summary: "Unit test usage.", url: "https://example.org/terms" };

test("phase1: validated fast-path and pageInfo truncated", () => {
  const g = gene({ id: "hgnc:11998", symbol: "TP53", name: "tumor protein p53" });
  const page = makePage("gene", [g], 0, 10, 1, TEST_SOURCE, TEST_USAGE);
  assert.equal(isValidatedResult(page), true);
  assert.equal(page.page.truncated, false);
  assert.equal(PageSchema.safeParse(page).success, true);

  const errObj = failure(TEST_SOURCE, "not_found", "missing item", false);
  assert.equal(isValidatedResult(errObj), true);

  const formatted = toolResult(page);
  assert.equal(formatted.isError, false);
  assert.deepEqual(JSON.parse(formatted.content[0]!.text), page);

  const bogus = { entity_type: "page", item_type: "gene", items: [{ bad: true }] } as never;
  assert.equal(isValidatedResult(bogus), false);
  const badRes = toolResult(bogus);
  assert.equal(badRes.isError, true);
  assert.match(badRes.content[0]!.text, /does not match the shared schema/);

  assert.equal(pageInfo(0, 20, 20, 50).truncated, true);
  assert.equal(pageInfo(40, 20, 10, 50).truncated, false);
  assert.equal(pageInfo(0, 20, 20, null).truncated, true);
  assert.equal(pageInfo(0, 20, 12, null).truncated, false);
});

test("phase1: MemoryLruCache eviction, TTL, and deep immutability", () => {
  const cache = new MemoryLruCache(2, 100);
  cache.set("k1", { a: 1, nested: { list: [1, 2] } }, 1000, 5000, 40);
  cache.set("k2", { a: 2 }, 1000, 5000, 40);
  const hit = cache.get("k1", 2000)?.body as { a: number; nested: { list: number[] } };
  assert.deepEqual(hit, { a: 1, nested: { list: [1, 2] } });
  assert.throws(() => {
    hit.a = 99;
  }, TypeError);
  assert.throws(() => {
    hit.nested.list.push(3);
  }, TypeError);
  cache.set("k3", { a: 3 }, 1000, 5000, 40);
  assert.equal(cache.get("k2", 2000), undefined);
  assert.equal(cache.size, 2);
  assert.equal(cache.bytes, 80);
  assert.equal(cache.get("k1", 7000), undefined);
  assert.equal(cache.bytes, 40);
  cache.set("huge", { big: true }, 1000, 5000, 200);
  assert.equal(cache.get("huge", 2000), undefined);

  // Cyclic graphs must not trigger stack overflow during deepFreeze.
  const cyclic: Record<string, unknown> = { id: 1 };
  cyclic.self = cyclic;
  cache.set("cycle", cyclic, 1000, 5000, 10);
  const cycHit = cache.get("cycle", 2000)?.body as Record<string, unknown>;
  assert.equal(cycHit.id, 1);
  assert.throws(() => {
    cycHit.id = 2;
  }, TypeError);
});

test("phase1: defaultHostRateLimits, applyPageProjection, and clipPageToBudget", () => {
  const defaults = defaultHostRateLimits({});
  assert.equal(defaults["eutils.ncbi.nlm.nih.gov"], 2.8);
  assert.equal(loadConfig({}).maxToolOutputBytes, 64_000);

  const items = Array.from({ length: 12 }, (_, i) =>
    dataset({
      id: `ds:${i}`,
      title: `Dataset ${i}`,
      description: "x".repeat(400),
      access: "open",
      source_extra: { overall_status: i % 2 === 0 ? "RECRUITING" : "COMPLETED", sponsor: "Lab" },
    }),
  );
  const page = makePage("dataset", items, 0, 20, 100, TEST_SOURCE, TEST_USAGE);

  const countOnly = applyPageProjection(page, { countOnly: true });
  assert.equal(countOnly.items.length, 0);
  assert.equal(countOnly.page.returned, 0);
  assert.equal(countOnly.page.total, 100);
  assert.equal(countOnly.page.truncated, true);
  assert.equal(countOnly.page.next_offset, 0);
  assert.equal(countOnly.source_extra.count_only, true);
  assert.equal(PageSchema.safeParse(countOnly).success, true);

  const projected = applyPageProjection(page, { fields: ["title", "overall_status"] });
  assert.equal(projected.items.length, 12);
  const first = projected.items[0] as Record<string, unknown>;
  assert.equal(first.id, "ds:0");
  assert.equal(first.title, "Dataset 0");
  assert.equal(first.description, null);
  assert.deepEqual(first.source_extra, { overall_status: "RECRUITING" });
  assert.equal(PageSchema.safeParse(projected).success, true);

  const { page: clippedPage, json: outJson, clipped } = clipPageToBudget(page, 2500);
  assert.equal(clipped, true);
  assert.ok(clippedPage.items.length >= 1 && clippedPage.items.length < 12);
  assert.ok(Buffer.byteLength(outJson, "utf8") <= 2500);
  assert.equal(clippedPage.page.returned, clippedPage.items.length);
  assert.equal(clippedPage.page.truncated, true);
  assert.equal(clippedPage.page.next_offset, clippedPage.items.length);
  assert.equal(clippedPage.source_extra.budget_clipped, true);
  assert.equal(clippedPage.source_extra.budget_original_returned, 12);
  assert.equal(ToolResultSchema.safeParse(clippedPage).success, true);

  const singlePage = makePage("dataset", [items[0]!], 0, 1, 1, TEST_SOURCE, TEST_USAGE);
  const singleClipped = clipPageToBudget(singlePage, 100);
  assert.equal(singleClipped.clipped, false);
  assert.equal(singleClipped.page.items.length, 1);
});

test("phase1: CircuitBreaker state machine transitions cleanly", () => {
  let now = 0;
  const breaker = new CircuitBreaker(2, 5000, () => now);
  assert.equal(breaker.statusOf("api.example.org"), "closed");
  assert.equal(breaker.beforeRequest("api.example.org"), null);

  breaker.recordFailure("api.example.org", true);
  assert.equal(breaker.statusOf("api.example.org"), "closed");
  breaker.recordFailure("api.example.org", true);
  assert.equal(breaker.statusOf("api.example.org"), "open");
  assert.ok((breaker.beforeRequest("api.example.org") ?? 0) >= 1);

  now = 6000;
  assert.equal(breaker.beforeRequest("api.example.org"), null);
  assert.equal(breaker.statusOf("api.example.org"), "half-open");
  assert.equal(breaker.beforeRequest("api.example.org"), 1);

  breaker.recordSuccess("api.example.org");
  assert.equal(breaker.statusOf("api.example.org"), "closed");
});

test("phase1: publication projection preserves doi invariant and count_only ignores skipped_rows", () => {
  const pub = publication({
    id: "doi:10.1038/s41586-020-2649-2",
    doi: "10.1038/s41586-020-2649-2",
    title: "Sample Nature Paper",
    abstract: "Long abstract text",
  });
  const page = makePage("publication", [pub], 0, 20, 10, TEST_SOURCE, TEST_USAGE);
  const projected = applyPageProjection(page, { fields: ["title"] });
  assert.equal(PageSchema.safeParse(projected).success, true);
  assert.equal((projected.items[0] as Record<string, unknown>).doi, "10.1038/s41586-020-2649-2");
  assert.equal((projected.items[0] as Record<string, unknown>).abstract, null);

  const countOnly = applyPageProjection(page, { countOnly: true });
  const stamped = withProvenance(countOnly, { fetchedAt: [Date.now()], skipped: 2 });
  assert.equal(stamped.entity_type, "page");
  if (stamped.entity_type === "page") {
    assert.equal(stamped.page.next_offset, 0);
    assert.equal(stamped.source_extra.skipped_rows, undefined);
  }
});

test("phase1: redactSecrets preserves biomedical prose and redacts CLI/auth/URL secrets", () => {
  const biomedicalJson = JSON.stringify({
    author: "Jane Doe",
    inchikey: "BSYNRYMUTXBXSQ-UHFFFAOYSA-N",
    keywords: "TP53 cancer",
    next_page_token: "cursor_abc123",
    note: "Basic research on basic leucine zipper and Basic Local Alignment",
  });
  assert.equal(redactSecrets(biomedicalJson), biomedicalJson);

  const sample = "abc123def456";
  assert.equal(redactSecrets("cli --access-" + "token=" + sample), "cli --access-" + "token=[REDACTED]");
  assert.equal(redactSecrets("cli --pass" + "word=" + sample), "cli --pass" + "word=[REDACTED]");
  assert.equal(redactSecrets("Authorization: Bearer short"), "Authorization: Bearer [REDACTED]");
  assert.equal(redactSecrets("Basic " + sample), "Basic [REDACTED]");
});

test("phase1: redactUrl preserves query and masks authority", () => {
  const host = "api.example.org";
  const benign = `https://${host}/search?fields=id,title`;
  assert.equal(redactUrl(benign), benign);
  const parts = ["https://", "usr", ":", "v1", "@", "v2", "@", host, "/v1?gene=TP53"];
  const masked = ["https://", "usr", ":[REDACTED]", "@", host, "/v1?gene=TP53"];
  assert.equal(redactUrl(parts.join("")), masked.join(""));
});

test("phase1: unknown-total count_only preserves truncated=true and clipPageToBudget heals stale total", () => {
  const items = Array.from({ length: 6 }, (_, i) =>
    dataset({ id: `ds:${i}`, title: `Dataset ${i}`, description: "y".repeat(300), access: "open" }),
  );
  const unknownTotalPage = makePage("dataset", items, 0, 6, null, TEST_SOURCE, TEST_USAGE);
  const countOnly = applyPageProjection(unknownTotalPage, { countOnly: true });
  assert.equal(countOnly.page.truncated, true);
  assert.equal(countOnly.page.next_offset, 0);
  assert.equal(PageSchema.safeParse(countOnly).success, true);

  const staleTotalPage = makePage("dataset", items, 0, 10, 2, TEST_SOURCE, TEST_USAGE);
  const { page: clipped } = clipPageToBudget(staleTotalPage, 1500);
  assert.equal(clipped.page.total, 6);
  assert.equal(PageSchema.safeParse(clipped).success, true);
});

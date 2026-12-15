import assert from 'node:assert/strict'
import { existsSync, readdirSync, readFileSync, statSync } from 'node:fs'
import { join } from 'node:path'
import { fileURLToPath } from 'node:url'
import test from 'node:test'

const root = process.env.PHI_PACKAGES_TEST_ROOT ?? fileURLToPath(new URL('..', import.meta.url))
const PHI_GATEWAY_ORIGIN = 'https://phi.omicsagent.cn'
const LIVE_ENABLED = process.env.PHI_MCP_LIVE_CONTRACT === '1'
const LIVE_TIMEOUT_MS = Number(process.env.PHI_MCP_LIVE_TIMEOUT_MS ?? 12000)

const SELF_HOSTED_SERVERS = [
  { dir: 'transcriptomics-single-cell', connectorId: 'transcriptomics-single-cell', heading: 'Transcriptomics and single-cell', mountPath: '/transcriptomics/mcp' },
  { dir: 'cancer-omics', connectorId: 'cancer-omics', heading: 'Cancer omics', mountPath: '/cancer/mcp' },
  { dir: 'epigenomics', connectorId: 'epigenomics', heading: 'Epigenomics', mountPath: '/epigenomics/mcp' },
  { dir: 'proteomics', connectorId: 'proteomics', heading: 'Proteomics', mountPath: '/proteomics/mcp' },
  { dir: 'metabolomics', connectorId: 'metabolomics', heading: 'Metabolomics', mountPath: '/metabolomics/mcp' },
  { dir: 'pharmacogenomics', connectorId: 'pharmacogenomics', heading: 'Pharmacogenomics', mountPath: '/pharmacogenomics/mcp' },
  { dir: 'literature', connectorId: 'literature', heading: 'Literature', mountPath: '/literature/mcp' },
  { dir: 'pubmed', connectorId: 'pubmed', heading: 'PubMed', mountPath: '/pubmed/mcp' },
  { dir: 'biorxiv', connectorId: 'biorxiv', heading: 'bioRxiv & medRxiv', mountPath: '/biorxiv/mcp' },
  { dir: 'clinical-trials', connectorId: 'clinical-trials', heading: 'Clinical Trials', mountPath: '/clinical-trials/mcp' },
  { dir: 'clinical-variants', connectorId: 'clinical-variants', heading: 'Clinical variants', mountPath: '/variants/mcp' },
  { dir: 'protein-structure', connectorId: 'protein-structure', heading: 'Protein structure', mountPath: '/structures/mcp' },
  { dir: 'gene-pathway', connectorId: 'gene-pathway', heading: 'Gene and pathway', mountPath: '/pathways/mcp' },
  { dir: 'drug-chemistry', connectorId: 'drug-chemistry', heading: 'Drug chemistry', mountPath: '/chemistry/mcp' },
  { dir: 'omics-sniffer', connectorId: 'omics-sniffer', heading: 'Omics Sniffer', mountPath: '/omics-sniffer/mcp' },
]

const IDC_GENERIC_TOOLS = new Set(['run_sql', 'get_stats', 'list_tables', 'get_citations'])

function readText(relPath) {
  return readFileSync(join(root, relPath), 'utf8')
}

function listConnectorUrls() {
  const connRoot = join(root, 'resources/connectors')
  const map = new Map()
  for (const name of readdirSync(connRoot).sort()) {
    const dir = join(connRoot, name)
    if (!statSync(dir).isDirectory()) continue
    const manifestPath = join(dir, 'phi-package.yaml')
    if (!existsSync(manifestPath)) continue
    const text = readFileSync(manifestPath, 'utf8')
    const url = (text.match(/^\s+url:\s*(\S+)/m) ?? [])[1]?.replace(/^["']|["']$/g, '')
    if (url) map.set(name, url)
  }
  return map
}

function extractGatewayMounts() {
  const src = readText('mcp-servers/gateway/src/mounts.ts')
  return [...src.matchAll(/\{\s*path:\s*"([^"]+)"\s*,\s*module:\s*[A-Za-z0-9_]+\s*\}/g)].map(m => m[1])
}

function extractSourceToolNames(serverDir) {
  const srcDir = join(root, 'mcp-servers', serverDir, 'src')
  const names = new Set()
  for (const entry of readdirSync(srcDir).sort()) {
    if (!entry.endsWith('.ts')) continue
    const text = readFileSync(join(srcDir, entry), 'utf8')
    // Match OmicsTool object definitions (name followed by inputSchema before the next name field)
    const blockRe = /\bname:\s*["']([a-z][a-z0-9_]*)["'](?:(?!\bname\s*:)[\s\S]){0,1500}?\binputSchema\s*:/g
    for (const match of text.matchAll(blockRe)) {
      names.add(match[1])
    }
  }
  return [...names].sort()
}

function extractMarkdownSection(markdown, headingPrefix, title) {
  const escaped = title.replace(/[.*+?^${}()|[\]\\]/g, '\\$&')
  const level = headingPrefix.length
  const re = new RegExp(`^${headingPrefix}\\s+${escaped}\\s*$([\\s\\S]*?)(?=^#{1,${level}}\\s|(?![\\s\\S]))`, 'm')
  const match = markdown.match(re)
  assert.ok(match, `Section "${headingPrefix} ${title}" not found`)
  return match[1]
}

function extractDocumentedServerTools(readmeText, heading) {
  const toolsSection = extractMarkdownSection(readmeText, '##', 'Tools')
  const section = extractMarkdownSection(toolsSection, '###', heading)
  const firstParagraph = section
    .trim()
    .split(/\n\s*\n/)[0]
  assert.ok(firstParagraph, `Missing tool list paragraph under "### ${heading}"`)
  const names = [...firstParagraph.matchAll(/`([a-z][a-z0-9_]*)`/g)].map(m => m[1])
  return [...new Set(names)].sort()
}

function extractIdcDocContract() {
  const skillMd = readText('resources/skills/imaging-data-commons/SKILL.md')
  const mcpGuide = readText('resources/skills/imaging-data-commons/references/mcp_guide.md')
  const connectorYaml = readText('resources/connectors/imaging-data-commons/phi-package.yaml')
  const endpointUrl = (connectorYaml.match(/^\s+url:\s*(\S+)/m) ?? [])[1]?.replace(/^["']|["']$/g, '')

  const inventorySection = extractMarkdownSection(mcpGuide, '##', 'Tool inventory')
  const tableRows = inventorySection
    .split('\n')
    .filter(line => line.startsWith('|') && !line.startsWith('| Group') && !line.startsWith('|---'))
  const documentedTools = new Set()
  for (const row of tableRows) {
    const cells = row.split('|').slice(1, -1)
    if (cells.length < 2) continue
    for (const match of cells[1].matchAll(/`([a-z][a-z0-9_]*)`/g)) {
      documentedTools.add(match[1])
    }
  }

  const identifySection = extractMarkdownSection(mcpGuide, '##', 'Identifying the server')
  const resourceUris = [...new Set([...identifySection.matchAll(/`(idc:\/\/[a-z0-9_/-]+)`/g)].map(m => m[1]))].sort()
  const fallbackMatch = identifySection.match(/\*\*Fallback — tool-name fingerprint\.\*\*([\s\S]*?)(?:\n\n|$)/)
  assert.ok(fallbackMatch, 'Missing fallback fingerprint paragraph in mcp_guide.md')
  const firstSentence = fallbackMatch[1].split('.')[0]
  const fingerprintTools = [...new Set([...firstSentence.matchAll(/`([a-z][a-z0-9_]*)`/g)].map(m => m[1]))].sort()

  return {
    skillMd,
    mcpGuide,
    endpointUrl,
    documentedTools: [...documentedTools].sort(),
    resourceUris,
    fingerprintTools,
  }
}

class McpTransportUnavailableError extends Error {}

let nextRpcId = 1

async function mcpRpcCall(url, method, params, sessionId, { notification = false } = {}) {
  const headers = {
    'content-type': 'application/json',
    accept: 'application/json, text/event-stream',
  }
  if (sessionId) headers['mcp-session-id'] = sessionId

  const rpcId = notification ? undefined : nextRpcId++
  const rpcBody = notification
    ? { jsonrpc: '2.0', method, params }
    : { jsonrpc: '2.0', id: rpcId, method, params }

  let res
  try {
    res = await fetch(url, {
      method: 'POST',
      headers,
      body: JSON.stringify(rpcBody),
      signal: AbortSignal.timeout(LIVE_TIMEOUT_MS),
    })
  } catch (err) {
    throw new McpTransportUnavailableError(`Network error contacting ${url} (${method}): ${err.message}`)
  }

  if (res.status === 502 || res.status === 503 || res.status === 504) {
    throw new McpTransportUnavailableError(`Gateway temporarily unavailable (HTTP ${res.status}) at ${url} (${method})`)
  }
  if (!res.ok) {
    throw new Error(`HTTP ${res.status} ${res.statusText} from ${url} (${method})`)
  }
  const nextSessionId = res.headers.get('mcp-session-id') ?? sessionId
  if (notification || res.status === 202 || res.status === 204) {
    return { result: null, sessionId: nextSessionId }
  }

  const contentType = res.headers.get('content-type') ?? ''
  const body = await res.text()

  let payload
  if (contentType.includes('text/event-stream')) {
    const dataLines = body
      .split(/\r?\n/)
      .filter(line => line.startsWith('data:'))
      .map(line => line.slice(5).trim())
      .filter(Boolean)
    assert.ok(dataLines.length > 0, `Empty SSE response from ${url} (${method})`)
    const parsedEvents = []
    for (const line of dataLines) {
      try {
        parsedEvents.push(JSON.parse(line))
      } catch {
        // Ignore non-JSON SSE keepalive/comment frames
      }
    }
    payload = parsedEvents.find(ev => ev && ev.id === rpcId) ?? parsedEvents[parsedEvents.length - 1]
    assert.ok(payload, `No JSON-RPC payload found in SSE response from ${url} (${method})`)
  } else {
    payload = JSON.parse(body)
  }

  if (payload.error) {
    throw new Error(`MCP error from ${url} (${method}): ${JSON.stringify(payload.error)}`)
  }
  return { result: payload.result, sessionId: nextSessionId }
}

async function probeLiveMcpServer(url) {
  const init = await mcpRpcCall(
    url,
    'initialize',
    {
      protocolVersion: '2025-03-26',
      capabilities: {},
      clientInfo: { name: 'phi-packages-contract-test', version: '1.0.0' },
    },
    null,
  )
  try {
    await mcpRpcCall(url, 'notifications/initialized', {}, init.sessionId, { notification: true })
  } catch {
    // Some stateless Streamable HTTP servers do not require notifications/initialized
  }
  const toolsRes = await mcpRpcCall(url, 'tools/list', {}, init.sessionId)
  const toolNames = (toolsRes.result?.tools ?? []).map(t => t.name).sort()
  let resourceUris = []
  try {
    const resourcesRes = await mcpRpcCall(url, 'resources/list', {}, init.sessionId)
    resourceUris = (resourcesRes.result?.resources ?? []).map(r => r.uri).sort()
  } catch {
    resourceUris = []
  }
  return { toolNames, resourceUris }
}

test('gateway mounts, connector manifests, and mcp-servers/README.md stay synchronized for all 15 self-hosted servers', () => {
  const gatewayMounts = extractGatewayMounts().sort()
  const expectedMounts = SELF_HOSTED_SERVERS.map(s => s.mountPath).sort()
  assert.deepEqual(gatewayMounts, expectedMounts, 'gateway/src/mounts.ts paths drifted from SELF_HOSTED_SERVERS list')

  const connectorUrls = listConnectorUrls()
  const readme = readText('mcp-servers/README.md')

  for (const server of SELF_HOSTED_SERVERS) {
    const expectedUrl = `${PHI_GATEWAY_ORIGIN}${server.mountPath}`
    assert.equal(
      connectorUrls.get(server.connectorId),
      expectedUrl,
      `connector ${server.connectorId} url must match gateway mount ${expectedUrl}`,
    )
    assert.equal(
      readme.includes(`POST ${server.mountPath}`),
      true,
      `mcp-servers/README.md missing documented gateway route POST ${server.mountPath}`,
    )
  }

  // Reverse check: every connector pointing at phi.omicsagent.cn must map to an active gateway mount
  const gatewayUrlSet = new Set(gatewayMounts.map(p => `${PHI_GATEWAY_ORIGIN}${p}`))
  for (const [connectorId, url] of connectorUrls.entries()) {
    if (url.startsWith(`${PHI_GATEWAY_ORIGIN}/`)) {
      assert.equal(
        gatewayUrlSet.has(url),
        true,
        `connector ${connectorId} points at ${url}, which is not mounted in mcp-servers/gateway/src/mounts.ts`,
      )
    }
  }
})

for (const server of SELF_HOSTED_SERVERS) {
  test(`self-hosted MCP ${server.dir}: documented tools in mcp-servers/README.md match TypeScript source`, () => {
    const readme = readText('mcp-servers/README.md')
    const docTools = extractDocumentedServerTools(readme, server.heading)
    const srcTools = extractSourceToolNames(server.dir)
    assert.ok(srcTools.length > 0, `${server.dir}: extracted zero tools from src/`)
    assert.equal(srcTools.includes('usage_terms'), true, `${server.dir}: must expose usage_terms`)
    assert.deepEqual(
      docTools,
      srcTools,
      `${server.dir}: mcp-servers/README.md tool list drifted from mcp-servers/${server.dir}/src/`,
    )
  })
}

test('imaging-data-commons: connector manifest, SKILL.md, and references/mcp_guide.md agree on endpoint, resources, and tool fingerprint', () => {
  const { skillMd, mcpGuide, endpointUrl, documentedTools, resourceUris, fingerprintTools } = extractIdcDocContract()

  assert.equal(endpointUrl, 'https://api.imaging.datacommons.cancer.gov/mcp')
  assert.equal(skillMd.includes(endpointUrl), true, 'SKILL.md missing IDC MCP endpoint URL')
  assert.equal(mcpGuide.includes(endpointUrl), true, 'references/mcp_guide.md missing IDC MCP endpoint URL')

  assert.ok(resourceUris.includes('idc://guide'), 'mcp_guide.md must document idc://guide resource URI')
  assert.equal(skillMd.includes('idc://guide'), true, 'SKILL.md must mention idc://guide resource URI')

  assert.ok(fingerprintTools.length >= 4, `expected >=4 IDC fingerprint tools, got ${fingerprintTools.length}`)
  for (const tool of fingerprintTools) {
    assert.equal(IDC_GENERIC_TOOLS.has(tool), false, `generic tool ${tool} must not be used in IDC fingerprint`)
    assert.equal(skillMd.includes(`\`${tool}\``), true, `SKILL.md missing fingerprint tool ${tool}`)
    assert.equal(documentedTools.includes(tool), true, `mcp_guide.md tool inventory missing fingerprint tool ${tool}`)
  }

  assert.ok(documentedTools.length >= 15, `expected full IDC tool inventory, got ${documentedTools.length}`)
})

test('live MCP contract probe: imaging-data-commons endpoint matches documented resources and tools', { skip: !LIVE_ENABLED }, async t => {
  const { endpointUrl, documentedTools, resourceUris, fingerprintTools } = extractIdcDocContract()
  let live
  try {
    live = await probeLiveMcpServer(endpointUrl)
  } catch (err) {
    if (err instanceof McpTransportUnavailableError) {
      t.skip(err.message)
      return
    }
    throw err
  }

  for (const uri of resourceUris) {
    assert.equal(live.resourceUris.includes(uri), true, `IDC live server missing documented resource ${uri}`)
  }
  for (const tool of fingerprintTools) {
    assert.equal(live.toolNames.includes(tool), true, `IDC live server missing fingerprint tool ${tool}`)
  }
  const missingDocTools = documentedTools.filter(tool => !live.toolNames.includes(tool))
  assert.deepEqual(missingDocTools, [], `IDC live server missing documented tools: ${missingDocTools.join(', ')}`)
})

for (const server of SELF_HOSTED_SERVERS) {
  test(`live MCP contract probe: ${server.connectorId} on phi.omicsagent.cn matches source tool inventory`, { skip: !LIVE_ENABLED }, async t => {
    const url = `${PHI_GATEWAY_ORIGIN}${server.mountPath}`
    const expectedTools = extractSourceToolNames(server.dir)
    let live
    try {
      live = await probeLiveMcpServer(url)
    } catch (err) {
      if (err instanceof McpTransportUnavailableError) {
        t.skip(err.message)
        return
      }
      throw err
    }
    assert.deepEqual(
      live.toolNames,
      expectedTools,
      `Live tools at ${url} drifted from mcp-servers/${server.dir}/src/`,
    )
  })
}

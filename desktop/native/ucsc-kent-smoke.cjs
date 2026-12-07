'use strict'
// Use only a locally obtained official Kent distribution; never falls back to PATH.
const assert = require('node:assert/strict')
const fs = require('node:fs/promises')
const { constants } = require('node:fs')
const os = require('node:os')
const path = require('node:path')
const { execFile } = require('node:child_process')
const { promisify } = require('node:util')
const run = promisify(execFile)
const { TOOLS, plan } = require('../ucsc-best-chain.cjs')
const fixture = path.join(__dirname, 'fixtures', 'ucsc-best-chain')
const axisExpected = new Map([
  [
    1,
    [
      ['chrT', 100, 300],
      ['chrQ', 100, 300],
    ],
  ],
  [
    2,
    [
      ['chrT', 500, 700],
      ['chrQ', 100, 300],
    ],
  ],
  [
    3,
    [
      ['chrT', 100, 300],
      ['chrQ', 500, 700],
    ],
  ],
])
function extract(text) {
  const blocks = []
  for (const chunk of text.trim().split(/\r?\n[ \t]*\r?\n/)) {
    const lines = chunk.split(/\r?\n/).filter((x) => x.trim() && !x.startsWith('#'))
    if (!lines.length) continue
    const h = lines[0].trim().split(/\s+/)
    assert.equal(h.length, 13)
    assert.equal(h[0], 'chain')
    assert.equal(h[4], '+')
    assert.equal(h[9], '+')
    assert.equal(lines.length, 2, 'fixture chains have exactly one ungapped block')
    const length = Number(lines[1].trim()),
      t = Number(h[5]),
      q = Number(h[10]),
      id = Number(h[12])
    assert.ok(Number.isSafeInteger(length) && length > 0)
    assert.equal(t + length, Number(h[6]))
    assert.equal(q + length, Number(h[11]))
    const sides = [
      [h[2], t, t + length],
      [h[7], q, q + length],
    ]
    assert.deepEqual(
      sides,
      axisExpected.get(id),
      'wrong block or original-axis mapping for chain ' + id
    )
    blocks.push({ id, sides })
  }
  const unique = (side) => {
    const rows = blocks
      .map((b) => b.sides[side])
      .sort((a, b) => a[0].localeCompare(b[0]) || a[1] - b[1])
    let n = 0,
      name = '',
      end = 0
    for (const [chr, a, b] of rows) {
      if (chr !== name) {
        name = chr
        end = 0
      }
      n += Math.max(0, b - Math.max(a, end))
      end = Math.max(b, end)
    }
    return n
  }
  return {
    ids: blocks.map((b) => b.id).sort((a, b) => a - b),
    targetUnique: unique(0),
    queryUnique: unique(1),
  }
}
async function smoke(dir) {
  if (!dir)
    throw new Error('Usage: node native/ucsc-kent-smoke.cjs /absolute/path/to/official/kent-bin')
  if (!path.isAbsolute(dir)) throw new Error('Require an absolute Kent directory path.')
  const tools = Object.fromEntries(TOOLS.map((t) => [t, path.join(dir, t)]))
  for (const f of Object.values(tools)) {
    try {
      if (!(await fs.lstat(f)).isFile()) throw new Error('not a regular file')
      await fs.access(f, constants.X_OK)
    } catch (error) {
      throw new Error('Missing or invalid official Kent executable ' + f + ': ' + error.message)
    }
  }
  const expected = JSON.parse(await fs.readFile(path.join(fixture, 'expected.json'), 'utf8'))
  const tmp = await fs.mkdtemp(path.join(os.tmpdir(), 'lia-kent-smoke-'))
  const results = {}
  try {
    for (const [method, key] of Object.entries({
      'one-to-one': 'reciprocal',
      'target-to-many': 'targetFirst',
      'query-to-many': 'queryFirst',
    })) {
      const stage = path.join(tmp, key)
      await fs.mkdir(path.join(stage, 'prepared'), { recursive: true })
      for (const f of ['target.chrom.sizes', 'query.chrom.sizes'])
        await fs.copyFile(path.join(fixture, f), path.join(stage, 'prepared', f))
      // Enter immediately after axtChain using analytical, known-score input.
      const allUnsorted = path.join(stage, 'all-unsorted.chain')
      await fs.copyFile(path.join(fixture, 'competing.chain'), allUnsorted)
      const p = plan({
        method,
        parameters: { linearGap: 'loose', chainMinScore: 1000, netMinScore: 2000, netMinSpace: 1 },
        converter: path.join(stage, 'not-used'),
        query: path.join(stage, 'not-used-q.fa'),
        target: path.join(stage, 'not-used-t.fa'),
        raw: path.join(stage, 'not-used-raw'),
        stage,
        tools,
        discard: os.devNull,
      })
      assert.deepEqual(
        p.steps.slice(0, 3).map((s) => s.name),
        ['prepare', 'axtChain', 'chainSort']
      )
      assert.equal(p.steps[2].args[0], allUnsorted)
      for (const step of p.steps.slice(2)) {
        try {
          await run(step.exe, step.args, {
            cwd: stage,
            timeout: 15000,
            env: { PATH: process.env.PATH, LC_ALL: 'C' },
          })
        } catch (error) {
          throw new Error(key + ' / ' + step.name + ': ' + error.message)
        }
      }
      results[key] = extract(await fs.readFile(p.primary, 'utf8'))
      assert.deepEqual(results[key], expected[key], key)
      const net = await fs.readFile(p.net, 'utf8')
      const chr = p.netAxis === 'lia-target' ? 'chrQ' : 'chrT'
      assert.match(net, new RegExp('^net ' + chr + ' 1000(?:\\s|$)', 'm'))
    }
    return results
  } finally {
    await fs.rm(tmp, { force: true, recursive: true })
  }
}
if (require.main === module)
  smoke(process.argv[2])
    .then((result) =>
      console.log(
        JSON.stringify(
          {
            result,
            scope: 'chainSort to selected chain/net; not converter or axtChain verification',
          },
          null,
          2
        )
      )
    )
    .catch((error) => {
      console.error(error.message)
      process.exitCode = 1
    })
module.exports = { extract }

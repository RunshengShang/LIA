const { Worker } = require('node:worker_threads')
const { stat } = require('node:fs/promises')
const { createReadStream } = require('node:fs')
const path = require('node:path')
const os = require('node:os')
const { createHash } = require('node:crypto')
const assert = require('node:assert/strict')
const root = path.join(os.tmpdir(), 'lia-whole-genome-viewer-20261126')
const args = process.argv.slice(2)
const prefix = args[0] || 'hg38.mm39'
const axis = prefix.split('.')
const file = path.join(root, prefix + '.all.chain.gz')
const source = {
  file,
  kind: 'external',
  query: path.join(root, axis[0] + '.chrom.sizes'),
  target: path.join(root, axis[1] + '.chrom.sizes'),
}
const database = path.join(root, prefix + '.v3.sqlite')
let peak = 0
const start = Date.now()
const timer = setInterval(() => {
  peak = Math.max(peak, process.memoryUsage().rss)
}, 300)
function call(action, region) {
  return new Promise((resolve, reject) => {
    const worker = new Worker(path.join(__dirname, '..', 'comparison-worker.cjs'), {
      workerData: { action, region, source, database },
    })
    let last = Date.now()
    worker.on('message', (m) => {
      if (m.progress) {
        if (Date.now() - last > 9000 || m.progress.phase === 'summaries') {
          process.stderr.write(JSON.stringify(m.progress) + '\n')
          last = Date.now()
        }
      } else if (m.error) reject(new Error(m.error))
      else resolve(m.value)
    })
    worker.on('error', reject)
    worker.on('exit', (code) => {
      if (code) reject(new Error('Worker exit ' + code))
    })
  })
}
async function main() {
  const h = createHash('md5')
  for await (const b of createReadStream(file)) h.update(b)
  const md5 = h.digest('hex')
  if (args[1]) assert.equal(md5, args[1])
  const s1 = Date.now()
  const meta = await call('index')
  assert.ok(meta.query.length > 1 && meta.target.length > 1)
  assert.ok(meta.query.every((x) => x.exact) && meta.target.every((x) => x.exact))
  const s2 = Date.now()
  const atlas = await call('atlas')
  const s3 = Date.now()
  assert.ok(atlas.density.some((x) => x.s < 0) && atlas.density.some((x) => x.s > 0))
  assert.ok(atlas.density.length <= 2 * atlas.grid ** 2)
  const pair = atlas.pairs[0],
    q = meta.query.find((x) => x.id === pair.q),
    t = meta.target.find((x) => x.id === pair.t)
  const region = await call('region', { q: q.id, t: t.id, a: 0, b: q.length, c: 0, d: t.length })
  assert.equal(region.count, pair.n)
  const s4 = Date.now()
  const big = atlas.longest.find((b) => b.q === q.id && b.t === t.id)
  const locus = { q: q.id, t: t.id, a: big.a, b: Math.min(big.a + 2e6, big.b), c: big.c, d: big.d }
  const small = await call('region', locus)
  const detail = await call('detail', { id: big.id, a: locus.a, b: locus.b })
  assert.ok(small.count > 0 && detail.segments.length > 0)
  const s5 = Date.now()
  const cache = await call('index')
  assert.deepEqual(cache, meta)
  const s6 = Date.now()
  const output = {
    file: prefix,
    md5,
    inputBytes: (await stat(file)).size,
    indexBytes: (await stat(database)).size,
    rssSampleMax: peak,
    query: meta.query.length,
    target: meta.target.length,
    queryBp: meta.totals[0],
    targetBp: meta.totals[1],
    chains: meta.blocks,
    pairs: meta.pairs,
    atlasCells: atlas.density.length,
    longestOverlay: atlas.longest.length,
    regionSequence: [q.name, t.name],
    regionChains: region.count,
    localizedChains: small.count,
    localChainSegments: detail.segments.length,
    timingMs: {
      md5: s1 - start,
      index: s2 - s1,
      atlas: s3 - s2,
      chromosomePair: s4 - s3,
      locusPlusChainDetail: s5 - s4,
      reopen: s6 - s5,
    },
    dbPath: database,
  }
  console.log(JSON.stringify(output, null, 2))
}
main()
  .catch((e) => {
    console.error(e)
    process.exitCode = 1
  })
  .finally(() => clearInterval(timer))

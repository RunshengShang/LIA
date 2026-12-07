const { Worker } = require('node:worker_threads')
const fs = require('node:fs/promises')
const os = require('node:os')
const path = require('node:path')
const assert = require('node:assert/strict')

function worker(source, database, action, region) {
  return new Promise((resolve, reject) => {
    const w = new Worker(path.join(__dirname, '..', 'comparison-worker.cjs'), {
      workerData: { source, database, action, region },
    })
    w.on('message', (message) => {
      if (message.error) reject(new Error(message.error))
      else if (!message.progress) resolve(message.value)
    })
    w.on('error', reject)
    w.on('exit', (code) => {
      if (code) reject(new Error('Worker exit ' + code))
    })
  })
}
async function test() {
  const root = await fs.mkdtemp(path.join(os.tmpdir(), 'lia-comparison-coordinates-'))
  try {
    const database = path.join(root, 'comparison.sqlite')
    const file = path.join(root, 'orgA.orgB.paf')
    const query = path.join(root, 'query.sizes')
    const target = path.join(root, 'target.sizes')
    await fs.writeFile(
      query,
      'chrX\t80000000\nchr10\t130000000\nchr1\t3300000000\nchr2\t250000000\nchrM\t16000\n'
    )
    await fs.writeFile(target, 'chrM\t14000\nchr10\t130000000\nchr2\t3210000000\nchr1\t400000000\n')
    await fs.writeFile(
      file,
      'chr1\t3300000000\t3250000000\t3250001000\t-\tchr2\t3210000000\t3180000100\t3180001100\t950\t1000\t60\n'
    )
    const inputs = { file, kind: 'external', query, target }
    const info = await worker(inputs, database, 'index')
    assert.deepEqual(
      info.query.map((s) => s.name),
      ['chr1', 'chr2', 'chr10', 'chrX', 'chrM']
    )
    assert.deepEqual(
      info.target.map((s) => s.name),
      ['chr1', 'chr2', 'chr10', 'chrM']
    )
    assert.equal(info.totals[0], 3760016000)
    assert.equal(info.totals[1], 3740014000)
    const [q, t] = [
      info.query.find((x) => x.name === 'chr1'),
      info.target.find((x) => x.name === 'chr2'),
    ]
    const scope = { q: q.id, t: t.id, a: 3240000000, b: 3260000000, c: 3170000000, d: 3210000000 }
    const result = await worker(inputs, database, 'region', scope)
    assert.equal(result.count, 1)
    assert.equal(result.rows[0].s, -1)
    assert.equal(result.rows[0].a, 3250000000)
    assert.equal(result.rows[0].identity, 0.95)
    const miss = await worker(inputs, database, 'region', {
      ...scope,
      a: 3250001000,
      b: 3250001001,
    })
    assert.equal(miss.count, 0)
    const filtered = await worker(inputs, database, 'atlas', { min: 1001 })
    assert.equal(filtered.density.length, 0)
    const minimum = await worker(inputs, database, 'atlas', { min: 1000 })
    assert.equal(minimum.density.length, 1)
    const maf = path.join(root, 'reverse.maf')
    const storage = path.join(root, 'reverse.sqlite')
    await fs.writeFile(
      maf,
      '##maf version=1\n\na\ns left 10 4 - 100 ACGT\ns right 20 4 + 120 ACAT\n'
    )
    const rows = await worker({ file: maf, kind: 'external' }, storage, 'index')
    const pos = await worker({ file: maf, kind: 'external' }, storage, 'region', {
      q: rows.query[0].id,
      t: rows.target[0].id,
      a: 80,
      b: 100,
      c: 10,
      d: 30,
    })
    assert.equal(pos.rows[0].a, 86)
    assert.equal(pos.rows[0].b, 90)
    assert.equal(pos.rows[0].s, -1)
    assert.equal(pos.rows[0].identity, 0.75)
    console.log(
      'natural chromosome order, coordinates above 2^31, half-open intervals, reverse PAF/MAF, thresholded atlas: passed'
    )
  } finally {
    const prefix = path.join(os.tmpdir(), 'lia-comparison-coordinates-')
    assert.ok(root.startsWith(prefix) && path.dirname(root) === os.tmpdir())
    await fs.rm(root, { recursive: true, force: true })
  }
}
test().catch((e) => {
  console.error(e)
  process.exitCode = 1
})

const test = require('node:test')
const assert = require('node:assert/strict')
const { Worker } = require('node:worker_threads')
const { mkdtemp, writeFile, readFile, rm } = require('node:fs/promises')
const { tmpdir } = require('node:os')
const { join } = require('node:path')
const { gzipSync } = require('node:zlib')
const { analyze, windowSequence, readFastaIndex } = require('../fasta-tools.cjs')
const { TrackReader } = require('../track-reader.cjs')
const { makeBedViewport, readBedViewport } = require('../ui/track-bounds.js')
const root = join(__dirname, '..')
function once(script, workerData) {
  return new Promise((resolve, reject) => {
    const w = new Worker(join(root, script), { workerData })
    w.once('message', (v) => (v.error === undefined ? resolve(v) : reject(new Error(v.error))))
    w.once('error', reject)
  })
}
test('batched FASTA statistics preserve counts, case, coordinates, CRLF and gzip', async (t) => {
  const p = await mkdtemp(join(tmpdir(), 'lia-fasta-'))
  t.after(() => rm(p, { recursive: true, force: true }))
  const sequence = 'A'.repeat(65_520) + 'N'.repeat(31) + 'acgU-?'
  const normal = join(p, 'sequence.fa'),
    zipped = normal + '.gz'
  const input = Buffer.from(
    '\ufeff>chr1 comment\r\n' + sequence + '\r\n>chr2\r\nAC\t N n N G T\r\n'
  )
  await writeFile(normal, input)
  await writeFile(zipped, gzipSync(input))
  const a = await analyze(normal, normal + '.bed'),
    b = await analyze(zipped, zipped + '.bed')
  assert.deepEqual(a, b)
  assert.deepEqual(a.records[0].counts, { A: 65521, C: 1, G: 1, T: 0, U: 1, N: 31, other: 2 })
  assert.deepEqual(
    a.examples.map((g) => [g.name, g.start, g.end]),
    [
      ['chr1', 65520, 65551],
      ['chr2', 2, 5],
    ]
  )
  assert.equal(await readFile(normal + '.bed', 'utf8'), await readFile(zipped + '.bed', 'utf8'))
  assert.equal(await windowSequence(normal, 'chr1', 65550, 65554), 'Nacg')
  await writeFile(normal, '>empty\n>chr2\nA\n')
  await assert.rejects(analyze(normal, join(p, 'invalid.bed')))
})
test('warm track reader preserves exact records, bins, feature families and errors', async (t) => {
  const p = await mkdtemp(join(tmpdir(), 'lia-track-'))
  const reader = new TrackReader()
  t.after(async () => {
    await reader.close()
    await rm(p, { recursive: true, force: true })
  })
  const b = { file: join(p, 'regions.bed'), db: join(p, 'regions.sqlite') }
  await writeFile(
    b.file,
    Array.from(
      { length: 2400 },
      (_, i) => `chr1\t${i * 2}\t${i * 2 + 4}\titem${i}\t0\t${i % 2 ? '+' : '-'}\n`
    ).join('')
  )
  const g = { file: join(p, 'sample.gff3'), db: join(p, 'sample.sqlite'), annotation: {} }
  await writeFile(
    g.file,
    '##gff-version 3\nchr1\tx\tgene\t1\t150\t.\t+\t.\tID=gene01;Name=Example\nchr1\tx\tmRNA\t10\t120\t.\t+\t.\tID=tx;Parent=gene01\nchr1\tx\texon\t12\t25\t.\t+\t.\tParent=tx\n'
  )
  for (const source of [b, g]) await once('track-worker.cjs', { action: 'index', ...source })
  const request = (source, action, region) =>
    once('track-worker.cjs', { action, ...source, region })
  for (const region of [
    { sequence: 'chr1', start: 0, end: 5000 },
    { sequence: 'chr1', start: 41, end: 99 },
    { sequence: 'chr3', start: 41, end: 99 },
  ])
    assert.deepEqual(await reader.request('region', b, region), await request(b, 'region', region))
  const preview = await reader.request('region', b, {
    sequence: 'chr1',
    start: 0,
    end: 1,
    mode: 'preview',
  })
  assert.equal(preview.length, 2400)
  const prepared = await reader.request('region', b, {
    mode: 'prepared-preview',
    sequence: 'chr1',
    start: 0,
    end: 1,
    limit: 4096,
  })
  assert.equal(prepared.rows.length, 2400)
  assert(prepared.lanes[0].starts instanceof Uint32Array)
  assert.deepEqual(prepared, makeBedViewport(preview))
  assert.equal(
    await reader.request('region', b, {
      mode: 'prepared-preview',
      sequence: 'chr1',
      start: 0,
      end: 1,
      limit: 2000,
    }),
    null
  )
  const fast = makeBedViewport(preview)
  for (const [start, end] of [
    [0, 5000],
    [15, 4790],
    [7, 4647],
    [200, 377],
    [0, 3],
    [4780, 5001],
    [28000, 28500],
  ]) {
    const expected = await reader.request('region', b, { sequence: 'chr1', start, end })
    assert.deepEqual(readBedViewport(fast, start, end), expected)
  }
  assert.deepEqual(
    preview.filter((row) => row.start < 99 && row.end > 41),
    (await reader.request('region', b, { sequence: 'chr1', start: 41, end: 99 })).rows
  )
  const region = { sequence: 'chr1', start: 0, end: 700, mode: 'overview' }
  const overview = await reader.request('region', g, region)
  assert.equal(overview.rows.length, 1)
  assert.equal(overview.rows[0].info.gene, 'Example')
  assert.deepEqual(overview, await request(g, 'region', region))
  const id = overview.rows[0].id
  assert.equal((await reader.request('family', g, { id })).rows.length, 2)
  await assert.rejects(reader.request('region', b, { sequence: 'chr1', start: 10, end: 0 }))
  assert.equal((await reader.request('region', b, { sequence: 'chr1', start: 2, end: 4 })).total, 2)
})
test('paired MAF windows, pairs and block details survive reader reuse', async (t) => {
  const p = await mkdtemp(join(tmpdir(), 'lia-paired-'))
  const reader = new TrackReader('comparison-worker.cjs')
  t.after(async () => {
    await reader.close()
    await rm(p, { recursive: true, force: true })
  })
  const file = join(p, 'sample.maf'),
    database = join(p, 'sample.sqlite'),
    source = { file, kind: 'external' }
  await writeFile(
    file,
    '##maf version=1\n\na score=7\ns chrQ 10 4 + 200 ATGC\ns chrT 20 4 + 300 ATGC\n\na score=9\ns chrQ 90 4 + 200 ACGA\ns chrT 99 4 - 300 ACGA\n\n'
  )
  const dispatch = (action, region) =>
    new Promise((resolve, reject) => {
      const w = new Worker(join(root, 'comparison-worker.cjs'), {
        workerData: { action, source, database, region },
      })
      w.on('message', (v) => {
        if (v.progress) return
        if (v.error !== undefined) reject(Error(v.error))
        else resolve(v.value)
      })
      w.once('error', reject)
    })
  const indexed = await dispatch('index')
  assert.equal(indexed.blocks, 2)
  const region = { q: 1, t: 1, a: 0, b: 200, c: 0, d: 300 }
  const rows = await reader.request('region', { db: database }, region)
  assert.deepEqual(rows, await dispatch('region', region))
  for (const [mode, args] of [
    ['pairs', { id: 1, side: 0 }],
    ['detail', { id: rows.rows[0].id }],
  ]) {
    assert.deepEqual(await reader.request(mode, { db: database }, args), await dispatch(mode, args))
  }
})

test('early FASTA navigation only accepts a current sidecar with valid coordinates', async (t) => {
  const p = await mkdtemp(join(tmpdir(), 'lia-fai-'))
  t.after(() => rm(p, { recursive: true, force: true }))
  const fasta = join(p, 'source.fa'),
    index = fasta + '.fai'
  await writeFile(fasta, '>chr1\nAACG\nATCC\n>chr2\nGTTT\n')
  assert.equal(await readFastaIndex(fasta), null)
  await writeFile(index, 'chr1\t8\t6\t4\t5\nchr2\t4\t22\t4\t5\n')
  assert.deepEqual(
    (await readFastaIndex(fasta)).map(({ name, length }) => [name, length]),
    [
      ['chr1', 8],
      ['chr2', 4],
    ]
  )
  assert.equal(await windowSequence(fasta, 'chr1', 3, 6), 'GAT')
  await writeFile(index, 'wrong\t8\t6\t4\t5\n')
  assert.equal(await readFastaIndex(fasta), null)
  await writeFile(index, 'chr1\t80\t6\t4\t5\n')
  assert.equal(await readFastaIndex(fasta), null)
})

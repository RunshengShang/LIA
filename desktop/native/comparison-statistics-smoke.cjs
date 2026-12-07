const assert = require('node:assert/strict')
const fs = require('node:fs/promises')
const os = require('node:os')
const path = require('node:path')
const { Worker } = require('node:worker_threads')
const root = path.resolve(__dirname, '..')

function run(action, source, database, extra = {}) {
  return new Promise((resolve, reject) => {
    const worker = new Worker(path.join(root, 'comparison-worker.cjs'), {
      workerData: { action, source, database, ...extra },
    })
    worker.on('message', (data) => {
      if (data.error) reject(new Error(data.error))
      else if (!data.progress) resolve(data.value)
    })
    worker.once('error', reject)
    worker.once('exit', (code) => {
      if (code !== 0) reject(new Error('Worker exited ' + code))
    })
  })
}
async function main() {
  const temp = await fs.mkdtemp(path.join(os.tmpdir(), 'lia-stats-'))
  try {
    const query = path.join(temp, 'A.chrom.sizes'),
      target = path.join(temp, 'B.chrom.sizes')
    await fs.writeFile(query, 'A\t100\nunmapped\t50\n')
    await fs.writeFile(target, 'B\t100\n')
    const raw = path.join(temp, 'raw')
    await fs.mkdir(raw)
    await fs.writeFile(path.join(raw, 'pairs.tsv'), 'query\ttarget\toutput\nA\tB\tpair.general\n')
    await fs.writeFile(
      path.join(raw, 'pair.general'),
      '100\tA\t10\t20\t+\tB\t30\t40\t10m\n100\tA\t15\t25\t-\tB\t70\t80\t10m\n'
    )
    const source = { kind: 'raw', file: raw, query, target }
    const database = path.join(temp, 'raw.sqlite')
    await run('index', source, database)
    const data = await run('statistics', source, database, {
      temp: path.join(temp, 'coverage.sqlite'),
    })
    assert.deepEqual(data.axis, [
      {
        unique: 15,
        repeat: 5,
        overlapRate: 1 / 3,
        assemblyBp: 150,
        completeAssembly: true,
        coverageRate: 0.1,
      },
      {
        unique: 20,
        repeat: 0,
        overlapRate: 0,
        assemblyBp: 100,
        completeAssembly: true,
        coverageRate: 0.2,
      },
    ])
    assert.equal(data.matchedColumns, 20)
    assert.equal(data.assessedRecords, 2)
    assert.equal(data.projection, null)
    const reverse = await run('detail', source, database, { region: { id: 2 } })
    assert.deepEqual([reverse.c, reverse.d, reverse.s], [70, 80, -1])

    const chain = path.join(temp, 'A.B.chain')
    await fs.writeFile(
      chain,
      'chain 100 A 100 + 10 30 B 100 - 40 60 1\n5 10 10\n5\n\nchain 90 A 100 + 12 18 B 100 + 41 47 2\n6\n'
    )
    const external = { kind: 'external', file: chain, query, target }
    const chainDb = path.join(temp, 'chain.sqlite')
    await run('index', external, chainDb)
    const blocks = await run('statistics', external, chainDb, {
      temp: path.join(temp, 'coverage.sqlite'),
    })
    assert.deepEqual(blocks.span, [26, 26])
    assert.equal(blocks.matchedColumns, 16)
    assert.deepEqual(
      blocks.axis.map(({ unique, repeat }) => [unique, repeat]),
      [
        [13, 3],
        [12, 4],
      ]
    )
    console.log(
      'raw reverse coordinates, unmapped assembly length, two-sided overlap and gapped chain paired coverage: passed'
    )
  } finally {
    await fs.rm(temp, { recursive: true, force: true })
  }
}
main().catch((e) => {
  console.error(e)
  process.exitCode = 1
})

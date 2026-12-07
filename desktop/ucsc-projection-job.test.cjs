'use strict'
const test = require('node:test')
const assert = require('node:assert/strict')
const fs = require('node:fs/promises')
const path = require('node:path')
const os = require('node:os')
const { runKentProjectionJob } = require('./ucsc-projection-job.cjs')
const { topology } = require('./linux-engine.cjs')
const { TOOLS } = require('./ucsc-best-chain.cjs')
const controller = () => new AbortController()
test(
  'real GENERAL converter: zero-hit Kent adapter publishes metadata atomically without looking for a chain',
  {
    skip: !process.env.LIA_GENERAL_TO_PSL || process.platform !== 'linux' || process.arch !== 'x64',
  },
  async (t) => {
    const root = await fs.mkdtemp(path.join(os.tmpdir(), 'lia-no-chain-'))
    t.after(() => fs.rm(root, { recursive: true, force: true }))
    const at = (x) => path.join(root, x)
    await fs.mkdir(at('raw'))
    await fs.writeFile(at('q.fa'), '>lhs\nGNNNA\n')
    await fs.writeFile(at('t.fa'), '>rhs\nTTGNNNATT\n')
    await fs.writeFile(at('raw/pairs.tsv'), 'query\ttarget\toutput\nlhs\trhs\tq1_t1.general\n')
    await fs.writeFile(at('raw/q1_t1.general'), '')
    const runtime = {
      version: 'empty converter test only, no Kent called',
      converter: path.resolve(process.env.LIA_GENERAL_TO_PSL),
      tools: Object.fromEntries(TOOLS.map((k) => [k, at('never-called-' + k)])),
    }
    const job = {
      operation: 'normalize',
      projection: 'one-to-one',
      query: { path: at('q.fa') },
      target: { path: at('t.fa') },
      raw: at('raw'),
      root,
      output: at('result'),
      log: at('projection.log'),
      cpus: [(await topology()).recommended[0]],
      projectionParameters: {
        linearGap: 'loose',
        chainMinScore: 1000,
        netMinScore: 2000,
        netMinSpace: 1,
      },
    }
    const m = await runKentProjectionJob(job, runtime, controller())
    assert.equal(m.state, 'no_alignments')
    assert.equal(m.stoppedAfter, 'prepare')
    assert.deepEqual((await fs.readdir(job.output)).sort(), [
      'query.chrom.sizes',
      'target.chrom.sizes',
      'ucsc-chain.json',
    ])
    assert.equal(await fs.readFile(at('result/target.chrom.sizes'), 'utf8'), 'lhs\t5\n')
    assert.equal(await fs.readFile(at('result/query.chrom.sizes'), 'utf8'), 'rhs\t9\n')
    assert.deepEqual(JSON.parse(await fs.readFile(at('result/ucsc-chain.json'), 'utf8')), m)
    await assert.rejects(runKentProjectionJob(job, runtime, controller()), { code: 'EEXIST' })
    assert.ok(!(await fs.readdir(root)).some((n) => n.startsWith('.lia-ucsc-')))
    assert.equal(await fs.readFile(at('raw/q1_t1.general'), 'utf8'), '')
    const aborted = controller()
    aborted.abort()
    await assert.rejects(runKentProjectionJob(job, runtime, aborted), { name: 'AbortError' })
  }
)

'use strict'
const test = require('node:test')
const assert = require('node:assert/strict')
const fs = require('node:fs/promises')
const path = require('node:path')
const os = require('node:os')
const s93 = require('./downstream-s93.cjs')
const { runLocal } = require('./local-job.cjs')
const temporary = async (fn) => {
  const dir = await fs.mkdtemp(path.join(os.tmpdir(), 'LIA S9.3 比对-'))
  try {
    return await fn(dir)
  } finally {
    await fs.rm(dir, { recursive: true, force: true })
  }
}
test('Adaptive projection uses automatic one-to-one even when a stored setting requests an explicit profile', () => {
  const trusted = {
    jobs: [{ operation: 'align', state: 'done', tier: 'Max', output: '/home/work/raw' }],
  }
  const spec = {
    operation: 'normalize',
    raw: '/home/work/raw',
    projection: 'target-to-many',
    projectionEngineId: 'ucsc-rbest',
    projectionParameters: { linearGap: 'medium' },
    downstreamProfile: 'Lite',
  }
  const result = s93.resolve(trusted, spec)
  assert.equal(result.projectionEngineId, s93.id)
  assert.equal(result.downstreamProfile, 'Max')
  assert.equal(result.projection, 'target-to-many')
  assert.equal(result.projectionParameters, undefined)
  assert.equal(
    s93.resolve(trusted, { ...spec, projection: 'one-to-one' }).downstreamProfile,
    'auto'
  )
  assert.equal(
    s93.resolve(
      { jobs: [] },
      { ...spec, projection: 'one-to-one', projectionEngineId: s93.legacyId }
    ).projectionEngineId,
    s93.id
  )
  assert.equal(
    s93.resolve({ jobs: [] }, { ...spec, projection: 'one-to-one', projectionEngineId: s93.id })
      .downstreamProfile,
    'auto'
  )
  assert.equal(
    s93.resolve(trusted, { ...spec, raw: '/tmp/Max-named-file.maf', projectionEngineId: s93.id })
      .downstreamProfile,
    'Lite'
  )
  assert.equal(
    s93.resolve(trusted, {
      ...spec,
      raw: '/tmp/Max-named-file.maf',
      projectionEngineId: s93.id,
      downstreamProfile: undefined,
    }).downstreamProfile,
    'auto'
  )
  assert.throws(
    () =>
      s93.resolve(trusted, {
        ...spec,
        raw: '/tmp/Max-named-file.maf',
        projectionEngineId: s93.id,
        downstreamProfile: 'future',
      }),
    /无效/
  )
})
test('query-minus MAF retains physical bounds and reverses CIGAR traversal; malformed axes reject', () =>
  temporary(async (root) => {
    const q = path.join(root, 'q.fa'),
      t = path.join(root, 't.fa'),
      file = path.join(root, 'external.maf'),
      raw = path.join(root, 'general')
    await fs.writeFile(q, '>q\n' + 'A'.repeat(24) + '\n>extra\nTT\n')
    await fs.writeFile(t, '>t\n' + 'A'.repeat(28) + '\n')
    const maf = '##maf version=1\n\na score=12\ns asm.q 4 5 - 24 AC-GTA\ns ref.t 3 5 + 28 ACG-TC\n'
    await fs.writeFile(file, maf)
    const signal = new AbortController().signal
    assert.equal(await s93.stageMaf(file, q, t, raw, signal), 1)
    assert.equal(
      await fs.readFile(path.join(raw, '0.general'), 'utf8'),
      '12\tq\t15\t20\t-\tt\t3\t8\t2m1i1d2m\n'
    )
    assert.equal(
      await fs.readFile(path.join(raw, 'pairs.tsv'), 'utf8'),
      'query\ttarget\toutput\nq\tt\t0.general\nextra\tt\t1.general\n'
    )
    await fs.writeFile(file, maf.replace('5 + 28', '5 + 27'))
    await assert.rejects(s93.stageMaf(file, q, t, path.join(root, 'other'), signal), /MAF 坐标/)
  }))
test(
  'run bundled adaptive projection with an archived tier, a bare MAF and a directional profile',
  {
    skip: process.arch !== 'x64' || (process.platform !== 'linux' && !process.env.LIA_TEST_WINDOWS),
  },
  () =>
    temporary(async (root) => {
      const runtime = await s93.inspect()
      const q = path.join(root, 'query.fa'),
        t = path.join(root, 'target.fa'),
        file = path.join(root, 'input.maf')
      let seq = '',
        n = 17291
      for (let i = 0; i < 9000; i++) {
        n = (Math.imul(n, 1664525) + 1013904223) | 0
        seq += 'ACGT'[n >>> 30]
      }
      await Promise.all([
        fs.writeFile(q, '>q\n' + seq + '\n'),
        fs.writeFile(t, '>t\n' + seq + '\n'),
      ])
      const original =
        '##maf version=1\n\na score=36000\ns q 0 9000 + 9000 ' +
        seq +
        '\ns t 0 9000 + 9000 ' +
        seq +
        '\n'
      await fs.writeFile(file, original)
      const raw = path.join(root, 'archive')
      await s93.stageMaf(file, q, t, raw, new AbortController().signal)
      await fs.writeFile(path.join(raw, 'search.json'), '{"search_mode":"Max"}\n')
      const [cpu] = (await require('./engine.cjs').topology()).recommended
      for (const input of [
        {
          name: 'managed',
          raw,
          want: 'Max',
          requested: 'Lite',
          method: 'one-to-one',
          jobs: [{ operation: 'align', state: 'done', tier: 'Max', output: raw }],
        },
        {
          name: 'standalone-reciprocal',
          raw: file,
          want: 'auto',
          requested: 'Lite',
          method: 'one-to-one',
          jobs: [],
        },
        {
          name: 'standalone',
          raw: file,
          want: 'Medium',
          requested: 'Medium',
          method: 'target-to-many',
          jobs: [],
        },
        {
          name: 'standalone-auto',
          raw: file,
          want: 'auto',
          requested: 'auto',
          method: 'query-to-many',
          jobs: [],
        },
      ]) {
        const jobRoot = path.join(root, input.name)
        await fs.mkdir(jobRoot)
        const settings = s93.resolve(
          { jobs: input.jobs },
          {
            operation: 'normalize',
            raw: input.raw,
            projection: input.method,
            projectionEngineId: s93.id,
            downstreamProfile: input.requested,
          }
        )
        const output = path.join(jobRoot, 'result')
        const log = path.join(jobRoot, 'kernel.log')
        await runLocal(
          {
            ...settings,
            load: 'preload',
            query: { path: q },
            target: { path: t },
            cpus: [cpu],
            root: jobRoot,
            output,
            log,
          },
          runtime,
          new AbortController()
        ).catch(async (error) => {
          throw Error(await fs.readFile(log, 'utf8'), { cause: error })
        })
        const report = JSON.parse(await fs.readFile(path.join(output, 'selection.json'), 'utf8'))
        assert.equal(
          JSON.parse(await fs.readFile(path.join(output, 'projection.json'), 'utf8')).version,
          s93.version
        )
        assert.equal(report.policy.upstream_search_mode, input.want)
        assert.equal(report.policy.mode, input.method)
        assert.ok(report.final_paired_bp > 0)
      }
      assert.equal(await fs.readFile(file, 'utf8'), original)
    })
)

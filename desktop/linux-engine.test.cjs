const test = require('node:test')
const a = require('node:assert/strict')
const fs = require('node:fs/promises')
const path = require('node:path')
const os = require('node:os')
const { execFileSync } = require('node:child_process')
const engine = require('./engine.cjs')
const registry = require('./registry.cjs')
const linux = require('./linux-engine.cjs')

test('Linux affinity parser rejects malformed and unsupported ranges', () => {
  a.deepEqual(linux.cpuList('0,2-4,4,7'), [0, 2, 3, 4, 7])
  for (const value of ['', '2-1', '1,', '3;4', '9-99999999']) a.throws(() => linux.cpuList(value))
})

test(
  'application registry + engine: real Medium alignment and one-to-one projection',
  { skip: process.platform !== 'linux' || process.arch !== 'x64', timeout: 60000 },
  async (t) => {
    const root = await fs.mkdtemp(path.join(os.tmpdir(), 'lia-adapter-'))
    t.after(() => fs.rm(root, { recursive: true, force: true }))
    const info = await engine.topology()
    const ids = info.cores.flatMap((c) => c.threads.map((x) => x.id))
    a.equal(ids.length, info.logical)
    a.equal(new Set(ids).size, ids.length)
    a.ok(info.recommended.length)
    a.equal(new Set(info.cores.map((c) => c.id)).size, info.cores.length)
    a.deepEqual(await engine.runtimeStatus(), { ready: true })
    const [registered] = await registry.available(root)
    a.equal(registered.id, 'bundled')
    a.equal(registered.name, 'LIA1.0.0')
    const selected = await registry.select(root, 'bundled')
    await a.rejects(registry.select(root, 'unconfigured'))
    const query = path.join(root, 'ref.fa'),
      target = path.join(root, 'target.fa')
    let seed = 1122334
    let dna = Array.from({ length: 18000 }, () => {
      seed = (Math.imul(seed, 1664525) + 1013904223) >>> 0
      return 'ACGT'[seed >>> 30]
    }).join('')
    await fs.writeFile(query, '>ref\n' + dna + '\n')
    await fs.writeFile(target, '>query\n' + dna.slice(31) + '\n')
    const spec = {
      query,
      target,
      cpus: [info.recommended[0]],
      tier: 'Medium',
      load: 'preload',
      operation: 'align',
      projection: 'one-to-one',
    }
    await a.rejects(engine.validate({ ...spec, cpus: [Math.max(...ids) + 1] }, selected))
    const inputs = await engine.validate(spec, selected)
    const output = path.join(root, 'raw'),
      log = path.join(root, 'run.log')
    const job = { ...spec, ...inputs, root, output, log, payload: selected.payload }
    const aborted = new AbortController()
    aborted.abort()
    await a.rejects(engine.runJob(job, aborted, () => {}))
    await a.rejects(fs.stat(output), { code: 'ENOENT' })
    try {
      await engine.runJob(job, new AbortController(), () => {})
    } catch (err) {
      t.diagnostic(await fs.readFile(log, 'utf8'))
      throw err
    }
    const manifest = (await fs.readFile(path.join(output, 'pairs.tsv'), 'utf8')).trim().split('\n')
    a.equal(manifest.length, 2)
    const name = manifest[1].split('\t').at(-1)
    const direct = path.join(root, 'direct')
    execFileSync('/usr/bin/taskset', [
      '-c',
      String(spec.cpus[0]),
      '/usr/bin/python3',
      '-I',
      selected.payload.linuxBundle,
      '--query',
      query,
      '--target',
      target,
      '--output',
      direct,
      '--threads',
      '1',
      '--search-mode',
      'Medium',
    ])
    a.deepEqual(
      await fs.readFile(path.join(output, name)),
      await fs.readFile(path.join(direct, name))
    )
    const normalized = path.join(root, 'projection')
    const normalizedSpec = { ...spec, operation: 'normalize', raw: output }
    await engine.validate(normalizedSpec, selected)
    await engine.runJob(
      { ...job, ...normalizedSpec, ...inputs, output: normalized },
      new AbortController(),
      () => {}
    )
    a.ok((await fs.stat(path.join(normalized, 'primary.maf'))).size > 1000)
    a.ok((await fs.stat(path.join(normalized, 'primary-edges.tsv'))).size > 100)
    const low = path.join(root, 'low')
    await engine.runJob({ ...job, load: 'low', output: low }, new AbortController(), () => {})
    a.deepEqual(
      await fs.readFile(path.join(low, 'pairs.tsv')),
      await fs.readFile(path.join(output, 'pairs.tsv'))
    )
    a.deepEqual(await fs.readFile(path.join(low, name)), await fs.readFile(path.join(output, name)))
    for (const outputFormat of ['maf', 'paf']) {
      const output = path.join(root, outputFormat)
      const tier = outputFormat === 'maf' ? 'Auto' : 'Medium'
      await engine.runJob({ ...job, tier, output, outputFormat }, new AbortController(), () => {})
      const rawIndex = await fs.readFile(path.join(output, 'pairs.tsv'), 'utf8')
      a.match(rawIndex, /q1_t1[.]general/)
      a.ok((await fs.stat(path.join(output, 'q1_t1.general'))).size > 0)
      const exported = path.join(output, 'export-' + outputFormat)
      a.match(
        await fs.readFile(path.join(exported, 'pairs.tsv'), 'utf8'),
        new RegExp('q1_t1[.]' + outputFormat)
      )
      const content = await fs.readFile(path.join(exported, 'q1_t1.' + outputFormat), 'utf8')
      if (outputFormat === 'maf') {
        a.match(content, /^##maf version=1/)
        const receipt = JSON.parse(
          await fs.readFile(path.join(output, 'auto-selection.json'), 'utf8')
        )
        a.equal(receipt.requested, 'Auto')
        a.ok(['Lite', 'Medium', 'High', 'Max'].includes(receipt.selected))
      } else a.match(content, /^ref\t18000\t/)
      a.equal(
        JSON.parse(await fs.readFile(path.join(exported, 'search.json'), 'utf8')).output_format,
        outputFormat
      )
    }
    const invalid = path.join(root, 'invalid.fa')
    await fs.writeFile(invalid, 'not a FASTA\n')
    const failOutput = path.join(root, 'invalid')
    await a.rejects(
      engine.runJob(
        { ...job, query: { path: invalid }, output: failOutput },
        new AbortController(),
        () => {}
      ),
      /LIA 内核执行失败/
    )
    await a.rejects(fs.stat(failOutput), { code: 'ENOENT' })
    const before = await fs.readFile(path.join(output, 'pairs.tsv'))
    await a.rejects(
      engine.runJob(job, new AbortController(), () => {}),
      { code: 'EEXIST' }
    )
    a.deepEqual(await fs.readFile(path.join(output, 'pairs.tsv')), before)
    a.ok(!(await fs.readdir(root)).some((name) => name.startsWith('.lia-linux-')))
  }
)

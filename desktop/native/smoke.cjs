const { mkdtemp, writeFile, mkdir, readdir, readFile } = require('node:fs/promises')
const { tmpdir } = require('node:os')
const path = require('node:path')
const { createHash } = require('node:crypto')
const engine = require(path.join(process.argv[2], 'engine.cjs'))
const registry = require(path.join(process.argv[2], 'registry.cjs'))

async function test() {
  const root = await mkdtemp(path.join(tmpdir(), 'lia-windows-native-'))
  const testPath = path.join(root, '比较 任务')
  await mkdir(testPath)
  const query = path.join(testPath, '人类 q.fa'),
    target = path.join(testPath, '鼠 t.fa')
  let seed = 38269
  const next = () => (seed = (Math.imul(seed, 1664525) + 1013904223) >>> 0)
  const a = Array.from({ length: 16000 }, () => 'ACGT'[next() >>> 30]).join('')
  const b = a.slice(150, 7600)
  await writeFile(query, '>q1\n' + a + '\n>q2\n' + b + '\n')
  await writeFile(
    target,
    '>t1\n' + a.slice(0, 7600) + 'N'.repeat(100) + a.slice(8000) + '\n>t2\n' + b + '\n'
  )
  const selected = await registry.select(root, 'bundled')
  const topology = await engine.topology()
  const first = topology.recommended[0]
  const result = {}
  for (const tier of engine.tiers) {
    for (const load of ['preload', 'low']) {
      const spec = {
        operation: 'align',
        tier,
        load,
        projection: 'one-to-one',
        cpus: load === 'low' ? [first] : topology.recommended.slice(0, 4),
        query,
        target,
      }
      const io = await engine.validate(spec, selected)
      const dest = path.join(root, tier + '-' + load)
      await mkdir(dest)
      const output = path.join(dest, 'raw')
      const common = {
        ...spec,
        ...io,
        root: dest,
        output,
        payload: selected.payload,
        log: path.join(dest, 'kernel.log'),
      }
      await engine.runJob(common, new AbortController(), () => {})
      const files = (await readdir(output)).sort()
      if (files.filter((file) => file.endsWith('.general')).length !== 4)
        throw new Error('Missing Cartesian pairs ' + JSON.stringify(files))
      let blocks = {}
      for (const projection of engine.modes) {
        const norm = path.join(dest, projection)
        await engine.runJob(
          { ...common, operation: 'normalize', raw: output, output: norm, projection },
          new AbortController(),
          () => {}
        )
        const report = JSON.parse(await readFile(path.join(norm, 'projection.json')))
        blocks[projection] = report.selected_paired_bp
        if (!blocks[projection]) throw new Error('Missing projected output')
      }
      result[tier + '-' + load] = { files: files.length, ...blocks }
    }
  }
  console.log(
    JSON.stringify({
      root,
      testPath,
      query,
      target,
      topology: { physical: topology.cores.length, logical: topology.logical },
      result,
    })
  )
}
test().catch((error) => {
  console.error(error)
  process.exitCode = 1
})

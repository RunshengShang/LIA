'use strict'
const { test } = require('node:test')
const a = require('node:assert/strict')
const { execFile } = require('node:child_process')
const fs = require('node:fs/promises')
const { promisify } = require('node:util')
const exec = promisify(execFile)
const os = require('node:os')
const path = require('node:path')
const { gzipSync } = require('node:zlib')
const engine = require('./engine.cjs')
const registry = require('./registry.cjs')
const { runLocal } = require('./local-job.cjs')
const { posix, linuxScript } = require('./command-export.cjs')
const { parse } = require('./linux-rerun.cjs')

test('the POSIX script preserves shell-sensitive paths as literal text', async () => {
  const literal = "路径 with spaces A's العربية \$(echo bad)\nkey | word"
  const quoted = posix(literal)
  a.equal(quoted.startsWith("'") && quoted.endsWith("'"), true)
  a.throws(() => parse(['--cpus', '0', '--cpus', '1']))
  a.throws(() => parse(['--cpus', '0,', '--output', '/tmp/result']))
  if (process.platform === 'win32') return
  const { stdout } = await exec('/bin/sh', ['-c', "printf '%s' " + quoted])
  a.equal(stdout, literal)
})
test(
  'exported Linux shell reruns with the same engine, stage and coordinates',
  {
    skip: process.platform !== 'linux' || process.arch !== 'x64',
    timeout: 30000,
  },
  async (t) => {
    const exe = require('electron')
    const root = await fs.mkdtemp(path.join(os.tmpdir(), "LIA 导出 test ' "))
    t.after(() => fs.rm(root, { recursive: true, force: true }))
    const query = path.join(root, "我的 人类's.fa.gz"),
      target = path.join(root, 'السمكة $(echo nope).fa')
    let state = 989898
    const seq = Array.from({ length: 25000 }, () => {
      state = (Math.imul(state, 1664525) + 1013904223) >>> 0
      return 'ACGT'[state >>> 30]
    }).join('')
    await fs.writeFile(query, gzipSync('>left\n' + seq + '\n'))
    await fs.writeFile(target, '>right\n' + seq.slice(71) + '\n')
    const sel = await registry.select(root, 'bundled')
    const cpus = [(await engine.topology()).recommended[0]]
    const spec = {
      query,
      target,
      operation: 'align',
      tier: 'Medium',
      load: 'low',
      projection: 'one-to-one',
      cpus,
    }
    const files = await engine.validate(spec, sel)
    const original = path.join(root, 'orig')
    const job = { ...spec, ...files, root, output: original, log: path.join(root, 'log') }
    await runLocal(job, sel, new AbortController(), () => {})
    const rerun = path.join(root, 'rerun result'),
      script = path.join(root, 'test.sh')
    await fs.writeFile(script, linuxScript(job, rerun, exe, __dirname))
    const result = await exec('/bin/sh', [script])
    a.equal(result.stdout.trim(), rerun)
    for (const file of ['pairs.tsv', 'q1_t1.general']) {
      const a0 = await fs.readFile(path.join(original, file))
      a.deepEqual(await fs.readFile(path.join(rerun, file)), a0)
    }
    await a.rejects(exec('/bin/sh', [script]))
    const norm = {
      ...job,
      operation: 'normalize',
      raw: original,
      output: path.join(root, 'orig primary'),
    }
    await runLocal(norm, sel, new AbortController(), () => {})
    const projected = path.join(root, 'new primary')
    await fs.writeFile(script, linuxScript(norm, projected, exe, __dirname))
    await exec('/bin/sh', [script])
    for (const file of ['primary.maf', 'primary-edges.tsv']) {
      const a0 = await fs.readFile(path.join(norm.output, file))
      a.ok(a0.length)
      a.deepEqual(await fs.readFile(path.join(projected, file)), a0)
    }
  }
)

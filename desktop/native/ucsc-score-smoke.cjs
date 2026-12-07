'use strict'
// Source-derived fixture for Kent v479; no mock binaries or PATH lookup.
const assert = require('node:assert/strict')
const fs = require('node:fs/promises')
const { constants } = require('node:fs')
const path = require('node:path')
const os = require('node:os')
const run = require('node:util').promisify(require('node:child_process').execFile)
const { TOOLS, plan } = require('../ucsc-best-chain.cjs')
const expectedPsl =
  [16, 24]
    .map((n) =>
      [
        n,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        '+',
        'q' + n,
        200,
        40,
        40 + n,
        't' + n,
        200,
        40,
        40 + n,
        1,
        n + ',',
        '40,',
        '40,',
      ].join('\t')
    )
    .join('\n') + '\n'
async function fixture(root) {
  const query = path.join(root, 'lia-query.fa'),
    target = path.join(root, 'lia-target.fa'),
    raw = path.join(root, 'raw')
  for (const [file, prefix] of [
    [query, 't'],
    [target, 'q'],
  ])
    await fs.writeFile(
      file,
      [16, 24].map((n) => '>' + prefix + n + '\n' + 'C'.repeat(200) + '\n').join('')
    )
  await fs.mkdir(raw)
  const rows = []
  for (const n of [16, 24])
    for (const m of [16, 24]) {
      const name = 'b' + n + '_' + m + '.general'
      rows.push(['t' + n, 'q' + m, name].join('\t'))
      await fs.writeFile(
        path.join(raw, name),
        n === m
          ? ['1000', 't' + n, 40, 40 + n, '+', 'q' + m, 40, 40 + n, n + 'm'].join('\t') + '\n'
          : ''
      )
    }
  await fs.writeFile(
    path.join(raw, 'pairs.tsv'),
    'query\ttarget\toutput\n' + rows.join('\n') + '\n'
  )
  return { query, target, raw }
}
function rawScores(text) {
  return text
    .split(/\r?\n/)
    .filter((l) => l.startsWith('chain '))
    .map((l) => {
      const h = l.trim().split(/\s+/)
      assert.equal(h[4], '+')
      assert.equal(h[9], '+')
      assert.equal(h[5], '40')
      assert.equal(h[10], '40')
      const size = Number(h[6]) - 40
      assert.equal(size, Number(h[11]) - 40)
      assert.equal(h[2], 't' + size)
      assert.equal(h[7], 'q' + size)
      return [size, Number(h[1])]
    })
    .sort((a, b) => a[0] - b[0])
}
async function smoke(converter, kentDir) {
  if (!converter || !path.isAbsolute(converter) || (kentDir && !path.isAbsolute(kentDir)))
    throw new Error(
      'Usage: node native/ucsc-score-smoke.cjs /absolute/converter [/absolute/official/kent-bin]'
    )
  const root = await fs.mkdtemp(path.join(os.tmpdir(), 'lia-kent-score-'))
  try {
    const inputs = await fixture(root)
    const front = path.join(root, 'converted')
    await run(converter, [inputs.raw, inputs.query, inputs.target, front], { timeout: 15000 })
    const actualPsl = (await fs.readFile(path.join(front, 'alignments.psl'), 'utf8'))
      .split('\n')
      .filter(Boolean)
      .sort()
    assert.deepEqual(actualPsl, expectedPsl.split('\n').filter(Boolean).sort())
    if (!kentDir) return { converter: 'verified 16 / 24 exact geometry', kent: 'not run' }
    const tools = Object.fromEntries(TOOLS.map((t) => [t, path.join(kentDir, t)]))
    for (const f of Object.values(tools)) {
      if (!(await fs.lstat(f)).isFile())
        throw new Error('Expected local regular official Kent executable ' + f)
      await fs.access(f, constants.X_OK)
    }
    const evidence = []
    for (const [chainMinScore, netMinScore, expectedScored, expectedSelected] of [
      [
        1000,
        2000,
        [
          [16, 1600],
          [24, 2400],
        ],
        [24],
      ],
      [
        1000,
        1000,
        [
          [16, 1600],
          [24, 2400],
        ],
        [16, 24],
      ],
      [1601, 1000, [[24, 2400]], [24]],
    ]) {
      const stage = path.join(root, chainMinScore + '-' + netMinScore)
      await fs.mkdir(stage)
      const p = plan({
        method: 'target-to-many',
        parameters: { linearGap: 'loose', chainMinScore, netMinScore, netMinSpace: 25 },
        converter,
        tools,
        stage,
        ...inputs,
        discard: os.devNull,
      })
      for (const s of p.steps)
        await run(s.exe, s.args, { cwd: stage, timeout: 15000, env: { LC_ALL: 'C' } })
      const scored = rawScores(await fs.readFile(path.join(stage, 'all.chain'), 'utf8'))
      const selected = rawScores(await fs.readFile(p.primary, 'utf8')).map((b) => b[0])
      assert.deepEqual(scored, expectedScored)
      assert.deepEqual(selected, expectedSelected)
      evidence.push({ chainMinScore, netMinScore, scored, selected })
      if (chainMinScore === 1000 && netMinScore === 2000) {
        const net = p.steps.find((s) => s.name === 'chainNet')
        const args = net.args.map((a) => (a === '-minScore=2000' ? '-minScore=1600.5' : a))
        await assert.rejects(
          run(net.exe, args, { cwd: stage, timeout: 15000, env: { LC_ALL: 'C' } }),
          (error) =>
            Number.isInteger(error.code) && error.code !== 0 && /1600\.5/.test(error.stderr ?? '')
        )
      }
    }
    return { evidence, kent: 'ran official-path tools; confirm version and hashes independently' }
  } finally {
    await fs.rm(root, { recursive: true, force: true })
  }
}
smoke(...process.argv.slice(2))
  .then((r) => console.log(JSON.stringify(r, null, 2)))
  .catch((e) => {
    console.error(e.message)
    process.exitCode = 1
  })

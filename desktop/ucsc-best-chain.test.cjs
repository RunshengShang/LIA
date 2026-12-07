'use strict'
const test = require('node:test')
const assert = require('node:assert/strict')
const path = require('node:path')
const { TOOLS, validateParameters, plan } = require('./ucsc-best-chain.cjs')
const root = path.resolve(__dirname, 'fixture-work')
const at = (name) => path.join(root, name)
const args = {
  method: 'one-to-one',
  parameters: { linearGap: 'loose', chainMinScore: 1000, netMinScore: 2000, netMinSpace: 1 },
  converter: at('lia-general-to-psl'),
  tools: Object.fromEntries(TOOLS.map((k) => [k, at(k)])),
  query: at('ref space.fa'),
  target: at('other.fa'),
  raw: at('raw'),
  stage: at('stage'),
}
test('UCSC flags are typed and stage-specific, and never accepted as command strings', () => {
  const p = args.parameters
  assert.deepEqual(validateParameters(p), p)
  for (const bad of [
    { ...p, linearGap: 'loose;echo' },
    { ...p, netMinSpace: 0 },
    { ...p, chainMinScore: '1000' },
    { ...p, foo: true },
    { ...p, netMinScore: 2147483648 },
  ])
    assert.throws(() => validateParameters(bad), /Invalid|explicit/)
  assert.throws(() => plan({ ...args, converter: 'unsigned-command' }), /explicit paths/)
})
test('reciprocal recipe first extracts one-direction best fills and preserves horizontal axis', () => {
  const p = plan(args)
  assert.deepEqual(p.steps[0].args.slice(0, 3), [args.raw, args.query, args.target])
  assert.ok(p.steps[1].args.includes('-minScore=1000'))
  const n = p.steps.filter((s) => s.name === 'chainNet')
  assert.equal(n.length, 3)
  assert.deepEqual(
    n.map((x) => x.args.slice(0, 2)),
    [
      ['-minSpace=1', '-minScore=2000'],
      ['-minSpace=1', '-minScore=0'],
      ['-minSpace=1', '-minScore=0'],
    ]
  )
  const skip = p.steps.findIndex((s) => s.name === 'chainSwap')
  assert.ok(p.steps.slice(0, skip).some((x) => x.name === 'netChainSubset'))
  assert.match(n[0].args[3], /target\.chrom\.sizes$/)
  assert.match(n[1].args[3], /query\.chrom\.sizes$/)
  assert.match(n[2].args[3], /target\.chrom\.sizes$/)
  assert.equal(p.netAxis, 'lia-query')
})
test('directional chain methods retain their unique axis without aliasing reciprocal best', () => {
  const forward = plan({ ...args, method: 'target-to-many' }),
    reverse = plan({ ...args, method: 'query-to-many' })
  assert.equal(forward.netAxis, 'lia-query')
  assert.equal(reverse.netAxis, 'lia-target')
  assert.equal(forward.steps.filter((s) => s.name === 'chainSwap').length, 0)
  assert.equal(reverse.steps.filter((s) => s.name === 'chainSwap').length, 2)
  assert.equal(reverse.steps.filter((s) => s.name === 'chainNet').length, 1)
})

test('header-only chain output is a no-hit result, not a populated chain', async (t) => {
  const fs = require('node:fs/promises'),
    os = require('node:os')
  const dir = await fs.mkdtemp(path.join(os.tmpdir(), 'lia-chain-test-'))
  t.after(() => fs.rm(dir, { recursive: true, force: true }))
  const f = path.join(dir, 'best.chain')
  const { hasRecords } = require('./ucsc-best-chain.cjs')
  await fs.writeFile(f, '##matrix=axtChain\n# generic comments\n')
  assert.equal(await hasRecords(f, 'chain'), false)
  await fs.appendFile(f, 'chain 1000 a 10 + 0 10 b 10 + 0 10 1\n10\n')
  assert.equal(await hasRecords(f, 'chain'), true)
})

test('Kent smoke oracle checks both original coordinates and unique union, not only chain IDs', async () => {
  const { extract } = require('./native/ucsc-kent-smoke.cjs')
  const fixture = await require('node:fs/promises').readFile(
    path.join(__dirname, 'native', 'fixtures', 'ucsc-best-chain', 'competing.chain'),
    'utf8'
  )
  assert.deepEqual(extract(fixture), { ids: [1, 2, 3], targetUnique: 400, queryUnique: 400 })
  assert.throws(
    () => extract(fixture.replace('chrQ 1000 + 100 300 2', 'chrQ 1000 + 101 301 2')),
    /wrong block/
  )
  assert.throws(() => extract(fixture.replace('chrQ 1000 + 100 300 2', 'chrQ 1000 - 100 300 2')))
})

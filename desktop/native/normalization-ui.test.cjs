'use strict'
const { test } = require('node:test')
const assert = require('node:assert/strict')
const fs = require('node:fs')
const path = require('node:path')
const vm = require('node:vm')
const ui = path.resolve(__dirname, '../ui')
const script = fs.readFileSync(path.join(ui, 'app.js'), 'utf8')
const markup = fs.readFileSync(path.join(ui, 'index.html'), 'utf8')
test('Chaining labels agree across the desktop and base dictionaries without changing stored operations', () => {
  const locale = require('../ui/locale.js')
  assert.match(markup, /data-operation="normalize" data-i18n="ui.normalize"/)
  assert.match(script, /job.operation === 'normalize'/)
  for (const [code, name, action, result] of [
    ['en', 'Chaining', 'Chain alignments', 'Chained alignments'],
    ['zh-CN', '构建比对链', '构建比对链', '比对链结果'],
  ]) {
    locale.setLanguage(code)
    const base = require('../ui/i18n/base-JSON/' + code + '.json').messages
    const pack = require('../ui/i18n/' + code + '.js')
    for (const [key, value] of Object.entries(pack)) {
      if (/normaliz|downstreamProfile|sequenceAlignment|ucscNoChains/i.test(key)) {
        assert.equal(value, base[key], key)
        assert.doesNotMatch(value, /归一化|\bnormaliz(?:e|ed|ation)\b/i, key)
      }
    }
    assert.equal(locale.translate('ui.normalize'), name)
    assert.equal(locale.translate('tasks.normalizeThisResult'), action)
    assert.equal(locale.translate('comparison.normalized'), result + ' · ')
    assert.equal(locale.translateMessage('无效的归一化方式'), locale.translate('engineErrors.invalidNormalizationMode'))
    assert.equal(locale.translateMessage('这次任务尚无归一化结果'), locale.translate('desktop.thisRunHasNoNormalizedResultYet'))
    assert.equal(locale.translateMessage('归一化模块未生成完整结果。'), locale.translateMessage('构链模块未生成完整结果。'))
    assert.match(locale.translateMessage('构链模块未生成完整结果。'), code === 'en' ? /chaining module/ : /构链模块/)
    assert.equal(locale.translateMessage('归一化-raw.normalized.maf'), '归一化-raw.normalized.maf')
    assert.match(locale.translate('tasks.normalize', 'normalize.fa'), /normalize\.fa$/)
  }
  locale.setLanguage('en')
})

function api(capabilities, session) {
  const window = {}
  const selectionCode = script.slice(
    script.indexOf('const nativeProjectionId'),
    script.indexOf('const projections =')
  )
  vm.runInNewContext(
    selectionCode +
      '\n' +
      (capabilities ? 'projectionEngines = supplied;\n' : '') +
      'window.api = { projectionBackend, projectionRunnable, ucscOptionsValid }',
    { window, supplied: capabilities, sessions: { id: session }, active: 'id' }
  )
  return window.api
}
test('native normalizer remains the default regardless of an alignment engine ID', () => {
  const n = api()
  for (const engineId of ['missing-upstream', 'bundled', 'another-module']) {
    const backend = n.projectionBackend({ engineId })
    assert.equal(backend.id, 'lia-builtin')
    assert.equal(n.projectionRunnable(backend, 'one-to-one'), true)
    assert.equal(n.projectionRunnable(backend, 'target-to-many'), true)
  }
  assert.equal(
    n.projectionRunnable(
      n.projectionBackend({ projectionEngineId: 'missing-downstream' }),
      'one-to-one'
    ),
    false
  )
})
test('UCSC requires available compatible backend and exposes only methods pinned by that backend', () => {
  const base = { id: 'ucsc-rbest', methods: ['one-to-one', 'target-to-many'] }
  const n = api()
  assert.equal(
    n.projectionRunnable(n.projectionBackend({ projectionEngineId: 'ucsc-rbest' }), 'one-to-one'),
    false
  )
  assert.equal(n.projectionRunnable(base, 'one-to-one'), false)
  assert.equal(
    n.projectionRunnable({ ...base, parameterSchema: 'ucsc-chain-v1' }, 'one-to-one'),
    false
  )
  const ready = { ...base, parameterSchema: 'ucsc-chain-v1', ready: true }
  assert.equal(n.projectionRunnable(ready, 'one-to-one'), true)
  assert.equal(n.projectionRunnable(ready, 'target-to-many'), true)
  assert.equal(n.projectionRunnable(ready, 'query-to-many'), false)
  assert.equal(n.projectionRunnable({ ...ready, error: 'cannot run' }, 'one-to-one'), false)
})
test('UCSC parameters use explicit preset plus separate chain and net scores', () => {
  const { ucscOptionsValid: valid } = api()
  assert.equal(valid({}), false)
  assert.equal(valid({ projectionParameters: { linearGap: 'medium' } }), true)
  assert.equal(
    valid({
      projectionParameters: {
        linearGap: 'loose',
        chainMinScore: 0,
        netMinScore: 500,
        netMinSpace: 3,
      },
    }),
    true
  )
  for (const invalid of [
    { linearGap: 'local-file' },
    { chainMinScore: -1 },
    { chainMinScore: 1.5 },
    { chainMinScore: null },
    { netMinScore: 0.5 },
    { netMinScore: 2147483648 },
    { netMinScore: Infinity },
    { netMinScore: '2000' },
    { netMinSpace: 0 },
    { netMinSpace: 1.25 },
  ]) {
    assert.equal(valid({ projectionParameters: { linearGap: 'medium', ...invalid } }), false)
  }
  const options = markup.match(
    /<details id="ucsc-options-menu" class="pop" hidden>[\s\S]*?<\/details>/
  )?.[0]
  assert.ok(options)
  for (const id of [
    'ucsc-linear-gap',
    'ucsc-chain-min-score',
    'ucsc-net-min-score',
    'ucsc-net-min-space',
  ])
    assert.ok(options.includes(`id="${id}"`))
  assert.match(
    script,
    /ucscOptions\.hidden\s*=\s*locked\s*\|\|\s*!normal\s*\|\|\s*current\.id\s*!==\s*ucscProjectionId/
  )
})

test('saved Max selects S9.3 and bare MAF only shows explicit profiles for directional projection', () => {
  const modes = ['one-to-one', 'query-to-many', 'target-to-many']
  const backends = [
    { id: 'lia-builtin', methods: modes },
    { id: 'lia-r261-s93', methods: modes, ready: true },
  ]
  const max = {
    files: { raw: { path: '/runs/one' } },
    jobs: [{ operation: 'align', state: 'done', tier: 'Max', output: '/runs/one' }],
  }
  assert.equal(
    api(backends, max).projectionBackend({ projectionEngineId: 'lia-builtin' }).id,
    'lia-r261-s93'
  )
  const external = { files: { raw: { path: '/input/Max.maf.gz' } }, jobs: [] }
  assert.equal(
    api(backends, external).projectionBackend({ projectionEngineId: 'lia-builtin' }).id,
    'lia-builtin'
  )
  assert.equal(
    api(backends, external).projectionBackend({ projectionEngineId: 'lia-r261-s91' }).id,
    'lia-r261-s93'
  )
  assert.match(markup, /id="projection-engine-fixed" class="tool"/)
  assert.match(script, /menu\.hidden\s*=\s*!normal\s*\|\|\s*locked/)
  assert.match(
    script,
    /profile\.hidden\s*=\s*!external\s*\|\|\s*!normal\s*\|\|\s*state\.projection\s*===\s*'one-to-one'/
  )
  const profile = markup.match(/<select id="downstream-profile">([\s\S]*?)<\/select>/)?.[1]
  assert.ok(profile)
  for (const v of ['Auto', 'Lite', 'Medium', 'High', 'Max']) assert.match(profile, new RegExp(v))
})

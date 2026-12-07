// Run with jsdom on NODE_PATH. Exercises the shipped renderer with an IPC fixture.
'use strict'
const { test } = require('node:test')
const a = require('node:assert/strict')
const fs = require('node:fs')
const path = require('node:path')
const { JSDOM } = require('jsdom')
const ui = path.join(__dirname, '../ui')
const turn = () => new Promise((r) => setTimeout(r, 32))
const noop = () => {}
function setup(t, bridge) {
  const dom = new JSDOM(fs.readFileSync(path.join(ui, 'index.html'), 'utf8'), {
    url: 'https://lia.example.test/?language=en',
    runScripts: 'outside-only',
    pretendToBeVisual: true,
  })
  t.after(() => dom.window.close())
  const w = dom.window
  w.lia = bridge
  w.ResizeObserver = class {
    observe() {}
  }
  w.structuredClone = structuredClone
  w.matchMedia = () => ({ matches: true, addEventListener: noop })
  w.HTMLCanvasElement.prototype.getContext = () => ({})
  w.HTMLDialogElement.prototype.showModal = function () {
    this.open = true
  }
  w.HTMLDialogElement.prototype.close = function () {
    this.open = false
    this.dispatchEvent(new w.Event('close'))
  }
  w.HTMLElement.prototype.scrollIntoView = noop
  w.HTMLElement.prototype.scrollTo = noop
  const get = (id) => w.document.getElementById(id)
  const run = (...files) => {
    for (const file of files) w.eval(fs.readFileSync(path.join(ui, file), 'utf8'))
  }
  run(
    'i18n/zh-CN.js',
    'i18n/en.js',
    'locale.js',
    'vector-surface.js',
    'motion.js',
    'identity-geometry.js',
    'viewer.js'
  )
  return { w, get, run }
}
test('custom aligned length applies to the comparison worker; invalid values do not replace it', async (t) => {
  const sides = [{ id: 1, name: 'chr1', offset: 0, length: 150000, exact: true }]
  const mins = []
  const { w, get } = setup(t, {
    localePacks: () => [],
    onComparisonProgress: noop,
    onStatisticsProgress: noop,
    comparisonLoad: async () => ({
      id: 'test',
      kind: 'external',
      query: sides,
      target: sides,
      totals: [150000, 150000],
      blocks: 0,
      known: 0,
      pairs: 0,
    }),
    comparisonQuery: async (_id, kind, options) => {
      if (kind === 'atlas') mins.push(options.min ?? 0)
      return { grid: 32, pairs: [], density: [], longest: [] }
    },
  })
  const view = w.createLiaViewer({
    message: (error) => {
      throw Error(error)
    },
    show: noop,
    prepareJob: () => true,
  })
  await view.openJob('job')
  const preset = get('plot-length'),
    value = get('chain-min-bp'),
    enabled = get('length-enabled')
  preset.value = 'custom'
  preset.dispatchEvent(new w.Event('change'))
  a.equal(get('custom-chain-length').hidden, false)
  value.value = '12345'
  value.dispatchEvent(new w.Event('change'))
  enabled.checked = true
  enabled.dispatchEvent(new w.Event('change'))
  await turn()
  a.equal(mins.at(-1), 12345)
  value.value = '-2'
  value.dispatchEvent(new w.Event('change'))
  value.value = '1.5'
  value.dispatchEvent(new w.Event('change'))
  await turn()
  a.deepEqual(mins, [0, 12345])
  preset.value = '20000'
  preset.dispatchEvent(new w.Event('change'))
  await turn()
  a.equal(mins.at(-1), 20000)
  a.equal(get('custom-chain-length').hidden, true)
})
test('task rename, pin/unpin, confirmed deletion, and live ETA work in the renderer', async (t) => {
  const settings = {
    operation: 'align',
    tier: 'Medium',
    load: 'preload',
    projection: 'one-to-one',
    cpus: [0],
    destination: 'local',
  }
  const sessions = {
    old: {
      id: 'old',
      title: 'Older',
      titleNumber: null,
      files: {},
      jobs: [],
      updated: 1,
      settings,
    },
    new: {
      id: 'new',
      title: 'Newer',
      titleNumber: null,
      files: {},
      jobs: [],
      updated: 2,
      settings,
    },
  }
  const topology = {
    cores: [{ id: '0', threads: [{ id: 0, logical: 0 }] }],
    logical: 1,
    recommended: [0],
  }
  let onHistory, onProgress
  const b = new Proxy(
    {
      localePacks: () => [],
      bootstrap: async () => ({
        sessions: structuredClone(sessions),
        engines: [],
        projectionEngines: [],
      }),
      topology: async () => topology,
      onHistory: (f) => (onHistory = f),
      onProgress: (f) => (onProgress = f),
      sessionTitle: async (id, title, kind) => {
        a.equal(kind, 'session')
        const updated = { title, titleNumber: null, updated: Date.now() }
        Object.assign(sessions[id], updated)
        return updated
      },
      historyPin: async (_kind, id, pin) => {
        sessions[id].pinnedAt = pin ? Date.now() : null
        onHistory({ sessions: structuredClone(sessions) })
      },
      historyDelete: async (_kind, id) => {
        delete sessions[id]
        onHistory({
          sessions: structuredClone(sessions),
          removed: { sessionIds: [id], batchId: null },
        })
      },
    },
    { get: (o, k) => o[k] ?? noop }
  )
  const { w, get, run } = setup(t, b)
  w.createLiaUtilities = () =>
    new Proxy({ connection: () => null }, { get: (o, k) => o[k] ?? noop })
  w.createLiaGenomeViewer = w.createLiaFastaPanel = () => new Proxy({}, { get: () => noop })
  run('app.js')
  await turn()
  const row = (name) =>
    [...w.document.querySelectorAll('#history .history-entry')].find((r) =>
      r.textContent.includes(name)
    )
  a.match(get('history').firstElementChild.textContent, /Newer/)
  row('Older').querySelector('.history-pin').click()
  await turn()
  a.match(get('history').firstElementChild.textContent, /Older/)
  row('Older').querySelector('.history-pin').click()
  await turn()
  a.match(get('history').firstElementChild.textContent, /Newer/)
  row('Older').querySelector('.history-edit').click()
  a.equal(get('task-name').value, 'Older')
  get('task-name').value = 'Reviewed task'
  get('rename-form').dispatchEvent(new w.Event('submit', { cancelable: true }))
  await turn()
  a.ok(row('Reviewed task'))
  a.equal(row('Older'), undefined)
  row('Reviewed task').querySelector('.history-trash').click()
  a.equal(get('delete-task-dialog').open, true)
  get('cancel-delete-task').click()
  a.ok(row('Reviewed task'))
  row('Reviewed task').querySelector('.history-trash').click()
  get('delete-task-form').dispatchEvent(new w.Event('submit', { cancelable: true }))
  await turn()
  a.equal(row('Reviewed task'), undefined)
  const active = {
    id: 'test-job',
    state: 'running',
    operation: 'align',
    query: { name: 'q' },
    target: { name: 't' },
    cpus: [0],
    tier: 'Medium',
    load: 'preload',
    started: Date.now(),
    progress: { phase: 'running', done: 0, total: 2 },
  }
  sessions.new.jobs.push(active)
  onHistory({ sessions: structuredClone(sessions) })
  a.match(get('run-test-job').textContent, /0\/2 sequence pairs/)
  a.equal(row('Newer').querySelector('.history-trash').disabled, true)
  onProgress({
    sessionId: 'new',
    id: 'test-job',
    phase: 'running',
    done: 1,
    total: 2,
    remaining: 12,
    at: Date.now(),
  })
  a.match(get('run-test-job').textContent, /1\/2 sequence pairs · about 1[23] s left/)
  onProgress({
    sessionId: 'new',
    id: 'test-job',
    phase: 'finalizing',
    done: 2,
    total: 2,
    remaining: null,
    at: Date.now(),
  })
  a.match(get('run-test-job').textContent, /Finalizing results/)
  a.doesNotMatch(get('run-test-job').textContent, / left/)
})
test('batch history edits the display title only, exposes pin, and guards live deletion', async (t) => {
  const queue = {
    id: 'queue',
    label: '/input/fixed/source',
    created: 2,
    state: 'running',
    total: 1,
    counts: { running: 1, done: 0, failed: 0, cancelled: 0 },
  }
  const operations = []
  let onHistory, batchChanged
  const b = new Proxy(
    {
      localePacks: () => [],
      onHistory: (f) => (onHistory = f),
      bootstrap: async () => ({ sessions: {}, engines: [], projectionEngines: [] }),
      sessionTitle: async (id, title, kind) => {
        operations.push(['rename', kind, id, title])
        queue.title = title
        batchChanged([structuredClone(queue)])
        return { title }
      },
      historyPin: async (kind, id, value) => {
        operations.push(['pin', kind, id, value])
        queue.pinnedAt = Date.now()
        batchChanged([structuredClone(queue)])
      },
      historyDelete: async (kind, id) => {
        operations.push(['delete', kind, id])
        onHistory({ sessions: {}, removed: { sessionIds: [], batchId: id } })
      },
    },
    { get: (o, k) => o[k] ?? noop }
  )
  const { w, get, run } = setup(t, b)
  w.createLiaUtilities = (options) => {
    batchChanged = options.batchChanged
    return new Proxy(
      { connection: () => null, forgetQueue: () => batchChanged([]) },
      { get: (o, k) => o[k] ?? noop }
    )
  }
  w.createLiaGenomeViewer = w.createLiaFastaPanel = () => new Proxy({}, { get: () => noop })
  run('app.js')
  await turn()
  batchChanged([structuredClone(queue)])
  await turn()
  const row = () => get('history').querySelector('.history-batch-entry')
  a.match(row().textContent, /source/)
  a.equal(row().querySelector('.history-trash').disabled, true)
  row().querySelector('.history-edit').click()
  a.equal(get('task-name').value, 'source')
  get('task-name').value = 'Review queue'
  get('rename-form').dispatchEvent(new w.Event('submit', { cancelable: true }))
  await turn()
  a.match(row().textContent, /Review queue/)
  a.equal(queue.label, '/input/fixed/source')
  row().querySelector('.history-pin').click()
  await turn()
  a.equal(row().querySelector('.history-pin').getAttribute('aria-pressed'), 'true')
  Object.assign(queue, {
    state: 'finished',
    counts: { running: 0, done: 1, failed: 0, cancelled: 0 },
  })
  batchChanged([structuredClone(queue)])
  await turn()
  a.equal(row().querySelector('.history-trash').disabled, false)
  row().querySelector('.history-trash').click()
  get('delete-task-form').dispatchEvent(new w.Event('submit', { cancelable: true }))
  await turn()
  a.equal(row(), null)
  a.deepEqual(operations, [
    ['rename', 'batch', 'queue', 'Review queue'],
    ['pin', 'batch', 'queue', true],
    ['delete', 'batch', 'queue'],
  ])
})

test('settings and task output dialogs apply defaults without overwriting a per-task override', async (t) => {
  let persisted = { outputDirectory: '', outputFormat: 'general', tier: 'High', load: 'preload' }
  const created = [],
    changed = []
  const bridge = new Proxy(
    {
      localePacks: () => [],
      bootstrap: async () => ({
        sessions: {},
        engines: [],
        projectionEngines: [],
        taskPreferences: persisted,
        outputFallback: '/data/managed',
      }),
      topology: async () => ({
        cores: [{ id: '0', threads: [{ id: 0, logical: 0 }] }],
        logical: 1,
        recommended: [0],
      }),
      saveTaskPreferences: async (p) => (persisted = structuredClone(p)),
      chooseOutputDirectory: async () => '/data/picked folder',
      validateOutputDirectory: async (p) => {
        if (!p.startsWith('/')) throw Error('invalid')
        return p
      },
      newSession: async (settings) => {
        created.push(structuredClone(settings))
        return {
          id: 'new-' + created.length,
          title: 'draft',
          titleNumber: created.length,
          files: {},
          jobs: [],
          settings,
          updated: Date.now(),
        }
      },
      sessionSettings: async (id, s) => changed.push([id, structuredClone(s)]),
    },
    { get: (o, k) => o[k] ?? noop }
  )
  const { w, get, run } = setup(t, bridge)
  w.createLiaUtilities = () =>
    new Proxy({ connection: () => null }, { get: (o, k) => o[k] ?? noop })
  w.createLiaGenomeViewer = w.createLiaFastaPanel = () => new Proxy({}, { get: () => noop })
  run('app.js')
  await turn()
  assertSettingsOrder()
  function assertSettingsOrder() {
    a.equal(get('interface-language').options[0].textContent, 'English')
  }
  a.match(get('new').textContent, /New task/)
  get('open-settings').click()
  a.equal(get('settings-output-directory').placeholder, '/data/managed')
  get('settings-choose-output').click()
  await turn()
  a.equal(get('settings-output-directory').value, '/data/picked folder')
  get('settings-output-format').value = 'paf'
  get('settings-tier').value = 'Medium'
  get('settings-load').value = 'low'
  const submit = (id) => get(id).dispatchEvent(new w.Event('submit', { cancelable: true }))
  submit('settings-preferences-form')
  await turn()
  a.equal(get('settings-dialog').open, false)
  get('new').click()
  await turn()
  for (const [k, v] of Object.entries(persisted)) a.equal(created[0][k], v)
  get('task-output-options').click()
  a.equal(get('task-output-format').value, 'paf')
  get('task-output-directory').value = 'bad'
  submit('task-output-form')
  await turn()
  a.equal(get('task-output-notice').hidden, false)
  a.match(get('task-output-notice').textContent, /writable/)
  get('task-output-directory').value = '/data/project'
  get('task-output-format').value = 'maf'
  submit('task-output-form')
  await turn()
  a.equal(get('task-output-dialog').open, false)
  a.equal(changed.at(-1)[1].outputFormat, 'maf')
  a.equal(changed.at(-1)[1].outputDirectory, '/data/project')
  get('new').click()
  await turn()
  a.equal(created[1].outputFormat, 'paf')
  a.equal(created[1].outputDirectory, '/data/picked folder')
})

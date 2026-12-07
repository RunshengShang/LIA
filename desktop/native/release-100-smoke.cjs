'use strict'
// Tests the release's main process, real workers, actual output files, and persisted
// preferences. Only Electron window/native chooser APIs are faked.
const assert = require('node:assert/strict')
const path = require('node:path')
const fs = require('node:fs/promises')
const os = require('node:os')
const Module = require('node:module')
const { EventEmitter } = require('node:events')
async function check() {
  const dir = path.resolve(process.argv[2] || path.join(__dirname, '..'))
  const fixture = path.resolve(process.argv[3] || path.join(dir, '..', 'LIA1.0.0', 'example'))
  const root = await fs.mkdtemp(path.join(os.tmpdir(), 'lia-100-release-'))
  try {
    const profile = path.join(root, 'profile'),
      results = path.join(root, 'output with space'),
      override = path.join(root, 'other output')
    await Promise.all([profile, results, override].map((p) => fs.mkdir(p)))
    const routes = new Map(),
      events = [],
      seen = []
    let w, picked
    class Window extends EventEmitter {
      constructor() {
        super()
        w = this
        this.webContents = Object.assign(new EventEmitter(), {
          mainFrame: {},
          send: (name, arg) => events.push([name, arg]),
          setWindowOpenHandler() {},
        })
      }
      removeMenu() {}
      isMaximized() {
        return false
      }
      isDestroyed() {
        return false
      }
      loadFile(file, { query }) {
        seen.push([file, query.language])
      }
    }
    const app = Object.assign(new EventEmitter(), {
      whenReady: () => Promise.resolve(),
      getPath: () => profile,
      requestSingleInstanceLock: () => true,
      quit() {},
      exit(code) {
        throw Error('Unexpected exit ' + code)
      },
    })
    const old = Module._load
    Module._load = function (name, ...args) {
      if (name === 'electron')
        return {
          app,
          BrowserWindow: Window,
          shell: {
            openPath: async (name) => {
              seen.push(name)
              return ''
            },
          },
          dialog: { showOpenDialog: async () => ({ canceled: false, filePaths: [picked] }) },
          ipcMain: { on() {}, handle: (name, fn) => routes.set(name, fn) },
        }
      return old.call(this, name, ...args)
    }
    try {
      require(path.join(dir, 'main.cjs'))
    } finally {
      Module._load = old
    }
    const wait = async (fn, timeout = 30000) => {
      const start = Date.now()
      for (;;) {
        const x = await fn()
        if (x) return x
        if (Date.now() - start > timeout)
          throw Error('Timed out waiting for expected application state')
        await new Promise((r) => setTimeout(r, 35))
      }
    }
    await wait(() => w)
    assert.equal(seen[0][1], 'en')
    const invoke = (name, ...args) =>
      routes.get(name)({ sender: w.webContents, senderFrame: w.webContents.mainFrame }, ...args)
    const setup = await invoke('bootstrap')
    assert.equal(setup.engines[0].name, 'LIA1.0.0')
    assert.equal(setup.engines[0].auto, true)
    const topology = await invoke('topology'),
      cpus = topology.recommended.slice(0, 2)
    assert.ok(cpus.length >= 1)
    const launch = async (tier, format, folder, load = 'preload') => {
      const { id, settings } = await invoke('new-session', {
        operation: 'align',
        tier,
        load,
        projection: 'one-to-one',
        engineId: 'bundled',
        cpus,
        ...(format ? { outputFormat: format, outputDirectory: folder } : {}),
      })
      picked = path.join(fixture, 'query.fa')
      const q = await invoke('choose-file', 'query')
      picked = path.join(fixture, 'target.fa')
      const t = await invoke('choose-file', 'target')
      await invoke('session-file', id, 'query', q)
      await invoke('session-file', id, 'target', t)
      await invoke('run', id, { ...settings, query: q.path, target: t.path })
      const job = await wait(
        () =>
          events.findLast(
            ([name, x]) =>
              name === 'history-changed' &&
              x.sessions?.[id]?.jobs?.[0]?.state &&
              x.sessions[id].jobs[0].state !== 'running'
          )?.[1].sessions[id].jobs[0]
      )
      assert.equal(job.state, 'done', job.error || job.errorLine)
      assert.equal(path.dirname(job.root), folder || results)
      assert.equal(job.outputFormat, format || 'maf')
      const raw = (await fs.readFile(path.join(job.output, 'pairs.tsv'), 'utf8')).trim()
      assert.match(raw, /\.general\b/)
      const stats = JSON.parse(await fs.readFile(path.join(job.output, 'search.json'), 'utf8'))
      assert.equal(stats.version, 'LIA1.0.0')
      const eff = format || 'maf'
      if (eff !== 'general') {
        const side = path.join(job.output, 'export-' + eff)
        const manifest = (await fs.readFile(path.join(side, 'pairs.tsv'), 'utf8')).trim()
        const file = manifest
          .split(/\r?\n/)
          .flatMap((line) => line.split('\t'))
          .find((x) => x.endsWith('.' + eff))
        assert.ok(file, manifest)
        const data = (await fs.readFile(path.join(side, file), 'utf8')).trim()
        if (eff === 'maf') assert.match(data, /^##maf/m)
        else assert.ok(data.split('\n')[0].split('\t').length >= 12)
        await invoke('open-job', job.id, 'export-' + eff)
        assert.equal(seen.at(-1), side)
      }
      return { job, stats }
    }
    await invoke('task-preferences-save', {
      outputFormat: 'maf',
      outputDirectory: results,
      tier: 'Medium',
      load: 'preload',
    })
    const result = []
    for (const [tier, format, folder, load] of [
      ['Lite', 'general', results],
      ['Medium', null, null],
      ['High', 'general', results],
      ['Max', 'paf', override, 'low'],
      ['Auto', 'general', results],
    ]) {
      const { stats, job } = await launch(tier, format, folder, load)
      result.push({ tier, selected: stats.search_mode, format: job.outputFormat })
    }
    assert.deepEqual(
      result.map((x) => x.format),
      ['general', 'maf', 'general', 'paf', 'general']
    )
    console.log(
      JSON.stringify({
        language: seen[0][1],
        results: result,
        checked: 'packaged main process and real Linux worker, native dialog simulated',
      })
    )
  } finally {
    await fs.rm(root, { recursive: true, force: true })
  }
}
check().catch((e) => {
  console.error(e)
  process.exitCode = 1
})

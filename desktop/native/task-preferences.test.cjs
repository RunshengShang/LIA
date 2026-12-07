'use strict'
const assert = require('node:assert/strict')
const { test } = require('node:test')
const Module = require('node:module')
const { EventEmitter } = require('node:events')
const os = require('node:os')
const fs = require('node:fs/promises')
const path = require('node:path')
const prefs = require('../task-preferences.cjs')

test('application opens clean profiles in English, preserves existing languages, saves valid preferences and snapshots defaults', async (t) => {
  const home = await fs.mkdtemp(path.join(os.tmpdir(), 'lia-prefs-'))
  t.after(() => fs.rm(home, { recursive: true, force: true }))
  const config = path.join(home, 'conversations.log'),
    selected = path.join(home, 'Chosen folder 测试')
  await fs.mkdir(selected)
  const routes = new Map()
  let window
  class FakeWindow extends EventEmitter {
    constructor() {
      super()
      window = this
      this.webContents = Object.assign(new EventEmitter(), {
        mainFrame: {},
        send() {},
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
    loadFile(_file, options) {
      this.language = options.query.language
    }
  }
  const state = {
    whenReady: () => Promise.resolve(),
    requestSingleInstanceLock: () => true,
    getPath: () => home,
    exit(code) {
      throw Error('unexpected exit ' + code)
    },
  }
  const entry = require.resolve('../main.cjs')
  const before = Module._load
  const start = async () => {
    const app = Object.assign(new EventEmitter(), state)
    window = null
    delete require.cache[entry]
    Module._load = function (name, ...args) {
      if (name === 'electron')
        return {
          app,
          BrowserWindow: FakeWindow,
          dialog: { showOpenDialog: async () => ({ canceled: false, filePaths: [selected] }) },
          ipcMain: { on() {}, handle: (name, fn) => routes.set(name, fn) },
          shell: {},
        }
      return before.call(this, name, ...args)
    }
    try {
      require(entry)
    } finally {
      Module._load = before
    }
    for (let i = 0; i < 80 && !window; i++) await new Promise((r) => setTimeout(r, 15))
    assert.ok(window)
  }
  await start()
  assert.equal(window.language, 'en')
  assert.equal(require('../ui/locale.js').languages[0], 'en')
  const call = (name, ...args) =>
    routes.get(name)(
      { sender: window.webContents, senderFrame: window.webContents.mainFrame },
      ...args
    )
  const settings = {
    operation: 'align',
    cpus: [0],
    tier: 'Medium',
    load: 'low',
    destination: 'local',
  }
  const values = { outputDirectory: selected, outputFormat: 'paf', tier: 'Medium', load: 'low' }
  assert.equal(await call('output-directory-pick', ''), selected)
  assert.deepEqual(await call('task-preferences-save', values), values)
  await assert.rejects(
    call('task-preferences-save', { ...values, outputDirectory: '../wrong' }),
    /settings.outputDirectoryInvalid/
  )
  await assert.rejects(
    call('task-preferences-save', { ...values, outputDirectory: path.join(home, 'missing') }),
    /settings.outputDirectoryInvalid/
  )
  const session = await call('new-session', settings)
  assert.equal(session.settings.outputDirectory, selected)
  assert.equal(session.settings.outputFormat, 'paf')
  await call('session-settings', session.id, { ...session.settings, outputFormat: 'maf' })
  await call('set-interface-language', 'zh-CN')
  const saved = JSON.parse(await fs.readFile(config, 'utf8'))
  assert.deepEqual(saved.taskPreferences, values)
  assert.equal(saved.sessions[session.id].settings.outputFormat, 'maf')
  assert.equal(saved.language, 'zh-CN')
  await start()
  assert.equal(window.language, 'zh-CN')
  const reboot = await call('bootstrap')
  assert.deepEqual(reboot.taskPreferences, values)
  assert.equal(reboot.sessions[session.id].settings.outputFormat, 'maf')
  const next = await call('new-session', settings)
  assert.equal(next.settings.outputFormat, 'paf')
})

test('reserve output creates distinct private job folders in selected root, without altering existing files', async (t) => {
  const root = await fs.mkdtemp(path.join(os.tmpdir(), 'lia-output-'))
  t.after(() => fs.rm(root, { recursive: true, force: true }))
  const keep = path.join(root, 'keep.maf')
  await fs.writeFile(keep, 'unchanged')
  const a = await prefs.reserveDirectory(root, root),
    b = await prefs.reserveDirectory('', root)
  assert.equal(path.dirname(a), root)
  assert.equal(path.dirname(b), root)
  assert.notEqual(a, b)
  assert.equal(await fs.readFile(keep, 'utf8'), 'unchanged')
  await assert.rejects(prefs.reserveDirectory(keep, root), /settings.outputDirectoryInvalid/)
})

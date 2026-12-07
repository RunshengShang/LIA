'use strict'
const assert = require('node:assert/strict')
const test = require('node:test')
const Module = require('node:module')
const { EventEmitter } = require('node:events')
const fs = require('node:fs/promises')
const os = require('node:os')
const path = require('node:path')

test('history IPC persists rename/pin/delete, protects active work, and keeps result files', async (t) => {
  const home = await fs.mkdtemp(path.join(os.tmpdir(), 'lia-history-'))
  t.after(() => fs.rm(home, { recursive: true, force: true }))
  const file = path.join(home, 'conversations.log'),
    output = path.join(home, 'result.maf')
  await fs.writeFile(output, 'test data')
  const ids = ['old', 'other', 'inside']
  const sessions = Object.fromEntries(
    ids.map((id, i) => [
      id,
      {
        id,
        title: id,
        titleNumber: null,
        updated: i + 1,
        files: {},
        jobs: [
          {
            id: id + '-job',
            operation: 'align',
            state: 'done',
            cpus: [0],
            query: { path: output },
            target: { path: output },
            output,
          },
        ],
        ...(id === 'inside' ? { batchId: 'queue' } : {}),
      },
    ])
  )
  sessions.keptDraft = {
    id: 'keptDraft',
    title: 'Renamed draft',
    titleNumber: null,
    updated: 6,
    files: {},
    jobs: [],
    customTitle: true,
  }
  const batch = {
    id: 'queue',
    label: '/inputs/example',
    created: 4,
    state: 'finished',
    counts: { running: 0, done: 1, failed: 0, cancelled: 0 },
    total: 1,
    items: {},
    plan: { settings: { tier: 'Medium' } },
  }
  await fs.writeFile(file, JSON.stringify({ sessions, batches: { queue: batch } }))
  const routes = new Map(),
    events = []
  const app = Object.assign(new EventEmitter(), {
    whenReady: () => Promise.resolve(),
    requestSingleInstanceLock: () => true,
    getPath: () => home,
    quit() {},
    exit(code) {
      throw Error('Unexpected app exit ' + code)
    },
  })
  let window
  class FakeWindow extends EventEmitter {
    constructor() {
      super()
      window = this
      this.webContents = Object.assign(new EventEmitter(), {
        send: (name, payload) => events.push([name, payload]),
        mainFrame: {},
        setWindowOpenHandler() {},
      })
    }
    removeMenu() {}
    isDestroyed() {
      return false
    }
    on() {
      return super.on(...arguments)
    }
    loadFile() {}
  }
  const original = Module._load
  Module._load = function (name, ...args) {
    if (name === 'electron')
      return {
        app,
        BrowserWindow: FakeWindow,
        dialog: {
          showErrorBox: (_, msg) => {
            throw Error(msg)
          },
        },
        ipcMain: { on() {}, handle: (name, fn) => routes.set(name, fn) },
        shell: {},
      }
    return original.call(this, name, ...args)
  }
  try {
    require('../main.cjs')
  } finally {
    Module._load = original
  }
  for (let i = 0; i < 100 && !window; i++) await new Promise((r) => setTimeout(r, 20))
  assert.ok(window)
  const call = (name, ...args) =>
    routes.get(name)(
      { sender: window.webContents, senderFrame: window.webContents.mainFrame },
      ...args
    )
  const saved = async () => JSON.parse(await fs.readFile(file, 'utf8'))
  const renamed = await call('session-title', 'old', '  First\nproject  ', 'session')
  assert.equal(renamed.title, 'First project')
  assert.equal(renamed.titleNumber, null)
  const afterRename = await saved()
  assert.equal(afterRename.sessions.old.customTitle, true)
  assert.equal(afterRename.sessions.keptDraft.title, 'Renamed draft')
  await assert.rejects(call('session-title', 'old', '   '))
  assert.equal((await saved()).sessions.old.title, 'First project')
  assert.deepEqual(await call('session-title', 'queue', 'Queue in review', 'batch'), {
    title: 'Queue in review',
  })
  const savedQueue = (await saved()).batches.queue
  assert.equal(savedQueue.title, 'Queue in review')
  assert.equal(savedQueue.label, '/inputs/example')
  const batchUpdate = events.findLast(([name]) => name === 'batch-changed')[1]
  assert.equal(batchUpdate.title, 'Queue in review')
  assert.equal(batchUpdate.label, '/inputs/example')
  await call('history-pin', 'session', 'old', true)
  assert.ok((await saved()).sessions.old.pinnedAt > 0)
  await call('history-pin', 'session', 'old', false)
  assert.equal((await saved()).sessions.old.pinnedAt, null)
  await assert.rejects(call('history-delete', 'session', 'inside'), /stopBeforeDeleting/)
  const removed = await call('history-delete', 'session', 'old')
  assert.deepEqual(removed, { sessionIds: ['old'], batchId: null })
  assert.equal((await saved()).sessions.old, undefined)
  await call('history-pin', 'batch', 'queue', true)
  assert.ok((await saved()).batches.queue.pinnedAt > 0)
  assert.deepEqual(await call('history-delete', 'batch', 'queue'), {
    sessionIds: ['inside'],
    batchId: 'queue',
  })
  const state = await saved()
  assert.deepEqual(Object.keys(state.sessions), ['other', 'keptDraft'])
  assert.deepEqual(state.batches, {})
  assert.equal(await fs.readFile(output, 'utf8'), 'test data')
  assert.deepEqual(events.at(-1)[1].removed.sessionIds, ['inside'])
})

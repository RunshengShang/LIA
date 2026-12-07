'use strict'
const { test } = require('node:test')
const assert = require('node:assert/strict')
const fs = require('node:fs/promises')
const os = require('node:os')
const path = require('node:path')
const { pairWeight, pairTiming, watchRunTiming } = require('./job-timing.cjs')
test('weights unequal lengths using current completed-pair measurements, without dividing by threads', () => {
  const calls = [],
    accept = pairTiming((p) => calls.push(p))
  const short = pairWeight(500, 500),
    long = pairWeight(500, 10000)
  accept('LIA_ETA1 PLAN 2 1 ' + (short + long))
  accept('LIA_ETA1 PAIR 0 ' + short + ' 2')
  assert.equal(calls[1].done, 1)
  assert.ok(Math.abs(calls[1].remaining - (2 * long) / short) < 1e-9)
  accept('LIA_ETA1 PAIR 0 ' + short + ' 2')
  assert.equal(calls.length, 2)
  accept('LIA_ETA1 PAIR 1 ' + long + ' 8')
  assert.deepEqual(calls.at(-1), { phase: 'finalizing', done: 2, total: 2, remaining: null })
})
test('handles independently parallel pairs, malformed events and an exact single pair', () => {
  const updates = [],
    accept = pairTiming((p) => updates.push(p))
  accept('LIA_ETA1 PLAN 4 2 400')
  accept('LIA_ETA1 PAIR 0 100 50')
  assert.equal(updates.at(-1).remaining, 75)
  accept('LIA_ETA1 PAIR 1 1e400 50')
  assert.equal(updates.length, 2)
  const single = pairTiming((p) => updates.push(p))
  single('LIA_ETA1 PLAN 1 1 200')
  assert.equal(updates.at(-1).remaining, undefined)
  single('LIA_ETA1 PAIR 0 200 20')
  assert.equal(updates.at(-1).remaining, null)
  assert.equal(updates.at(-1).phase, 'finalizing')
})
test('reads complete incremental log lines and ignores unrelated diagnostics', async () => {
  const root = await fs.mkdtemp(path.join(os.tmpdir(), 'lia-eta-test-'))
  const log = path.join(root, 'kernel.log')
  const updates = []
  const stop = watchRunTiming(log, (p) => updates.push(p))
  try {
    await fs.writeFile(log, 'hello\nLIA_ETA1 PLAN 2 1 300\nLIA_ETA1 P')
    await new Promise((r) => setTimeout(r, 510))
    assert.equal(updates.length, 1)
    await fs.appendFile(log, 'AIR 0 100 3\n')
    await stop()
    assert.equal(updates.length, 2)
    assert.equal(updates[1].remaining, 6)
  } finally {
    await fs.rm(root, { recursive: true, force: true })
  }
})

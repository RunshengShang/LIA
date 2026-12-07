'use strict'
const fs = require('node:fs/promises')

function pairWeight(a, b) {
  const shorter = Math.min(a, b)
  return a + b + shorter * Math.log2(2 + shorter)
}

// The plan's parallel slots are independent pairs, not the worker threads
// within a pair. Measure time from the current run only.
function pairTiming(update) {
  let plan = null,
    doneWeight = 0,
    seconds = 0
  const seen = new Set()
  return (line) => {
    const m = /^LIA_ETA1 (PLAN|PAIR) ([\deE+.-]+) ([\deE+.-]+) ([\deE+.-]+)$/.exec(line.trim())
    if (!m) return
    const [, kind, a, b, c] = m,
      x = Number(a),
      y = Number(b),
      z = Number(c)
    if (![x, y, z].every(Number.isFinite) || !Number.isSafeInteger(x) || z < 0) return
    if (kind === 'PLAN') {
      if (plan || x < 1 || !Number.isSafeInteger(y) || y < 1 || y > x || z <= 0) return
      plan = { total: x, slots: y, totalWeight: z }
      return update({ phase: 'running', done: 0, total: x })
    }
    if (!plan || x < 0 || x >= plan.total || y <= 0 || seen.has(x)) return
    if (doneWeight + y > plan.totalWeight * 1.00001) return
    seen.add(x)
    doneWeight += y
    seconds += z
    const countLeft = plan.total - seen.size
    const phase = countLeft === 0 ? 'finalizing' : 'running'
    const remaining =
      seconds >= 0.1 && countLeft > 0
        ? (seconds * Math.max(0, plan.totalWeight - doneWeight)) /
          doneWeight /
          Math.min(plan.slots, countLeft)
        : null
    update({ phase, done: seen.size, total: plan.total, remaining })
  }
}

// Poll only unread bytes, not the entire log. ETA telemetry never holds up a
// run or changes its result; older/imported kernels may emit no events.
function watchRunTiming(log, update) {
  let offset = 0,
    fragment = '',
    polling = null,
    stopped = false
  const accept = pairTiming(update)
  async function read() {
    let file
    try {
      file = await fs.open(log, 'r')
      const buffer = Buffer.allocUnsafe(32768)
      for (let i = 0; i < 8 && !stopped; i++) {
        const { bytesRead } = await file.read(buffer, 0, buffer.length, offset)
        if (!bytesRead) break
        offset += bytesRead
        const lines = (fragment + buffer.toString('ascii', 0, bytesRead)).split('\n')
        fragment = lines.pop()
        if (fragment.length > 1024) fragment = '\0'
        for (const line of lines) accept(line)
        if (bytesRead < buffer.length) break
      }
    } catch {
    } finally {
      await file?.close().catch(() => {})
    }
  }
  const timer = setInterval(() => {
    if (!polling)
      polling = read().finally(() => {
        polling = null
      })
  }, 400)
  timer.unref()
  return async () => {
    clearInterval(timer)
    await polling
    await read()
    stopped = true
  }
}
module.exports = { pairWeight, pairTiming, watchRunTiming }

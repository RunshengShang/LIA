const { randomUUID } = require('node:crypto')
const { pair, parameters, takeNext } = require('./batch-schedule.cjs')

function summary(batch) {
  return {
    id: batch.id,
    label: batch.label,
    title: batch.title,
    mode: batch.mode,
    state: batch.state,
    total: batch.total,
    counts: batch.counts,
    created: batch.created,
    pinnedAt: batch.pinnedAt,
    destination: batch.destination,
    threads: batch.threads,
    concurrency: batch.concurrency,
    tier: batch.plan.settings.tier,
    pool: batch.pool,
    strategy: batch.strategy,
  }
}

function permutation(order, total) {
  const entries = Object.entries(order || {}).map(([key, value]) => [Number(key), value])
  const positions = new Set(entries.map(([index]) => index))
  const targets = new Set(entries.map(([, target]) => target))
  if (
    targets.size !== entries.length ||
    entries.some(
      ([index, target]) =>
        !Number.isInteger(index) || index < 0 || index >= total || !positions.has(target)
    )
  )
    throw new Error('任务顺序无效，请重新生成队列。')
  return Object.fromEntries(entries)
}

class BatchQueue {
  constructor(records, { save, notify, startPair, cancelPair, cleanup }) {
    this.records = records
    this.save = save
    this.notify = notify
    this.startPair = startPair
    this.cancelPair = cancelPair
    this.cleanup = cleanup
    this.active = null
    this.records.batches ??= {}
    for (const batch of Object.values(this.records.batches)) {
      if (!['running', 'paused', 'stopping'].includes(batch.state)) continue
      batch.state = 'interrupted'
      for (const item of Object.values(batch.items)) {
        if (item.state === 'running') {
          item.state = 'failed'
          item.error = '应用退出时任务仍在运行。'
          batch.counts.failed++
        }
      }
      batch.counts.running = 0
    }
  }

  list() {
    return Object.values(this.records.batches)
      .map(summary)
      .sort((a, b) => b.created - a.created)
  }

  page(id, offset = 0) {
    const batch = this.records.batches[id]
    if (!batch) throw new Error('找不到批量任务。')
    const first = Math.max(
      0,
      Math.min(Math.trunc(Number(offset) || 0), Math.max(0, batch.total - 1))
    )
    const items = Array.from({ length: Math.min(12, batch.total - first) }, (_, row) => {
      const position = first + row
      const [query, target] = pair(batch.plan, position)
      return {
        position,
        query: query.label,
        target: target.label,
        state: ['cancelled', 'stopping'].includes(batch.state) ? 'cancelled' : 'queued',
        parameters: parameters(batch.plan, position),
        ...batch.items[position],
      }
    })
    return { ...summary(batch), items, offset: first }
  }

  publish(batch) {
    this.notify(summary(batch))
  }

  async start({ label, plan, schedule, pool, connection, localIds }) {
    if (this.active) throw new Error('已有一批任务正在调度。')
    const { total, limit, strategy } = schedule
    const batch = {
      id: randomUUID(),
      label,
      mode: plan.mode,
      total,
      state: 'running',
      created: Date.now(),
      destination: connection ? connection.topology.hostname : '本机',
      concurrency: limit,
      pool: { cores: schedule.cores, threads: schedule.threads },
      strategy,
      items: {},
      counts: { running: 0, done: 0, failed: 0, cancelled: 0 },
      plan,
    }
    const run = {
      batch,
      pool,
      connection,
      localIds,
      pending: schedule.pending,
      used: new Set(),
      tasks: new Map(),
      inputs: new AbortController(),
      reservedCpuIds: new Set(pool.flatMap((core) => core.siblings)),
    }
    this.active = run
    this.records.batches[batch.id] = batch
    try {
      await this.save()
    } catch (error) {
      this.active = null
      delete this.records.batches[batch.id]
      throw error
    }
    this.publish(batch)
    run.finished = this.work(run)
      .catch((error) => {
        run.error = error
      })
      .then(async () => {
        if (batch.state === 'stopping') {
          batch.state = 'cancelled'
          batch.counts.cancelled += run.pending.length
        } else if (run.error) batch.state = 'interrupted'
        else batch.state = 'finished'
        await this.cleanup(run)
        this.active = null
        this.publish(batch)
        await this.save()
      })
    run.finished.catch(() => {})
    return this.page(batch.id)
  }

  async work(run) {
    const { batch } = run
    while (run.pending.length || run.tasks.size) {
      while (!run.error && batch.state === 'running' && run.tasks.size < batch.concurrency) {
        const next = takeNext(run.pending, batch.plan, run.pool, run.used, batch.strategy)
        if (!next) break
        for (const core of next.cores) run.used.add(core)
        const task = this.runPair(run, next)
          .catch((error) => {
            run.error = error
          })
          .finally(() => {
            for (const core of next.cores) run.used.delete(core)
            run.tasks.delete(next.position)
            run.wake?.()
          })
        run.tasks.set(next.position, task)
      }
      if (!run.tasks.size && (run.error || batch.state === 'stopping' || !run.pending.length))
        return
      await new Promise((resolve) => {
        run.wake = resolve
      })
      run.wake = null
    }
  }

  async runPair(run, { position, cpus }) {
    const { batch } = run
    const request = parameters(batch.plan, position)
    const item = { state: 'running', sessionId: randomUUID(), cpus, started: Date.now() }
    batch.items[position] = item
    batch.counts.running++
    this.publish(batch)
    try {
      const outcome = await this.startPair(
        run,
        pair(batch.plan, position),
        request,
        cpus,
        item.sessionId
      )
      Object.assign(item, outcome)
    } catch (error) {
      item.state = batch.state === 'stopping' ? 'cancelled' : 'failed'
      item.error = error.message
    }
    batch.counts.running--
    batch.counts[item.state]++
    this.publish(batch)
    await this.save()
  }

  control(id, action) {
    const run = this.active
    if (!run || run.batch.id !== id) return null
    const { batch } = run
    if (action === 'pause' && batch.state === 'running') batch.state = 'paused'
    else if (action === 'resume' && batch.state === 'paused') batch.state = 'running'
    else if (action === 'cancel' && ['running', 'paused'].includes(batch.state)) {
      batch.state = 'stopping'
      run.inputs.abort()
      for (const item of Object.values(batch.items))
        if (item.state === 'running') this.cancelPair(item.sessionId)
    } else return summary(batch)
    run.wake?.()
    this.publish(batch)
    return summary(batch)
  }
}

module.exports = { BatchQueue, permutation }

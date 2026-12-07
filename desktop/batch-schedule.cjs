const { pairAt, pairCount } = require('./utilities.cjs')

const tiers = ['Lite', 'Medium', 'High', 'Max']
const tierWeight = { Lite: 1, Medium: 2, High: 4, Max: 6 }

function jobParameters(value, windows) {
  const { tier, load, cores, perCore } = value || {}
  if (
    !tiers.includes(tier) ||
    !['preload', 'low'].includes(load) ||
    !Number.isInteger(cores) ||
    cores < 1 ||
    ![1, 2].includes(perCore) ||
    cores * perCore > 64
  )
    throw new Error('每项须选档位、核心数和每核线程数。')
  return { tier, load, cores, perCore }
}

function cpuPool(topology, chosen) {
  const selected = new Set(chosen)
  const actual = new Set(topology.cores.flatMap((core) => core.threads.map((thread) => thread.id)))
  if (!selected.size || selected.size !== chosen.length || chosen.some((id) => !actual.has(id)))
    throw new Error('CPU 选择已变化，请刷新后重新选择。')
  return topology.cores
    .map((core, index) => ({
      index,
      group: core.group ?? 0,
      siblings: core.threads.map((thread) => thread.id),
      ids: core.threads.filter((thread) => selected.has(thread.id)).map((thread) => thread.id),
    }))
    .filter((core) => core.ids.length)
}

function pair(plan, position) {
  return pairAt(plan.files.length, plan.mode, plan.order[position] ?? position).map(
    (i) => plan.files[i]
  )
}

function parameters(plan, position) {
  return plan.overrides?.[plan.order[position] ?? position] || plan.defaults
}

function allocate(pool, request, used) {
  const groups = new Map()
  for (const core of pool) {
    if (used.has(core.index) || core.ids.length < request.perCore) continue
    if (!groups.has(core.group)) groups.set(core.group, [])
    groups.get(core.group).push(core)
  }
  const candidates = [...groups.values()]
    .filter((group) => group.length >= request.cores)
    .sort((a, b) => a.length - b.length)[0]
  if (!candidates) return null
  // Give single-threaded jobs the cores with the fewest selected siblings first.
  const cores = candidates
    .sort((a, b) => a.ids.length - b.ids.length || a.index - b.index)
    .slice(0, request.cores)
  return {
    cores: cores.map((core) => core.index),
    cpus: cores.flatMap((core) => core.ids.slice(0, request.perCore)),
  }
}

function weight(plan, position) {
  const [query, target] = pair(plan, position)
  const task = parameters(plan, position)
  const smaller = Math.min(query.size, target.size)
  return (
    ((query.size + target.size + smaller * Math.log2(2 + smaller)) * tierWeight[task.tier]) /
    Math.sqrt(task.cores * task.perCore)
  )
}

function calculate(plan, pool, requestedLimit, strategy) {
  if (requestedLimit != null && (!Number.isInteger(requestedLimit) || requestedLimit < 1))
    throw new Error('并发上限应为正整数。')
  if (!['auto', 'listed'].includes(strategy)) throw new Error('调度顺序无效。')
  const total = pairCount(plan.files.length, plan.mode)
  const limit = Math.min(pool.length, total, requestedLimit ?? pool.length)
  const pending = Array.from({ length: total }, (_, index) => index)
  const checked = new Set()
  for (const position of pending) {
    const task = parameters(plan, position)
    const key = task.cores + ':' + task.perCore
    if (checked.has(key)) continue
    if (!allocate(pool, task, new Set())) {
      const [query, target] = pair(plan, position)
      throw new Error(
        query.name +
          ' × ' +
          target.name +
          ' 需要 ' +
          task.cores +
          ' 核 × ' +
          task.perCore +
          ' 线程，所选 CPU 中没有足够的可用核心。'
      )
    }
    checked.add(key)
  }
  if (strategy === 'auto') {
    const weights = pending.map((position) => weight(plan, position))
    pending.sort((a, b) => weights[b] - weights[a] || a - b)
  }
  const preview = pending.slice()
  const waves = []
  for (let wave = 0; wave < 4 && preview.length; wave++) {
    const used = new Set(),
      entries = []
    for (let slot = 0; slot < limit; slot++) {
      const next = takeNext(preview, plan, pool, used, strategy)
      if (!next) break
      for (const index of next.cores) used.add(index)
      const [query, target] = pair(plan, next.position)
      entries.push({
        position: next.position,
        query: query.label,
        target: target.label,
        ...parameters(plan, next.position),
        cpus: next.cpus,
      })
    }
    waves.push(entries)
  }
  return {
    total,
    limit,
    pending,
    waves,
    strategy,
    cores: pool.length,
    threads: pool.reduce((sum, core) => sum + core.ids.length, 0),
  }
}

function takeNext(pending, plan, pool, used, strategy) {
  // Skip jobs that cannot fit the currently free cores. Memoize unfit shapes for this pass.
  const blocked = new Set()
  for (let index = 0; index < pending.length; index++) {
    const position = pending[index]
    const task = parameters(plan, position)
    const shape = task.cores + ':' + task.perCore
    if (blocked.has(shape)) continue
    const allocation = allocate(pool, task, used)
    if (allocation) {
      pending.splice(index, 1)
      return { position, ...allocation }
    }
    if (strategy === 'listed') break
    blocked.add(shape)
  }
  return null
}

module.exports = { jobParameters, cpuPool, pair, parameters, calculate, takeNext }

'use strict'
const fs = require('node:fs/promises')
const path = require('node:path')
const engine = require('./engine.cjs')
const { runKentProjectionJob } = require('./ucsc-projection-job.cjs')
const { compressed, stageLocalFasta } = require('./utilities.cjs')
const s93 = require('./downstream-s93.cjs')

async function runLocal(job, selected, controller, update = () => {}) {
  const inputs = [job.query, job.target]
  const withPayload = { ...job, payload: selected.payload }
  const run = async (ready) => {
    update({ phase: 'running' })
    if (selected.kind === 'r261-s93') return s93.run(ready, selected.payload, controller)
    const task = (j) =>
      selected.kind === 'ucsc-kent'
        ? runKentProjectionJob(j, selected.payload.kent, controller)
        : engine.runJob(j, controller, update)
    if (ready.operation === 'align') {
      await task(ready)
      controller.signal.throwIfAborted()
      update({ phase: 'finalizing' })
      await fs
        .writeFile(
          path.join(ready.output, 'search.json'),
          JSON.stringify({ search_mode: ready.tier }) + '\n',
          { flag: 'wx' }
        )
        .catch((error) => {
          if (error.code !== 'EEXIST') throw error
        })
      return
    }
    if (!s93.maf.test(ready.raw)) return task(ready)
    const tmp = await fs.mkdtemp(path.join(job.root, 'maf-stage-'))
    try {
      const raw = path.join(tmp, 'general')
      await s93.stageMaf(ready.raw, ready.query.path, ready.target.path, raw, controller.signal)
      return await task({ ...ready, raw })
    } finally {
      await fs.rm(tmp, { recursive: true, force: true }).catch(() => {})
    }
  }
  if (!inputs.some((file) => compressed(file.path))) return run(withPayload)
  const stage = await fs.mkdtemp(path.join(job.root, 'inputs-'))
  try {
    const [query, target] = await Promise.allSettled(
      inputs.map(async (file, index) => ({
        ...file,
        path: await stageLocalFasta(file.path, path.join(stage, index + '.fa'), controller.signal),
      }))
    )
    if (query.status === 'rejected') throw query.reason
    if (target.status === 'rejected') throw target.reason
    return await run({ ...withPayload, query: query.value, target: target.value })
  } finally {
    await fs.rm(stage, { recursive: true, force: true }).catch(() => {})
  }
}
const emptyFastaLine =
  '输入中有只有标题、没有序列的 FASTA 记录。请补齐或去除空记录，再运行失败的配对。'
function failureReason(job) {
  return job?.state === 'failed' && job.errorLine === emptyFastaLine ? 'empty_fasta' : null
}
function failureSummary(tail) {
  const lines = String(tail)
    .slice(-8192)
    .split(/\r?\n/)
    .map((s) => s.trim())
    .filter((s) => s && !s.startsWith('LIA_ETA1 '))
  if (lines.some((s) => /^lia-native:\s*Empty FASTA record:/i.test(s))) return emptyFastaLine
  const known = lines.findLast(
    (s) =>
      s.length <= 300 &&
      !/^R261 exited with\b|^Incomplete batch retained\b/i.test(s) &&
      /\berror\b|\bfailed\b|\bcannot\b|\binvalid\b|\bexception\b|错误|失败/i.test(s)
  )
  if (known) return known
  if (lines.some((s) => /^R261 exited with\b|^lia-native:/i.test(s)))
    return 'LIA 内核执行失败，请查看运行日志。'
  const last = lines.at(-1)
  return last?.length <= 300 ? last : undefined
}
module.exports = { runLocal, failureSummary, failureReason }

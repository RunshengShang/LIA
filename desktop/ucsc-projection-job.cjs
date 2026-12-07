'use strict'
// Adapter for an independently validated, local Kent runtime. No system PATH
// lookup, downloaded script, or path supplied by the renderer is used.
const fs = require('node:fs/promises')
const path = require('node:path')
const { validateParameters, runWorkflow, METHODS } = require('./ucsc-best-chain.cjs')
async function runKentProjectionJob(job, runtime, controller) {
  const { signal } = controller
  signal.throwIfAborted()
  if (job.operation !== 'normalize' || !METHODS.includes(job.projection))
    throw new Error('UCSC best-chain is available only for normalization.')
  const parameters = validateParameters(job.projectionParameters)
  const query = job.query?.path,
    target = job.target?.path
  if (
    ![job.root, job.output, job.log, job.raw, query, target].every(
      (x) => typeof x === 'string' && path.isAbsolute(x)
    ) ||
    path.dirname(job.output) !== job.root ||
    path.dirname(job.log) !== job.root ||
    job.output === job.log ||
    job.raw === job.output
  )
    throw new Error('Invalid UCSC best-chain job paths.')
  const cpus = job.cpus
  if (
    !Array.isArray(cpus) ||
    !cpus.length ||
    cpus.length > 64 ||
    new Set(cpus).size !== cpus.length ||
    cpus.some((n) => !Number.isSafeInteger(n) || n < 0 || n > 1048575)
  )
    throw new Error('Invalid Linux CPU selection.')
  if (process.platform !== 'linux' || process.arch !== 'x64')
    throw new Error('UCSC best-chain needs a tested Linux x86-64 runtime.')
  const stage = await fs.mkdtemp(path.join(job.root, '.lia-ucsc-'))
  try {
    const log = await fs.open(job.log, 'a')
    try {
      const { out, metadata } = await runWorkflow(
        {
          method: job.projection,
          parameters,
          version: runtime.version,
          converter: runtime.converter,
          tools: runtime.tools,
          query,
          target,
          raw: job.raw,
          stage,
        },
        { signal, logFd: log.fd, linuxAffinity: cpus }
      )
      signal.throwIfAborted()
      await fs.mkdir(job.output)
      try {
        signal.throwIfAborted()
        await fs.rename(out, job.output)
      } catch (error) {
        await fs.rmdir(job.output).catch(() => {})
        throw error
      }
      return metadata
    } finally {
      await log.close()
    }
  } finally {
    await fs.rm(stage, { recursive: true, force: true })
  }
}
module.exports = { runKentProjectionJob }

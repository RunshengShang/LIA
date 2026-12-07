'use strict'
const path = require('node:path')
const { id, legacyId } = require('./downstream-s93.cjs')
const native = Object.freeze(['primary.maf', 'primary-edges.tsv', 'projection.json'])
const adaptive = Object.freeze([...native, 'primary.chain', 'selection.json'])
const raw = Object.freeze(['pairs.tsv'])
const kentEmpty = Object.freeze(['ucsc-chain.json', 'target.chrom.sizes', 'query.chrom.sizes'])
const kentFull = Object.freeze(['best.chain', 'best.net', ...kentEmpty])
function projectionResult(job) {
  if (job.operation !== 'normalize') return { artifacts: raw, comparison: 'raw', data: 'pairs.tsv' }
  if (job.projectionEngineId !== 'ucsc-rbest')
    return {
      artifacts: [id, legacyId].includes(job.projectionEngineId) ? adaptive : native,
      comparison: 'projection',
      data: 'primary-edges.tsv',
      report: 'projection.json',
    }
  if (job.projectionResultState === 'complete')
    return { artifacts: kentFull, comparison: 'external', data: 'best.chain' }
  return { artifacts: kentEmpty, comparison: null, data: null }
}
function comparisonOutput(job) {
  const plan = projectionResult(job)
  if (!plan.comparison)
    throw new Error('这次 UCSC 归一化没有可加载的配对链。请打开结果目录查看状态和参数。')
  return {
    kind: plan.comparison,
    file: plan.comparison === 'raw' ? job.output : path.join(job.output, plan.data),
    ...(plan.report ? { report: path.join(job.output, plan.report) } : {}),
  }
}
function artifactPath(job, name) {
  if (!projectionResult(job).artifacts.includes(name)) throw new Error('此结果不包含该文件。')
  return path.join(job.output, name)
}
module.exports = { projectionResult, comparisonOutput, artifactPath }

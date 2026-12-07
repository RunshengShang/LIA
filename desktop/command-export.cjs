'use strict'
const path = require('node:path')
function argsFor(job, output) {
  const args = [
    '--operation',
    job.operation,
    '--query',
    job.query.path,
    '--target',
    job.target.path,
    '--output',
    output,
    '--tier',
    job.tier,
    '--load',
    job.load,
    '--projection',
    job.projection,
    '--cpus',
    job.cpus.join(','),
    '--engineId',
    job.engineId || 'bundled',
  ]
  if (job.raw) args.push('--raw', job.raw)
  if (job.operation === 'align' && job.outputFormat) args.push('--outputFormat', job.outputFormat)
  if (job.operation === 'normalize' && job.projectionEngineId)
    args.push('--projectionEngineId', job.projectionEngineId)
  if (job.operation === 'normalize' && job.projectionEngineVersion)
    args.push('--projectionEngineVersion', job.projectionEngineVersion)
  return args
}
function posix(s) {
  return "'" + String(s).replaceAll("'", "'\\''") + "'"
}
function linuxScript(job, destination, electron, appDir, registry) {
  const argv = [electron, path.join(appDir, 'linux-rerun.cjs'), ...argsFor(job, destination)]
  if (
    job.operation === 'normalize' &&
    job.projectionEngineId &&
    job.projectionEngineId !== 'lia-builtin' &&
    registry
  )
    argv.push('--projectionRegistry', registry)
  return (
    '#!/bin/sh\n# Run with sh. A new output directory preserves the original result.\n' +
    'export ELECTRON_RUN_AS_NODE=1\nexec ' +
    argv.map(posix).join(' ') +
    '\n'
  )
}
module.exports = { argsFor, linuxScript, posix }

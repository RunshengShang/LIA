'use strict'
const fs = require('node:fs/promises')
const path = require('node:path')
const engine = require('./engine.cjs')
const registry = require('./registry.cjs')
const projections = require('./projection-registry.cjs')
const linux = require('./linux-engine.cjs')
const { runLocal } = require('./local-job.cjs')
const allowed = new Set([
  'operation',
  'query',
  'target',
  'output',
  'tier',
  'load',
  'projection',
  'cpus',
  'engineId',
  'raw',
  'projectionEngineId',
  'projectionEngineVersion',
  'projectionRegistry',
  'outputFormat',
])

function parse(argv) {
  if (argv.length % 2) throw new Error('Every option requires a value.')
  const spec = Object.create(null)
  for (let i = 0; i < argv.length; i += 2) {
    const key = argv[i].slice(2)
    if (!argv[i].startsWith('--') || !allowed.has(key) || Object.hasOwn(spec, key))
      throw new Error('Unknown or repeated option.')
    spec[key] = argv[i + 1]
  }
  if (!spec.cpus || !/^\d+(?:,\d+)*$/.test(spec.cpus))
    throw new Error('Specify comma-separated logical CPUs.')
  if (!spec.output || !path.isAbsolute(spec.output))
    throw new Error('Specify a new absolute output directory.')
  spec.cpus = spec.cpus.split(',').map(Number)
  return spec
}

async function main(argv) {
  if (!((process.platform === 'linux' && process.arch === 'x64') ||
    (process.platform === 'darwin' && ['arm64', 'x64'].includes(process.arch))))
    throw new Error('This rerun script requires Linux x86-64 or macOS.')
  const spec = parse(argv)
  if ((spec.engineId || 'bundled') !== 'bundled')
    throw new Error('This script uses the bundled LIA 1.0.0.')
  if (spec.projectionRegistry && !path.isAbsolute(spec.projectionRegistry))
    throw new Error('Invalid projection registry directory.')
  const selected =
    spec.operation === 'normalize'
      ? await projections.select(spec.projectionRegistry, spec, linux)
      : await registry.select(null, 'bundled')
  const io = await engine.validate(spec, selected)
  const root = path.dirname(spec.output)
  await fs.mkdir(root, { recursive: true })
  const ctl = new AbortController()
  const cancel = () => ctl.abort()
  process.on('SIGINT', cancel)
  process.on('SIGTERM', cancel)
  try {
    await runLocal({ ...spec, ...io, root, log: spec.output + '.log' }, selected, ctl, () => {})
    return spec.output
  } finally {
    process.off('SIGINT', cancel)
    process.off('SIGTERM', cancel)
  }
}
if (require.main === module)
  main(process.argv.slice(2))
    .then((dir) => console.log(dir))
    .catch((e) => {
      console.error(e.message)
      process.exitCode = 1
    })
module.exports = { parse }

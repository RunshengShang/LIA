'use strict'
const path = require('node:path')
const fs = require('node:fs/promises')
const { constants } = require('node:fs')

const formats = new Set(['general', 'maf', 'paf'])
const tiers = new Set(['Lite', 'Medium', 'High', 'Max'])
const loads = new Set(['preload', 'low'])
const presets = { outputDirectory: '', outputFormat: 'general', tier: 'High', load: 'preload' }

function read(value = {}) {
  const p = value && typeof value === 'object' ? value : {}
  return {
    outputDirectory: typeof p.outputDirectory === 'string' ? p.outputDirectory : '',
    outputFormat: formats.has(p.outputFormat) ? p.outputFormat : presets.outputFormat,
    tier: tiers.has(p.tier) ? p.tier : presets.tier,
    load: loads.has(p.load) ? p.load : presets.load,
  }
}
function output(spec = {}) {
  const result = {}
  if (Object.hasOwn(spec, 'outputDirectory'))
    result.outputDirectory = String(spec.outputDirectory ?? '')
  if (Object.hasOwn(spec, 'outputFormat')) result.outputFormat = read(spec).outputFormat
  return result
}

async function checkedDirectory(candidate, internal) {
  const invalid = () => new Error('settings.outputDirectoryInvalid')
  if (typeof candidate !== 'string' || candidate.includes('\0')) throw invalid()
  if (candidate === '') return internal
  if (
    !path.isAbsolute(candidate) ||
    (process.platform === 'win32' && /^\\\\[?.]\\/.test(candidate))
  )
    throw invalid()
  const resolved = path.normalize(candidate)
  try {
    if (!(await fs.stat(resolved)).isDirectory()) throw invalid()
    await fs.access(resolved, constants.W_OK)
  } catch {
    throw invalid()
  }
  return resolved
}

async function reserveDirectory(candidate, internal) {
  const parent = await checkedDirectory(candidate, internal)
  try {
    return await fs.mkdtemp(path.join(parent, 'LIA-' + new Date().toISOString().slice(0, 10) + '-'))
  } catch {
    throw new Error('settings.outputDirectoryInvalid')
  }
}

module.exports = { read, output, checkedDirectory, reserveDirectory }

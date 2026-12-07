'use strict'
const fs = require('node:fs')
const path = require('node:path')
const base = require('./zh-CN.js')
const BASE_CODES = new Set(['zh-CN', 'en'])
const MAX_BYTES = 512 * 1024
const CODE = /^[a-z]{2,3}(?:-[A-Z][a-z]{3})?(?:-(?:[A-Z]{2}|[0-9]{3}))?$/
const CONTROL = /[\u0000-\u001f\u007f-\u009f\u202a-\u202e\u2066-\u2069]/u
const strings = Object.keys(base)
const required = ['code', 'messages', 'name']
const marks = (value) =>
  [...value.matchAll(/\{\d+\}/g)]
    .map((m) => m[0])
    .sort()
    .join(' ')
const isObject = (value) => value && typeof value === 'object' && !Array.isArray(value)

function validatePack(pack, expected) {
  if (
    !isObject(pack) ||
    required.some((key) => !Object.hasOwn(pack, key)) ||
    Object.keys(pack).some((key) => !required.includes(key))
  )
    throw new Error('Expected code, name and messages')
  const { code, name, messages } = pack
  if (
    typeof code !== 'string' ||
    !CODE.test(code) ||
    Intl.getCanonicalLocales(code)[0] !== code ||
    code !== expected ||
    BASE_CODES.has(code)
  )
    throw new Error(
      'Use one canonical locale code in both filename and JSON; do not replace zh-CN or en'
    )
  if (typeof name !== 'string' || name.length > 80 || !name.trim() || CONTROL.test(name))
    throw new Error('Invalid language name')
  if (!isObject(messages)) throw new Error('Expected a messages object')
  for (const key of Object.keys(messages))
    if (!Object.hasOwn(base, key)) throw new Error('Unknown message: ' + key)
  for (const key of strings) {
    const message = messages[key]
    if (
      !Object.hasOwn(messages, key) ||
      typeof message !== 'string' ||
      !message.trim() ||
      message.length > 2400
    )
      throw new Error('Missing or invalid message: ' + key)
    if (marks(message) !== marks(base[key])) throw new Error('Placeholder mismatch: ' + key)
  }
  return { code, name, messages: Object.fromEntries(strings.map((key) => [key, messages[key]])) }
}

function readPack(file) {
  if (fs.statSync(file).size > MAX_BYTES) throw new Error('Language pack exceeds 512 KiB')
  const data = fs.readFileSync(file, 'utf8')
  if (Buffer.byteLength(data, 'utf8') > MAX_BYTES) throw new Error('Language pack exceeds 512 KiB')
  return validatePack(JSON.parse(data.replace(/^\uFEFF/u, '')), path.basename(file, '.json'))
}

function readPacks(directories, onInvalid = () => {}) {
  const loaded = new Map()
  for (const folder of directories) {
    if (!folder) continue
    let entries
    try {
      entries = fs.readdirSync(folder, { withFileTypes: true })
    } catch (error) {
      if (error.code !== 'ENOENT') onInvalid(folder, error.message)
      continue
    }
    for (const entry of entries.sort((a, b) => a.name.localeCompare(b.name, 'en'))) {
      if (!entry.isFile() || !/\.json$/.test(entry.name) || !CODE.test(entry.name.slice(0, -5)))
        continue
      const file = path.join(folder, entry.name)
      try {
        const data = readPack(file)
        loaded.set(data.code, data)
      } catch (error) {
        onInvalid(file, error.message)
      }
    }
  }
  return [...loaded.values()]
}
module.exports = { validatePack, readPacks }

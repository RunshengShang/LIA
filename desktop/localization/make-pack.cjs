'use strict'
const fs = require('node:fs')
const path = require('node:path')
const base = require('../ui/i18n/zh-CN.js')
const [code, name, dest] = process.argv.slice(2)
if (!code || !name || !dest || path.basename(dest) !== code + '.json') {
  console.error(
    'Usage: node localization/make-pack.cjs <code> "<language name>" <output directory>/<code>.json'
  )
  process.exit(2)
}
if (
  !/^[a-z]{2,3}(?:-[A-Z][a-z]{3})?(?:-(?:[A-Z]{2}|[0-9]{3}))?$/.test(code) ||
  Intl.getCanonicalLocales(code)[0] !== code ||
  ['zh-CN', 'en'].includes(code)
) {
  console.error('Use a new canonical BCP 47 language code')
  process.exit(2)
}
const draftPath = path.join(__dirname, 'drafts', code + '.json')
const draft = fs.existsSync(draftPath) ? JSON.parse(fs.readFileSync(draftPath, 'utf8')) : {}
// Empty values denote untranslated keys and deliberately fail validation.
const messages = Object.fromEntries(Object.keys(base).map((key) => [key, draft[key] ?? '']))
const pack = { code, name, messages }
fs.writeFileSync(dest, JSON.stringify(pack, null, 2) + '\n', { flag: 'wx' })

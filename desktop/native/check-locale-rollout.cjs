'use strict'
const a = require('node:assert/strict')
const fs = require('node:fs')
const path = require('node:path')
const root = path.join(__dirname, '..')
const plan = require('../localization/target-locales.json')
const { languages } = require('../ui/locale.js')
const base = require('../ui/i18n/zh-CN.js')
const keys = Object.keys(base)
const marks = (text) => (text.match(/\{\d+\}/g) || []).sort()

a.equal(new Set(plan.priority).size, plan.priority.length)
a.deepEqual(Intl.getCanonicalLocales(plan.priority), plan.priority)
for (const code of plan.baseline) a.ok(languages.includes(code), code)

console.log('Bundled UI languages: ' + languages.join(', ') + '; next: ' + plan.priority.join(', '))
for (const file of fs.readdirSync(path.join(root, 'localization/drafts'))) {
  if (!file.endsWith('.json')) continue
  const code = file.slice(0, -5)
  const draft = JSON.parse(fs.readFileSync(path.join(root, 'localization/drafts', file), 'utf8'))
  for (const [key, value] of Object.entries(draft)) {
    a.ok(Object.hasOwn(base, key), code + ' has nonexistent key: ' + key)
    a.ok(typeof value === 'string' && value.trim().length, code + ' has empty key: ' + key)
    a.deepEqual(marks(value), marks(base[key]), code + ' placeholder mismatch: ' + key)
  }
  console.log(code + ' draft: ' + Object.keys(draft).length + '/' + keys.length)
}

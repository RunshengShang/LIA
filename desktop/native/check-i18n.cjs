const assert = require('node:assert/strict')
const fs = require('node:fs')
const path = require('node:path')

const { readPacks } = require('../ui/i18n/pack-loader.cjs')
const chinese = require('../ui/i18n/zh-CN.js')
const translations = {
  en: require('../ui/i18n/en.js'),
  ...Object.fromEntries(
    readPacks([path.join(__dirname, '../ui/i18n')], (file, error) =>
      assert.fail(file + ': ' + error)
    ).map((pack) => [pack.code, pack.messages])
  ),
}
const keys = Object.keys(chinese).sort()
const placeholders = (text) => (text.match(/\{\d+\}/g) || []).sort()
for (const [language, messages] of Object.entries(translations)) {
  assert.deepEqual(Object.keys(messages).sort(), keys, 'Message keys differ for ' + language)
  for (const key of keys) {
    assert.equal(typeof messages[key], 'string', language + ' ' + key)
    assert.deepEqual(
      placeholders(messages[key]),
      placeholders(chinese[key]),
      'Placeholders differ for ' + language + ' ' + key
    )
  }
}

const markup = fs.readFileSync(path.join(__dirname, '../ui/index.html'), 'utf8')
for (const [, key] of markup.matchAll(/\bdata-i18n(?:-[a-z-]+)?="([^"]+)"/g)) {
  assert.ok(Object.hasOwn(chinese, key), 'Missing interface message ' + key)
}
for (const [, key] of markup.matchAll(/<!--i18n:([^\s]+)-->/g)) {
  assert.ok(Object.hasOwn(chinese, key), 'Missing inline interface message ' + key)
}
for (const language of ['zh-CN', 'en']) {
  assert.ok(
    markup.includes('src="i18n/' + language + '.js"'),
    'Missing renderer resource ' + language
  )
}
assert.ok(markup.includes('<select id="interface-language">'), 'Missing dynamic locale selector')
console.log(
  keys.length + ' messages checked in ' + (Object.keys(translations).length + 1) + ' languages'
)

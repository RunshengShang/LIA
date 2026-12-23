/** Check both locales and a real alignment -> chaining job in a temporary profile. */
'use strict'
const assert = require('node:assert/strict')
const fs = require('node:fs/promises')
const path = require('node:path')
const os = require('node:os')
const { _electron } = require('playwright')

async function check() {
  const folder = await fs.mkdtemp(path.join(path.resolve(process.argv[3] || os.tmpdir()), 'chaining-'))
  const profile = path.join(folder, 'profile')
  console.log('Test directory', folder)
  const args = ['--disable-gpu', '--disable-renderer-backgrounding', '--user-data-dir=' + profile]
  const executablePath = process.argv[2]
  const launch = () => _electron.launch(executablePath
    ? { executablePath, args }
    : { args: [...args, path.resolve(__dirname, '..')] })
  let seed = 38269
  const seq = Array.from({ length: 16000 }, () => {
    seed = (Math.imul(seed, 1664525) + 1013904223) >>> 0
    return 'ACGT'[seed >>> 30]
  }).join('')
  await fs.writeFile(path.join(folder, 'query.fa'), '>q\n' + seq + '\n')
  await fs.writeFile(path.join(folder, 'target.fa'), '>t\n' + seq.slice(0, 7600) + 'N'.repeat(100) + seq.slice(8000) + '\n')
  const errors = []
  let app, page
  const el = id => page.locator('#' + id)
  const snapshot = name => page.screenshot({ path: path.join(folder, name + '.png'), animations: 'disabled' })
  const prepare = async () => {
    app = await launch()
    page = await app.firstWindow()
    page.setDefaultTimeout(20000)
    page.on('pageerror', e => errors.push(e.message))
    await page.emulateMedia({ reducedMotion: 'reduce' })
    await app.evaluate(({ BrowserWindow }) => {
      const w = BrowserWindow.getAllWindows()[0]
      w.webContents.setBackgroundThrottling(false)
      w.setContentSize(1330, 880)
    })
    await page.waitForFunction(() => window.liaLocale && document.querySelector('#interface-language option[value=en]'))
  }
  const language = async lang => {
    await el('interface-language').evaluate((element, value) => {
      element.value = value
      element.dispatchEvent(new Event('change'))
    }, lang)
    await page.waitForFunction(v => document.documentElement.lang === v, lang)
  }
  const menu = async (lang, align, chaining) => {
    await language(lang)
    await page.locator('#task-menu summary').click()
    const op = page.locator('[data-operation=normalize]')
    await op.waitFor()
    assert.equal(await page.locator('[data-operation=align]').textContent(), align)
    assert.equal(await op.textContent(), chaining)
    assert.match(await op.getAttribute('title'), lang === 'en' ? /directional mappings/ : /指定方向/)
    await snapshot(lang + '-menu')
    await op.click()
    await el('task-label').filter({ hasText: chaining }).waitFor()
    await el('projection-engine-menu').waitFor()
    assert.match(await page.locator('#projection-engine-menu summary').getAttribute('aria-label'),
      lang === 'en' ? /Chaining algorithm/ : /构链算法/)
    assert.match(await el('import-projection-engine').textContent(), lang === 'en' ? /chaining module/ : /构链模块/)
    assert.equal(await page.locator('[data-projection]').count(), 3)
    await snapshot(lang + '-options')
    await page.locator('#task-menu summary').click()
    await page.locator('[data-operation=align]').click()
    await el('task-label').filter({ hasText: align }).waitFor()
  }
  const results = () => page.evaluate(async () => {
    const db = await window.lia.bootstrap()
    return Object.values(db.sessions || {}).flatMap(s => s.jobs).map(j =>
      ({ operation: j.operation, state: j.state, output: j.output, error: j.error || j.errorLine }))
  })
  try {
    await prepare()
    await menu('zh-CN', '序列比对', '构建比对链')
    await menu('en', 'Alignment', 'Chaining')
    for (const kind of ['query', 'target']) {
      await app.evaluate(({ dialog }, p) => {
        dialog.showOpenDialog = async () => ({ canceled: false, filePaths: [p] })
      }, path.join(folder, kind + '.fa'))
      await page.locator('#attach-menu summary').click()
      await page.locator('[data-file="' + kind + '"]').click()
      await el('files').filter({ hasText: kind + '.fa' }).waitFor()
    }
    await page.locator('#send:enabled').click()
    const chain = page.getByRole('button', { name: 'Chain alignments', exact: true })
    await chain.waitFor({ timeout: 60000 })
    await snapshot('en-action')
    await language('zh-CN')
    await page.locator('.exchange button').filter({ hasText: '构建比对链' }).first().click()
    await el('task-label').filter({ hasText: '构建比对链' }).waitFor()
    await page.locator('#send:enabled').click()
    await page.locator('.exchange').nth(1).filter({ hasText: '构建比对链已完成' }).waitFor({ timeout: 60000 })
    await page.locator('.exchange button').filter({hasText:'primary.chain'}).waitFor()
    await snapshot('zh-CN-result')
    const jobs = await results()
    assert.deepEqual(jobs.map(j => [j.operation, j.state]), [['align','done'],['normalize','done']])
    const out = jobs[1].output
    const report = JSON.parse(await fs.readFile(path.join(out, 'projection.json'), 'utf8'))
    assert.equal(report.mode, 'one-to-one')
    assert(report.selected_paired_bp > 0)
    assert.match(await fs.readFile(path.join(out, 'primary.chain'), 'utf8'), /^chain /m)
    await language('en')
    await page.locator('.exchange').nth(1).filter({ hasText: 'Chaining completed' }).waitFor()
    await snapshot('en-result')
    assert.doesNotMatch(await page.locator('body').innerText(), /\bnormaliz(?:e|ation|ed)\b|归一化/i)
    await el('view-tab').click()
    await el('existing-comparison').click()
    await page.locator('.compare-result').filter({ hasText: 'Chained alignments' }).first().click()
    await el('comparison-source').filter({ hasText: 'Chained alignments' }).waitFor()
    await snapshot('en-viewer')
    await language('zh-CN')
    await el('comparison-source').filter({ hasText: '比对链结果' }).waitFor()
    await snapshot('zh-CN-viewer')
    await app.close()
    app = null
    await prepare()
    await language('en')
    assert.deepEqual(await results(), jobs)
    assert.deepEqual(errors, [])
    console.log(JSON.stringify({ alignment: 'done', chaining: 'done', retained: report.selected_paired_bp,
      preset: report.mode, locales: ['zh-CN','en'], reopened: true, errors }))
  } catch (error) {
    if (page && !page.isClosed()) {
      await snapshot('failure').catch(() => {})
      console.error((await page.locator('body').innerText()).slice(-950))
      console.error(await results().catch(() => []), errors)
    }
    throw error
  } finally {
    if (app) await app.close()
  }
}
check().catch(error => { console.error(error); process.exitCode = 1 })

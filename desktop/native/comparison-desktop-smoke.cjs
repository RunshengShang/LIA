const assert = require('node:assert/strict')
const fs = require('node:fs/promises')
const os = require('node:os')
const path = require('node:path')
const { _electron } = require('playwright')
const root = path.resolve(__dirname, '..')
const p = path.join(os.tmpdir(), 'lia-whole-genome-viewer-20261126')
async function main() {
  const evidence = await fs.mkdtemp(path.join(os.tmpdir(), 'lia-comparison-ui-'))
  const profile = process.env.LIA_SMOKE_PROFILE || path.join(evidence, 'profile'),
    option = '--user-data-dir=' + profile
  const species = process.argv[2] || 'dm6.droSim2'
  const app = process.argv[3]
    ? await _electron.launch({ executablePath: process.argv[3], args: [option] })
    : await _electron.launch({ args: [root, option] })
  console.log(JSON.stringify({ evidence, fixture: species, phase: 'running' }))
  const errors = []
  try {
    const page = await app.firstWindow()
    page.on('pageerror', (e) => errors.push(e.message))
    // This test checks Chinese control labels on every Windows display language.
    await page.locator('#interface-language').evaluate(el => {
      el.value = 'zh-CN'
      el.dispatchEvent(new Event('change'))
    })
    await page.waitForFunction(() => window.liaLocale.getLanguage() === 'zh-CN')
    const switcher = page.locator('#toggle-history')
    if ((await switcher.getAttribute('aria-expanded')) === 'false') await switcher.click()
    await page.waitForFunction(() => document.querySelector('.sidebar').clientWidth > 190)
    const initial = await page.locator('.workspace').boundingBox()
    await switcher.click()
    await page.waitForFunction(
      (w) => document.querySelector('.workspace').clientWidth > w + 100,
      initial.width
    )
    assert.equal(await switcher.getAttribute('aria-expanded'), 'false')
    await switcher.click()
    assert.equal(await switcher.getAttribute('aria-expanded'), 'true')
    await page.locator('#view-tab').click()
    const fixture = process.argv[4] ? path.resolve(process.argv[4]) : path.join(p, species + '.all.chain.gz')
    await fs.access(fixture)
    await app.evaluate(({ dialog }, file) => {
      dialog.showOpenDialog = async () => ({ canceled: false, filePaths: [file] })
    }, fixture)
    await page.locator('#load-track').click()
    const startImport = Date.now()
    await page.locator('#import-comparison-confirm').click()
    await page.locator('#track-data').waitFor({ timeout: 420000 })
    await page.locator('#assembly-summary').getByText('条比对记录', { exact: false }).waitFor()
    assert.ok(
      (await page.locator('#assembly-summary').textContent()).includes(species.split('.')[0])
    )
    const importMs = Date.now() - startImport
    await page.screenshot({ path: path.join(evidence, 'whole-genome.png') })
    const startFilter = Date.now()
    const options = page.locator('#plot-settings summary')
    await options.click()
    await page.locator('#plot-length').selectOption('10000')
    await page.locator('#length-enabled').check()
    await page
      .locator('#region-status')
      .filter({ hasText: '全基因组分箱' })
      .waitFor({ timeout: 45000 })
    const thresholdMs = Date.now() - startFilter
    await page.screenshot({ path: path.join(evidence, 'whole-genome-10kb.png') })
    assert.equal(await page.locator('#length-enabled').isVisible(), true)
    assert.equal(await page.locator('#export-view').isEnabled(), true)
    await page.locator('#length-enabled').uncheck()
    await options.click()
    assert.deepEqual(await page.locator('[data-compare-mode]').evaluateAll(
      nodes => nodes.map(node => node.dataset.compareMode)), ['atlas', 'pair', 'tracks'])
    const startPair = Date.now()
    await page.locator('#pair-list button').first().click()
    await page.locator('#region-status').filter({ hasText: '条记录' }).waitFor()
    assert.equal(await page.locator('#track-canvas').getAttribute('data-mode'), 'tracks')
    const pairMs = Date.now() - startPair
    await page.screenshot({ path: path.join(evidence, 'selected-pair-ribbons.png') })
    const original = await page.locator('#position').inputValue()
    const box = await page.locator('#track-canvas').boundingBox()
    await page.mouse.move(box.x + box.width * 0.3, box.y + box.height * 0.31)
    await page.mouse.down({ button: 'left' })
    await page.mouse.move(box.x + box.width * 0.63, box.y + box.height * 0.65, { steps: 12 })
    await page.mouse.up({ button: 'left' })
    await page.getByRole('button', { name: '放大此区域', exact: true }).waitFor()
    await page.screenshot({ path: path.join(evidence, 'left-drag-zoom.png') })
    const startRegion = Date.now()
    await page.locator('#confirm-zoom').click()
    assert.notEqual(await page.locator('#position').inputValue(), original)
    assert.equal(await page.locator('#zoom-confirm').isVisible(), false)
    await page.locator('[data-compare-mode=tracks]').click()
    await page.locator('#region-status').filter({ hasText: '条记录' }).waitFor()
    const regionMs = Date.now() - startRegion
    await page.screenshot({ path: path.join(evidence, 'paired-tracks.png') })
    if (species === 'hg38.mm39') {
      await page.locator('[data-compare-mode=atlas]').click()
      await options.click()
      await page.locator('#show-density').uncheck()
      assert.equal(await page.locator('#density-opacity').isVisible(), false)
      await page.locator('#show-density').check()
      await page.locator('#density-opacity').fill('42')
      await page.locator('#density-opacity').fill('80')
      await options.click()
    }
    if (species === 'hg38.mm39') {
      const dense = path.join(evidence, 'atlas.svg')
      await app.evaluate(({ dialog }, file) => {
        dialog.showSaveDialog = async () => ({ canceled: false, filePath: file })
      }, dense)
      await page.locator('#export-view').click()
      await page.locator('#vector-type').selectOption('SVG')
      await page.locator('#vector-preview').check()
      await page.locator('#save-vector').click()
      await page.locator('#vector-dialog').waitFor({ state: 'hidden' })
      const actual = await fs.readFile(dense, 'utf8')
      assert.ok(actual.length > 100000)
      assert.doesNotMatch(actual, /<image\b/)
    }
    await page.locator('[data-compare-mode=tracks]').click()
    for (const [type, scale] of [
      ['svg', 0],
      ['pdf', 0],
      ['png', 1],
      ['png', 2],
      ['png', 3],
      ['png', 4],
    ]) {
      const file = path.join(evidence, 'export' + (scale ? '-' + scale : '') + '.' + type)
      await app.evaluate(({ dialog }, file) => {
        dialog.showSaveDialog = async () => ({ canceled: false, filePath: file })
      }, file)
      await page.locator('#export-view').click()
      await page.locator('#vector-type').selectOption(type.toUpperCase())
      await page.locator('#vector-font').fill('Microsoft YaHei')
      await page.locator('#vector-width').fill('1.2')
      let dimensions
      if (type === 'png') {
        await page.locator('#png-scale').selectOption(String(scale))
        dimensions = (await page.locator('#png-pixels').textContent())
          .match(/[0-9,]+/g)
          .map((value) => Number(value.replaceAll(',', '')))
        if (scale === 3) await page.screenshot({ path: path.join(evidence, 'export-options.png') })
      }
      await page.locator('#save-vector').click()
      let contents
      for (let i = 0; i < 100 && !contents; i++) {
        contents = await fs
          .readFile(file)
          .catch((e) => (e.code === 'ENOENT' ? null : Promise.reject(e)))
        if (!contents) await new Promise((resolve) => setTimeout(resolve, 100))
      }
      assert.ok(
        contents,
        (await page.locator('#browser-notice').textContent()) || 'Figure was not written'
      )
      assert.ok(contents.length > 1000)
      if (type === 'svg') {
        const figure = contents.toString()
        assert.match(figure, /^<svg .*<path .*<text /)
        assert.match(figure, /<rect x="0" y="0" width="\d+" height="\d+" fill="#fff"/)
        assert.doesNotMatch(
          figure,
          /fill="#(?:f5eee2|fffefa)"|fill="#f1e8da"|>Alignment links<\/text>/
        )
      }
      if (type === 'pdf') {
        assert.equal(contents.subarray(0, 4).toString(), '%PDF')
        assert.doesNotMatch(contents.toString('latin1'), /\/Subtype\s*\/Image\b/)
        assert.match(contents.toString('latin1'), /\/Type\s*\/Font\b/)
      }
      if (type === 'png') {
        assert.equal(contents.subarray(1, 4).toString(), 'PNG')
        assert.deepEqual([contents.readUInt32BE(16), contents.readUInt32BE(20)], dimensions)
      }
    }
    await switcher.click()
    assert.equal(await switcher.getAttribute('aria-expanded'), 'false')
    await page.locator('#run-tab').click()
    await page.locator('#composer').waitFor()
    assert.equal(await switcher.getAttribute('aria-expanded'), 'false')
    assert.deepEqual(errors, [])
    console.log(
      JSON.stringify({
        evidence,
        fixture: species,
        wholeGenome: true,
        chromosomePair: true,
        linkedTracks: true,
        leftDragZoom: true,
        exportFormats: ['svg', 'pdf', 'png'],
        pngScales: [1, 2, 3, 4],
        pinnedSidebarToggle: true,
        timingMs: {
          import: importMs,
          minimumLength: thresholdMs,
          chromosomePair: pairMs,
          zoomAndTracks: regionMs,
        },
        rendererErrors: errors,
      })
    )
  } finally {
    await app.close()
  }
}
main().catch((e) => {
  console.error(e)
  process.exitCode = 1
})

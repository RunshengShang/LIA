const { _electron } = require('playwright')
const assert = require('node:assert/strict')
const fs = require('node:fs/promises')
const path = require('node:path')
const os = require('node:os')
async function main() {
  const home = await fs.mkdtemp(path.join(os.tmpdir(), 'lia-cancel-import-'))
  const profile = path.join(home, 'profile')
  const opt = '--user-data-dir=' + profile
  const launch = () => _electron.launch({ executablePath: process.argv[2], args: [opt] })
  const file = path.join(os.tmpdir(), 'lia-whole-genome-viewer-20261126', 'hg38.mm39.all.chain.gz')
  let app = await launch()
  try {
    let page = await app.firstWindow()
    await page.locator('#view-tab').click()
    await app.evaluate(({ dialog }, file) => {
      dialog.showOpenDialog = async () => ({ canceled: false, filePaths: [file] })
    }, file)
    await page.locator('#load-track').click()
    await page.locator('#import-comparison-confirm').click()
    await page
      .locator('#comparison-progress-text')
      .filter({ hasText: '索引比对记录' })
      .waitFor({ timeout: 30000 })
    await page.locator('#cancel-comparison').click()
    await page.locator('#comparison-progress').waitFor({ state: 'hidden' })
    const cache = path.join(profile, 'track-cache')
    const deadline = Date.now() + 5000
    while ((await fs.readdir(cache)).some((x) => x.includes('building')) && Date.now() < deadline)
      await new Promise((resolve) => setTimeout(resolve, 50))
    assert.equal((await fs.readdir(cache)).filter((x) => x.includes('building')).length, 0)
    assert.equal(
      (await fs.readdir(cache)).filter((x) => x.endsWith('.comparison.sqlite')).length,
      0
    )
    await page.locator('#toggle-history').click()
    assert.equal(await page.locator('#toggle-history').getAttribute('aria-expanded'), 'false')
    await app.close()
    app = await launch()
    page = await app.firstWindow()
    assert.equal(await page.locator('#toggle-history').getAttribute('aria-expanded'), 'false')
    await page.locator('#toggle-history').click()
    assert.equal(await page.locator('#toggle-history').getAttribute('aria-expanded'), 'true')
    console.log(
      JSON.stringify({ cancelledLargeImport: true, noUnfinishedIndex: true, sidebarPersists: true })
    )
  } finally {
    await app.close()
  }
}
main().catch((e) => {
  console.error(e)
  process.exitCode = 1
})

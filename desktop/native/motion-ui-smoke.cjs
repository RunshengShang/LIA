// Run from a desktop session. Tests the actual LIA app without replacing IPC or renderer handlers.
'use strict'
const { _electron } = require('playwright')
const assert = require('node:assert/strict')
const fs = require('node:fs/promises')
const os = require('node:os')
const path = require('node:path')
const appDir = path.resolve(__dirname, '..')
async function smoke() {
  const root = await fs.mkdtemp(path.join(os.tmpdir(), 'lia-motion-'))
  const errors = []
  try {
    const app = await _electron.launch({
      cwd: appDir,
      args: ['--disable-gpu', '--user-data-dir=' + root, appDir],
      timeout: 12000,
    })
    try {
      const page = await app.firstWindow({ timeout: 8000 })
      page.on('pageerror', (e) => errors.push(String(e)))
      const summary = page.locator('#tier-menu summary')
      const slider = page.locator('#tier-range')
      const selected = page.locator('.tier-stops button[aria-pressed=true]')
      const load = page.locator('#load')
      const thumb = load.locator('.switch i')
      const css = (node, prop) => node.evaluate((e, p) => getComputedStyle(e)[p], prop)
      const expectTier = async (tier) => {
        assert.equal(await selected.textContent(), tier)
        assert.equal(await css(selected, 'fontWeight'), '700')
        assert.equal(await css(selected, 'backgroundColor'), 'rgba(0, 0, 0, 0)')
      }
      await page.locator('#engine-name').filter({ hasText: 'LIA1.0.0' }).waitFor()
      await summary.click()
      assert.equal(await page.locator('.tier-choice-indicator').count(), 0)
      await slider.press('Home')
      assert.equal(await slider.getAttribute('aria-valuetext'), 'Lite')
      await expectTier('Lite')
      assert.equal(await css(page.locator('.slider'), 'outlineStyle'), 'none')
      await slider.press('ArrowRight')
      assert.equal(await slider.getAttribute('aria-valuetext'), 'Medium')
      await expectTier('Medium')
      await slider.press('End')
      assert.equal(await slider.getAttribute('aria-valuetext'), 'Max')
      await expectTier('Max')
      const rail = page.locator('.slider-rail')
      const knob = rail.locator('.slider-knob')
      const bar = await rail.boundingBox(),
        center = bar.y + bar.height / 2
      await page.mouse.move(bar.x + bar.width * 0.12, center)
      await page.mouse.down()
      assert.equal(await slider.getAttribute('aria-valuetext'), 'Lite')
      await page.mouse.move(bar.x + bar.width * 0.71, center, { steps: 3 })
      assert.equal(await slider.getAttribute('aria-valuetext'), 'High')
      await page.waitForFunction(
        () => getComputedStyle(document.querySelector('.slider-knob')).width === '25px'
      )
      await expectTier('High')
      const railState = await rail.evaluate((e) => [
        e.getBoundingClientRect().width,
        parseFloat(getComputedStyle(e.querySelector('.slider-knob')).left),
      ])
      assert.ok(Math.abs(railState[1] - (railState[0] * 2) / 3) < 1)
      await page.mouse.up()
      assert.equal(await page.locator('#tier-label').textContent(), 'High')
      await page.waitForFunction(
        () => getComputedStyle(document.querySelector('.slider-knob')).width === '19px'
      )
      await slider.press('Escape')
      assert.equal(await summary.evaluate((e) => document.activeElement === e), true)
      assert.equal(await page.locator('#tier-menu').evaluate((e) => e.open), false)
      assert.equal(await load.getAttribute('aria-pressed'), 'false')
      const point = await load.boundingBox()
      const geometry = () =>
        page.evaluate(() =>
          Object.fromEntries(
            ['#load', '#core-menu summary', '#send'].map((sel) => {
              const { x, y, width, height } = document.querySelector(sel).getBoundingClientRect()
              return [sel, [x, y, width, height]]
            })
          )
        )
      const expectStable = async (baseline) => {
        const after = await geometry()
        for (const [selector, box] of Object.entries(baseline))
          box.forEach((n, i) =>
            assert.ok(Math.abs(n - after[selector][i]) < 1, selector + ' moved or resized')
          )
      }
      const preloadGeometry = await geometry()
      await page.mouse.move(point.x + point.width / 2, point.y + point.height / 2)
      await page.mouse.down()
      await page.waitForFunction(
        () =>
          Math.abs(
            parseFloat(getComputedStyle(document.querySelector('#load .switch i')).width) - 12
          ) < 0.1
      )
      assert.equal(await load.getAttribute('aria-pressed'), 'false')
      await page.mouse.up()
      assert.equal(await load.getAttribute('aria-pressed'), 'true')
      await expectStable(preloadGeometry)
      const ink = () =>
        load.evaluate((e) => getComputedStyle(e.querySelector('.switch'), '::before').clipPath)
      assert.match(await ink(), /^circle\(/)
      await load.press('Space')
      await load.press('Enter')
      await page.waitForFunction(
        () =>
          Math.abs(
            parseFloat(getComputedStyle(document.querySelector('#load .switch i')).left) - 13
          ) < 0.1
      )
      assert.equal(await css(thumb, 'width'), '10px')
      assert.equal(await load.getAttribute('aria-pressed'), 'true')
      await page.emulateMedia({ reducedMotion: 'reduce' })
      await load.press('Space')
      assert.equal(await load.getAttribute('aria-pressed'), 'false')
      assert.equal(await css(thumb, 'left'), '2px')
      await expectStable(preloadGeometry)
      await summary.click()
      await slider.press('ArrowLeft')
      await expectTier('Medium')
      assert.equal(await css(selected, 'translate'), 'none')
      // If the row wraps at smaller window widths, the switch still must not move another control.
      await app.evaluate(({ BrowserWindow }) => BrowserWindow.getAllWindows()[0].setSize(940, 760))
      await page.waitForFunction(() => innerWidth <= 940)
      const narrow = await geometry()
      await load.press('Space')
      await expectStable(narrow)
      await load.press('Space')
      await expectStable(narrow)
      assert.deepEqual(errors, [])
      console.log(
        'LIA motion passed: tier text, keyboard & Escape, thumb press, quick reversal, reduced motion'
      )
    } finally {
      await app.close()
    }
  } finally {
    await fs.rm(root, { recursive: true, force: true })
  }
}
let completed = false
process.once('beforeExit', () => {
  if (!completed && !process.exitCode) {
    console.error('Electron closed before motion verification; run in a desktop session.')
    process.exitCode = 1
  }
})
smoke().then(
  () => {
    completed = true
  },
  (error) => {
    console.error(error)
    process.exitCode = 1
  }
)

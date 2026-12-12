const assert = require('node:assert/strict')
const fs = require('node:fs/promises')
const os = require('node:os')
const path = require('node:path')
const { _electron } = require('playwright')

async function main() {
  const work = await fs.mkdtemp(path.join(os.tmpdir(), 'lia-ribbons-'))
  const appDir = path.join(__dirname, '..')
  const fixture = path.join(work, 'pairs.paf')
  await fs.writeFile(
    fixture,
    [
      ['chr1', 100000, 10000, 20000, '+', 'scaffold1', 200000, 100000, 120000, 10000, 20000, 60],
      ['chr1', 100000, 70000, 85000, '-', 'scaffold1', 200000, 25000, 45000, 12000, 23000, 60],
      ['chr2', 50000, 5000, 35000, '+', 'scaffold2', 80000, 12000, 52000, 30000, 40000, 60],
    ]
      .map((row) => row.join('\t'))
      .join('\n') + '\n'
  )
  const app = await _electron.launch({
    args: ['--disable-gpu', '--user-data-dir=' + path.join(work, 'profile'), appDir],
  })
  const errors = []
  try {
    const page = await app.firstWindow()
    page.on('pageerror', (error) => errors.push(error.message))
    const canvas = page.locator('#track-canvas')
    const active = () => canvas.getAttribute('data-mode')
    const waitForRecords = (count) =>
      page.locator('#region-status').filter({ hasText: new RegExp('^' + count + ' (条记录|records)') }).waitFor()
    const exportPlot = async (name, fontSize = 11) => {
      const file = path.join(work, name + '.svg')
      await app.evaluate(({ dialog }, filePath) => {
        dialog.showSaveDialog = async () => ({ canceled: false, filePath })
      }, file)
      await page.locator('#export-view').click()
      await page.locator('#vector-type').selectOption('SVG')
      await page.locator('#vector-size').fill(String(fontSize))
      await page.locator('#save-vector').click()
      await page.waitForFunction(
        () => /已导出当前比较图|comparison figure exported/i.test(document.querySelector('#browser-notice').textContent)
      )
      const svg = await fs.readFile(file, 'utf8')
      return page.evaluate((text) => {
        const doc = new DOMParser().parseFromString(text, 'image/svg+xml')
        let leftAxisGap = null
        if (doc.querySelector('text[transform*="rotate(-90)"]')) {
          const preview = document.importNode(doc.documentElement, true)
          Object.assign(preview.style, { position: 'fixed', left: '0', top: '0', visibility: 'hidden' })
          document.body.append(preview)
          const title = preview.querySelector('text[transform*="rotate(-90)"]').getBoundingClientRect()
          const labelLeft = Math.min(
            ...Array.from(preview.querySelectorAll('text[text-anchor="end"]'), (label) =>
              label.getBoundingClientRect().left
            )
          )
          leftAxisGap = labelLeft - title.right
          preview.remove()
        }
        return {
          leftAxisGap,
          ribbons: [...doc.querySelectorAll('path')]
            .map((node) => node.getAttribute('d'))
            .filter((d) => d?.includes('C') && d.endsWith('Z'))
            .map((d) => [...d.matchAll(/-?\d+(?:\.\d+)?/g)].map(([n]) => Number(n))),
          labels: [...doc.querySelectorAll('text')].map((node) => node.textContent),
        }
      }, svg)
    }

    await page.locator('#view-tab').click()
    await app.evaluate(({ dialog }, file) => {
      dialog.showOpenDialog = async () => ({ canceled: false, filePaths: [file] })
    }, fixture)
    await page.locator('#load-track').click()
    await page.locator('#import-comparison-confirm').click()
    await canvas.waitFor()
    assert.equal(await active(), 'atlas')
    const box = await canvas.boundingBox()
    const atlasPoint = (q, t) => [
      box.x + 112 + (box.width - 129) * (q / 150000),
      box.y + box.height - 50 - (box.height - 65) * (t / 280000),
    ]
    const atlas = await exportPlot('atlas', 18)
    assert.ok(Number.isFinite(atlas.leftAxisGap) && atlas.leftAxisGap >= 4, String(atlas.leftAxisGap))
    await page.mouse.click(...atlasPoint(15000, 110000))
    await page.mouse.move(box.x - 2, box.y - 2)
    await waitForRecords(2)
    assert.equal(await active(), 'tracks')
    assert.equal(await page.locator('#position').inputValue(), 'chr1:1-100,000')
    assert.equal(await page.locator('#target-position').inputValue(), 'scaffold1:1-200,000')

    const { ribbons, labels } = await exportPlot('full')
    assert.equal(ribbons.length, 2)
    for (const sequence of ['chr1', 'scaffold1'])
      assert.ok(labels.some((label) => label.includes(sequence)), sequence)
    const width = (await canvas.boundingBox()).width - 133
    const expectEndpoints = (ribbon, positions) => {
      for (const [index, fraction] of [0, 2, 8, 10].map((index, i) => [index, positions[i]]))
        assert.ok(Math.abs(ribbon[index] - (116 + width * fraction)) < 1, String(ribbon))
    }
    expectEndpoints(ribbons[0], [0.1, 0.2, 0.6, 0.5])
    expectEndpoints(ribbons[1], [0.7, 0.85, 0.125, 0.225])

    await page.locator('#position').fill('chr1:15001-25000')
    await page.locator('#target-position').fill('scaffold1:105001-125000')
    await page.locator('#position-form button').click()
    await waitForRecords(1)
    const zoom = await exportPlot('zoom')
    assert.equal(zoom.ribbons.length, 1)
    expectEndpoints(zoom.ribbons[0], [-0.5, 0.5, 0.75, -0.25])

    await page.locator('[data-compare-mode=atlas]').click()
    assert.equal(await active(), 'atlas')
    const start = atlasPoint(104000, 210000),
      end = atlasPoint(138000, 255000)
    await page.mouse.move(...start)
    await page.mouse.down()
    await page.mouse.move(...end)
    await page.mouse.up()
    await page.locator('#confirm-zoom').click()
    await waitForRecords(1)
    assert.equal(await active(), 'tracks')
    assert.match(await page.locator('#position').inputValue(), /^chr2:/)
    assert.match(await page.locator('#target-position').inputValue(), /^scaffold2:/)

    await page.locator('[data-compare-mode=atlas]').click()
    await page.locator('#pair-list button').filter({ hasText: 'scaffold1' }).click()
    await waitForRecords(2)
    assert.equal(await active(), 'tracks')
    assert.deepEqual(errors, [])
    console.log('Comparison ribbon navigation and SVG coordinates verified. ' + work)
  } finally {
    await app.close()
  }
}

main().catch((error) => {
  console.error(error)
  process.exitCode = 1
})

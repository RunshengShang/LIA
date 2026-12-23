/** Run against a staged Electron app, using only temporary files and its normal IPC. */
const assert = require('node:assert/strict')
const { _electron } = require('playwright')
const fs = require('node:fs/promises')
const path = require('node:path')
const os = require('node:os')
const { gzipSync } = require('node:zlib')
const desktop = path.resolve(__dirname, '..')

async function main() {
  const destination = path.resolve(process.argv[2] || os.tmpdir())
  const out = await fs.mkdtemp(path.join(destination,'vector-'))
  const exe = process.argv[3]
  const args=['--disable-gpu','--disable-backgrounding-occluded-windows','--disable-renderer-backgrounding',
    '--user-data-dir='+path.join(out,'profile')]
  const app = await _electron.launch(exe ? {executablePath:exe,args} : {args:[...args,desktop]})
  const errors=[]
  console.log('Outputs',out)
  try {
    const page = await app.firstWindow()
    page.on('pageerror',e=>{errors.push(e.message);console.error(e)})
    await app.evaluate(({BrowserWindow})=>{
      const win=BrowserWindow.getAllWindows()[0]
      win.webContents.setBackgroundThrottling(false)
      win.setContentSize(1510,1000)
      win.setOpacity(0.01)
    })
    page.setDefaultTimeout(15000)
    await page.emulateMedia({reducedMotion:'reduce'})
    const $=id=>page.locator('#'+id)
    await $('view-tab').click()
    const language=async value=>{
      await $('interface-language').evaluate((el,language)=>{
        el.value=language
        el.dispatchEvent(new Event('change'))
      },value)
      await page.waitForFunction(lang=>window.liaLocale.getLanguage()===lang,value)
    }
    const pick=async(button,file)=>{
      await app.evaluate(({dialog},file)=>{
        dialog.showOpenDialog=async()=>({canceled:false,filePaths:[file]})
      }, file)
      await button.click()
    }
    async function load(file,q,t) {
      await pick($('load-track'),file)
      const controls=page.locator('#comparison-dialog-content button')
      if(q) await pick(controls.nth(0),q)
      if(t) await pick(controls.nth(1),t)
      await $('import-comparison-confirm').click()
      await page.locator('#comparison-dialog').waitFor({state:'hidden'})
      await page.locator('#track-canvas[data-mode="atlas"]').waitFor()
      await page.locator('#export-view:enabled').waitFor()
    }
    const write=async(name,data)=>{
      const file=path.join(out,name)
      await fs.writeFile(file,data)
      return file
    }
    async function save(name,type,opts={}) {
      const file=path.join(out,name+'.'+type)
      await app.evaluate(({dialog},file)=>{
        dialog.showSaveDialog=async()=>({canceled:false,filePath:file})
      },file)
      await $(opts.monitor?'batch-monitor-export':opts.assembly?'genome-export':'export-view').click()
      await $('vector-type').selectOption(type.toUpperCase())
      await $('vector-legend').check()
      assert(!await $('vector-preview').isChecked())
      if(opts.preview)await $('vector-preview').check()
      if(opts.width)await $('vector-width').fill(String(opts.width))
      if(opts.font)await $('vector-font').fill(opts.font)
      if(opts.screenshot)await $('vector-dialog').screenshot({path:path.join(out,name+'-dialog.png')})
      const t0=Date.now()
      await $('save-vector').click()
      await page.waitForFunction(()=>!document.getElementById('vector-dialog').open ||
        !document.getElementById('save-vector').disabled,null,{timeout:90000})
      if(await $('vector-dialog').isVisible()) throw Error(name+'.'+type+' '+await $('vector-status').textContent())
      const data=await fs.readFile(file)
      assert(data.length>100)
      if(type==='svg') {
        assert.doesNotMatch(data.toString(),/<image|data:image|foreignObject|NaN|Infinity/)
        assert.match(data.toString(),/<text /)
        assert.match(data.toString(),/<path /)
      }else if(type==='pdf'){
        assert.equal(data.subarray(0,5).toString(),'%PDF-')
        assert.doesNotMatch(data.toString('latin1'),/\/Subtype\s*\/Image\b/)
        assert.match(data.toString('latin1'),/\/ToUnicode\b/)
      }else assert.equal(data.subarray(1,4).toString(),'PNG')
      console.log(name,type,data.length,Date.now()-t0)
      return type==='svg'?data.toString():''
    }
    async function both(name,opts={}) {
      const svg=await save(name,'svg',opts)
      await save(name,'pdf',{...opts,screenshot:false})
      return svg
    }
    const strokes=svg=>[...svg.matchAll(/<path d="([^"]+)" [^>]*stroke-linecap="round"/g)]
      .reduce((n,m)=>n+(m[1].match(/L/g)||[]).length,0)
    await language('zh-CN')
    const n=process.argv.includes('--large') ? 250337 : 10337
    const sequenceLength=Math.ceil((n+1)/1000)*100000
    const dense=await write('密集.示例.paf',Array.from({length:n},(_,i)=>{
      const start=i*100,len=i%3?20:79, y=i%2?start:n*100-start
      return ['q1',sequenceLength,start,start+len,i%2?'+':'-','t1',sequenceLength,y,y+len,len,len,60].join('\t')
    }).join('\n')+'\n')
    await load(dense)
    assert.deepEqual(await page.locator('[data-compare-mode]').evaluateAll(els=>els.map(e=>e.dataset.compareMode)),['atlas','pair','tracks'])
    const atlas=await both('dense-genome',{screenshot:true})
    assert.equal(strokes(atlas),n)
    const options = page.locator('#plot-settings summary')
    await options.click()
    await $('plot-length').selectOption('custom')
    await $('chain-min-bp').fill('50')
    await $('chain-min-bp').press('Enter')
    await $('length-enabled').check()
    await page.locator('#export-view:enabled').waitFor()
    assert(await $('chain-min-bp').isVisible())
    await options.click()
    const filtered=await both('minimum')
    assert.equal(strokes(filtered),Math.ceil(n/3))
    await options.click()
    await $('length-enabled').uncheck()
    await options.click()
    assert(await $('export-view').isEnabled())
    await page.locator('[data-compare-mode="atlas"]').press('ArrowRight')
    await page.locator('#track-canvas[data-mode="pair"]').waitFor()
    async function checkTab(name) {
      const id = 'compare-'+name+'-tab'
      const selected = page.locator('.compare-tabs [role=tab][aria-selected=true]')
      assert.equal(await selected.getAttribute('id'),id)
      assert.equal(await selected.getAttribute('aria-controls'),'compare-panel')
      assert.equal(await $('compare-panel').getAttribute('aria-labelledby'),id)
      assert.deepEqual(await page.locator('.compare-tabs [role=tab]').evaluateAll(
        tabs=>tabs.filter(t=>t.tabIndex===0).map(t=>t.id)),[id])
    }
    await checkTab('pair')
    await $('compare-pair-tab').press('End')
    await checkTab('tracks')
    await $('compare-tracks-tab').press('Home')
    await checkTab('atlas')
    await $('compare-atlas-tab').press('ArrowLeft')
    await checkTab('tracks')
    await $('compare-tracks-tab').press('ArrowLeft')
    await checkTab('pair')
    await page.locator('#export-view:enabled').waitFor()
    const pair=await both('dense-chrom')
    assert.equal(strokes(pair),n)
    const preview=await both('explicit-preview',{preview:true})
    assert(strokes(preview)<n)
    const strand = async value => {
      const menu = page.locator('#plot-settings summary')
      await menu.click()
      await $('plot-strand').selectOption(value)
      await menu.click()
    }
    await strand('-1')
    const minus=await both('reverse',{width:1.5,font:'Arial'})
    assert.equal(strokes(minus),Math.ceil(n/2))
    await save('bitmap','png')
    await app.evaluate(({dialog})=>{dialog.showSaveDialog=async()=>({canceled:true})})
    await $('export-view').click()
    await $('vector-type').selectOption('PDF')
    await $('save-vector').click()
    await page.locator('#save-vector:enabled').waitFor()
    assert(await $('vector-status').isHidden())
    await page.keyboard.press('Escape')
    await strand('0')
    const q='ACGT'.repeat(6000)
    const target=Array.from(q,(c,i)=>i%1000<250&&i%3===0?'C':c).join('')
    const queryFile=await write('窗口.fa','>chrA\n'+q+'\n')
    const targetFile=await write('目标.fa','>chrB\n'+target+'\n')
    const paf=await write('窗口.目标.paf','chrA\t24000\t0\t24000\t+\tchrB\t24000\t0\t24000\t22500\t24000\t60\tcg:Z:24000M\n')
    const gff=await write('注释.gff3.gz',gzipSync(
      '##gff-version 3\nchrA\tx\tgene\t801\t16400\t.\t+\t.\tID=g1;Name=测试基因\n'+
      'chrA\tx\tmRNA\t901\t16300\t.\t+\t.\tID=tx1;Parent=g1\n'+
      'chrA\tx\texon\t901\t4400\t.\t+\t.\tParent=tx1\n'+
      'chrA\tx\tCDS\t1001\t4200\t.\t+\t0\tParent=tx1\n'+
      'chrA\tx\texon\t12001\t16300\t.\t+\t.\tParent=tx1\n'+
      'chrA\tx\tCDS\t12101\t16100\t.\t+\t0\tParent=tx1\n'))
    await load(paf,queryFile,targetFile)
    await page.locator('[data-compare-mode=tracks]').click()
    await $('convert-track-gff').click()
    await pick($('gff-choose'),gff)
    await $('gff-advanced').evaluate(el=>{el.open=true})
    await page.waitForFunction(()=>[...document.getElementById('gff-feature').options].some(o=>o.value==='gene'))
    await $('gff-advanced').evaluate(el=>{el.open=false})
    await $('gff-convert').click()
    await $('track-gff-dialog').waitFor({state:'hidden'})
    await page.locator('#export-view:enabled').waitFor()
    const tracks = await both('tracks-gff',{font:'Microsoft YaHei',width:1})
    assert.match(tracks,/C[-\d.]/)
    assert.match(tracks,/GFF/)
    await $('track-identity').click()
    await $('identity-description').waitFor()
    await page.locator('#export-view:enabled').waitFor()
    const similarity=await both('similarity')
    assert((similarity.match(/L/g)||[]).length>100)
    await $('open-query-assembly').click()
    await $('genome-track-legend').waitFor()
    const assembly=await both('assembly',{assembly:true})
    assert.match(assembly,/测试基因/)
    await language('en')
    await both('assembly-en',{assembly:true})
    // Supply synthetic readings through IPC in this disposable instance only.
    await app.evaluate(({ipcMain,BrowserWindow})=>{
      const batch={id:'monitor-fixture',title:'Monitor',label:'Monitor',created:Date.now(),
        state:'running',destination:'本机',tier:'High',mode:'1vn',total:1,threads:1,concurrency:1,
        items:[],offset:0,counts:{queued:0,running:1,done:0,failed:0,cancelled:0}}
      ipcMain.removeHandler('batch-page')
      ipcMain.handle('batch-page',()=>batch)
      ipcMain.removeHandler('batch-monitor')
      ipcMain.handle('batch-monitor',()=>({at:Date.now(),cpu:30,poolCpu:12,memoryUsed:4e9,memoryTotal:16e9,allocated:1}))
      BrowserWindow.getAllWindows()[0].webContents.send('batch-changed',batch)
    })
    await $('utilities-tab').click()
    await page.locator('[data-utility="batch"]').click()
    if(!await $('batch-monitor').isVisible())await $('batch-history').selectOption('monitor-fixture')
    await page.locator('#batch-monitor-export:enabled').waitFor()
    assert(await $('browser-view').isHidden())
    assert.match(await both('resources',{monitor:true}),/System CPU/)
    assert.deepEqual(errors,[])
    console.log('Verified vector exports, all '+n+' alignments, GFF, assembly, keyboard navigation, cancel and PNG')
  } finally {await app.close()}
}
main().catch(error=>{console.error(error);process.exitCode=1})

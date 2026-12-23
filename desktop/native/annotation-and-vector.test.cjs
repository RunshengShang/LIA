const test = require('node:test')
const assert = require('node:assert/strict')
const { Worker } = require('node:worker_threads')
const { mkdtemp, writeFile, readFile, rm } = require('node:fs/promises')
const { join } = require('node:path')
const { tmpdir } = require('node:os')
const { gzipSync } = require('node:zlib')
const { gffMetadata, gffToBed } = require('../utilities.cjs')
const { TrackReader } = require('../track-reader.cjs')

async function workspace(t) {
  const dir = await mkdtemp(join(tmpdir(), 'lia-browser-test-'))
  t.after(() => rm(dir, { recursive: true, force: true }))
  return dir
}
function call(file, workerData) {
  return new Promise((resolve, reject) => {
    const worker = new Worker(join(__dirname, '..', file), { workerData })
    worker.on('message', data => {
      if (data.progress) return
      if (data.error) reject(new Error(data.error))
      else resolve(file === 'comparison-worker.cjs' ? data.value : data)
    })
    worker.once('error', reject)
  })
}
test('GFF batches keep BOM, CRLF split at a chunk, Unicode, quotes and BED clipping', async t => {
  const dir = await workspace(t)
  const header = '\ufeff##gff-version 3\r\n##sequence-region chrA 1 999\r\n#'
  const lines = [
    header + 'a'.repeat(262143 - Buffer.byteLength(header)),
    'chrA\ts\tgene\t9\t29\t.\t-\t.\tID=g;Name=%E9%B8%9F%20A',
    'chrA\ts\texon\t11\t15\t.\t-\t.\tParent=g',
    'chrB\ts\tgene\t7\t99\t.\t+\t.\tgene_id "B"; gene_name "B;二";',
    '##FASTA', '>chr3', 'chr3\ts\tnot_a_record',
  ]
  for (const [index, separator] of ['\r\n', '\n', '\r'].entries()) {
    const src = join(dir, 'input'+index+'.gff3'+(index===1 ? '.gz' : ''))
    const text = lines.join(separator)
    await writeFile(src, index===1 ? gzipSync(text) : text)
    assert.deepEqual(await gffMetadata(src), { sequences: ['chrA','chrB'], types: ['exon','gene'] })
    const bed = src+'.bed'
    const region = { sequence: 'chrA', start: 10, end: 20, rebase: true }
    const result = await gffToBed(src,bed,'gene',region)
    assert.deepEqual([result.rows,result.filtered,result.outside,result.clipped], [1,1,1,1])
    assert.equal(await readFile(bed,'utf8'),'chrA\t0\t11\t鸟 A\t0\t-\n')
    const all = bed+'.all'
    await gffToBed(src,all,'',null)
    assert.match(await readFile(all,'utf8'), /chrB\t6\t99\tB;二\t0\t\+\n$/)
  }
  const bad = join(dir,'bad.gff3')
  await writeFile(bad, '##gff-version 3\r\nchr1\ts\tgene\t0\t1\t.\t+\t.\tID=x')
  await assert.rejects(gffToBed(bad,bad+'.bed','',null),/2/)
  await assert.rejects(readFile(bad+'.bed'), {code:'ENOENT'})
})

test('annotation span indexes retain unsorted, nested, orphan and synthetic gene records',async t=>{
  const dir=await workspace(t)
  const source={file:join(dir,'genes.gff3.gz'),db:join(dir,'genes.sqlite'),annotation:{}}
  const annotations=[
    'chrA\ts\texon\t110\t170\t.\t+\t.\tParent=tx1,tx2',
    'chrA\ts\tCDS\t130\t150\t.\t+\t0\tParent=tx1',
    'chrB\ts\tmRNA\t100\t200\t.\t+\t.\tID=tx1;Parent=long',
    'chrA\ts\tmRNA\t100\t200\t.\t+\t.\tID=tx1;Parent=long',
    'chrA\ts\tmRNA\t110\t170\t.\t+\t.\tID=tx2;Parent=long',
    'chrA\ts\tgene\t31\t99\t.\t+\t.\tID=short',
    'chrA\ts\tgene\t1\t1500000\t.\t+\t.\tID=long',
    'chrC\ts\texon\t8\t13\t.\t-\t.\tgene_id "G"; transcript_id "T"; gene_name "Synth";',
    'chrC\ts\texon\t1\t4\t.\t-\t.\tgene_id "G"; transcript_id "T"; gene_name "Synth";',
    'chrD\ts\tCDS\t42\t42\t.\t-\t0\tID=singleton',
  ]
  await writeFile(source.file,gzipSync(annotations.join('\n')))
  const send=(action,region)=>call('track-worker.cjs',{...source,action,region})
  const initial=await send('index')
  assert.equal(initial.count,annotations.length+1)
  assert.deepEqual(await send('index'),initial)
  const get=(sequence,start,end,mode='overview')=>send('region',{sequence,start,end,mode})
  assert.equal((await get('chrA',98,99)).total,2)
  assert.equal((await get('chrA',99,100)).total,1)
  const far=await get('chrA',1499999,1500000)
  assert.equal(far.total,1)
  assert.equal((await get('chrA',1500000,1500001)).total,0)
  assert.deepEqual((await send('family',{id:far.rows[0].id})).rows.map(r=>r.id),[4,1,5,2])
  assert.equal((await get('chrB',100,104)).rows[0].kind,'mrna')
  const synth=(await get('chrC',5,6)).rows[0]
  assert.deepEqual([synth.kind,synth.start,synth.end,synth.info.gene],['gene',0,13,'Synth'])
  assert.equal((await get('chrD',41,42)).total,1)
  assert.equal((await get('chrD',42,43)).total,0)
  const peaks=await get('chrA',110,160,'peaks')
  assert.equal(peaks.hasCoding,true)
  assert.deepEqual(peaks.rows.filter(r=>r.kind==='inferred-utr').map(r=>[r.start,r.end]),[[110,129],[150,160]])
  assert.deepEqual((await get('chrA',121,122,'detail')).lanes.find(r=>r.kind==='exon').rows.map(r=>r.id),[1])
})

test('transcripts with identical endpoints retain each ID and parent across lane and density queries', async t => {
  const dir = await workspace(t)
  const source = { file: join(dir,'ties.gff3'), db: join(dir,'ties.sqlite'), annotation: {} }
  const rows = ['chr1\ts\tgene\t10\t250\t.\t+\t.\tID=g']
  for (let i = 0; i < 64; i++)
    rows.push('chr1\ts\tmRNA\t20\t240\t.\t+\t.\tID=tx' + i + ';Parent=g')
  for (let i = 0; i < 2250; i++)
    rows.push('chr1\ts\texon\t24\t224\t.\t+\t.\tParent=tx' + (i % 64))
  await writeFile(source.file, rows.join('\n'))
  const send = (action, region) => call('track-worker.cjs',{...source,action,region})
  assert.equal((await send('index')).count, rows.length)
  const range = {sequence:'chr1',start:0,end:400}
  const { lanes } = await send('region',range)
  const rna = lanes.find(l => l.kind === 'mrna')
  const exon = lanes.find(l => l.kind === 'exon')
  assert.equal(rna.total,64)
  assert.deepEqual(rna.rows.map(r => r.id).sort((a,b)=>a-b), Array.from({length:64},(_,i)=>i+2))
  assert.ok(rna.rows.every(r => r.start === 19 && r.end === 240))
  assert.equal(exon.total,2250)
  assert.deepEqual(exon.bins, Array.from({length:200},(_,i)=>[i >= 11 && i < 112 ? 2250 : 0,0]))
  const overview = await send('region',{...range,mode:'overview'})
  assert.deepEqual(overview.rows.map(r=>r.id),[1])
  const family = await send('family',{id:1})
  assert.equal(family.rows.filter(r=>r.kind==='mrna').length,64)
})

test('vector queries keep all source coordinates beyond both preview limits and honor filters',async t=>{
  const dir=await workspace(t)
  const file=join(dir,'Q.T.paf'),database=join(dir,'blocks.sqlite')
  const size=1000000
  const n=9201
  const records=Array.from({length:n},(_,i)=>{
    const start=i*100,len=i%2?20:9
    return ['q1',size,start,start+len,i%3?'+':'-','t1',size,start+4,start+4+len,len,len,60].join('\t')
  })
  records.push('q2\t200\t2\t12\t-\tt2\t100\t17\t27\t10\t10\t60')
  await writeFile(file,records.join('\n')+'\n')
  const meta=await call('comparison-worker.cjs',{action:'index',database,source:{file,kind:'external'}})
  assert.equal(meta.blocks,n+1)
  const reader=new TrackReader('comparison-worker.cjs')
  try {
    const request=(action,region)=>reader.request(action,{db:database},region)
    const whole={whole:true,a:0,b:size+200,c:0,d:size+100,min:0,strand:0}
    const pair={q:1,t:1,a:0,b:size,c:0,d:size,min:0,strand:0}
    const atlas=await request('plot',whole)
    assert.equal(atlas.count,n+1)
    assert.deepEqual(atlas.chunks.map(c=>c.length),[8192*6,(n+1-8192)*6])
    const plot=await request('plot',pair)
    const preview=await request('region',pair)
    assert.equal(plot.count,n)
    assert.equal(preview.count,n)
    assert(preview.top.length<plot.count && preview.bins.length)
    const end=await request('plot',{...whole,a:size,c:size})
    assert.deepEqual([...end.chunks[0]],[n+1,size+2,size+12,size+17,size+27,-1])
    for(const scope of [pair,whole]){
      const part=await request('plot',{...scope,a:301,b:1100,c:305,d:1104,min:15,strand:-1})
      assert.equal(part.count,2)
      const values=part.chunks[0]
      const rows=Array.from({length:part.count},(_,i)=>Array.from(values.slice(6*i,6*i+6)))
      assert.deepEqual(rows.sort((a,b)=>a[0]-b[0]),[[4,300,320,304,324,-1],[10,900,920,904,924,-1]])
    }
    await assert.rejects(request('plot',{...whole,a:-1}))
  } finally { await reader.close() }
})

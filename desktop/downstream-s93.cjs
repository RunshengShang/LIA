'use strict'
const fs = require('node:fs/promises')
const { createReadStream, constants } = require('node:fs')
const { createGunzip } = require('node:zlib')
const { createInterface } = require('node:readline')
const path = require('node:path')
const { fasta } = require('./comparison-io.cjs')
const id = 'lia-r261-s93'
const legacyId = 'lia-r261-s91'
const profiles = Object.freeze(['auto', 'Lite', 'Medium', 'High', 'Max'])
const methods = Object.freeze(['one-to-one', 'query-to-many', 'target-to-many'])
const engine = require('./linux-engine.cjs')
const { kernelName: version, bundle } = engine
const maf = /\.maf(?:\.gz)?$/i

function resolve(session, spec) {
  if (spec.operation !== 'normalize') return spec
  const source = session.jobs.find(
    (j) => j.operation === 'align' && j.state === 'done' && j.output === spec.raw
  )
  if (!['Max', 'Auto'].includes(source?.tier) && ![id, legacyId].includes(spec.projectionEngineId))
    return spec
  const profile =
    spec.projection === 'one-to-one' || source?.tier === 'Auto'
      ? 'auto'
      : (source?.tier ?? spec.downstreamProfile ?? 'auto')
  if (!profiles.includes(profile)) throw Error('无效的下游分析档位。')
  return {
    ...spec,
    projectionEngineId: id,
    projectionEngineVersion: version,
    downstreamProfile: profile,
    projectionParameters: undefined,
  }
}
async function inspect() {
  await engine.inspect()
  return {
    id,
    name: 'LIA Adaptive',
    version,
    kind: 'r261-s93',
    methods: [...methods],
    ready: true,
    payload: { bundle },
  }
}
function int(s) {
  if (!/^\d+$/.test(s)) throw Error('MAF 坐标无效。')
  const n = Number(s)
  if (n > 2147483647) throw Error('MAF 坐标超出下游支持的范围。')
  return n
}
function matchName(name, names) {
  if (names.has(name)) return name
  const hits = []
  for (let dot = name.indexOf('.'); dot >= 0; dot = name.indexOf('.', dot + 1)) {
    const suffix = name.slice(dot + 1)
    if (names.has(suffix)) hits.push(suffix)
  }
  if (hits.length !== 1) throw Error('MAF 序列标识无法唯一匹配到选中的 FASTA。')
  return hits[0]
}
function row(parts, names) {
  const [_, label, start, size, sign, total, text] = parts
  if (parts.length !== 7 || !['+', '-'].includes(sign) || !/^[A-Za-z-]+$/.test(text))
    throw Error('MAF 序列行无效。')
  const name = matchName(label, names),
    i = int(start),
    n = int(size),
    srcLen = int(total)
  if (
    !n ||
    names.get(name) !== srcLen ||
    i + n > srcLen ||
    text.length - (text.match(/-/g)?.length ?? 0) !== n
  )
    throw Error('MAF 坐标或序列长度与选中的 FASTA 不一致。')
  return {
    name,
    start: sign === '+' ? i : srcLen - i - n,
    end: sign === '+' ? i + n : srcLen - i,
    sign,
    text,
    n,
  }
}
function general(q, t, value) {
  if (q.text.length !== t.text.length) throw Error('MAF 两行的对齐列数不一致。')
  const ops = []
  let code = '',
    n = 0,
    paired = 0
  for (let k = 0; k < q.text.length; k++) {
    const i = q.sign === '+' ? k : q.text.length - k - 1
    if (q.text[i] === '-' && t.text[i] === '-') throw Error('MAF 含有双缺口列。')
    const x = q.text[i] === '-' ? 'd' : t.text[i] === '-' ? 'i' : 'm'
    if (x === 'm') paired++
    if (x !== code) {
      if (n) ops.push(n + code)
      n = 0
      code = x
    }
    n++
  }
  if (n) ops.push(n + code)
  if (!paired) throw Error('MAF 区块没有双侧匹配列。')
  const score = value === undefined ? paired : Number(value)
  if (!Number.isFinite(score) || Math.abs(score) > 2000 * (q.n + t.n))
    throw Error('MAF 区块分值超出下游范围。')
  return (
    [
      Math.round(score),
      q.name,
      q.start,
      q.end,
      q.sign === t.sign ? '+' : '-',
      t.name,
      t.start,
      t.end,
      ops.join(''),
    ].join('\t') + '\n'
  )
}
async function stageMaf(file, query, target, dir, signal) {
  if (!maf.test(file)) throw Error('仅接受独立 MAF 或 MAF.gz 文件。')
  const [qs, ts] = await Promise.all([fasta(query), fasta(target)])
  if (!qs.size || !ts.size || qs.size * ts.size > 100000)
    throw Error('MAF 输入为空或序列组合过多。')
  signal.throwIfAborted()
  await fs.mkdir(dir)
  const pairs = new Map(),
    manifest = await fs.open(path.join(dir, 'pairs.tsv'), 'wx')
  try {
    await manifest.write('query\ttarget\toutput\n')
    for (const q of qs.keys())
      for (const t of ts.keys()) {
        signal.throwIfAborted()
        const name = pairs.size + '.general'
        pairs.set(JSON.stringify([q, t]), name)
        await fs.writeFile(path.join(dir, name), '', { flag: 'wx' })
        await manifest.write(q + '\t' + t + '\t' + name + '\n')
      }
  } finally {
    await manifest.close()
  }
  const input = createReadStream(file, { signal }),
    inputZip = /.gz$/i.test(file) ? createGunzip() : null
  if (inputZip) input.on('error', (e) => inputZip.destroy(e))
  const stream = inputZip ? input.pipe(inputZip) : input
  const lines = createInterface({ input: stream, crlfDelay: Infinity })
  let data = null,
    count = 0
  const flush = async () => {
    if (!data) return
    if (data.rows.length !== 2) throw Error('仅支持严格的双序列 MAF 区块。')
    const [q, t] = [row(data.rows[0], qs), row(data.rows[1], ts)]
    await fs.appendFile(
      path.join(dir, pairs.get(JSON.stringify([q.name, t.name]))),
      general(q, t, data.score)
    )
    data = null
    count++
  }
  try {
    for await (const line of lines) {
      signal.throwIfAborted()
      const l = line.trim()
      if (!l) {
        await flush()
        continue
      }
      if (l.startsWith('#')) continue
      const f = l.split(/\s+/)
      if (f[0] === 'a') {
        await flush()
        data = { rows: [], score: l.match(/(?:^|\s)score=(\S+)/)?.[1] }
      } else if (f[0] === 's') {
        if (!data || data.rows.length === 2) throw Error('仅支持严格的双序列 MAF 区块。')
        data.rows.push(f)
      } else if (!['q', 'i', 'e'].includes(f[0])) throw Error('无法读取 MAF 区块。')
    }
    await flush()
    if (!count) throw Error('MAF 没有可分析的双序列区块。')
  } finally {
    lines.close()
    stream.destroy()
    input.destroy()
  }
  return count
}
async function run(job, runtime, controller) {
  const { signal } = controller
  if (
    !profiles.includes(job.downstreamProfile) ||
    !methods.includes(job.projection) ||
    runtime.bundle !== bundle ||
    (job.projection === 'one-to-one' && job.downstreamProfile !== 'auto')
  )
    throw Error('下游分析设置无效。')
  signal.throwIfAborted()
  const work = await fs.mkdtemp(path.join(job.root, '.lia-s93-'))
  try {
    const dest = path.join(work, 'result')
    const raw = maf.test(job.raw) ? path.join(work, 'raw-maf') : job.raw
    if (raw !== job.raw) await stageMaf(job.raw, job.query.path, job.target.path, raw, signal)
    await engine.runJob(
      { ...job, raw, root: work, output: dest, payload: { linuxBundle: bundle } },
      controller
    )
    signal.throwIfAborted()
    for (const f of [
      'primary.maf',
      'primary-edges.tsv',
      'primary.chain',
      'projection.json',
      'selection.json',
    ])
      if (!(await fs.stat(path.join(dest, f))).isFile()) throw Error('LIA 下游结果不完整。')
    const receipt = JSON.parse(await fs.readFile(path.join(dest, 'selection.json'), 'utf8'))
    const report = JSON.parse(await fs.readFile(path.join(dest, 'projection.json'), 'utf8'))
    if (
      report.version !== version ||
      receipt.policy?.mode !== job.projection ||
      !profiles.includes(receipt.policy?.upstream_search_mode) ||
      (job.downstreamProfile !== 'auto' &&
        receipt.policy.upstream_search_mode !== job.downstreamProfile)
    )
      throw Error('LIA 下游模式与请求不一致。')
    const previous = await fs.lstat(job.output).catch((error) => {
      if (error.code !== 'ENOENT') throw error
    })
    if (previous) throw Error('下游结果目录已存在。')
    signal.throwIfAborted()
    await fs.rename(dest, job.output)
  } finally {
    await fs.rm(work, { recursive: true, force: true })
  }
}
module.exports = { id, legacyId, version, profiles, methods, maf, resolve, inspect, stageMaf, run }

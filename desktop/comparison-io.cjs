const { createReadStream } = require('node:fs')
const fs = require('node:fs/promises')
const path = require('node:path')
const { createGunzip } = require('node:zlib')
const { createInterface } = require('node:readline')

function format(file) {
  return path.extname(file.replace(/\.gz$/i, '')).toLowerCase().slice(1)
}
function stream(file) {
  const input = createReadStream(file)
  if (!file.toLowerCase().endsWith('.gz')) return input
  const zip = createGunzip()
  input.on('error', (error) => zip.destroy(error))
  return input.pipe(zip)
}
async function* lines(file) {
  const input = stream(file)
  const reader = createInterface({ input, crlfDelay: Infinity })
  try {
    yield* reader
  } finally {
    reader.close()
    input.destroy()
  }
}
function int(value) {
  if (typeof value !== 'number' && (typeof value !== 'string' || !/^\d+$/.test(value)))
    throw new Error('无效的坐标或长度 ' + value)
  const n = Number(value)
  if (!Number.isSafeInteger(n) || n < 0) throw new Error('坐标超出范围 ' + value)
  return n
}
function parseStrand(strand) {
  if (strand !== '+' && strand !== '-') throw new Error('无效的链向 ' + strand)
  return strand
}

async function fasta(file, tick) {
  const entries = new Map()
  if (!file) return entries
  if (format(file) === 'sizes' || format(file) === 'fai') {
    for await (const line of lines(file)) {
      if (!line.trim()) continue
      const [name, length] = line.trim().split(/\s+/)
      if (entries.has(name) || !int(length)) throw new Error('重复或空序列 ' + name)
      entries.set(name, int(length))
    }
    return entries
  }
  // Sequence bytes are counted in bounded chunks, including unwrapped FASTA records.
  let name = null,
    size = 0,
    prefix = true,
    header = null,
    first = true,
    read = 0
  for await (let chunk of stream(file)) {
    read += chunk.length
    if (first && chunk.subarray(0, 3).equals(Buffer.from([239, 187, 191])))
      chunk = chunk.subarray(3)
    first = false
    for (let at = 0; at < chunk.length;) {
      if (prefix && chunk[at] === 62) {
        if (name !== null) {
          if (!size) throw new Error('空 FASTA 记录 ' + name)
          entries.set(name, size)
        }
        header = ''
        size = 0
      }
      const newline = chunk.indexOf(10, at)
      const end = newline < 0 ? chunk.length : newline
      if (header !== null) {
        header += chunk.subarray(at, end).toString('latin1')
        if (header.length > 1024 * 1024) throw new Error('FASTA 标题过长')
        if (newline >= 0) {
          name = Buffer.from(header, 'latin1').toString('utf8').slice(1).trim().split(/\s+/)[0]
          if (!name || entries.has(name)) throw new Error('重复或无效的 FASTA 标识 ' + name)
          header = null
        }
      } else {
        for (let i = at; i < end; i++) {
          if (chunk[i] === 32 || chunk[i] === 13 || chunk[i] === 9) continue
          if (name === null) throw new Error('序列缺少 FASTA 标题')
          size++
        }
      }
      at = end + (newline >= 0 ? 1 : 0)
      prefix = newline >= 0
    }
    if (tick) tick(read)
  }
  if (!name || !size || header !== null) throw new Error('空或不完整的 FASTA')
  entries.set(name, size)
  return entries
}

function oriented(start, end, strand, length) {
  start = int(start)
  end = int(end)
  if (start >= end) throw new Error('无效的半开区间')
  if (strand === '+') return [start, end]
  if (length == null) throw new Error('反链需要目标组装的 FASTA 或染色体长度文件')
  return [int(length) - end, int(length) - start]
}
function row(q, a, b, t, c, d, strand, paired, extra = {}) {
  if (!q || !t) throw new Error('缺少序列标识')
  a = int(a)
  b = int(b)
  c = int(c)
  d = int(d)
  if (a >= b || c >= d) throw new Error('比对区间为空')
  return { q, a, b, t, c, d, s: parseStrand(strand), paired, ...extra }
}

function cigar(text, qSpan, tSpan) {
  let q = 0,
    t = 0,
    count = 0,
    cursor = 0
  for (const m of text.matchAll(/(\d+)([mid])/g)) {
    if (m.index !== cursor) throw new Error('无效 GENERAL CIGAR')
    const n = int(m[1])
    if (!n) throw new Error('CIGAR 长度为零')
    if (m[2] !== 'd') q += n
    if (m[2] !== 'i') t += n
    if (m[2] === 'm') count += n
    cursor += m[0].length
  }
  if (cursor !== text.length || q !== qSpan || t !== tSpan)
    throw new Error('GENERAL CIGAR 与区间不一致')
  return count
}

async function* raw(dir) {
  let first = true
  const seen = new Set()
  for await (const descriptor of lines(path.join(dir, 'pairs.tsv'))) {
    if (first) {
      first = false
      if (descriptor !== 'query\ttarget\toutput') throw new Error('无法识别原始比对清单 pairs.tsv')
      continue
    }
    if (!descriptor.trim()) continue
    const [q, t, file] = descriptor.split('\t')
    if (!file || path.basename(file) !== file || seen.has(file))
      throw new Error('原始比对清单有无效或重复文件')
    seen.add(file)
    const p = path.join(dir, file)
    if (!(await fs.lstat(p)).isFile()) throw new Error('比对数据必须是普通文件')
    for await (const line of lines(p)) {
      if (!line.trim()) continue
      const v = line.split('\t')
      if (v.length !== 9 || v[1] !== q || v[5] !== t)
        throw new Error('GENERAL 中的序列与清单不一致')
      const [c, d] = [int(v[6]), int(v[7])]
      const paired = cigar(v[8], int(v[3]) - int(v[2]), int(v[7]) - int(v[6]))
      if (paired)
        yield row(q, v[2], v[3], t, c, d, v[4], paired, {
          score: Number(v[0]),
          cigar: v[8],
          label: 'GENERAL',
        })
    }
  }
  if (first) throw new Error('空的比对清单')
}

async function* fromMaf(file) {
  let seq = []
  const flush = () => {
    if (seq.length < 2) return null
    const [q, t] = seq
    const [qSize, tSize] = [int(q[2]), int(t[2])]
    if (q[5].length !== t[5].length) throw new Error('MAF 两行的比对列数不一致')
    let paired = 0,
      identical = 0,
      qObserved = 0,
      tObserved = 0
    const ops = []
    for (let i = 0; i < q[5].length; i++) {
      qObserved += Number(q[5][i] !== '-')
      tObserved += Number(t[5][i] !== '-')
      if (q[5][i] === '-' && t[5][i] === '-') continue
      const op = q[5][i] === '-' ? 'd' : t[5][i] === '-' ? 'i' : 'm'
      if (ops.length && ops.at(-1)[1] === op) ops.at(-1)[0]++
      else ops.push([1, op])
      if (op === 'm') {
        paired++
        if (
          q[5][i].toUpperCase() === t[5][i].toUpperCase() &&
          'ACGT'.includes(q[5][i].toUpperCase())
        )
          identical++
      }
    }
    if (qObserved !== qSize || tObserved !== tSize)
      throw new Error('MAF 的 size 必须等于比对文本中的非缺口碱基数')
    if (!qSize || !tSize || !paired) return null
    const [a, b] = oriented(q[1], int(q[1]) + qSize, parseStrand(q[3]), q[4])
    const [c, d] = oriented(t[1], int(t[1]) + tSize, parseStrand(t[3]), t[4])
    if (t[3] === '-') ops.reverse()
    const cigarText = ops.map((op) => op.join('')).join('')
    return row(q[0], a, b, t[0], c, d, q[3] === t[3] ? '+' : '-', paired, {
      qLen: int(q[4]),
      tLen: int(t[4]),
      identity: identical / paired,
      cigar: cigarText,
      label: 'MAF',
    })
  }
  for await (const line of lines(file)) {
    const value = line.trim()
    if (!value || /^a(?:\s|$)/.test(value)) {
      const result = flush()
      if (result) yield result
      seq = []
    } else if (/^s\s/.test(value)) {
      const cells = value.split(/\s+/).slice(1)
      if (cells.length !== 6) throw new Error('无效 MAF 序列行')
      if (seq.length >= 2) throw new Error('请选择含两套组装的 pairwise MAF')
      seq.push(cells)
    }
  }
  const result = flush()
  if (result) yield result
}

async function* fromChain(file) {
  let head,
    a,
    c,
    paired,
    segments,
    n = 0
  for await (const line of lines(file)) {
    const text = line.trim()
    if (!text || text.startsWith('#')) continue
    const v = text.split(/\s+/)
    if (v[0] === 'chain') {
      if (head || v.length !== 13 || v[4] !== '+') throw new Error('不完整或无效的 chain 文件')
      head = v
      a = int(v[5])
      c = int(v[10])
      paired = 0
      segments = []
      n++
    } else {
      if (!head || ![1, 3].includes(v.length)) throw new Error('意外的 chain 区块')
      const len = int(v[0])
      if (!len) throw new Error('空 chain 区块')
      const tLen = int(head[8])
      const c0 = head[9] === '-' ? tLen - c - len : c
      segments.push([a, c0, len])
      paired += len
      if (segments.length === 2048 || v.length === 1) {
        yield { segments, chain: n }
        segments = []
      }
      a += len
      c += len
      if (v.length === 3) {
        a += int(v[1])
        c += int(v[2])
      } else {
        if (a !== int(head[6]) || c !== int(head[11])) throw new Error('chain 区块端点与标题不一致')
        const [lo, hi] = oriented(head[10], head[11], head[9], tLen)
        yield row(head[2], head[5], head[6], head[7], lo, hi, head[9], paired, {
          qLen: int(head[3]),
          tLen,
          score: Number(head[1]),
          label: 'UCSC chain',
          chain: n,
          sourceId: head[12],
        })
        head = null
      }
    }
  }
  if (head) throw new Error('chain 在最后一个区块结束前截断')
}

async function* delimited(file, type, target) {
  let first = true
  for await (const line of lines(file)) {
    if (!line.trim() || line.startsWith('#')) continue
    const v = line.split('\t')
    if (type === 'paf') {
      if (v.length < 12) throw new Error('无效 PAF 记录')
      const match = int(v[9]),
        length = int(v[10])
      if (match > length || !length) throw new Error('无效 PAF 匹配统计')
      const cg = v
        .slice(12)
        .find((field) => field.startsWith('cg:Z:'))
        ?.slice(5)
      const cigarText =
        cg && /^(?:[1-9][0-9]*[M=XIDN])+$/.test(cg)
          ? cg.replace(/[M=X]/g, 'm').replace(/I/g, 'i').replace(/[DN]/g, 'd')
          : null
      const paired = cigarText
        ? cigar(cigarText, int(v[3]) - int(v[2]), int(v[8]) - int(v[7]))
        : null
      yield row(v[0], v[2], v[3], v[5], v[7], v[8], v[4], paired, {
        qLen: int(v[1]),
        tLen: int(v[6]),
        identity: match / length,
        cigar: cigarText,
        label: 'PAF',
      })
    } else if (first) {
      if (v[0] !== 'reference' || v[1] !== 'start' || v[5] !== 'oriented_start')
        throw new Error('需要 LIA1.0.0 primary-edges.tsv')
    } else {
      if (v.length < 10) throw new Error('不完整的投影记录')
      const [c, d] = oriented(v[5], v[6], v[4], target.get(v[3]))
      if (int(v[2]) - int(v[1]) !== d - c) throw new Error('投影区块长度不一致')
      yield row(v[0], v[1], v[2], v[3], c, d, v[4], d - c, { label: v[9] })
    }
    first = false
  }
}

async function* parse(source, tSizes) {
  if (source.kind === 'raw') return yield* raw(source.file)
  const type = format(source.file)
  if (type === 'chain') return yield* fromChain(source.file)
  if (type === 'maf') return yield* fromMaf(source.file)
  if (type === 'paf' || type === 'tsv') return yield* delimited(source.file, type, tSizes)
  throw new Error('支持 UCSC chain、PAF、pairwise MAF 和 LIA1.0.0 投影 TSV')
}
module.exports = { fasta, parse, format }

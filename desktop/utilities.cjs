const fs = require('node:fs/promises')
const path = require('node:path')
const { createReadStream, createWriteStream } = require('node:fs')
const { randomUUID } = require('node:crypto')
const { pipeline } = require('node:stream/promises')
const { createGunzip } = require('node:zlib')

const fastaName = /\.(?:fa|fasta|fna|fas|fsa)(?:\.gz)?$/i
const compressed = (file) => /\.gz$/i.test(file)

async function fastaHeader(file) {
  const stream = createReadStream(file, { highWaterMark: 8192 })
  const input = compressed(file) ? stream.pipe(createGunzip()) : stream
  if (input !== stream) stream.on('error', (error) => input.destroy(error))
  try {
    for await (const chunk of input) return /^\s*>\s*\S/.test(chunk.toString('utf8'))
    return false
  } finally {
    stream.destroy()
  }
}

async function scanFasta(root) {
  const files = []
  const unreadable = []
  const pending = [root]
  while (pending.length) {
    const dir = pending.pop()
    const candidates = []
    for (const entry of await fs.readdir(dir, { withFileTypes: true })) {
      const file = path.join(dir, entry.name)
      if (entry.isDirectory()) pending.push(file)
      else if (entry.isFile() && fastaName.test(entry.name))
        candidates.push({ file, name: entry.name })
    }
    // Limit concurrent reads; retain directory traversal order for invalid
    // entries and the stable ordering of equivalent file labels.
    for (let i = 0; i < candidates.length; i += 8) {
      const results = await Promise.all(
        candidates.slice(i, i + 8).map(async ({ file, name }) => {
          const label = path.relative(root, file)
          try {
            const stat = await fs.stat(file)
            if (!(await fastaHeader(file))) return label
            return { path: file, name, label, size: stat.size, modified: stat.mtimeMs }
          } catch {
            return label
          }
        })
      )
      for (const result of results) {
        if (typeof result === 'string') unreadable.push(result)
        else files.push(result)
      }
    }
  }
  const compare = new Intl.Collator('zh-CN', { numeric: true }).compare
  files.sort((a, b) => compare(a.label, b.label))
  return { files, unreadable }
}

function pairCount(length, mode) {
  return mode === '1vn' ? Math.max(0, length - 1) : (length * (length - 1)) / 2
}

function pairAt(length, mode, index) {
  if (mode === '1vn') return [0, index + 1]
  // Index the upper triangle, in row order, without storing every pair.
  const offset = (row) => (row * (2 * length - row - 1)) / 2
  let low = 0,
    high = length - 1
  while (high - low > 1) {
    const middle = Math.floor((low + high) / 2)
    if (offset(middle) <= index) low = middle
    else high = middle
  }
  return [low, low + 1 + index - offset(low)]
}

function gffAttributes(attributes) {
  const values = new Map()
  const decode = (value) => {
    if (!value.includes('%')) return value
    try {
      return decodeURIComponent(value)
    } catch {
      return value
    }
  }
  const fields = /["\\]/.test(attributes)
    ? attributes.match(/(?:[^;"\\]|\\.|"(?:[^"\\]|\\.)*")+/g) || []
    : attributes.split(';')
  for (const raw of fields) {
    const field = raw.trim()
    const eq = field.indexOf('=')
    if (eq > 0 && !/\s/.test(field.slice(0, eq))) {
      const key = field.slice(0, eq), value = field.slice(eq + 1)
      values.set(
        key,
        key === 'Parent' || key === 'Dbxref' ? value.split(',').map(decode) : decode(value)
      )
    } else {
      const quoted = field.match(/^(\S+)\s+"(.*)"$/)
      if (quoted) values.set(quoted[1], quoted[2].replace(/\\([\\"])/g, '$1'))
    }
  }
  return values
}

function bedName(values, feature) {
  return (
    (
      values.get('Name') || values.get('gene_name') || values.get('ID') ||
      values.get('transcript_id') || values.get('gene_id') || feature
    )
      .replace(/[\x00-\x1f\x7f]+/g, ' ')
      .trim() || feature
  )
}

// Decode once per chunk and keep promises off the per-feature hot path.
async function* gffLines(file, fatal) {
  const stream = createReadStream(file, { highWaterMark: 256 * 1024 })
  const input = compressed(file) ? stream.pipe(createGunzip({ chunkSize: 128 * 1024 })) : stream
  if (input !== stream) stream.on('error', (error) => input.destroy(error))
  const decoder = new TextDecoder('utf-8', { fatal })
  let tail = ''
  try {
    for await (const chunk of input) {
      const text = tail + decoder.decode(chunk, { stream: true })
      // Hold a trailing CR until the next chunk distinguishes CRLF from CR.
      const pending = text.endsWith('\r')
      const body = pending ? text.slice(0, -1) : text
      const lines = body.includes('\r') ? body.split(/\r\n?|\n/) : body.split('\n')
      tail = lines.pop() + (pending ? '\r' : '')
      yield lines
    }
    yield [(tail + decoder.decode()).replace(/\r$/, '')]
  } finally {
    input.destroy()
    stream.destroy()
  }
}
async function gffMetadata(file) {
  const sequences = new Set(),
    types = new Set()
  scan: for await (const lines of gffLines(file, false)) {
    for (const raw of lines) {
      const line = raw.replace(/^\uFEFF/, '')
      if (line.startsWith('#')) {
        if (/^##FASTA(?:\s|$)/.test(line)) break scan
        const definition = /^##sequence-region\s+(\S+)/.exec(line)
        if (definition) sequences.add(definition[1])
        continue
      }
      const first = line.indexOf('\t')
      const second = line.indexOf('\t', first + 1)
      const third = line.indexOf('\t', second + 1)
      if (first > 0 && second > first && third !== second + 1 && second + 1 < line.length) {
        sequences.add(line.slice(0, first))
        types.add(line.slice(second + 1, third < 0 ? undefined : third))
      }
    }
  }
  return { sequences: [...sequences], types: [...types].sort() }
}

function gffRegion(value) {
  if (value == null) return null
  const { sequence, start, end, rebase } = value
  if (
    typeof sequence !== 'string' ||
    !sequence.trim() ||
    /[\x00-\x20\x7f]/.test(sequence.trim()) ||
    !Number.isSafeInteger(start) ||
    start < 1 ||
    (end != null && (!Number.isSafeInteger(end) || end < start))
  )
    throw new Error('请选择染色体，输入有效的起止坐标。终点可留空。')
  return { sequence: sequence.trim(), start, end: end ?? null, rebase: rebase === true }
}

async function* gffBatches(
  source,
  feature,
  region,
  counts = { rows: 0, filtered: 0, outside: 0, clipped: 0 }
) {
  let lineNumber = 0
  function transform(line) {
    lineNumber++
    if (!line.trim() || line.startsWith('#')) return null
    const fields = line.split('\t')
    const [sequence, , type, from, to, , strand, phase, attributes = phase] = fields
    const start = Number(from),
      end = Number(to)
    if (
      fields.length < 8 ||
      fields.length > 9 ||
      !sequence ||
      !type ||
      !/^\d+$/.test(from) ||
      !/^\d+$/.test(to) ||
      !Number.isSafeInteger(start) ||
      !Number.isSafeInteger(end) ||
      start < 1 ||
      end < start
    )
      throw new Error('GFF 第 ' + lineNumber + ' 行的字段或坐标无效。')
    if (feature && feature !== type) {
      counts.filtered++
      return null
    }
    let left = start,
      right = end
    if (region) {
      if (
        sequence !== region.sequence ||
        end < region.start ||
        (region.end != null && start > region.end)
      ) {
        counts.outside++
        return null
      }
      left = Math.max(start, region.start)
      right = Math.min(end, region.end ?? end)
      if (left !== start || right !== end) counts.clipped++
    }
    counts.rows++
    const values = gffAttributes(attributes)
    return {
      sequence,
      type,
      start: left - 1,
      end: right,
      label: bedName(values, type),
      attributes: values,
      strand: strand === '+' || strand === '-' ? strand : '.',
    }
  }
  for await (const lines of gffLines(source, true)) {
    const batch = []
    let embedded = false
    for (const line of lines) {
      if (/^##FASTA(?:\s|$)/.test(line)) {
        embedded = true
        break
      }
      const row = transform(line)
      if (row) batch.push(row)
    }
    if (batch.length) yield batch
    if (embedded) break
  }
  if (!counts.rows)
    throw new Error(
      region
        ? '此染色体区间没有符合条件的注释。'
        : feature
          ? '找不到类型为 ' + feature + ' 的条目。'
          : '没有可转换的注释条目。'
    )
}

async function* gffFeatures(...args) {
  for await (const batch of gffBatches(...args)) yield* batch
}

async function gffToBed(source, destination, feature, region) {
  if (path.resolve(source).toLowerCase() === path.resolve(destination).toLowerCase())
    throw new Error('请为 BED 选择不同的文件名。')
  const temp = destination + '.' + randomUUID() + '.tmp'
  const counts = { rows: 0, filtered: 0, outside: 0, clipped: 0 }
  const offset = region?.rebase ? region.start - 1 : 0
  async function* toBed() {
    for await (const batch of gffBatches(source, feature, region, counts)) {
      let lines = ''
      for (const row of batch)
        lines += [row.sequence, row.start - offset, row.end - offset, row.label, 0, row.strand].join('\t') + '\n'
      yield lines
    }
  }
  try {
    await pipeline(toBed(), createWriteStream(temp, { flags: 'wx' }))
    await fs.rename(temp, destination)
    return {
      path: destination,
      name: path.basename(destination),
      ...counts,
      region: region || null,
    }
  } finally {
    await fs.rm(temp, { force: true }).catch(() => {})
  }
}

async function stageLocalFasta(file, output, signal) {
  if (!compressed(file)) return file
  await pipeline(
    createReadStream(file),
    createGunzip(),
    createWriteStream(output, { flags: 'wx' }),
    { signal }
  )
  return output
}

module.exports = {
  scanFasta,
  fastaName,
  fastaHeader,
  pairCount,
  pairAt,
  gffToBed,
  gffBatches,
  gffFeatures,
  gffMetadata,
  gffRegion,
  stageLocalFasta,
  compressed,
}

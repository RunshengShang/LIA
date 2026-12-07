const fs = require('node:fs/promises')
const { createReadStream, createWriteStream } = require('node:fs')
const { createGunzip } = require('node:zlib')
const { pipeline } = require('node:stream/promises')
const { randomUUID } = require('node:crypto')
const path = require('node:path')

const countsKeys = ['A', 'C', 'G', 'T', 'U', 'N', 'other']
const suffix = /\.(?:fa|fasta|fna|fas|fsa)(?:\.gz)?$/i

async function* tokens(file, signal, batchSequence = false) {
  const stream = createReadStream(file, { signal })
  const input = /\.gz$/i.test(file) ? stream.pipe(createGunzip()) : stream
  if (input !== stream) stream.on('error', (error) => input.destroy(error))
  let first = true,
    atStart = true,
    header = null,
    name = null,
    size = 0
  const names = new Set()
  try {
    for await (let chunk of input) {
      if (first && chunk.subarray(0, 3).equals(Buffer.from([239, 187, 191])))
        chunk = chunk.subarray(3)
      first = false
      let combined = '',
        combinedStart = 0
      for (let start = 0; start < chunk.length;) {
        if (atStart && chunk[start] === 62) {
          if (combined) {
            yield { name, start: combinedStart, data: combined }
            combined = ''
          }
          if (name && !size) throw new Error('FASTA 记录为空：' + name)
          header = ''
          size = 0
        }
        const newline = chunk.indexOf(10, start),
          end = newline < 0 ? chunk.length : newline
        const part = chunk.subarray(start, end)
        if (header !== null) {
          header += part.toString('latin1')
          if (header.length > 1024 * 1024) throw new Error('FASTA 标题过长。')
          if (newline >= 0) {
            const description = Buffer.from(header, 'latin1').toString('utf8').slice(1).trim()
            name = description.split(/\s+/, 1)[0]
            if (!name || names.has(name)) throw new Error('FASTA 记录名为空或重复：' + name)
            names.add(name)
            yield { name, description }
            header = null
          }
        } else if (part.length) {
          const data = part.toString('latin1').replace(/[\r \t]/g, '')
          if (data.length) {
            if (!name || /[^A-Za-z.*?\-]/.test(data))
              throw new Error('FASTA 内容无效' + (name ? '：' + name : '，缺少标题。'))
            if (batchSequence) {
              if (!combined) combinedStart = size
              combined += data
            } else yield { name, start: size, data }
            size += data.length
          }
        }
        start = end + (newline >= 0 ? 1 : 0)
        atStart = newline >= 0
      }
      if (combined) yield { name, start: combinedStart, data: combined }
    }
    if (!name || !size || header !== null) throw new Error('FASTA 为空或记录不完整。')
  } finally {
    input.destroy()
    stream.destroy()
  }
}

function blankCounts() {
  return Object.fromEntries(countsKeys.map((key) => [key, 0]))
}
const baseIndex = new Uint8Array(128).fill(6)
for (const [index, key] of countsKeys.slice(0, -1).entries()) {
  baseIndex[key.charCodeAt(0)] = index
  baseIndex[key.toLowerCase().charCodeAt(0)] = index
}

function describe(record) {
  const { A, C, G, T, U } = record.counts
  const known = A + C + G + T + U
  return { ...record, gc: known ? (G + C) / known : null }
}

async function analyze(file, bed, signal) {
  const rows = [],
    examples = []
  const totals = { length: 0, gaps: 0, counts: blankCounts() }
  let record,
    counts,
    gap = -1
  function emitGap(end) {
    if (gap < 0) return ''
    record.gaps++
    if (examples.length < 40) examples.push({ name: record.name, start: gap, end })
    const line = [record.name, gap, end, 'N × ' + (end - gap), 0, '.'].join('\t') + '\n'
    gap = -1
    return line
  }
  function finish() {
    for (const [index, key] of countsKeys.entries()) {
      record.counts[key] = counts[index]
      totals.counts[key] += counts[index]
    }
    totals.length += record.length
    totals.gaps += record.gaps
    rows.push(describe(record))
  }
  async function* gapRows() {
    for await (const token of tokens(file, signal, true)) {
      if (token.description !== undefined) {
        if (record) {
          const tail = emitGap(record.length)
          if (tail) yield tail
          finish()
        }
        record = { name: token.name, length: 0, counts: blankCounts(), gaps: 0 }
        counts = new Float64Array(countsKeys.length)
        continue
      }
      let pending = ''
      for (let index = 0; index < token.data.length; index++) {
        const key = baseIndex[token.data.charCodeAt(index)]
        counts[key]++
        const position = token.start + index
        if (key === 5) {
          if (gap < 0) gap = position
        } else if (gap >= 0) pending += emitGap(position)
        if (pending.length > 65536) {
          yield pending
          pending = ''
        }
      }
      if (pending) yield pending
      record.length += token.data.length
    }
    const line = emitGap(record.length)
    if (line) yield line
    finish()
  }
  await pipeline(gapRows(), createWriteStream(bed, { flags: 'wx' }), { signal })
  return { records: rows, totals: describe(totals), examples }
}

function complement(value, alphabet) {
  const pairs = {
    A: alphabet === 'RNA' ? 'U' : 'T',
    C: 'G',
    G: 'C',
    T: 'A',
    U: 'A',
    R: 'Y',
    Y: 'R',
    K: 'M',
    M: 'K',
    B: 'V',
    V: 'B',
    D: 'H',
    H: 'D',
    W: 'W',
    S: 'S',
    N: 'N',
  }
  return value.replace(/[A-Za-z]/g, (char) => {
    const upper = char.toUpperCase(),
      translated = pairs[upper]
    if (!translated) throw new Error('无法互补非 IUPAC 核酸字符：' + char)
    return char === upper ? translated : translated.toLowerCase()
  })
}

// Optional FASTA index for a first coordinate view. Base composition and N
// positions are never inferred from this file; analyze() still computes them.
async function readFastaIndex(file) {
  if (/\.gz$/i.test(file)) return null
  try {
    const [data, index] = await Promise.all([fs.stat(file), fs.stat(file + '.fai')])
    if (!index.isFile() || index.mtimeMs < data.mtimeMs || index.size > 2 * 1024 * 1024) return null
    const records = Object.create(null)
    const order = []
    let lastByte = -1
    const handle = await fs.open(file, 'r')
    try {
      const raw = await fs.readFile(file + '.fai', 'utf8')
      if (Buffer.byteLength(raw) > 2 * 1024 * 1024) return null
      for (const line of raw.replace(/\r?\n$/, '').split(/\r?\n/)) {
        const [name, ...fields] = line.split('\t')
        if (
          !name ||
          /\s/.test(name) ||
          records[name] ||
          fields.length !== 4 ||
          !fields.every((x) => /^\d+$/.test(x))
        )
          return null
        const [length, offset, bases, width] = fields.map(Number)
        if (
          ![length, offset, bases, width].every(Number.isSafeInteger) ||
          length < 1 ||
          bases < 1 ||
          offset <= lastByte ||
          bases > length ||
          width < bases ||
          width > bases + 2
        )
          return null
        lastByte = offset + Math.floor((length - 1) / bases) * width + ((length - 1) % bases)
        if (!Number.isSafeInteger(lastByte) || lastByte >= data.size || order.length >= 10000)
          return null
        records[name] = { name, length, offset, bases, width }
        order.push(records[name])
      }
      if (!order.length) return null
      // Reject broken files and wrong first record before using coordinates.
      const head = Buffer.alloc(Math.min(1_048_576, data.size, order[0].offset))
      const { bytesRead } = await handle.read(head, 0, head.length, 0)
      const first = /^\uFEFF?>\s*([^\s>]+)/.exec(head.subarray(0, bytesRead).toString('utf8'))?.[1]
      if (first !== order[0].name) return null
      return order
    } finally {
      await handle.close()
    }
  } catch {
    return null
  }
}

async function windowSequence(file, name, start, end, signal) {
  if (
    !name ||
    !Number.isSafeInteger(start) ||
    !Number.isSafeInteger(end) ||
    start < 0 ||
    end <= start
  )
    throw new Error('序列区间无效。')
  if (!/\.gz$/i.test(file)) {
    const index = await fs.stat(file + '.fai').catch(() => null)
    if (index && index.size < 32 * 1024 ** 2 && index.mtimeMs >= (await fs.stat(file)).mtimeMs) {
      const rows = (await fs.readFile(file + '.fai', 'utf8')).split(/\r?\n/)
      const row = rows.find((line) => line.split('\t', 1)[0] === name)?.split('\t')
      const [length, offset, bases, width] = row?.slice(1, 5).map(Number) || []
      if (
        [length, offset, bases, width].every(Number.isSafeInteger) &&
        end <= length &&
        offset >= 0 &&
        bases > 0 &&
        width >= bases &&
        width <= bases + 2
      ) {
        const position = (at) => offset + Math.floor(at / bases) * width + (at % bases)
        const begin = position(start),
          bytes = position(end - 1) - begin + 1
        const handle = await fs.open(file, 'r')
        try {
          signal?.throwIfAborted()
          const buffer = Buffer.alloc(bytes)
          const { bytesRead } = await handle.read(buffer, 0, bytes, begin)
          const text = buffer
            .subarray(0, bytesRead)
            .toString('latin1')
            .replace(/[\r\n]/g, '')
          if (text.length === end - start && !/[^A-Za-z.*?\-]/.test(text)) return text
        } finally {
          await handle.close()
        }
      }
    }
  }
  let found = false,
    text = ''
  for await (const token of tokens(file, signal)) {
    if (token.name !== name) {
      if (found) break
      continue
    }
    found = true
    if (!token.data) continue
    const hi = token.start + token.data.length
    if (hi > start && token.start < end)
      text += token.data.slice(Math.max(0, start - token.start), end - token.start)
    if (hi >= end) break
  }
  if (text.length !== end - start) throw new Error('FASTA 中没有完整的区间 ' + name)
  return text
}

async function transform(source, destination, options, signal) {
  if (path.resolve(source).toLowerCase() === path.resolve(destination).toLowerCase())
    throw new Error('请使用不同的输出文件名。')
  // Detect aliases as well: a second path through a symlinked directory can
  // otherwise resolve to the source even when the entered names differ.
  const original = await fs.stat(source, { bigint: true })
  const target = await fs.stat(destination, { bigint: true }).catch((error) => {
    if (error.code !== 'ENOENT') throw error
    return null
  })
  if (target && original.ino !== 0n && original.dev === target.dev && original.ino === target.ino)
    throw new Error('请使用不同的输出文件名。')
  const { operation, alphabet, name, start, end } = options
  const reverse = ['reverse', 'revcomp'].includes(operation)
  const baseTransform =
    operation === 'uppercase'
      ? (value) => value.toUpperCase()
      : ['complement', 'revcomp'].includes(operation)
        ? (value) => complement(value, alphabet)
        : (value) => value
  const temp = destination + '.' + randomUUID() + '.tmp'
  const scratch = reverse ? temp + '.rev' : null
  let records = 0,
    bases = 0,
    spool,
    spoolLength = 0,
    carry = ''
  function* wrap(value) {
    const text = carry + value
    let index = 0
    while (index + 60 <= text.length) {
      yield text.slice(index, index + 60) + '\n'
      index += 60
    }
    carry = text.slice(index)
  }
  async function* finish() {
    if (spool && spoolLength) {
      const buffer = Buffer.alloc(65536)
      for (let end = spoolLength; end > 0;) {
        signal?.throwIfAborted()
        const length = Math.min(buffer.length, end)
        end -= length
        await spool.read(buffer, 0, length, end)
        yield* wrap(buffer.subarray(0, length).reverse().toString('latin1'))
      }
      await spool.truncate(0)
      spoolLength = 0
    }
    if (carry) {
      yield carry + '\n'
      carry = ''
    }
  }
  async function* output() {
    if (operation === 'extract') {
      yield '>' + name + ':' + (start + 1) + '-' + end + '\n'
      let found = false
      for await (const token of tokens(source, signal)) {
        if (token.name !== name) {
          if (found) break
          continue
        }
        found = true
        if (!token.data) continue
        const hi = token.start + token.data.length
        if (hi > start && token.start < end) {
          const text = token.data.slice(Math.max(0, start - token.start), end - token.start)
          yield* wrap(text)
          bases += text.length
        }
        if (hi >= end) break
      }
      if (bases !== end - start) throw new Error('FASTA 中没有完整的区间 ' + name)
      yield* finish()
      records = 1
      return
    }
    for await (const token of tokens(source, signal)) {
      if (token.description !== undefined) {
        yield* finish()
        yield '>' + token.description + '\n'
        records++
        continue
      }
      const data = baseTransform(token.data)
      bases += data.length
      if (spool) {
        const block = Buffer.from(data, 'latin1')
        await spool.write(block, 0, block.length, spoolLength)
        spoolLength += block.length
      } else yield* wrap(data)
    }
    yield* finish()
  }
  try {
    if (scratch) spool = await fs.open(scratch, 'wx+')
    await pipeline(output(), createWriteStream(temp, { flags: 'wx' }), { signal })
    await fs.rename(temp, destination)
    return { records, bases }
  } finally {
    await spool?.close()
    for (const file of [temp, scratch].filter(Boolean))
      await fs.rm(file, { force: true }).catch(() => {})
  }
}

module.exports = { tokens, analyze, transform, windowSequence, readFastaIndex, suffix }

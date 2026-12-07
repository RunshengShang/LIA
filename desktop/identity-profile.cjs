const { windowSequence } = require('./fasta-tools.cjs')
const { runs } = require('./comparison-stats.cjs')
const { format } = require('./comparison-io.cjs')

const nucleotides = new Set('ACGT')
const complement = { A: 'T', C: 'G', G: 'C', T: 'A' }
const hasSequence = (file) => Boolean(file && !['sizes', 'fai'].includes(format(file)))

async function profile(source, region, query, target, blocks, chainDetail) {
  const { a, b, c, d } = region
  const width = b - a
  if (width > 1000000 || d - c > 1000000 || blocks.length > 20000) return { kind: 'zoom' }
  if (!blocks.length) return { kind: 'empty' }
  if (!hasSequence(source.query) || !hasSequence(source.target)) {
    const known = blocks.filter((block) => Number.isFinite(block.identity))
    return {
      kind: known.length ? 'blocks' : 'no-sequence',
      reason: 'no-sequence',
      blocks: known.slice(0, 2000).map((block) => ({
        start: Math.max(a, block.a),
        end: Math.min(b, block.b),
        identity: block.identity,
      })),
    }
  }
  const [reference, subject] = (
    await Promise.all([
      windowSequence(source.query, query, a, b),
      windowSequence(source.target, target, c, d),
    ])
  ).map((text) => text.toUpperCase())
  const state = new Uint8Array(width)
  let trackable = 0
  for (const block of blocks) {
    const emit = (qa, ta, length) => {
      let left = Math.max(a, qa),
        right = Math.min(b, qa + length)
      if (block.s < 0) {
        left = Math.max(left, qa + ta + length - d)
        right = Math.min(right, qa + ta + length - c)
      } else {
        left = Math.max(left, qa + c - ta)
        right = Math.min(right, qa + d - ta)
      }
      for (let position = left; position < right; position++) {
        const index = position - a
        if (state[index]) continue
        const offset = position - qa
        const base = reference[index]
        const other = subject[ta - c + (block.s < 0 ? length - 1 - offset : offset)]
        if (nucleotides.has(base) && nucleotides.has(other))
          state[index] = base === (block.s < 0 ? complement[other] : other) ? 2 : 1
      }
    }
    if (block.chain != null) {
      const detail = chainDetail(block.id, a, b)
      if (detail.truncated) return { kind: 'zoom' }
      for (const segment of detail.segments) emit(...segment)
      trackable++
    } else if (runs(block, emit)) trackable++
  }
  if (!trackable) {
    const known = blocks.filter((block) => Number.isFinite(block.identity))
    return {
      kind: known.length ? 'blocks' : 'no-columns',
      reason: 'no-columns',
      blocks: known.slice(0, 2000).map((block) => ({
        start: Math.max(a, block.a),
        end: Math.min(b, block.b),
        identity: block.identity,
      })),
    }
  }
  const aligned = new Uint32Array(width + 1),
    matches = new Uint32Array(width + 1)
  for (let pos = 0; pos < width; pos++) {
    aligned[pos + 1] = aligned[pos] + Number(state[pos] > 0)
    matches[pos + 1] = matches[pos] + Number(state[pos] === 2)
  }
  const window = Math.min(
    width,
    Math.max(5, Math.min(2000, Math.trunc(Number(region.window) || 100)))
  )
  const step = Math.max(1, Math.floor(width / 720), Math.floor(window / 5))
  const points = []
  const sample = (left) => {
    const right = Math.min(width, left + window)
    const compared = aligned[right] - aligned[left]
    const identity =
      compared >= Math.ceil((right - left) / 2) ? (matches[right] - matches[left]) / compared : null
    points.push({ at: a + (left + right) / 2, identity, compared })
  }
  for (let left = 0; left + window <= width; left += step) sample(left)
  if ((width - window) % step) sample(width - window)
  return { kind: 'exact', points, aligned: aligned[width], span: width, window, step }
}

module.exports = { profile }

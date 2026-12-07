'use strict'
const a = require('node:assert/strict')
const crypto = require('node:crypto')
const fs = require('node:fs/promises')
const os = require('node:os')
const p = require('node:path')
const { transform } = require('../fasta-tools.cjs')

async function main() {
  const fixture = process.argv[2] && p.resolve(process.argv[2])
  if (!fixture) throw new Error('Provide the verified mousebird fixture directory.')
  const input = p.join(fixture, 'Z.fa'),
    first = p.join(fixture, 'Z-native-101-200.fa')
  const manifest = JSON.parse(await fs.readFile(p.join(fixture, 'fixture.json'), 'utf8')).find(
    (x) => x.chromosome === 'Z'
  )
  const digest = async (f) =>
    crypto
      .createHash('sha256')
      .update(await fs.readFile(f))
      .digest('hex')
  const read = async (f) => {
    const [header, ...lines] = (await fs.readFile(f, 'utf8')).trimEnd().split(/\r?\n/)
    a.match(header, /^>/)
    return { name: header.slice(1).split(/\s+/)[0], sequence: lines.join('') }
  }
  const rc = (s) =>
    Array.from(s, (x) => ({ A: 'T', C: 'G', G: 'C', T: 'A' })[x])
      .reverse()
      .join('')
  a.equal(await digest(input), manifest.fasta_sha256)
  const initialHash = '7b411f75ba0ae314585c21b864fcd93fc4ce3312ae547a0e2422a682515db371'
  a.equal(await digest(first), initialHash)
  const source = await read(input),
    firstData = await read(first)
  a.equal(firstData.sequence, source.sequence.slice(100, 200))
  a.equal(manifest.record, 'NC_084790.1')
  a.equal(manifest.strand, '+')
  const d = await fs.mkdtemp(p.join(os.tmpdir(), 'lia-crop-check-'))
  try {
    const plus = p.join(d, 'plus.fa'),
      minus = p.join(d, 'minus.fa'),
      reversed = p.join(d, 'reversed.fa')
    a.deepEqual(
      await transform(first, plus, {
        operation: 'extract',
        name: firstData.name,
        start: 20,
        end: 40,
      }),
      { records: 1, bases: 20 }
    )
    a.deepEqual(await transform(first, reversed, { operation: 'revcomp', alphabet: 'DNA' }), {
      records: 1,
      bases: 100,
    })
    const rev = await read(reversed)
    a.equal(rev.sequence, rc(firstData.sequence))
    a.deepEqual(
      await transform(reversed, minus, {
        operation: 'extract',
        name: rev.name,
        start: 20,
        end: 40,
      }),
      { records: 1, bases: 20 }
    )
    a.equal((await read(plus)).sequence, source.sequence.slice(120, 140))
    a.equal((await read(minus)).sequence, rc(source.sequence.slice(160, 180)))
    const ranges = [
      [121, 140],
      [161, 180],
    ].map((range) => range.map((x) => manifest.start0 + x))
    a.deepEqual(ranges, [
      [5222710, 5222729],
      [5222750, 5222769],
    ])
    const original = p.join(d, 'original.fa')
    await fs.copyFile(first, original)
    await a.rejects(transform(original, original, { operation: 'uppercase' }), /不同的输出文件名/)
    const alias = p.join(d, 'alias.fa')
    await fs.symlink(original, alias)
    await a.rejects(transform(original, alias, { operation: 'uppercase' }), /不同的输出文件名/)
    a.equal(await digest(original), initialHash)
    a.ok((await fs.lstat(alias)).isSymbolicLink())
    a.equal(await digest(first), initialHash)
    console.log(
      JSON.stringify(
        {
          record: manifest.record,
          scope: 'application FASTA core and independent reference, not desktop GUI',
          local: [21, 40],
          forward: { range: ranges[0], sha256: await digest(plus) },
          reverse: { range: ranges[1], sha256: await digest(minus) },
          sourceUnchanged: true,
        },
        null,
        2
      )
    )
  } finally {
    await fs.rm(d, { recursive: true, force: true })
  }
}
main().catch((e) => {
  console.error(e)
  process.exitCode = 1
})

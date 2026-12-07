const { DatabaseSync } = require('node:sqlite')
const { inflateRawSync } = require('node:zlib')
const fs = require('node:fs/promises')
const { format } = require('./comparison-io.cjs')

function sweep(sorted) {
  let seq = null,
    cursor = 0,
    last = 0,
    second = 0,
    unique = 0,
    repeat = 0
  function advance(to) {
    unique += Math.max(0, Math.min(to, last) - cursor)
    repeat += Math.max(0, Math.min(to, second) - cursor)
    cursor = to
  }
  for (const row of sorted) {
    if (row.seq !== seq) {
      advance(last)
      seq = row.seq
      cursor = row.lo
      last = cursor
      second = cursor
    }
    if (row.lo < cursor) throw new Error('覆盖区间顺序不正确')
    advance(row.lo)
    if (row.hi >= last) {
      second = last
      last = row.hi
    } else if (row.hi > second) second = row.hi
  }
  advance(last)
  return { unique, repeat, overlapRate: unique ? repeat / unique : null }
}

function runs(row, emit) {
  if (row.paired == null) return false
  if (row.paired === row.b - row.a && row.paired === row.d - row.c) {
    emit(row.a, row.c, row.paired)
    return true
  }
  if (!row.cigar) return false
  let q = row.s < 0 ? row.b : row.a,
    t = row.c,
    total = 0
  for (const m of row.cigar.matchAll(/(\d+)([mid])/g)) {
    const n = Number(m[1]),
      op = m[2]
    if (op === 'm') {
      emit(row.s < 0 ? q - n : q, t, n)
      total += n
    }
    if (op !== 'd') q += row.s * n
    if (op !== 'i') t += n
  }
  if (q !== (row.s < 0 ? row.a : row.b) || t !== row.d || total !== row.paired)
    throw new Error('配对列和轨道坐标不一致')
  return true
}

function reportValues(r) {
  if (!r) return null
  const values = { mode: r.mode }
  for (const [field, key] of [
    ['input_rows', 'before'],
    ['blocks', 'after'],
    ['raw_matched_occurrences', 'beforePaired'],
    ['selected_paired_bp', 'afterPaired'],
    ['reciprocal_first_bp', 'mutual'],
    ['additional_disjoint_bp', 'rescued'],
    ['query_best_bp', 'queryBest'],
    ['target_best_bp', 'targetBest'],
  ]) {
    const value = r[field]
    values[key] = Number.isSafeInteger(value) && value >= 0 ? value : null
  }
  if (values.mode !== 'one-to-one') {
    values.mutual = null
    values.rescued = null
  }
  return values
}
async function provenance(source) {
  if (!source.report) return null
  return reportValues(JSON.parse(await fs.readFile(source.report, 'utf8')))
}
function totals(db) {
  return db
    .prepare('SELECT side,sum(length) AS n FROM sequence GROUP BY side ORDER BY side')
    .all()
    .map((x) => x.n)
}
async function statistics(db, source, temp, progress) {
  const projection = await provenance(source)
  const summary = db.prepare('SELECT count,paired,known FROM summary').get()
  const sizes = totals(db),
    completeness = [Boolean(source.query), Boolean(source.target)]
  const span = db
    .prepare('SELECT coalesce(sum(b-a),0) AS q,coalesce(sum(d-c),0) AS t FROM block')
    .get()
  const normalized = source.kind === 'projection' || format(source.file) === 'tsv'
  if (
    projection &&
    (projection.after !== summary.count || projection.afterPaired !== summary.paired)
  )
    throw new Error('投影报告与当前比对数据的记录数或配对列数不一致')
  let assessed = 0,
    axes,
    paired = 0
  const began = Date.now()
  if (normalized) {
    assessed = summary.count
    paired = summary.paired
    progress({ phase: 'coverage', value: 0 })
    const q = db.prepare('SELECT q AS seq,a AS lo,b AS hi FROM block ORDER BY q,a,b')
    const t = db.prepare('SELECT t AS seq,c AS lo,d AS hi FROM block ORDER BY t,c,d')
    axes = [sweep(q.iterate()), sweep(t.iterate())]
  } else {
    let disk = new DatabaseSync(temp)
    try {
      disk.exec(
        'PRAGMA journal_mode=OFF; PRAGMA synchronous=OFF; PRAGMA temp_store=FILE; PRAGMA cache_size=-24576; BEGIN; CREATE TABLE coverage(side INTEGER,seq INTEGER,lo INTEGER,hi INTEGER)'
      )
      const add = disk.prepare('INSERT INTO coverage VALUES(?,?,?,?)')
      const record = (q, t, a, c, n) => {
        add.run(0, q, a, a + n)
        add.run(1, t, c, c + n)
        paired += n
      }
      progress({ phase: 'coverage', value: 0 })
      let visited = 0,
        last = 0
      function tick(n) {
        const now = Date.now()
        if (now - last > 450) {
          last = now
          progress({ phase: 'coverage', value: n })
        }
      }
      if (format(source.file) === 'chain') {
        for (const b of db
          .prepare('SELECT b.q,b.t,d.data FROM detail d JOIN block b ON b.chain=d.chain')
          .iterate()) {
          for (const line of inflateRawSync(b.data).toString().split('\n')) {
            const [a, c, n] = line.split(' ').map(Number)
            record(b.q, b.t, a, c, n)
          }
          if (++visited % 256 === 0) tick(visited)
        }
        assessed = summary.count
      } else {
        for (const row of db.prepare('SELECT q,t,a,b,c,d,s,paired,cigar FROM block').iterate()) {
          if (runs(row, (a, c, n) => record(row.q, row.t, a, c, n))) assessed++
          if (++visited % 512 === 0) tick(visited)
        }
      }
      progress({ phase: 'merge', value: visited })
      const read = disk.prepare('SELECT seq,lo,hi FROM coverage WHERE side=? ORDER BY seq,lo,hi')
      axes = assessed ? [sweep(read.iterate(0)), sweep(read.iterate(1))] : [null, null]
      disk.close()
      disk = null
    } finally {
      if (disk) disk.close()
      await fs.rm(temp, { force: true })
    }
  }
  if (assessed === summary.count && summary.known === summary.count && paired !== summary.paired)
    throw new Error('实际配对列的区间统计与索引汇总不一致')
  const axis = axes.map((value, i) => {
    if (!value) return null
    const assemblyBp = sizes[i]
    if (value.unique > assemblyBp || value.repeat > value.unique)
      throw new Error('覆盖统计超出组装坐标范围')
    return {
      ...value,
      assemblyBp,
      completeAssembly: completeness[i],
      coverageRate: assemblyBp ? value.unique / assemblyBp : null,
    }
  })
  return {
    records: summary.count,
    assessedRecords: assessed,
    matchedColumns: summary.known === summary.count ? summary.paired : null,
    measuredPairedColumns: assessed ? paired : null,
    span: [span.q, span.t],
    axis,
    projection,
    elapsedMs: Date.now() - began,
  }
}
module.exports = { statistics, provenance, sweep, runs }

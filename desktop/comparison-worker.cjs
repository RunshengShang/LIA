const { parentPort, workerData } = require('node:worker_threads')
const { DatabaseSync } = require('node:sqlite')
const fs = require('node:fs/promises')
const { randomUUID } = require('node:crypto')
const { deflateRawSync, inflateRawSync } = require('node:zlib')
const { fasta, parse } = require('./comparison-io.cjs')
const { statistics } = require('./comparison-stats.cjs')
const { profile } = require('./identity-profile.cjs')

const { source, database, action, region } = workerData
const GRID = 384
const MAX_ROWS = 6000
function readOnly() {
  return new DatabaseSync(database, { readOnly: true })
}
function scalar(db, sql, ...args) {
  return Object.values(db.prepare(sql).get(...args))[0]
}

function loadMetadata(db) {
  const seqs = db.prepare(
    'SELECT id,name,length,offset,exact FROM sequence WHERE side=? ORDER BY rank'
  )
  const summary = db.prepare('SELECT count AS blocks,paired,known FROM summary').get()
  const query = seqs.all(0),
    target = seqs.all(1)
  return {
    query,
    target,
    totals: [query.reduce((n, s) => n + s.length, 0), target.reduce((n, s) => n + s.length, 0)],
    ...summary,
    pairs: scalar(db, 'SELECT count(*) FROM pair'),
  }
}

function atlas(db, opt = {}) {
  const minimum = Number.isSafeInteger(opt.min) ? Math.max(0, opt.min) : 0
  let density, pairs
  if (minimum) {
    const sizes = db
      .prepare('SELECT sum(length) AS n FROM sequence GROUP BY side ORDER BY side')
      .all()
    density = db
      .prepare(
        'SELECT min(?,cast((sq.offset+(a+b)/2.0)*?/? AS INTEGER)) AS x,' +
          'min(?,cast((st.offset+(c+d)/2.0)*?/? AS INTEGER)) AS y,s,sum(weight) AS w FROM block b ' +
          'JOIN sequence sq ON sq.side=0 AND sq.id=b.q JOIN sequence st ON st.side=1 AND st.id=b.t ' +
          'WHERE b.weight>=? GROUP BY x,y,s'
      )
      .all(GRID - 1, GRID, sizes[0].n, GRID - 1, GRID, sizes[1].n, minimum)
    pairs = db
      .prepare(
        'SELECT q,t,count(*) AS n,sum(weight) AS weight,sum(paired) AS paired,' +
          'sum(s=1) AS plus,sum(s=-1) AS minus FROM block WHERE weight>=? GROUP BY q,t ORDER BY weight DESC,q,t LIMIT 150'
      )
      .all(minimum)
  } else {
    density = db.prepare('SELECT x,y,s,w FROM atlas ORDER BY y,x,s').all()
    pairs = db.prepare('SELECT * FROM pair ORDER BY weight DESC,q,t LIMIT 150').all()
  }
  return {
    density,
    pairs,
    grid: GRID,
    minimum,
    longest: db
      .prepare(
        'SELECT id,q,t,a,b,c,d,s,paired,sourceId FROM block WHERE weight>=? ORDER BY weight DESC,id LIMIT 2600'
      )
      .all(minimum),
  }
}

async function index() {
  try {
    await fs.access(database)
    const db = readOnly()
    try {
      return loadMetadata(db)
    } finally {
      db.close()
    }
  } catch (error) {
    if (error.code !== 'ENOENT') throw error
  }

  const temp = workerData.temp || database + '.' + randomUUID() + '.tmp'
  let db = null
  let last = 0
  const tick = (phase, value, force = false) => {
    const now = Date.now()
    if (force || now - last > 300) {
      last = now
      parentPort.postMessage({ progress: { phase, value } })
    }
  }
  try {
    tick('query', 0, true)
    const qSizes = await fasta(source.query, (bytes) => tick('query', bytes))
    tick('target', 0, true)
    const tSizes = await fasta(source.target, (bytes) => tick('target', bytes))
    const sequences = [new Map(), new Map()]
    const supply = (side, name, length, inferred) => {
      const map = sequences[side]
      if (!map.has(name)) map.set(name, { id: map.size + 1, name, length: 0, exact: 0 })
      const item = map.get(name)
      if (length != null) {
        if (
          !Number.isSafeInteger(length) ||
          length < 1 ||
          item.length > length ||
          (item.exact && item.length !== length)
        )
          throw new Error('组装长度与记录不一致 ' + name)
        item.length = length
        item.exact = 1
      }
      if (inferred > item.length) {
        if (item.exact) throw new Error('比对坐标超出组装长度 ' + name)
        item.length = inferred
      }
      return item.id
    }
    for (const [name, length] of qSizes) supply(0, name, length, 0)
    for (const [name, length] of tSizes) supply(1, name, length, 0)
    db = new DatabaseSync(temp)
    db.exec(
      'PRAGMA journal_mode=OFF; PRAGMA synchronous=OFF; PRAGMA temp_store=FILE; PRAGMA cache_size=-32768; BEGIN;' +
        'CREATE TABLE sequence(side INTEGER,id INTEGER,name TEXT,length INTEGER,offset INTEGER,exact INTEGER,rank INTEGER,PRIMARY KEY(side,id));' +
        'CREATE TABLE block(id INTEGER PRIMARY KEY,q INTEGER,t INTEGER,a INTEGER,b INTEGER,c INTEGER,d INTEGER,s INTEGER,paired INTEGER,weight INTEGER,identity REAL,score REAL,label TEXT,cigar TEXT,chain INTEGER,sourceId TEXT);' +
        'CREATE VIRTUAL TABLE box USING rtree(id,q0,q1,t0,t1,a,b,c,d);' +
        'CREATE TABLE detail(chain INTEGER,a INTEGER,b INTEGER,data BLOB);' +
        'CREATE TABLE summary(count INTEGER,paired INTEGER,known INTEGER);'
    )
    const feature = db.prepare('INSERT INTO block VALUES(?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)')
    const box = db.prepare('INSERT INTO box VALUES(?,?,?,?,?,?,?,?,?)')
    const detail = db.prepare('INSERT INTO detail VALUES(?,?,?,?)')
    tick('blocks', 0, true)
    let i = 0,
      known = 0,
      paired = 0
    for await (const record of parse(source, tSizes)) {
      if (record.segments) {
        const first = record.segments[0],
          lastBlock = record.segments.at(-1)
        detail.run(
          record.chain,
          first[0],
          lastBlock[0] + lastBlock[2],
          deflateRawSync(Buffer.from(record.segments.map((s) => s.join(' ')).join('\n')), {
            level: 1,
          })
        )
        continue
      }
      const { q, t, a, b, c, d, s, qLen, tLen, identity, score, label, cigar, sourceId } = record
      if ((qSizes.size && !qSizes.has(q)) || (tSizes.size && !tSizes.has(t)))
        throw new Error('比对标识不在提供的组装中 ' + q + ' ↔ ' + t)
      const qId = supply(0, q, qLen, a < b ? b : a)
      const tId = supply(1, t, tLen, c < d ? d : c)
      if (record.paired != null) {
        paired += record.paired
        known++
      }
      feature.run(
        ++i,
        qId,
        tId,
        a,
        b,
        c,
        d,
        s === '+' ? 1 : -1,
        record.paired,
        record.paired ?? Math.min(b - a, d - c),
        identity ?? null,
        Number.isFinite(score) ? score : null,
        label || null,
        cigar ?? null,
        record.chain ?? null,
        sourceId ?? null
      )
      box.run(i, qId, qId, tId, tId, a, b, c, d)
      if (i % 256 === 0) tick('blocks', i)
    }
    if (!sequences[0].size || !sequences[1].size) throw new Error('文件没有可索引的双组装数据')
    const seq = db.prepare('INSERT INTO sequence VALUES(?,?,?,?,?,?,?)')
    const natural = new Intl.Collator('en', { numeric: true })
    const primary = /^(?:chr)?([1-9]\d*[LR]?|[XYWZ]|MT?)$/i
    function order(side) {
      const values = [...sequences[side].values()]
      const tags = new Map(values.map((s) => [s.name, s.name.match(primary)?.[1].toUpperCase()]))
      values.sort((a, b) => {
        const x = tags.get(a.name),
          y = tags.get(b.name)
        if (x && y) {
          const special = (key) => (key === 'M' || key === 'MT' ? 2 : /^\d/.test(key) ? 0 : 1)
          return special(x) - special(y) || natural.compare(x, y)
        }
        if (x || y) return x ? -1 : 1
        return b.length - a.length || natural.compare(a.name, b.name)
      })
      let offset = 0
      for (const [rank, entry] of values.entries()) {
        seq.run(side, entry.id, entry.name, entry.length, offset, entry.exact, rank)
        offset += entry.length
      }
      if (!Number.isSafeInteger(offset)) throw new Error('组装总长度超出精确坐标范围')
      return offset
    }
    const qSize = order(0),
      tSize = order(1)
    db.prepare('INSERT INTO summary VALUES(?,?,?)').run(i, paired, known)
    tick('summaries', i, true)
    db.exec(
      'CREATE INDEX chain_detail ON detail(chain,a,b); CREATE INDEX block_weight ON block(weight DESC);' +
        'CREATE TABLE pair AS SELECT q,t,count(*) AS n,sum(weight) AS weight,sum(paired) AS paired,sum(s=1) AS plus,sum(s=-1) AS minus FROM block GROUP BY q,t;' +
        'CREATE UNIQUE INDEX pair_q ON pair(q,t); CREATE INDEX pair_t ON pair(t,q); CREATE INDEX pair_weight ON pair(weight DESC);'
    )
    db.prepare(
      'CREATE TABLE atlas AS SELECT min(?,cast((sq.offset+(a+b)/2.0)*?/? AS INTEGER)) AS x,' +
        'min(?,cast((st.offset+(c+d)/2.0)*?/? AS INTEGER)) AS y,s,sum(weight) AS w FROM block b ' +
        'JOIN sequence sq ON sq.side=0 AND sq.id=b.q JOIN sequence st ON st.side=1 AND st.id=b.t GROUP BY x,y,s'
    ).run(GRID - 1, GRID, qSize, GRID - 1, GRID, tSize)
    db.exec('COMMIT')
    const meta = loadMetadata(db)
    db.close()
    db = null
    await fs.rename(temp, database)
    return meta
  } finally {
    if (db) db.close()
    await fs.rm(temp, { force: true })
  }
}

function intervalOptions(db, value) {
  const q = db.prepare('SELECT length FROM sequence WHERE side=0 AND id=?').get(value.q)
  const t =
    value.t == null
      ? null
      : db.prepare('SELECT length FROM sequence WHERE side=1 AND id=?').get(value.t)
  if (!q || (value.t != null && !t)) throw new Error('序列不存在')
  function bounded(a, b, length) {
    if (!Number.isSafeInteger(a) || !Number.isSafeInteger(b) || a < 0 || b <= a || b > length)
      throw new Error('视野坐标超出序列')
    return [a, b]
  }
  const [a, b] = bounded(value.a, value.b, q.length)
  const params = [value.q, value.q, b, a, value.q, b, a]
  let where = 'r.q0<=? AND r.q1>=? AND r.a<? AND r.b>? AND b.q=? AND b.a<? AND b.b>?'
  if (t) {
    const [c, d] = bounded(value.c, value.d, t.length)
    where += ' AND r.t0<=? AND r.t1>=? AND r.c<? AND r.d>? AND b.t=? AND b.c<? AND b.d>?'
    params.push(value.t, value.t, d, c, value.t, d, c)
  }
  if (value.strand === 1 || value.strand === -1) {
    where += ' AND b.s=?'
    params.push(value.strand)
  }
  if (Number.isSafeInteger(value.min) && value.min > 0) {
    where += ' AND b.weight>=?'
    params.push(value.min)
  }
  return { from: ' FROM box r CROSS JOIN block b ON b.id=r.id WHERE ' + where, params }
}

function regionRows(db, value) {
  const { from, params } = intervalOptions(db, value)
  const count = scalar(db, 'SELECT count(*)' + from, ...params)
  const projection =
    'SELECT b.id,b.q,b.t,b.a,b.b,b.c,b.d,b.s,b.paired,b.identity,b.score,b.label,b.chain,b.sourceId'
  if (count <= MAX_ROWS) {
    return { count, rows: db.prepare(projection + from + ' ORDER BY b.a,b.c,b.id').all(...params) }
  }
  const width = 192
  const origin = [value.a, value.b - value.a]
  const focus = value.t != null
  const target = focus ? [value.c, value.d - value.c] : []
  const y = focus ? 'min(191,max(0,cast(((b.c+b.d)/2.0-?)*192/? AS INTEGER)))' : 'b.t'
  const bins = db
    .prepare(
      'SELECT min(191,max(0,cast(((b.a+b.b)/2.0-?)*192/? AS INTEGER))) AS x,' +
        y +
        ' AS y,b.s,sum(b.weight) AS w' +
        from +
        ' GROUP BY x,y,b.s'
    )
    .all(...origin, ...target, ...params)
  const top = db.prepare(projection + from + ' ORDER BY b.weight DESC,b.id LIMIT 60').all(...params)
  return { count, bins, top, grid: width, paired: focus }
}

// Preview bins are intentionally lossy. Export the matching records at source
// precision, including short alignments and both endpoints of inversions.
function plotRows(db, value) {
  let query, params
  if (value.whole) {
    const { a, b, c, d, min, strand } = value
    if (![a, b, c, d].every(Number.isFinite) || a < 0 || c < 0 || b <= a || d <= c ||
        !Number.isSafeInteger(min) || min < 0 || ![-1, 0, 1].includes(strand))
      throw new Error('视野坐标超出序列')
    query = 'SELECT b.id,b.a+q.offset AS a,b.b+q.offset AS b,b.c+t.offset AS c,b.d+t.offset AS d,b.s ' +
      'FROM block b JOIN sequence q ON q.side=0 AND q.id=b.q JOIN sequence t ON t.side=1 AND t.id=b.t ' +
      'WHERE b.weight>=? AND b.a+q.offset<? AND b.b+q.offset>? AND b.c+t.offset<? AND b.d+t.offset>?'
    params = [min, b, a, d, c]
    if (strand) {
      query += ' AND b.s=?'
      params.push(strand)
    }
  } else {
    if (!value.t) throw new Error('序列不存在')
    const bounds = intervalOptions(db, value)
    query = 'SELECT b.id,b.a,b.b,b.c,b.d,b.s' + bounds.from
    params = bounds.params
  }
  // Bound the IPC payload. An overflow is surfaced, never a silently truncated plot.
  const chunks = []
  let count = 0, chunk, offset = 0
  // R-tree traversal order varies with SQLite page size (desktop vs WASM).
  // Stable source order also keeps stroke batching identical in both exports.
  for (const row of db.prepare(query + ' ORDER BY b.id LIMIT 2000001').iterate(...params)) {
    if (count >= 2000000) return { overflow: true }
    if (!chunk || offset === chunk.length) {
      chunk = new Float64Array(8192 * 6)
      chunks.push(chunk)
      offset = 0
    }
    chunk[offset++] = row.id
    chunk[offset++] = row.a
    chunk[offset++] = row.b
    chunk[offset++] = row.c
    chunk[offset++] = row.d
    chunk[offset++] = row.s
    count++
  }
  if (chunk) chunks[chunks.length - 1] = chunk.slice(0, offset)
  return { count, chunks }
}

function blockDetail(db, value) {
  const b = db.prepare('SELECT * FROM block WHERE id=?').get(value.id)
  if (!b) throw new Error('区块不存在')
  const result = { ...b, segments: [], truncated: false }
  if (b.chain == null) return result
  const from = Math.max(b.a, Number(value.a) || 0),
    to = Math.min(b.b, Number(value.b) || b.b)
  const cap = 2000
  let total = 0
  for (const chunk of db
    .prepare('SELECT data FROM detail WHERE chain=? AND a<? AND b>? ORDER BY a')
    .iterate(b.chain, to, from)) {
    for (const line of inflateRawSync(chunk.data).toString().split('\n')) {
      const [a, c, n] = line.split(' ').map(Number)
      if (a < to && a + n > from) {
        if (++total > cap) {
          result.truncated = true
          return result
        }
        result.segments.push([a, c, n])
      }
    }
  }
  return result
}

function interactive(db, action, region) {
  if (action === 'plot') return plotRows(db, region)
  if (action === 'region') return regionRows(db, region)
  if (action === 'detail') return blockDetail(db, region)
  if (action === 'pairs')
    return region.side === 1
      ? db.prepare('SELECT * FROM pair WHERE t=? ORDER BY weight DESC LIMIT 250').all(region.id)
      : db.prepare('SELECT * FROM pair WHERE q=? ORDER BY weight DESC LIMIT 250').all(region.id)
  throw new Error('未知浏览器请求')
}

async function run() {
  if (action === 'index') return index()
  const db = readOnly()
  try {
    if (action === 'statistics')
      return await statistics(db, source, workerData.temp, (progress) =>
        parentPort.postMessage({ progress })
      )
    if (action === 'atlas') return atlas(db, region)
    if (action === 'identity') {
      const { from, params } = intervalOptions(db, region)
      const query = db
        .prepare('SELECT name,length FROM sequence WHERE side=0 AND id=?')
        .get(region.q)
      const target = db
        .prepare('SELECT name,length FROM sequence WHERE side=1 AND id=?')
        .get(region.t)
      if (
        !target ||
        ![region.a, region.b, region.c, region.d].every(Number.isSafeInteger) ||
        region.a < 0 ||
        region.b > query.length ||
        region.c < 0 ||
        region.d > target.length ||
        region.a >= region.b ||
        region.c >= region.d
      )
        throw new Error('同源视图范围无效')
      if (region.b - region.a > 1000000 || region.d - region.c > 1000000) return { kind: 'zoom' }
      const blocks = db
        .prepare('SELECT b.*' + from + ' ORDER BY b.weight DESC,b.id LIMIT 20001')
        .all(...params)
      return await profile(source, region, query.name, target.name, blocks, (id, a, b) =>
        blockDetail(db, { id, a, b })
      )
    }
    return interactive(db, action, region)
  } finally {
    db.close()
  }
}
if (workerData.reader) {
  const handles = new Map()
  parentPort.on('message', ({ id, action, db, region }) => {
    try {
      const handle = handles.get(db) || new DatabaseSync(db, { readOnly: true })
      handles.delete(db)
      handles.set(db, handle)
      if (handles.size > 4) {
        const key = handles.keys().next().value
        handles.get(key).close()
        handles.delete(key)
      }
      parentPort.postMessage({ id, value: interactive(handle, action, region) })
    } catch (error) {
      parentPort.postMessage({ id, error: error.message })
    }
  })
} else
  run()
    .then((value) => parentPort.postMessage({ value }))
    .catch((error) => parentPort.postMessage({ error: error.message }))

const { workerData, parentPort } = require('node:worker_threads')
const { DatabaseSync } = require('node:sqlite')
const { createReadStream } = require('node:fs')
const fs = require('node:fs/promises')
const { createInterface } = require('node:readline')
const path = require('node:path')
const { randomUUID } = require('node:crypto')
const { gffBatches, gffMetadata } = require('./utilities.cjs')
const { makeBedViewport } = require('./ui/track-bounds.js')

function lines(file) {
  return createInterface({ input: createReadStream(file), crlfDelay: Infinity })
}

async function fastaSizes(file) {
  if (!file) return new Map()
  const lengths = new Map()
  // Scan bytes in fixed-size chunks rather than materializing a chromosome line.
  let name,
    pendingHeader = null,
    start = true
  for await (const chunk of createReadStream(file)) {
    for (let i = 0; i < chunk.length;) {
      if (start && chunk[i] === 62) pendingHeader = ''
      let newline = chunk.indexOf(10, i)
      const end = newline < 0 ? chunk.length : newline
      if (pendingHeader !== null) {
        pendingHeader += chunk.subarray(i, end).toString('latin1')
        if (pendingHeader.length > 1048576) throw new Error('FASTA 标题过长')
        if (newline >= 0) {
          name = Buffer.from(pendingHeader, 'latin1')
            .toString('utf8')
            .slice(1)
            .trim()
            .split(/\s+/, 1)[0]
          lengths.set(name, 0)
          pendingHeader = null
        }
      } else if (name) {
        let count = 0
        for (let p = i; p < end; p++)
          if (chunk[p] !== 13 && chunk[p] !== 32 && chunk[p] !== 9) count++
        lengths.set(name, lengths.get(name) + count)
      }
      start = newline >= 0
      i = start ? end + 1 : end
    }
  }
  return lengths
}

function block(start, end, name, target, strand, targetStart, targetEnd, relation) {
  return {
    start: Number(start),
    end: Number(end),
    name,
    target,
    strand,
    targetStart: Number(targetStart),
    targetEnd: Number(targetEnd),
    relation,
  }
}

async function* blocks(file) {
  const format = path.extname(file).toLowerCase()
  let maf = [],
    first = true,
    lineNumber = 0
  const flush = () => {
    if (maf.length < 2) return null
    const [, name, p, n, strand, length, bases] = maf[0]
    const [, target, t, m, orient, targetLength, targetBases] = maf[1]
    const start = strand === '-' ? +length - +p - +n : +p
    if (bases.length !== targetBases.length) throw new Error('MAF 区块序列列数不一致')
    return {
      ...block(start, start + +n, name, target, strand === orient ? '+' : '-', t, +t + +m, 'MAF'),
      length: +length,
    }
  }
  for await (const line of lines(file)) {
    lineNumber++
    if (format === '.maf') {
      if (line.startsWith('s ')) {
        if (maf.length < 2) maf.push(line.trim().split(/\s+/))
      } else if (!line.trim() || line.startsWith('a')) {
        const result = flush()
        if (result) yield result
        maf = []
      }
    } else if (line.trim() && !/^(#|track\s|browser\s)/.test(line)) {
      const v = line.split('\t')
      if (format === '.tsv' && first) {
        if (v[0] !== 'reference' || v[1] !== 'start' || v[4] !== 'strand')
          throw new Error('需要 LIA1.0.0 primary-edges.tsv')
      } else {
        if (v.length < (format === '.bed' ? 3 : 10)) throw new Error('无效轨道行 ' + lineNumber)
        const row =
          format === '.bed'
            ? block(v[1], v[2], v[0], v[3] || '区间', v[5] || '.', '', '', 'BED')
            : block(v[1], v[2], v[0], v[3], v[4], v[5], v[6], v[9])
        if (
          !row.name ||
          !Number.isSafeInteger(row.start) ||
          !Number.isSafeInteger(row.end) ||
          row.start < 0 ||
          row.end <= row.start ||
          row.end > 2147483647
        )
          throw new Error('轨道坐标无效，行 ' + lineNumber)
        yield row
      }
      first = false
    }
  }
  if (format === '.maf') {
    const result = flush()
    if (result) yield result
  }
}

function featureKind(type) {
  const name = type.toLowerCase()
  if (name === 'gene' || name === 'pseudogene' || name.endsWith('_gene')) return 'gene'
  if (name === 'lncrna' || name === 'lnc_rna' || name === 'lincrna' || name === 'linc_rna')
    return 'lncrna'
  if (name.endsWith('rna') || name.endsWith('transcript')) return 'mrna'
  if (name === 'utr' || name.endsWith('_utr') || /^([35](?:prime)?_utr)$/.test(name)) return 'utr'
  return name === 'exon' || name === 'cds' ? name : 'other'
}

function annotationBlock(row) {
  const attrs = row.attributes
  function get(...keys) {
    for (const key of keys) {
      const value = attrs.get(key)
      if (value) return value
    }
  }
  const kind = featureKind(row.type),
    cross = get('Dbxref') || []
  const info = {
    gene:
      get('gene', 'gene_name', 'gene_symbol', 'locus_tag') ||
      (kind === 'gene' ? get('Name') : undefined),
    id: get('ID', 'exon_id', 'transcript_id', 'gene_id'),
    geneId: cross.find((value) => value.startsWith('GeneID:'))?.slice(7),
    transcript: get('transcript_id'),
    protein: get('protein_id'),
    accession:
      get('accession', 'gene_accession') ||
      cross.find((value) => /^(Genbank|RefSeq):/i.test(value))?.split(':')[1] ||
      (/^(?:[NX][MRP]_\d+|ENS[A-Z]*\d+)(?:\.\d+)?$/.test(get('Name') || '')
        ? get('Name')
        : undefined),
    biotype: get('gene_biotype', 'gene_type', 'transcript_biotype', 'transcript_type', 'gbkey'),
    product: get('product', 'description'),
    cross,
  }
  const geneId = get('gene_id')
  const gtf = !attrs.has('ID') && !attrs.has('Parent') && geneId
  const geneKey = gtf ? 'gene:' + geneId : null
  const transcriptKey = gtf && info.transcript ? 'transcript:' + info.transcript : null
  const external = gtf
    ? kind === 'gene'
      ? geneKey
      : ['mrna', 'lncrna'].includes(kind)
        ? transcriptKey
        : null
    : get('ID')
  const parents = gtf
    ? [
        kind !== 'gene' && geneKey,
        !['gene', 'mrna', 'lncrna'].includes(kind) && transcriptKey,
      ].filter(Boolean)
    : get('Parent') || []
  if (kind === 'gene' && !info.gene) info.gene = get('gene_id')
  return {
    ...block(row.start, row.end, row.sequence, row.label, row.strand, '', '', row.type),
    kind,
    external,
    parents,
    geneKey,
    info,
  }
}

function metadata(db, annotation) {
  if (annotation)
    return {
      sequences: db
        .prepare(
          'SELECT name,max(length) AS length,sum(count) AS count FROM sequence GROUP BY name ORDER BY min(id)'
        )
        .all(),
      features: db
        .prepare('SELECT DISTINCT kind FROM sequence')
        .all()
        .map((row) => row.kind),
      count: db.prepare('SELECT coalesce(sum(count),0) AS n FROM sequence').get().n,
    }
  return {
    sequences: db.prepare('SELECT name, length, count FROM sequence ORDER BY rowid').all(),
    count: db.prepare('SELECT coalesce(sum(count), 0) AS n FROM sequence').get().n,
  }
}

async function index(data) {
  try {
    await fs.access(data.db)
    const db = new DatabaseSync(data.db, { readOnly: true })
    try {
      return metadata(db, data.annotation)
    } finally {
      db.close()
    }
  } catch (error) {
    if (error.code !== 'ENOENT') throw error
  }
  const temp = data.db + '.' + randomUUID() + '.temp'
  let db = new DatabaseSync(temp)
  try {
    db.exec(
      'PRAGMA journal_mode=OFF; PRAGMA synchronous=OFF; CREATE TABLE sequence (id INTEGER PRIMARY KEY,name TEXT,length INTEGER,count INTEGER,kind TEXT,UNIQUE(name,kind));' +
        'CREATE TABLE feature (id INTEGER PRIMARY KEY,target TEXT,strand TEXT,ts INTEGER,te INTEGER,relation TEXT);' +
        (data.annotation
          ? 'CREATE TABLE interval(id INTEGER PRIMARY KEY,seq1 INTEGER,seq2 INTEGER,start INTEGER,end INTEGER);'
          : 'CREATE VIRTUAL TABLE interval USING rtree_i32(id,seq1,seq2,start,end);') +
        'BEGIN'
    )
    const insert = db.prepare('INSERT INTO feature VALUES (?,?,?,?,?,?)')
    const interval = db.prepare('INSERT INTO interval VALUES (?,?,?,?,?)')
    const sequence = db.prepare('INSERT INTO sequence VALUES (?,?,?,?,?)')
    if (data.annotation)
      db.exec(`
      CREATE TABLE annotation (id INTEGER PRIMARY KEY, seq TEXT, external TEXT, geneKey TEXT, kind TEXT, info TEXT);
      CREATE TABLE parent (key TEXT, child INTEGER, PRIMARY KEY(child,key)) WITHOUT ROWID;
      CREATE TABLE overview_sequence (id INTEGER PRIMARY KEY, name TEXT UNIQUE);
      CREATE TABLE overview(id INTEGER PRIMARY KEY,seq1 INTEGER,seq2 INTEGER,start INTEGER,end INTEGER);
      CREATE TABLE spans(view TEXT,lane INTEGER,span INTEGER,PRIMARY KEY(view,lane)) WITHOUT ROWID;
    `)
    const annotation = data.annotation && db.prepare('INSERT INTO annotation VALUES (?,?,?,?,?,?)')
    const parent = data.annotation && db.prepare('INSERT OR IGNORE INTO parent VALUES (?,?)')
    const view = new Map()
    for (const [name, length] of await fastaSizes(data.input))
      view.set(name, { id: view.size + 1, name, length, count: 0, kind: '' })
    let id = 0
    function add(row) {
      if (
        !Number.isSafeInteger(row.start) ||
        !Number.isSafeInteger(row.end) ||
        row.start < 0 ||
        row.end <= row.start ||
        row.end > 2147483647
      )
        throw new Error('轨道坐标超出支持范围')
      const key = row.kind ? row.name + '\t' + row.kind : row.name
      if (!view.has(key))
        view.set(key, {
          id: view.size + 1,
          name: row.name,
          length: 0,
          count: 0,
          kind: row.kind || '',
        })
      const ref = view.get(key)
      ref.length = Math.max(ref.length, row.length || row.end)
      ref.count++
      insert.run(++id, row.target, row.strand, row.targetStart, row.targetEnd, row.relation)
      interval.run(id, ref.id, ref.id, row.start, row.end)
      if (annotation) {
        annotation.run(
          id,
          row.name,
          row.external ?? null,
          row.geneKey ?? null,
          row.kind,
          JSON.stringify(row.info)
        )
        for (const key of row.parents) parent.run(key, id)
      }
    }
    if (annotation) {
      const { feature, region } = data.annotation
      for await (const rows of gffBatches(data.file, feature, region))
        for (const row of rows) add(annotationBlock(row))
      db.exec(`
        CREATE TEMP TABLE synthetic AS
        SELECT a.seq, a.geneKey, min(i.start) AS start, max(i.end) AS end,
               max(json_extract(a.info,'$.gene')) AS gene, max(json_extract(a.info,'$.biotype')) AS biotype,
               CASE WHEN min(f.strand)=max(f.strand) THEN min(f.strand) ELSE '.' END AS strand
        FROM annotation a JOIN interval i ON i.id=a.id JOIN feature f ON f.id=a.id
        WHERE a.geneKey IS NOT NULL GROUP BY a.seq,a.geneKey
        HAVING sum(CASE WHEN a.external=a.geneKey THEN 1 ELSE 0 END)=0;
      `)
      for (const gene of db.prepare('SELECT * FROM synthetic').iterate()) {
        const name = gene.gene || gene.geneKey.slice(5)
        add({
          ...block(gene.start, gene.end, gene.seq, name, gene.strand, '', '', 'gene'),
          kind: 'gene',
          external: gene.geneKey,
          geneKey: gene.geneKey,
          parents: [],
          info: { gene: name, id: gene.geneKey.slice(5), biotype: gene.biotype },
        })
      }
      db.exec(`
        CREATE INDEX annotation_external ON annotation(seq,external);
        CREATE INDEX parent_key ON parent(key,child);
        CREATE INDEX interval_start ON interval(seq1,start,end);
        INSERT INTO overview_sequence(name) SELECT DISTINCT seq FROM annotation;
        INSERT INTO overview
        SELECT a.id, s.id, s.id, i.start, i.end
        FROM annotation a JOIN overview_sequence s ON s.name=a.seq JOIN interval i ON i.id=a.id
        WHERE a.kind='gene' OR (a.kind IN ('mrna','lncrna') AND NOT EXISTS (
          -- Look up the child's parents first. Scanning an entire chromosome
          -- per transcript makes this step quadratic in the annotation size.
          SELECT 1 FROM parent p CROSS JOIN annotation b ON b.seq=a.seq AND b.external=p.key
          WHERE p.child=a.id AND b.id<>a.id
        ));
        WITH orphan AS MATERIALIZED (
          SELECT s.id,s.name FROM overview_sequence s WHERE s.id NOT IN (SELECT seq1 FROM overview)
        ) INSERT INTO overview
        SELECT a.id, s.id, s.id, i.start, i.end
        FROM annotation a JOIN interval i ON i.id=a.id JOIN orphan s ON s.name=a.seq;
        CREATE INDEX overview_start ON overview(seq1,start,end);
        INSERT INTO spans SELECT 'overview',seq1,max(end-start) FROM overview GROUP BY seq1;
        INSERT INTO spans SELECT 'interval',seq1,max(end-start) FROM interval GROUP BY seq1;
      `)
    } else for await (const row of blocks(data.file)) add(row)
    for (const row of view.values()) sequence.run(row.id, row.name, row.length, row.count, row.kind)
    if (!view.size) throw new Error('这个轨道文件没有可显示的区间')
    db.exec('COMMIT')
    const result = metadata(db, data.annotation)
    db.close()
    db = null
    await fs.rename(temp, data.db)
    return result
  } finally {
    if (db) db.close()
    await fs.rm(temp, { force: true })
  }
}

function intervals(db, id, start, end, overview = false, annotation = false) {
  const table = overview ? 'overview' : 'interval'
  // A feature ending after start must start strictly after start - maxSpan.
  // Bound both ends of the B-tree scan even for nested or unsorted genes.
  const span = annotation && db.prepare('SELECT span FROM spans WHERE view=? AND lane=?').get(table, id)?.span
  const condition = annotation
    ? 'i.seq1=? AND i.start>? AND i.start<? AND i.end>?'
    : 'i.seq1=? AND i.seq2=? AND i.start<? AND i.end>?'
  const bindings = [id, annotation ? start - (span || end) : id, end, start]
  const sql = `FROM ${table} AS i JOIN feature AS f ON i.id=f.id WHERE ${condition}`
  const total = db.prepare(`SELECT count(*) AS n FROM ${table} AS i WHERE ${condition}`).get(...bindings).n
  const detail = 'SELECT i.start,i.end,f.target,f.strand,f.ts,f.te,f.relation '
  if (total <= 2200) {
    if (overview)
      return {
        total,
        rows: db
          .prepare(
            detail +
              ',i.id,a.kind,a.info ' +
              sql.replace(' WHERE ', ' JOIN annotation AS a ON a.id=i.id WHERE ') +
              ' ORDER BY i.start,i.end'
          )
          .all(...bindings)
          .map((row) => ({ ...row, info: JSON.parse(row.info) })),
        bins: [],
      }
    const rows = db.prepare(detail + ',i.id ' + sql + ' ORDER BY i.start,i.end').all(...bindings)
    return { total, rows, bins: [] }
  }
  const count = 200
  const step = (end - start) / count
  const forward = Array(count).fill(0),
    reverse = Array(count).fill(0)
  const ff = Array(count + 1).fill(0),
    rf = Array(count + 1).fill(0)
  for (const row of db.prepare('SELECT i.start,i.end,f.strand ' + sql).iterate(...bindings)) {
    const low = Math.max(0, Math.floor((row.start - start) / step))
    const high = Math.min(count, Math.ceil((row.end - start) / step))
    const update = row.strand === '-' ? rf : ff
    if (low < high) {
      update[low]++
      update[high]--
    }
  }
  let p = 0,
    n = 0
  for (let i = 0; i < count; i++) {
    forward[i] = p += ff[i]
    reverse[i] = n += rf[i]
  }
  return { total, rows: [], bins: forward.map((value, i) => [value, reverse[i]]) }
}

// Only the read worker retains handles. Each DB is immutable after its atomic index rename.
const readers = new Map()
function readWith(data, read) {
  if (!workerData.reader) {
    const db = new DatabaseSync(data.db, { readOnly: true })
    try {
      return read(db)
    } finally {
      db.close()
    }
  }
  const db = readers.get(data.db) || new DatabaseSync(data.db, { readOnly: true })
  readers.delete(data.db)
  readers.set(data.db, db)
  if (readers.size > 8) {
    const oldest = readers.keys().next().value
    readers.get(oldest).close()
    readers.delete(oldest)
  }
  return read(db)
}

function region(data) {
  const { sequence, start, end } = data.region
  if (!Number.isSafeInteger(start) || !Number.isSafeInteger(end) || start < 0 || end <= start)
    throw new Error('坐标范围无效')
  return readWith(data, (db) => {
    if (data.annotation) {
      if (data.region.mode === 'overview') {
        const ref = db
          .prepare('SELECT id FROM overview_sequence WHERE name=?')
          .get(String(sequence))
        return ref ? intervals(db, ref.id, start, end, true, true) : { rows: [], bins: [], total: 0 }
      }
      const lanes = db.prepare('SELECT id,kind FROM sequence WHERE name=?').all(String(sequence))
      if (data.region.mode === 'peaks')
        return {
          hasCoding: lanes.some((lane) => lane.kind === 'exon' || lane.kind === 'cds'),
          rows: db
            .prepare(
              `
        WITH visible AS MATERIALIZED (
          SELECT max(i.start,?) AS start, min(i.end,?) AS end,
                 s.kind, i.id
          FROM sequence s JOIN spans m ON m.view='interval' AND m.lane=s.id
          JOIN interval i ON i.seq1=s.id AND i.start>?-m.span
          WHERE s.name=? AND s.kind IN ('exon','cds','utr') AND i.start<? AND i.end>?
        ), transcripts AS MATERIALIZED (
          SELECT DISTINCT p.key FROM visible v JOIN parent p ON p.child=v.id
          WHERE v.kind='exon' AND (p.key LIKE 'transcript:%' OR EXISTS (
            SELECT 1 FROM annotation a WHERE a.seq=? AND a.external=p.key AND a.kind='mrna'
          ))
        ), coding AS (
          SELECT t.key,min(i.start) AS start,max(i.end) AS end
          FROM transcripts t CROSS JOIN parent p ON p.key=t.key
          CROSS JOIN annotation a ON a.id=p.child AND a.seq=? AND a.kind='cds'
          JOIN interval i ON i.id=a.id GROUP BY t.key
        ), exons_with_coding AS (
          SELECT v.start,v.end,c.start AS cds_start,c.end AS cds_end
          FROM visible v JOIN parent p ON p.child=v.id JOIN coding c ON c.key=p.key WHERE v.kind='exon'
        ), features AS (
          SELECT start,end,kind FROM visible
          UNION ALL SELECT start,min(end,cds_start),'inferred-utr' FROM exons_with_coding WHERE start<cds_start
          UNION ALL SELECT max(start,cds_end),end,'inferred-utr' FROM exons_with_coding WHERE end>cds_end
        ), sorted AS (
          SELECT *,max(end) OVER (PARTITION BY kind ORDER BY start,end ROWS BETWEEN UNBOUNDED PRECEDING AND 1 PRECEDING) AS prev
          FROM features
        ), groups AS (
          SELECT *,sum(CASE WHEN prev IS NULL OR start>prev THEN 1 ELSE 0 END)
          OVER (PARTITION BY kind ORDER BY start,end ROWS UNBOUNDED PRECEDING) AS group_id FROM sorted
        )
        SELECT min(start) AS start,max(end) AS end,kind FROM groups GROUP BY kind,group_id ORDER BY start,end
      `
            )
            .all(start, end, start, String(sequence), end, start, String(sequence), String(sequence)),
        }
      return {
        lanes: lanes.map((lane) => ({ kind: lane.kind, ...intervals(db, lane.id, start, end, false, true) })),
      }
    }
    const ref = db.prepare('SELECT id,count FROM sequence WHERE name=?').get(String(sequence))
    if (data.region.mode === 'preview' || data.region.mode === 'prepared-preview') {
      const limit = Number.isSafeInteger(data.region.limit)
        ? Math.max(1, Math.min(65000, data.region.limit))
        : 65000
      if (!ref?.count || ref.count > limit) return null
      const rows = db
        .prepare(
          `SELECT i.start,i.end,f.target,f.strand,f.ts,f.te,f.relation,i.id FROM interval i
        CROSS JOIN feature f ON i.id=f.id WHERE i.seq1=? AND i.seq2=? ORDER BY i.start,i.end`
        )
        .all(ref.id, ref.id)
      if (rows.length !== ref.count) return null
      return data.region.mode === 'prepared-preview' ? makeBedViewport(rows) : rows
    }
    return ref ? intervals(db, ref.id, start, end) : { rows: [], bins: [], total: 0 }
  })
}

function family(data) {
  const id = data.region?.id
  if (!data.annotation || !Number.isSafeInteger(id) || id < 1) throw new Error('请选择注释要素。')
  return readWith(data, (db) => {
    const rows = db
      .prepare(
        `
      WITH RECURSIVE relatives(id) AS (
        VALUES (?) UNION
        SELECT a.id FROM relatives r CROSS JOIN annotation b ON b.id=r.id
        CROSS JOIN parent p ON p.key=b.external CROSS JOIN annotation a ON a.id=p.child AND a.seq=b.seq
      )
      SELECT a.id,a.kind,a.info,i.start,i.end,f.target,f.strand,f.relation
      FROM relatives r JOIN annotation a ON a.id=r.id JOIN interval i ON i.id=r.id JOIN feature f ON f.id=r.id
      WHERE r.id<>? ORDER BY i.start,i.end,a.id LIMIT 1001
    `
      )
      .all(id, id)
    return {
      rows: rows.slice(0, 1000).map((row) => ({ ...row, info: JSON.parse(row.info) })),
      truncated: rows.length > 1000,
    }
  })
}

if (workerData.reader)
  parentPort.on('message', (data) => {
    try {
      if (data.action !== 'family' && data.action !== 'region')
        throw new Error('Unknown track read operation')
      const value = data.action === 'family' ? family(data) : region(data)
      parentPort.postMessage({ id: data.id, value })
    } catch (error) {
      parentPort.postMessage({ id: data.id, error: error.message })
    }
  })
else
  Promise.resolve()
    .then(() =>
      workerData.action === 'metadata'
        ? gffMetadata(workerData.file)
        : workerData.action === 'index'
          ? index(workerData)
          : workerData.action === 'family'
            ? family(workerData)
            : region(workerData)
    )
    .then((value) => parentPort.postMessage(value))
    .catch((error) => parentPort.postMessage({ error: error.message }))

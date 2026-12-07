const { spawn, execFile } = require('node:child_process')
const { promisify } = require('node:util')
const { cpus } = require('node:os')
const fs = require('node:fs/promises')
const { createReadStream } = require('node:fs')
const { pairWeight, pairTiming, watchRunTiming } = require('./job-timing.cjs')
const path = require('node:path')
const execute = promisify(execFile)
const bundled = require('./linux-engine.cjs')
const linux = ['linux', 'darwin'].includes(process.platform) ? bundled : null
const tiers = ['Lite', 'Medium', 'High', 'Max']
const modes = ['one-to-one', 'query-to-many', 'target-to-many']
const scheduler = path.join(bundled.kernelRoot, 'runtime', 'win32-x64', 'scheduler.exe')

function kernel(name) {
  return path.join(__dirname, 'runtime', 'lia-' + name + '.exe')
}

async function topology() {
  if (linux) return linux.topology()
  const { stdout } = await execute(scheduler, ['topology'], { windowsHide: true, timeout: 5000 })
  const cores = JSON.parse(stdout)
  const before = cpus()
  await new Promise((resolve) => setTimeout(resolve, 280))
  const after = cpus()
  const singleGroup = new Set(cores.map((core) => core.group)).size === 1 && after.length <= 64
  for (const core of cores) {
    for (const thread of core.threads) {
      thread.busy = null
      if (!singleGroup) continue
      const old = before[thread.logical]?.times
      const now = after[thread.logical]?.times
      if (!old || !now) continue
      const total = Object.keys(now).reduce((sum, key) => sum + now[key] - old[key], 0)
      if (total)
        thread.busy = Math.max(
          0,
          Math.min(100, Math.round(100 * (1 - (now.idle - old.idle) / total)))
        )
    }
  }
  const primary =
    Object.values(Object.groupBy(cores, (core) => core.group)).sort(
      (a, b) => b.length - a.length
    )[0] || []
  const load = (core) =>
    core.threads.reduce((sum, thread) => sum + (thread.busy ?? 50), 0) / core.threads.length
  const idle = primary.filter((core) => load(core) < 50)
  const available = (idle.length ? idle : primary).toSorted((a, b) => load(a) - load(b))
  const recommended = available
    .slice(0, Math.max(1, Math.floor(available.length / 2)))
    .flatMap((core) => core.threads.slice(0, 2).map((thread) => thread.id))
    .slice(0, 64)
  return { cores, logical: after.length, recommended }
}

async function runtimeStatus() {
  if (linux) {
    try {
      await linux.inspect()
      return { ready: true }
    } catch {
      return { ready: false, message: '当前内置比对器不可用。' }
    }
  }
  try {
    await bundled.inspect()
    return { ready: true }
  } catch {
    return { ready: false, message: '当前应用包缺少 Windows 内核。' }
  }
}

async function validate(spec, selected) {
  if (!['align', 'normalize'].includes(spec.operation)) throw new Error('未知任务类型')
  const auto =
    spec.tier === 'Auto' &&
    (spec.operation === 'normalize' || (selected?.auto && spec.load === 'preload'))
  if ((!auto && !tiers.includes(spec.tier)) || !['preload', 'low'].includes(spec.load))
    throw new Error('无效的比对档位或载入方式')
  if (
    spec.operation === 'align' &&
    spec.outputFormat !== undefined &&
    !['general', 'maf', 'paf'].includes(spec.outputFormat)
  )
    throw new Error('Invalid alignment output format.')
  if (
    spec.operation === 'align' &&
    !selected?.auto &&
    spec.outputFormat &&
    spec.outputFormat !== 'general'
  )
    throw new Error('MAF and PAF export require the bundled LIA 1.0.0 kernel.')
  if (!modes.includes(spec.projection)) throw new Error('无效的归一化方式')
  const { cores } = await topology()
  const group = new Map(
    cores.flatMap((core) => core.threads.map((thread) => [thread.id, core.group]))
  )
  if (
    !Array.isArray(spec.cpus) ||
    spec.cpus.length < 1 ||
    spec.cpus.length > 64 ||
    new Set(spec.cpus).size !== spec.cpus.length ||
    spec.cpus.some((cpu) => !group.has(cpu)) ||
    new Set(spec.cpus.map((cpu) => group.get(cpu))).size !== 1
  )
    throw new Error('核心选择已变化或跨越处理器组，请刷新后重新选择。')
  const [query, target] = await Promise.all(
    [spec.query, spec.target].map(async (file) => {
      if (typeof file !== 'string' || !path.isAbsolute(file))
        throw new Error('请选择两个 FASTA 文件。')
      const info = await fs.stat(file)
      if (!info.isFile() || !info.size) throw new Error('FASTA 文件不能为空。')
      return { path: file, name: path.basename(file), size: info.size }
    })
  )
  if (spec.operation === 'normalize') {
    if (!spec.raw || !path.isAbsolute(spec.raw))
      throw new Error('请选择包含 pairs.tsv 的比对结果。')
    const maf = require('./downstream-s93.cjs').maf.test(spec.raw)
    const info = await fs.stat(maf ? spec.raw : path.join(spec.raw, 'pairs.tsv'))
    if (!info.isFile() || !info.size)
      throw new Error(maf ? 'MAF 文件不可读或为空。' : '找不到 pairs.tsv。')
  }
  if (!selected?.payload) throw new Error('请先选择一个可用的比对器。')
  return {
    query,
    target,
    coreCount: cores.filter((core) => core.threads.some((thread) => spec.cpus.includes(thread.id)))
      .length,
  }
}

function alignmentCommand(job, query, target, output, threads) {
  const { tier, payload } = job
  if (tier === 'Lite') return [payload.lite, query, target, output, String(threads)]
  const settings =
    tier === 'Medium'
      ? ['--search-mode', 'first-pass']
      : ['--search-mode', 'full', '--rescue-mode', 'band']
  return [
    payload[tier.toLowerCase()],
    'align-batch',
    ...settings,
    '--threads',
    String(threads),
    '--output-format',
    'general',
    '--query',
    query,
    '--target',
    target,
    '--output',
    output,
  ]
}

function nativeCommand(job, args, environment, controller, log) {
  if (controller.signal.aborted) throw new Error('任务已取消')
  return new Promise((resolve, reject) => {
    const process = spawn(scheduler, ['run', job.cpus.join(','), ...args], {
      windowsHide: true,
      env: environment,
      stdio: ['ignore', log, log],
    })
    const cancel = () => process.kill()
    controller.signal.addEventListener('abort', cancel, { once: true })
    process.once('error', reject)
    process.once('close', (code) => {
      controller.signal.removeEventListener('abort', cancel)
      if (controller.signal.aborted) reject(new Error('任务已取消'))
      else if (code !== 0) reject(Object.assign(new Error('内核执行失败'), { exitCode: code }))
      else resolve()
    })
  })
}

async function splitFasta(source, dir, signal) {
  await fs.mkdir(dir)
  const records = []
  const names = new Set()
  let handle,
    atStart = true,
    header = null
  try {
    for await (let chunk of createReadStream(source, { signal })) {
      if (
        !records.length &&
        header === null &&
        chunk.subarray(0, 3).equals(Buffer.from([239, 187, 191]))
      )
        chunk = chunk.subarray(3)
      for (let offset = 0; offset < chunk.length;) {
        if (atStart && chunk[offset] === 62) {
          header = ''
          atStart = false
        }
        if (header === null && handle) {
          let end = offset
          while (
            (end = chunk.indexOf(10, end)) >= 0 &&
            end + 1 < chunk.length &&
            chunk[end + 1] !== 62
          )
            end++
          if (end < 0) end = chunk.length
          else end++
          const bases = chunk.subarray(offset, end)
          await handle.write(bases)
          records.at(-1).bases +=
            bases.length - (bases.toString('latin1').match(/[ \t\r\n\v\f]/g)?.length || 0)
          atStart = chunk[end - 1] === 10
          offset = end
          continue
        }
        const nl = chunk.indexOf(10, offset)
        const end = nl < 0 ? chunk.length : nl + 1
        const part = chunk.subarray(offset, end).toString('latin1')
        offset = end
        atStart = nl >= 0
        if (header === null) {
          if (part.trim()) throw new Error('FASTA 序列之前缺少标题行')
          continue
        }
        header += part
        if (header.length > 1048576) throw new Error('FASTA 标题行过长')
        if (atStart) {
          if (handle) await handle.close()
          handle = null
          const name = Buffer.from(header, 'latin1')
            .toString('utf8')
            .slice(1)
            .trim()
            .split(/\s+/, 1)[0]
          if (!name || names.has(name)) throw new Error('FASTA 序列名称为空或重复')
          names.add(name)
          const file = path.join(dir, String(records.length + 1) + '.fa')
          handle = await fs.open(file, 'wx')
          await handle.write(Buffer.from(header, 'latin1'))
          records.push({ name, file, bases: 0 })
          header = null
        }
      }
    }
    if (header !== null) throw new Error('FASTA 最后一条记录缺少序列')
    if (!records.length) throw new Error('FASTA 中没有记录')
    return records
  } finally {
    if (handle) await handle.close()
  }
}

async function serialAlignment(job, run, update, signal) {
  const workspace = await fs.mkdtemp(path.join(job.root, 'serial-'))
  const stage = path.join(workspace, 'raw')
  await fs.mkdir(stage)
  try {
    const query = await splitFasta(job.query.path, path.join(workspace, 'q'), signal)
    const target = await splitFasta(job.target.path, path.join(workspace, 't'), signal)
    const pair = path.join(workspace, 'pair')
    const manifest = await fs.open(path.join(stage, 'pairs.tsv'), 'wx')
    try {
      await manifest.write('query\ttarget\toutput\n')
      const total = query.length * target.length
      const qs = query.map((record) => record.bases),
        ts = target.map((record) => record.bases)
      let weight = 0
      for (const a of qs) for (const b of ts) weight += pairWeight(a, b)
      const accept = pairTiming(update)
      accept('LIA_ETA1 PLAN ' + total + ' 1 ' + weight)
      let done = 0
      for (const [i, q] of query.entries()) {
        for (const [j, t] of target.entries()) {
          const tick = Date.now()
          await run(alignmentCommand(job, q.file, t.file, pair, job.cpus.length))
          const name = 'q' + (i + 1) + '_t' + (j + 1) + '.general'
          await fs.rename(path.join(pair, 'q1_t1.general'), path.join(stage, name))
          await fs.unlink(path.join(pair, 'pairs.tsv'))
          await fs.rmdir(pair)
          await manifest.write(q.name + '\t' + t.name + '\t' + name + '\n')
          accept(
            'LIA_ETA1 PAIR ' +
              done++ +
              ' ' +
              pairWeight(qs[i], ts[j]) +
              ' ' +
              (Date.now() - tick) / 1000
          )
        }
      }
    } finally {
      await manifest.close()
    }
    await fs.rename(stage, job.output)
  } finally {
    await fs.rm(workspace, { recursive: true, force: true })
  }
}

async function runJob(job, controller, update = () => {}) {
  if (linux || job.payload?.linuxBundle === bundled.bundle)
    return bundled.runJob(job, controller, update)
  const env = Object.fromEntries(
    Object.entries(process.env).filter(([key]) => !/^(LIA_|LD_)/i.test(key))
  )
  if (job.operation === 'align' && job.tier === 'Medium')
    Object.assign(env, {
      LIA_DISABLE_BAND_SEARCH: '1',
      LIA_OBSERVED_PATHS: '2',
      LIA_EXACT_RECORDS: '1',
      LIA_FIRSTPASS_TUNE: 'engine',
      LIA_FIRSTPASS_AFFINE: '1',
      LIA_FIRSTPASS_OPEN_SEEDS: '1',
      LIA_FIRSTPASS_LAZY_QRC: '1',
    })
  const log = await fs.open(job.log, 'a')
  const telemetry = job.operation === 'align' && job.load === 'preload' && job.tier !== 'Lite'
  if (telemetry) env.LIA_DESKTOP_ETA = '1'
  const stopTiming = telemetry ? watchRunTiming(job.log, update) : null
  const run = (args) => nativeCommand(job, args, env, controller, log.fd)
  try {
    if (job.operation === 'normalize') {
      const stage = await fs.mkdtemp(path.join(job.root, 'projection-'))
      try {
        await run([
          job.payload.projectionExecutable || job.payload.project,
          job.projection,
          job.query.path,
          job.target.path,
          job.raw,
          stage,
          String(job.cpus.length),
        ])
        controller.signal.throwIfAborted()
        for (const file of ['projection.json', 'primary-edges.tsv', 'primary.maf'])
          if (!(await fs.stat(path.join(stage, file))).isFile())
            throw new Error('归一化模块未生成完整结果。')
        await fs.rename(stage, job.output)
      } finally {
        await fs.rm(stage, { recursive: true, force: true })
      }
    } else if (job.load === 'low' && job.tier !== 'Lite') {
      await serialAlignment(job, run, update, controller.signal)
    } else {
      await run(alignmentCommand(job, job.query.path, job.target.path, job.output, job.cpus.length))
    }
  } finally {
    await log.close()
    await stopTiming?.()
  }
}

module.exports = { topology, runtimeStatus, validate, runJob, tiers, modes }

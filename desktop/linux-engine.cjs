const fs = require('node:fs/promises')
const { constants, existsSync } = require('node:fs')
const { spawn, execFile } = require('node:child_process')
const { promisify } = require('node:util')
const { cpus } = require('node:os')
const path = require('node:path')
const exec = promisify(execFile)
const kernelName = 'LIA1.0.0'
const releaseRoot = path.join(__dirname, '..', kernelName)
const kernelRoot = existsSync(path.join(releaseRoot, 'lia'))
  ? releaseRoot
  : path.join(__dirname, '..', 'kernel')
const bundle = path.join(kernelRoot, 'lia')
const exporter = path.join(__dirname, 'lia-format-export.py')
const windows = process.platform === 'win32'
const mac = process.platform === 'darwin'
const natives = path.join(kernelRoot, 'runtime', `${process.platform}-${process.arch}`)
const suffix = windows ? '.exe' : ''
const projectionBinary = path.join(natives, 'lia-project' + suffix)
const formats = Object.freeze(['general', 'maf', 'paf'])
const workers = [
  'lia-lite',
  'lia-medium',
  'lia-high',
  'lia-max',
  'lia-sketch',
  'lia-project',
  'lia-downstream',
  'raw-profiled',
  'adaptive-selector',
  'directional-selector',
  'coherence-filter',
  'raw-rescue',
  'raw-retain',
]
const embeddedPython = path.join(kernelRoot, 'python', 'python.exe')
const python = windows
  ? existsSync(embeddedPython)
    ? embeddedPython
    : process.env.LIA_DEV_PYTHON ||
      (process.env.PATH ?? '')
        .split(path.delimiter)
        .map((dir) => path.resolve(dir, 'python.exe'))
        .find(existsSync) ||
      embeddedPython
  : mac ? path.join(kernelRoot, 'python', 'bin', 'python3.13') : '/usr/bin/python3'
const taskset = windows ? path.join(natives, 'scheduler.exe') : '/usr/bin/taskset'

function cpuList(value) {
  const parts = value.trim().split(',')
  if (parts.some((p) => !/^\d+(?:-\d+)?$/.test(p))) throw new Error('无法读取 Linux CPU 亲和性。')
  const ids = new Set()
  for (const p of parts) {
    const [lo, hi = lo] = p.split('-').map(Number)
    if (lo > hi || hi > 1048575 || hi - lo > 16384) throw new Error('无效的 Linux CPU 范围。')
    for (let i = lo; i <= hi; i++) ids.add(i)
  }
  return [...ids].sort((a, b) => a - b)
}

async function topology() {
  if (mac) {
    const cores = cpus().map((_, logical) => ({
      id: '0:' + logical,
      group: 0,
      core: logical,
      threads: [{ id: logical, logical, busy: null }],
    }))
    return {
      cores,
      logical: cores.length,
      recommended: cores.slice(0, Math.min(64, Math.max(1, Math.floor(cores.length / 2))))
        .map((core) => core.threads[0].id),
    }
  }
  const cpuset = /^Cpus_allowed_list:\s*(.+)$/m.exec(
    await fs.readFile('/proc/self/status', 'utf8')
  )?.[1]
  const ids = cpuList(cpuset || '')
  const read = async (id, key) =>
    (await fs.readFile('/sys/devices/system/cpu/cpu' + id + '/topology/' + key, 'utf8')).trim()
  const groups = new Map()
  for (const { logical, siblings } of await Promise.all(
    ids.map(async (logical) => ({
      logical,
      siblings: await read(logical, 'thread_siblings_list').catch(() => String(logical)),
    }))
  )) {
    const key = /^\d+(?:-\d+)?(?:,\d+(?:-\d+)?)*$/.test(siblings) ? siblings : String(logical)
    if (!groups.has(key)) groups.set(key, [])
    groups.get(key).push({ id: logical, logical, busy: null })
  }
  const cores = [...groups.values()].map((threads, index) => ({
    id: '0:' + index,
    group: 0,
    core: index,
    threads,
  }))
  const recommended = cores
    .slice(0, Math.max(1, Math.floor(cores.length / 2)))
    .flatMap((c) => c.threads.map((t) => t.id))
    .slice(0, 64)
  return { cores, logical: ids.length, recommended }
}

async function inspect() {
  if (!(mac ? ['arm64', 'x64'].includes(process.arch) :
    ['linux', 'win32'].includes(process.platform) && process.arch === 'x64'))
    throw new Error('LIA does not support this platform or architecture.')
  const runtime = path.join(kernelRoot, 'runtime')
  const model = path.join(runtime, 'auto-model')
  await Promise.all(
    [
      bundle,
      path.join(natives, 'sha256.json'),
      path.join(model, 'model.json'),
      path.join(model, 'training-signatures.bin'),
      path.join(kernelRoot, 'lib', 'formats.py'),
    ].map((f) => fs.access(f, constants.R_OK))
  )
  await Promise.all(
    [
      python,
      ...(mac ? [] : [taskset]),
      ...(windows || mac ? [] : ['/lib64/ld-linux-x86-64.so.2']),
      ...workers.map((name) => path.join(natives, name + suffix)),
    ].map((f) => fs.access(f, constants.X_OK))
  )
  const { stdout } = await exec(python, ['-I', bundle, '--version'], { timeout: 5000 })
  if (stdout.trim() !== kernelName) throw new Error('LIA 内置比对器版本不匹配。')
  return {
    name: kernelName,
    dir: kernelRoot,
    auto: true,
    payload: { linuxBundle: bundle, autoBundle: bundle },
  }
}

function runNative(args, cpus, env, signal, fd, projectionExecutable) {
  signal.throwIfAborted()
  return new Promise((resolve, reject) => {
    const [executable, ...argv] = projectionExecutable ? [projectionExecutable] : [python, '-I', bundle]
    const child = spawn(
      mac ? executable : taskset,
      mac ? [...argv, ...args] : [windows ? 'run' : '-c', cpus.join(','), executable, ...argv, ...args],
      { detached: !windows, windowsHide: true, stdio: ['ignore', fd, fd], env }
    )
    let killTimer
    function kill(sig) {
      if (windows) {
        child.kill()
        return
      }
      if (child.pid) {
        try {
          process.kill(-child.pid, sig)
        } catch (err) {
          if (err.code !== 'ESRCH') child.kill(sig)
        }
      }
    }
    function cancel() {
      kill('SIGTERM')
      killTimer = setTimeout(() => kill('SIGKILL'), 750)
      killTimer.unref()
    }
    signal.addEventListener('abort', cancel, { once: true })
    if (signal.aborted) cancel()
    child.once('error', (err) => {
      signal.removeEventListener('abort', cancel)
      clearTimeout(killTimer)
      reject(err)
    })
    child.once('close', (code) => {
      signal.removeEventListener('abort', cancel)
      clearTimeout(killTimer)
      if (signal.aborted) {
        kill('SIGKILL')
        reject(new Error('任务已取消'))
      } else if (code !== 0)
        reject(Object.assign(new Error('LIA 内核执行失败，请查看运行日志。'), { exitCode: code }))
      else resolve()
    })
  })
}

async function runJob(job, controller, update = () => {}) {
  const { signal } = controller
  signal.throwIfAborted()
  const projection = job.operation === 'normalize' && job.payload?.projectionExecutable
  if (!projection && job.payload?.linuxBundle !== bundle) throw new Error('LIA 内置比对器未就绪。')
  const outputFormat = job.operation === 'align' ? (job.outputFormat ?? 'general') : 'general'
  if (!formats.includes(outputFormat)) throw new Error('Invalid alignment output format.')
  const work = await fs.mkdtemp(path.join(job.root, '.lia-linux-'))
  const stage = path.join(work, 'result')
  const log = await fs.open(job.log, 'a').catch(async (e) => {
    await fs.rm(work, { recursive: true, force: true })
    throw e
  })
  try {
    const env = Object.fromEntries(
      Object.entries(process.env).filter(([key]) => !/^(?:LIA_|LD_)/i.test(key))
    )
    env.TMPDIR = work
    if (projection) await fs.mkdir(stage)
    const args = [
      '--query',
      job.query.path,
      '--target',
      job.target.path,
      '--output',
      stage,
      '--threads',
      String(job.cpus.length),
      '--load-mode',
      job.load || 'preload',
    ]
    if (job.operation === 'normalize' && !projection) {
      args.push('--downstream-only', '--alignments', job.raw, '--downstream-mode', job.projection)
      const profile = job.downstreamProfile ?? job.tier
      if (job.projection !== 'one-to-one' && profile !== 'auto') args.push('--search-mode', profile)
    } else if (!projection)
      args.push('--search-mode', job.tier, '--reference-side', job.referenceSide ?? 'target')
    const result = stage
    await runNative(
      projection
        ? [job.projection, job.query.path, job.target.path, job.raw, stage, String(job.cpus.length)]
        : args,
      job.cpus,
      env,
      signal,
      log.fd,
      projection
    )
    signal.throwIfAborted()
    if (job.operation === 'align') {
      const receipt = JSON.parse(await fs.readFile(path.join(result, 'search.json'), 'utf8'))
      if (receipt.version !== kernelName) throw new Error('Invalid LIA kernel receipt.')
      if (job.tier === 'Auto') {
        if (
          receipt.requested_mode !== 'Auto' ||
          receipt.selection?.tier !== receipt.search_mode ||
          !['Lite', 'Medium', 'High', 'Max'].includes(receipt.search_mode)
        )
          throw new Error('Invalid LIA Auto selection receipt.')
        await fs.writeFile(
          path.join(result, 'auto-selection.json'),
          JSON.stringify({
            requested: 'Auto',
            selected: receipt.search_mode,
            reason: receipt.selection.reason,
          }) + '\n',
          { flag: 'wx' }
        )
      } else if (receipt.search_mode !== job.tier) throw new Error('Invalid LIA tier receipt.')
      if (outputFormat !== 'general') {
        update({ phase: 'finalizing' })
        await runNative(
          ['-I', exporter, kernelRoot, job.query.path, job.target.path, result, outputFormat],
          job.cpus,
          env,
          signal,
          log.fd,
          python
        )
      }
    }
    const required =
      job.operation === 'normalize'
        ? ['primary.maf', 'primary-edges.tsv', 'projection.json']
        : ['pairs.tsv']
    for (const name of required)
      if (!(await fs.stat(path.join(result, name))).isFile())
        throw new Error('LIA 内核未生成完整结果。')
    // Exclusive directory reservation prevents replacing a concurrent destination.
    signal.throwIfAborted()
    if (windows) {
      await fs.rename(result, job.output)
      return
    }
    await fs.mkdir(job.output)
    try {
      signal.throwIfAborted()
      await fs.rename(result, job.output)
    } catch (error) {
      await fs.rmdir(job.output).catch(() => {})
      throw error
    }
  } finally {
    await log.close()
    await fs.rm(work, { recursive: true, force: true })
  }
}

module.exports = {
  topology,
  inspect,
  runJob,
  cpuList,
  kernelName,
  kernelRoot,
  bundle,
  projectionBinary,
  formats,
}

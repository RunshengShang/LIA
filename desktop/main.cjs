const { app, BrowserWindow, dialog, ipcMain, shell } = require('electron')
const fs = require('node:fs/promises')
const path = require('node:path')
const { randomUUID, createHash } = require('node:crypto')
const { Worker } = require('node:worker_threads')
const { TrackReader } = require('./track-reader.cjs')
const trackReader = new TrackReader()
const codingTrackReader = new TrackReader()
const previewTrackReader = new TrackReader()
const comparisonReader = new TrackReader('comparison-worker.cjs')
const os = require('node:os')
const engine = require('./engine.cjs')
const registry = require('./registry.cjs')
const projections = require('./projection-registry.cjs')
const jobResults = require('./projection-results.cjs')
const linuxProjectionFallback = ['linux', 'darwin'].includes(process.platform) ? require('./linux-engine.cjs') : null
const { runLocal, failureSummary } = require('./local-job.cjs')
const { linuxScript } = require('./command-export.cjs')
const { provenance } = require('./comparison-stats.cjs')
const {
  scanFasta,
  fastaName,
  fastaHeader,
  pairCount,
  gffToBed,
  gffRegion,
} = require('./utilities.cjs')
const { RemoteConnection, savedProfile, publicProfile, remotePath } = require('./remote.cjs')
const { BatchQueue, permutation } = require('./batch.cjs')
const { jobParameters, cpuPool, calculate } = require('./batch-schedule.cjs')
const fasta = require('./fasta-tools.cjs')
const { getLanguage, languages, setLanguage, translate, installPacks } = require('./ui/locale.js')
let window, parent, records, enginesRoot, projectionEnginesRoot, batches, connection
let localePacks = []
let connecting = false
let writeQueue = Promise.resolve()
const running = new Map()
const serialRuns = new Map()
const serialSubmissions = new Set()
const transfers = new Map()
const terminals = new Map()
const scans = new Map()
const remoteFiles = new Map()
const fastaEntries = new Map()
const fastaOperations = new Map()
const tracks = new Map()
const comparisons = new Map()
const imports = new Map()
const savedInputs = new Set()
const statisticsTasks = new Map()
const identityTasks = new Map()
const ui = path.join(__dirname, 'ui', 'index.html')

function push(event, data) {
  if (window && !window.isDestroyed()) window.webContents.send(event, data)
}

function writeHistory() {
  const snapshot = JSON.stringify(records, null, 2)
  const file = path.join(parent, 'conversations.log')
  writeQueue = writeQueue
    .catch(() => {})
    .then(async () => {
      const temp = file + '.tmp'
      await fs.writeFile(temp, snapshot, 'utf8')
      await fs.rename(temp, file)
    })
  return writeQueue
}

function historyData() {
  return structuredClone({ sessions: records.sessions, sequence: records.sequence })
}

function windowCreate() {
  window = new BrowserWindow({
    width: 1430,
    height: 980,
    minWidth: 820,
    minHeight: 660,
    backgroundColor: '#faf8f2',
    title: 'LIA',
    autoHideMenuBar: true,
    icon: path.join(
      __dirname,
      'ui',
      'assets',
      process.platform === 'win32' ? 'lia.ico' : 'lia.png'
    ),
    ...(process.platform === 'win32' && { titleBarStyle: 'hidden' }),
    webPreferences: {
      preload: path.join(__dirname, 'preload.cjs'),
      sandbox: true,
      contextIsolation: true,
      nodeIntegration: false,
    },
  })
  window.removeMenu()
  window.webContents.setWindowOpenHandler(() => ({ action: 'deny' }))
  window.webContents.on('will-navigate', (event) => event.preventDefault())
  window.on('maximize', () => push('window-maximized', true))
  window.on('unmaximize', () => push('window-maximized', false))
  window.loadFile(ui, { query: { language: getLanguage() } })
  window.on('close', (event) => {
    if (!running.size && !serialRuns.size && !batches.active && !transfers.size && !terminals.size)
      return
    event.preventDefault()
    dialog
      .showMessageBox(window, {
        type: 'warning',
        buttons: [translate('desktop.keepRunning'), translate('desktop.cancelTasksAndQuit')],
        defaultId: 0,
        cancelId: 0,
        message: translate('desktop.tasksOrTransfersAreStillRunning'),
      })
      .then(async ({ response }) => {
        if (response === 1) {
          const batch = batches.active
          if (batch) batches.control(batch.batch.id, 'cancel')
          const series = [...serialRuns.entries()]
          for (const [id] of series) stopSeries(id)
          for (const controller of [...transfers.values(), ...terminals.values()])
            controller.abort()
          for (const operation of running.values()) operation.controller.abort()
          await Promise.allSettled([...running.values()].map((operation) => operation.finished))
          await Promise.allSettled(series.map(([, run]) => run.finished))
          await batch?.finished
          app.exit(0)
        }
      })
  })
}

function route(name, handler) {
  ipcMain.handle(name, (event, ...args) => {
    if (
      event.sender !== window?.webContents ||
      event.senderFrame !== window.webContents.mainFrame
    ) {
      throw new Error('请求来源无效')
    }
    return handler(...args)
  })
}

const downstreamS93 = require('./downstream-s93.cjs')
const taskPreferences = require('./task-preferences.cjs')
const snapshot = (spec) => ({
  ...taskPreferences.output(spec),
  operation: spec.operation,
  tier: spec.tier,
  load: spec.load,
  ...(downstreamS93.profiles.includes(spec.downstreamProfile)
    ? { downstreamProfile: spec.downstreamProfile }
    : {}),
  projection: spec.projection,
  projectionEngineId: projections.projectionId(spec),
  engineId: spec.engineId || 'bundled',
  cpus: [...spec.cpus],
  ...(spec.operation === 'normalize' &&
  spec.projectionEngineId === 'ucsc-rbest' &&
  spec.projectionParameters &&
  typeof spec.projectionParameters === 'object' &&
  !Array.isArray(spec.projectionParameters)
    ? {
        projectionParameters: Object.fromEntries(
          ['linearGap', 'chainMinScore', 'netMinScore', 'netMinSpace']
            .filter(
              (k) =>
                Object.hasOwn(spec.projectionParameters, k) &&
                ['string', 'number'].includes(typeof spec.projectionParameters[k])
            )
            .map((k) => [k, spec.projectionParameters[k]])
        ),
      }
    : {}),
  destination: spec.destination === 'server' ? 'server' : 'local',
  serverCpus: Array.isArray(spec.serverCpus) ? [...spec.serverCpus] : [],
  serverKey: spec.serverKey || null,
})

async function fileInfo(file) {
  const info = await fs.stat(file)
  if (!info.isFile()) throw new Error('请选择文件')
  return { path: file, name: path.basename(file), size: info.size, modified: info.mtimeMs }
}

function inputKey(file) {
  if (!file) return ''
  return file.location === 'server'
    ? JSON.stringify([file.serverKey, file.path])
    : process.platform === 'win32'
      ? path.normalize(file.path).toLowerCase()
      : path.normalize(file.path)
}

function sessionAttachments(session) {
  return session.attachments || [session.files.query, session.files.target].filter(Boolean)
}

function applyAttachments(session, files, reference) {
  const byKey = new Map(files.map((file) => [inputKey(file), file]))
  session.attachments = [...byKey.values()]
  if (byKey.size >= 3 || session.series) {
    const fixed = session.series?.reference || byKey.get(reference)
    session.reference = inputKey(fixed)
    session.files.query = fixed || null
    session.files.target = null
  } else {
    const rememberedTarget = byKey.get(inputKey(session.files.target))
    const query =
      byKey.get(reference) ||
      byKey.get(inputKey(session.files.query)) ||
      session.attachments.find((file) => file !== rememberedTarget)
    session.reference = ''
    session.files.query = query || null
    session.files.target = session.attachments.find((file) => file !== query) || null
  }
}

function allowedFasta(file, kind = 'fasta') {
  if (!file?.path || typeof file.path !== 'string') throw new Error('请先选择 FASTA 文件。')
  if (file.location === 'server') {
    const item = remoteFiles.get(file.serverKey + file.path)
    if (item && fastaName.test(item.name)) return item
  } else if (allowedInputs.get(kind)?.has(file.path)) {
    return fileInfo(file.path)
  }
  throw new Error('请通过文件选择窗口添加 FASTA。')
}

function jobInputs(session, spec) {
  if (spec.operation === 'normalize' && session.series) {
    const source = session.jobs.find(
      (job) => job.output === spec.raw && job.operation === 'align' && job.state === 'done'
    )
    if (source) return [source.query, source.target]
    const target = session.series.items[0]?.file
    if (target && session.series.items.every((item) => inputKey(item.file) === inputKey(target)))
      return [session.series.reference, target]
  }
  return [session.files.query, session.files.target]
}

async function verifyInput(input, remote) {
  if (input.location === 'server') {
    if (input.serverKey !== remote?.key) throw new Error('请选择这些 FASTA 所在的服务器执行。')
  } else {
    const current = await fileInfo(input.path)
    if (current.size !== input.size || current.modified !== input.modified)
      throw new Error('原始 FASTA 已变化，请重新选择文件。')
  }
}

function quote(s) {
  return "'" + String(s).replaceAll("'", "''") + "'"
}

function command(job, destination = job.output) {
  const args = [
    '--run-cli',
    '--operation',
    job.operation,
    '--query',
    job.query.path,
    '--target',
    job.target.path,
    '--output',
    destination,
    '--tier',
    job.tier,
    '--load',
    job.load,
    '--projection',
    job.projection,
    '--cpus',
    job.cpus.join(','),
    '--engineId',
    job.engineId || 'bundled',
  ]
  if (job.raw) args.push('--raw', job.raw)
  if (job.operation === 'align' && job.outputFormat) args.push('--outputFormat', job.outputFormat)
  if (job.operation === 'normalize' && job.projectionEngineId)
    args.push('--projectionEngineId', job.projectionEngineId)
  if (job.operation === 'normalize' && job.projectionEngineVersion)
    args.push('--projectionEngineVersion', job.projectionEngineVersion)
  const prefix = app.isPackaged ? [process.execPath] : [process.execPath, __dirname]
  return '& ' + [...prefix, ...args].map(quote).join(' ')
}

function findJob(id) {
  const job = Object.values(records.sessions)
    .flatMap((session) => session.jobs)
    .find((job) => job.id === id)
  if (!job) throw new Error('没有找到这次运行')
  return job
}

function server(key) {
  if (!connection || (key && connection.key !== key))
    throw new Error('请先连接此任务使用的服务器。')
  return connection
}

function validateServerJob(spec, remote) {
  if (spec.operation !== 'align') throw new Error('服务器计算支持序列比对。')
  if (!engine.tiers.includes(spec.tier) || !['preload', 'low'].includes(spec.load))
    throw new Error('比对参数无效。')
  if (!remote.topology.engineReady || !remote.topology.writable)
    throw new Error('请检查服务器工作目录和 LIA1.0.0 比对器。')
  const ids = new Set(
    remote.topology.cores.flatMap((core) => core.threads.map((thread) => thread.id))
  )
  const cpus = spec.serverCpus
  if (
    !Array.isArray(cpus) ||
    cpus.length < 1 ||
    cpus.length > 64 ||
    new Set(cpus).size !== cpus.length ||
    cpus.some((id) => !ids.has(id))
  )
    throw new Error('服务器 CPU 选择已变化，请刷新后重新选择。')
  return {
    coreCount: remote.topology.cores.filter((core) =>
      core.threads.some((thread) => cpus.includes(thread.id))
    ).length,
  }
}

function isOccupied(key, cpus) {
  return [...running.values(), ...serialRuns.values()].some(
    (item) => item.cpuKey === key && item.cpus.some((cpu) => cpus.includes(cpu))
  )
}

function checkBatchReservation(batchRun, cpuKey, cpus, series = null) {
  if (cpuKey !== 'local' && transfers.has('lia-engine-install'))
    throw new Error('服务器内核正在安装，请安装完成后再启动比对。')
  if (batchRun?.batch.state === 'stopping') throw new Error('任务已取消。')
  if (series?.stopping) throw new Error('任务已取消。')
  if (
    [...serialRuns.values()].some(
      (run) => run !== series && run.cpuKey === cpuKey && run.cpus.some((cpu) => cpus.includes(cpu))
    )
  )
    throw new Error('所选 CPU 已分配给串行比对。')
  const reservation = batches.active
  if (
    !batchRun &&
    reservation &&
    (reservation.connection?.key || 'local') === cpuKey &&
    cpus.some((cpu) => reservation.reservedCpuIds.has(cpu))
  )
    throw new Error('所选 CPU 已分配给批量任务，请选择其他核心。')
}

async function startJob(sessionId, spec, batchRun = null, serial = null) {
  const session = records.sessions[sessionId]
  if (!session || running.has(sessionId)) throw new Error('当前对话已有任务在运行')
  if (records.sessions[sessionId].launching) throw new Error('任务正在准备')
  if (
    !serial &&
    (serialSubmissions.has(sessionId) ||
      serialRuns.has(sessionId) ||
      (spec.operation === 'align' && (session.series || sessionAttachments(session).length > 2)))
  )
    throw new Error('请选择参考并通过串行队列发送。')
  session.launching = true
  try {
    const inputs = serial ? [session.series.reference, serial.item.file] : jobInputs(session, spec)
    if (
      spec.query !== inputs[0]?.path ||
      spec.target !== inputs[1]?.path ||
      inputs.some((input) => !input)
    )
      throw new Error('请先在当前任务中选定两个 FASTA。')
    spec = downstreamS93.resolve(session, spec)
    if (spec.operation === 'normalize' && spec.raw !== session.files.raw?.path)
      throw new Error('请先选定当前任务的原始比对目录。')
    const remote =
      spec.destination === 'server'
        ? serial?.run.remote || batchRun?.connection || server(spec.serverKey)
        : null
    for (const input of inputs) await verifyInput(input, remote)
    if (remote && inputs.some((file) => file.location !== 'server')) remote.requireTransfer()
    if (remote) spec = { ...spec, outputFormat: 'general' }
    if (remote && spec.operation === 'normalize') throw new Error('构链模块目前只在本机运行。')
    const selected = remote
      ? null
      : spec.operation === 'normalize'
        ? await projections.select(projectionEnginesRoot, spec, linuxProjectionFallback)
        : await registry.select(enginesRoot, spec.engineId || 'bundled')
    const { coreCount } = remote
      ? validateServerJob(spec, remote)
      : await engine.validate(spec, selected)
    const id = randomUUID()
    const cpuKey = remote?.key || 'local'
    const cpus = remote ? spec.serverCpus : spec.cpus
    checkBatchReservation(batchRun, cpuKey, cpus, serial?.run)
    const root = await taskPreferences.reserveDirectory(
      spec.outputDirectory ?? '',
      path.join(parent, 'runs')
    )
    try {
      checkBatchReservation(batchRun, cpuKey, cpus, serial?.run)
    } catch (error) {
      await fs.rmdir(root)
      throw error
    }
    const [query, target] = inputs
    const job = {
      id,
      ...snapshot(spec),
      cpus: [...cpus],
      query,
      target,
      coreCount,
      batchId: batchRun?.batch.id,
      inputGroupId: serial?.run.inputGroup,
      engineName: remote ? 'LIA1.0.0' : selected.name,
      ...(spec.operation === 'normalize'
        ? {
            projectionEngineId: selected.id,
            projectionEngineName: selected.name,
            projectionEngineVersion: selected.version,
          }
        : {}),
      remote: remote ? { key: remote.key, hostname: remote.topology.hostname } : null,
      raw: spec.operation === 'normalize' ? spec.raw : null,
      root,
      output: path.join(root, 'result'),
      log: path.join(root, 'kernel.log'),
      state: 'running',
      started: Date.now(),
    }
    job.progress = { phase: 'preparing' }
    const previouslyLocked = session.locked
    session.jobs.push(job)
    if (serial) Object.assign(serial.item, { jobId: id, state: 'running' })
    session.locked = true
    session.updated = Date.now()
    delete session.launching
    const controller = new AbortController()
    const operation = { controller, cpuKey, cpus }
    running.set(sessionId, operation)
    try {
      await writeHistory()
    } catch (error) {
      running.delete(sessionId)
      session.jobs.pop()
      if (serial) Object.assign(serial.item, { jobId: null, state: 'queued' })
      session.locked = previouslyLocked
      throw error
    }
    push('history-changed', historyData())
    operation.finished = (async () => {
      let remoteLog = ''
      const update = (progress) => {
        job.progress = { ...progress, at: Date.now() }
        push('job-progress', { sessionId, id, ...job.progress })
      }
      try {
        if (remote) {
          const result = await remote.align(
            job,
            inputs,
            controller,
            (data) => {
              remoteLog = (remoteLog + data).slice(-32768)
            },
            batchRun?.inputs.signal,
            update
          )
          Object.assign(job.remote, result)
        } else {
          const result = await runLocal(job, selected, controller, update)
          if (selected.kind === 'ucsc-kent') job.projectionResultState = result.state
        }
        job.state = 'done'
      } catch (error) {
        job.state = controller.signal.aborted ? 'cancelled' : 'failed'
        job.exitCode = error.exitCode ?? null
        job.error = String(error.message)
        if (job.state === 'failed' && !remote) {
          try {
            const file = await fs.open(job.log)
            try {
              const { size } = await file.stat()
              const tail = Buffer.alloc(Math.min(8192, size))
              await file.read(tail, 0, tail.length, size - tail.length)
              job.errorLine = failureSummary(tail.toString('utf8'))
            } finally {
              await file.close()
            }
          } catch {}
        }
      } finally {
        if (remote) {
          await fs
            .writeFile(
              job.log,
              [remote.topology.hostname, job.remote.root || '', remoteLog, job.error || '']
                .filter(Boolean)
                .join('\n')
            )
            .catch((error) => push('app-error', error.message))
        }
        job.duration = (Date.now() - job.started) / 1000
        if (serial)
          Object.assign(serial.item, { state: job.state, error: job.errorLine || job.error })
        session.updated = Date.now()
        running.delete(sessionId)
        await writeHistory()
        push('history-changed', historyData())
      }
    })()
    operation.finished.catch((error) => push('app-error', error.message))
    return id
  } finally {
    delete session.launching
  }
}

function stopSeries(id) {
  const run = serialRuns.get(id)
  if (!run || run.stopping) return
  run.stopping = true
  records.sessions[id].series.state = 'stopping'
  running.get(id)?.controller.abort()
  push('history-changed', historyData())
}

async function runSeries(session, run) {
  const { series } = session,
    { settings } = series
  let interrupted = false
  try {
    while (!run.stopping) {
      const commit = run.commit
      await commit.catch(() => {})
      if (commit !== run.commit) continue
      if (run.stopping) break
      const item = series.items.find((entry) => entry.state === 'queued')
      if (!item) break
      try {
        await startJob(
          session.id,
          { ...settings, query: series.reference.path, target: item.file.path },
          null,
          { run, item }
        )
        await running.get(session.id)?.finished
      } catch (error) {
        if (!item.jobId)
          Object.assign(item, {
            state: run.stopping ? 'cancelled' : 'failed',
            error: error.message,
          })
        await writeHistory()
        push('history-changed', historyData())
      }
    }
  } catch (error) {
    interrupted = true
    throw error
  } finally {
    if (run.stopping) {
      for (const item of series.items) if (item.state === 'queued') item.state = 'cancelled'
    }
    if (interrupted)
      for (const item of series.items) if (item.state === 'queued') item.state = 'interrupted'
    series.state = run.stopping ? 'cancelled' : interrupted ? 'interrupted' : 'done'
    session.updated = Date.now()
    serialRuns.delete(session.id)
    try {
      await writeHistory()
      push('history-changed', historyData())
    } finally {
      if (run.remote && run.staged)
        await run.remote
          .cleanupInputs(run.inputGroup)
          .catch((error) => push('app-error', error.message))
    }
  }
}

async function submitSeries(id, spec) {
  const session = records.sessions[id]
  if (
    !session ||
    serialSubmissions.has(id) ||
    (!serialRuns.has(id) && (session.launching || running.has(id)))
  )
    throw new Error('当前任务正在准备，请稍候。')
  if (spec.operation !== 'align') throw new Error('串行任务用于序列比对。')
  serialSubmissions.add(id)
  try {
    const prior = session.series
    const reference = prior?.reference || session.files.query
    const attached = sessionAttachments(session)
    const multi = attached.length > 2
    if (!reference || (!prior && multi && !session.reference))
      throw new Error('请从已添加的文件中选定一个固定参考。')
    const sent = new Set((prior?.items || []).map((item) => inputKey(item.file)))
    const targets =
      !prior && !multi
        ? [session.files.target].filter(Boolean)
        : attached.filter(
            (file) => inputKey(file) !== inputKey(reference) && !sent.has(inputKey(file))
          )
    const items = targets.map((file) => ({ file, state: 'queued', jobId: null }))
    if (!items.length) throw new Error('请添加要继续比对的目标 FASTA。')
    const settings = prior?.settings || snapshot(spec)
    const remote = settings.destination === 'server' ? server(settings.serverKey) : null
    const cpus = remote ? settings.serverCpus : settings.cpus
    const cpuKey = remote?.key || 'local'
    if (remote) validateServerJob(settings, remote)
    else
      await engine.validate(
        { ...settings, query: reference.path, target: items[0].file.path },
        await registry.select(enginesRoot, settings.engineId)
      )
    const hasLocal =
      reference.location !== 'server' || items.some((item) => item.file.location !== 'server')
    if (remote && hasLocal) remote.requireTransfer()
    await verifyInput(reference, remote)
    for (const item of items) await verifyInput(item.file, remote)
    const active = serialRuns.get(id)
    checkBatchReservation(null, cpuKey, cpus, active)
    if (!active && isOccupied(cpuKey, cpus))
      throw new Error('所选 CPU 正在使用，请等待当前运行结束。')
    const run = active || { remote, cpus, cpuKey, inputGroup: randomUUID(), stopping: false }
    const series = prior || { reference, settings, state: 'running', items: [] }
    const previousState = series.state
    const previous = {
      updated: session.updated,
      settings: session.settings,
      locked: session.locked,
      reference: session.reference,
    }
    Object.assign(session, {
      series,
      reference: inputKey(reference),
      settings: { ...settings },
      locked: true,
      updated: Date.now(),
    })
    series.state = 'running'
    series.items.push(...items)
    if (!active) serialRuns.set(id, run)
    run.staged ||= hasLocal
    run.commit = writeHistory()
    if (!active)
      run.finished = run.commit
        .then(
          () => runSeries(session, run),
          () => {}
        )
        .catch((error) => push('app-error', error.message))
    try {
      await run.commit
    } catch (error) {
      series.items.splice(-items.length)
      series.state = previousState
      Object.assign(session, previous)
      if (!prior) delete session.series
      if (!active) serialRuns.delete(id)
      throw error
    }
    push('history-changed', historyData())
  } finally {
    serialSubmissions.delete(id)
  }
}

function restorePairSeries(session) {
  if (session.batchId || session.series) return
  const jobs = session.jobs.filter((job) => job.operation === 'align')
  const first = jobs[0]
  if (!first) return
  const settings = snapshot({
    ...first,
    destination: first.remote ? 'server' : first.destination,
    serverKey: first.remote?.key || first.serverKey,
    serverCpus: first.serverCpus?.length ? first.serverCpus : first.remote ? first.cpus : [],
  })
  session.series = {
    reference: first.query,
    settings,
    state: 'done',
    items: jobs.map((job) => ({
      file: job.target,
      state: job.state,
      jobId: job.id,
      error: job.errorLine || job.error,
    })),
  }
  applyAttachments(
    session,
    [first.query, ...jobs.map((job) => job.target), ...sessionAttachments(session)],
    inputKey(first.query)
  )
  if (session.settings?.operation !== 'normalize') session.settings = { ...settings }
}

async function showTracked(file, input = null, annotation = null) {
  const info = await fileInfo(file)
  const stat = await fs.stat(file)
  const fingerprint = [file, stat.size, stat.mtimeMs, input]
  if (annotation) fingerprint.push('gff-model-v3', stat.ctimeMs, annotation)
  const id = createHash('sha256').update(JSON.stringify(fingerprint)).digest('hex')
  if (!tracks.has(id))
    tracks.set(id, {
      file,
      input,
      annotation,
      size: info.size,
      title: info.name,
      db: path.join(parent, 'track-cache', id + '.sqlite'),
    })
  const source = tracks.get(id)
  if (!source.index) {
    source.index = trackRequest('index', source).catch((error) => {
      delete source.index
      throw error
    })
  }
  const meta = await source.index
  return { id, title: source.title, ...meta }
}

function trackRequest(action, source, region) {
  if (action === 'region' || action === 'family')
    return (region?.mode === 'peaks' ? codingTrackReader : trackReader).request(
      action,
      source,
      region
    )
  return new Promise((resolve, reject) => {
    const worker = new Worker(path.join(__dirname, 'track-worker.cjs'), {
      workerData: {
        action,
        file: source.file,
        input: source.input,
        annotation: source.annotation,
        db: source.db,
        region,
      },
    })
    worker.once('message', (data) => (data.error ? reject(new Error(data.error)) : resolve(data)))
    worker.once('error', reject)
    worker.once('exit', (code) => {
      if (code !== 0) reject(new Error('轨道读取失败'))
    })
  })
}

function comparisonWorker(action, entry, region, progress) {
  const worker = new Worker(path.join(__dirname, 'comparison-worker.cjs'), {
    workerData: {
      action,
      source: entry.source,
      database: entry.database,
      temp: entry.temp,
      region,
    },
  })
  const result = new Promise((resolve, reject) => {
    worker.on('message', (data) => {
      if (data.progress) progress?.(data.progress)
      else if (data.error) reject(new Error(data.error))
      else resolve(data.value)
    })
    worker.once('error', reject)
    worker.once('exit', (code) => {
      if (code !== 0) reject(new Error('索引操作已取消或中断'))
    })
  })
  return { worker, result }
}

async function fingerprint(file) {
  if (!file) return null
  const s = await fs.stat(file, { bigint: true })
  return [file, String(s.size), String(s.mtimeNs), String(s.ino)]
}

async function assemblySide(file, key) {
  if (!file || !key) return null
  const candidate = path.join(path.dirname(file), key + '.chrom.sizes')
  try {
    await fs.access(candidate)
    return candidate
  } catch {
    return null
  }
}

async function prepareComparison(request) {
  if (typeof request.token !== 'string' || !request.token || request.token.length > 128)
    throw new Error('无效载入请求')
  const task = { cancelled: false, controller: new AbortController() }
  imports.set(request.token, task)
  try {
    let source
    if (request.jobId) {
      const job = findJob(request.jobId)
      if (job.state !== 'done') throw new Error('这次任务还没有可加载的结果')
      if (job.remote && !job.remote.assemblies) {
        push('comparison-progress', { token: request.token, phase: 'transfer' })
        await syncJob(job, task.controller)
        push('comparison-progress', { token: request.token, phase: 'start' })
      }
      const session = Object.values(records.sessions).find((s) =>
        s.jobs.some((item) => item.id === job.id)
      )
      source = {
        ...jobResults.comparisonOutput(job),
        query: job.remote?.assemblies?.[0] || job.query.path,
        target: job.remote?.assemblies?.[1] || job.target.path,
        title: session?.title || job.query.name + ' × ' + job.target.name,
        titleNumber: session?.titleNumber ?? null,
        queryName: job.query.name,
        targetName: job.target.name,
        mode: job.operation === 'normalize' ? job.projection : job.tier,
      }
      source.run = {
        sessionId: session?.id,
        jobId: job.id,
        batchId: session?.batchId,
        engine: job.engineName || 'LIA1.0.0',
        kernel: job.engineId === 'bundled' ? (job.engineName ?? null) : null,
        tier: job.operation === 'align' ? job.tier : null,
        load: job.operation === 'align' ? job.load : null,
        projection: job.operation === 'normalize' ? job.projection : null,
        cores: job.coreCount ?? null,
        threads: job.cpus.length,
        cpuIds: job.cpus,
        duration: job.duration,
        started: job.started,
        files: [job.query, job.target].map((file, i) => {
          const modified = session?.files?.[i ? 'target' : 'query']?.modified
          return {
            ...file,
            modified:
              file.location === 'server' && /^\d+$/.test(modified)
                ? Math.trunc(Number(modified) / 1e6)
                : (modified ?? null),
          }
        }),
      }
    } else {
      const file = request.file
      const raw = request.raw === true
      if (!selectedTracks.has(file)) throw new Error('请先从本地选择比对文件')
      for (const p of [request.query, request.target])
        if (p && !savedInputs.has(p)) throw new Error('无效组装输入')
      const keys = path.basename(file).split('.')
      if (raw && !selectedRawComparisons.has(file))
        throw new Error('请从本地选择 LIA1.0.0 原始比对目录')
      if (!raw && selectedRawComparisons.has(file)) throw new Error('请用原始目录选项打开该结果')
      const companion = !raw && /\.(chain|maf|paf)(?:\.gz)?$/i.test(file) && keys.length >= 3
      const assemblyLabel = (input, fallback) =>
        input
          ? path.basename(input).replace(/\.(?:chrom\.sizes|sizes|fai|fasta|fna|fa)(?:\.gz)?$/i, '')
          : fallback
      source = {
        file,
        kind: raw ? 'raw' : 'external',
        title: path.basename(file),
        query: request.query || (companion && (await assemblySide(file, keys[0]))) || null,
        target: request.target || (companion && (await assemblySide(file, keys[1]))) || null,
        queryName: assemblyLabel(request.query, companion ? keys[0] : null),
        targetName: assemblyLabel(request.target, companion ? keys[1] : null),
      }
    }
    const fingerprintPaths = [
      source.query,
      source.target,
      source.kind === 'raw' ? path.join(source.file, 'pairs.tsv') : source.file,
      source.report,
    ]
    if (source.kind === 'raw') {
      const names = (await fs.readdir(source.file, { withFileTypes: true }))
        .filter((e) => e.isFile() && /\.general$/i.test(e.name))
        .map((e) => e.name)
        .sort()
      for (const name of names) fingerprintPaths.push(path.join(source.file, name))
    }
    const readFingerprint = async () => {
      const hash = createHash('sha256').update(JSON.stringify(['comparison-v4', source.kind]))
      for (const p of fingerprintPaths) {
        if (task.cancelled) throw new Error('索引已取消')
        hash.update(JSON.stringify(await fingerprint(p)))
      }
      return hash.digest('hex')
    }
    const id = await readFingerprint()
    const entry = {
      source,
      database: path.join(parent, 'track-cache', id + '.comparison.sqlite'),
      temp: path.join(parent, 'track-cache', id + '-' + randomUUID() + '.building'),
    }
    if (task.cancelled) throw new Error('索引已取消')
    if ([...imports.values()].some((other) => other !== task && other.id === id))
      throw new Error('同一个数据集正在建立索引')
    task.id = id
    const cached = await fs.access(entry.database).then(
      () => true,
      () => false
    )
    if (task.cancelled) throw new Error('索引已取消')
    const pending = comparisonWorker('index', entry, null, (progress) =>
      push('comparison-progress', { token: request.token, ...progress })
    )
    task.worker = pending.worker
    let metadata
    try {
      metadata = await pending.result
    } finally {
      await Promise.all(
        [entry.temp, entry.temp + '-journal'].map((p) => fs.rm(p, { force: true }).catch(() => {}))
      )
    }
    if (task.cancelled) throw new Error('索引已取消')
    if ((await readFingerprint()) !== id) {
      if (!cached) await fs.rm(entry.database, { force: true })
      throw new Error('索引期间输入文件发生变化，请重新导入。')
    }
    comparisons.set(id, entry)
    const summary = await provenance(source)
    return {
      id,
      ...metadata,
      title: source.title,
      titleNumber: source.titleNumber ?? null,
      kind: source.kind,
      mode: source.mode,
      run: source.run,
      summary,
      complete: [Boolean(source.query), Boolean(source.target)],
      queryName: source.queryName,
      targetName: source.targetName,
    }
  } finally {
    imports.delete(request.token)
  }
}

async function listEngines() {
  return (await registry.available(enginesRoot)).map(({ id, name, error, auto }) => ({
    id,
    name,
    error,
    auto,
  }))
}

function rememberRemote(remote, file) {
  const entry = { ...file, serverKey: remote.key }
  remoteFiles.set(remote.key + entry.path, entry)
  return entry
}

async function syncJob(job, controller = new AbortController()) {
  const id = job.id
  if (job.state !== 'done' || !job.remote?.root) throw new Error('这次任务还没有可下载的结果。')
  if (job.remote.assemblies) return true
  if (transfers.has(id)) throw new Error('结果正在同步。')
  const remote = server(job.remote.key)
  transfers.set(id, controller)
  try {
    job.remote.assemblies = await remote.sync(job, controller.signal)
    await writeHistory()
    push('history-changed', historyData())
    return true
  } finally {
    transfers.delete(id)
  }
}

async function prepareBatch(request) {
  const scan = scans.get(request?.scanId)
  if (!scan || !Array.isArray(request.files) || !['1vn', 'nvn'].includes(request.mode))
    throw new Error('请先扫描 FASTA 目录。')
  const spec = {
    ...taskPreferences.output(taskPreferences.read(records.taskPreferences)),
    ...request.settings,
    operation: 'align',
    projection: 'one-to-one',
  }
  const remote = spec.destination === 'server' ? server(spec.serverKey) : null
  const files = request.files.map((file) => scan.files.get(file))
  if (files.includes(undefined) || new Set(files).size !== files.length)
    throw new Error('序列列表已变化，请重新扫描。')
  if (request.mode === '1vn') {
    const key = request.reference
    let reference = scan.files.get(key) || (remote && remoteFiles.get(remote.key + key))
    if (!reference && allowedInputs.get('query')?.has(key)) {
      if (!(await fastaHeader(key))) throw new Error('查询参考不是有效的 FASTA。')
      reference = await fileInfo(key)
    }
    if (!reference) throw new Error('请选择查询参考 FASTA。')
    const self = files.findIndex(
      (file) => file.path === reference.path && file.location === reference.location
    )
    if (self >= 0) files.splice(self, 1)
    files.unshift({ ...reference, label: reference.label || reference.name })
  }
  const total = pairCount(files.length, request.mode)
  if (!Number.isSafeInteger(total) || total < 1) throw new Error('请选择可组成比对的 FASTA。')
  if (scan.serverKey && remote?.key !== scan.serverKey)
    throw new Error('请选择存放这些 FASTA 的服务器执行。')
  if (files.some((file) => file.location === 'server' && file.serverKey !== remote?.key))
    throw new Error('请选择存放这些 FASTA 的服务器执行。')
  if (remote && files.some((file) => file.location !== 'server')) remote.requireTransfer()
  if (remote && (!remote.topology.engineReady || !remote.topology.writable))
    throw new Error('请检查服务器比对器和工作目录。')
  if (!remote) await registry.select(enginesRoot, spec.engineId || 'bundled')
  const defaults = jobParameters(request.defaults, !remote)
  const order = permutation(request.order, total)
  const overrides = {}
  for (const [key, value] of Object.entries(request.parameters || {})) {
    if (!/^\d+$/.test(key) || Number(key) >= total)
      throw new Error('配对参数已失效，请重新生成队列。')
    overrides[key] = jobParameters(value, !remote)
  }
  const settings = snapshot({ ...spec, tier: defaults.tier, load: defaults.load })
  const topology = remote ? remote.topology : await engine.topology()
  const pool = cpuPool(topology, remote ? settings.serverCpus : settings.cpus)
  const plan = { mode: request.mode, files, settings, order, defaults, overrides }
  const schedule = calculate(plan, pool, request.concurrency, request.strategy)
  const groups = new Set(topology.cores.map((core) => core.group))
  const chosen = new Set(pool.flatMap((core) => core.ids))
  const localIds =
    groups.size === 1
      ? topology.cores.flatMap((core) =>
          core.threads.filter((thread) => chosen.has(thread.id)).map((thread) => thread.logical)
        )
      : []
  return { label: scan.root, plan, schedule, pool, connection: remote, localIds }
}

function cpuUsage(before, after, ids) {
  let total = 0,
    idle = 0
  for (const i of ids) {
    const a = before[i]?.times,
      b = after[i]?.times
    if (!a || !b) continue
    for (const key of Object.keys(b)) total += b[key] - a[key]
    idle += b.idle - a.idle
  }
  return total > 0 ? Math.max(0, Math.min(100, Math.round((1 - idle / total) * 100))) : null
}

async function monitorBatch(id) {
  const run = batches.active
  if (!run || run.batch.id !== id) return null
  let sample
  if (run.connection) {
    const cpus = run.pool.flatMap((core) => core.ids)
    sample = await run.connection.invoke('usage', [cpus.join(',')], { timeout: 12000 })
  } else {
    const before = os.cpus()
    await new Promise((resolve) => setTimeout(resolve, 420))
    const after = os.cpus()
    sample = {
      cpu: cpuUsage(
        before,
        after,
        after.map((_, i) => i)
      ),
      poolCpu: cpuUsage(before, after, run.localIds),
      memoryTotal: os.totalmem(),
      memoryUsed: os.totalmem() - os.freemem(),
    }
  }
  return { ...sample, at: Date.now(), allocated: run.used.size }
}

function utilitiesRoutes() {
  route('server-defaults', async () => {
    const saved = await savedProfile(app.getPath('home'))
    return saved ? publicProfile(saved) : null
  })
  route('server-connect', async (request) => {
    if (connecting || connection) throw new Error('请先断开或等待当前连接。')
    connecting = true
    try {
      connection = await RemoteConnection.open(
        request,
        await savedProfile(app.getPath('home')),
        records.serverEngines
      )
      return connection.descriptor()
    } finally {
      connecting = false
    }
  })
  route('server-refresh', () => server().refresh())
  route('server-install-engine', async () => {
    const remote = server()
    if (
      batches.active?.connection ||
      [...running.values(), ...serialRuns.values()].some((item) => item.cpuKey === remote.key) ||
      transfers.has('lia-engine-install')
    )
      throw new Error('请等待服务器比对结束后再切换内核。')
    const controller = new AbortController()
    transfers.set('lia-engine-install', controller)
    try {
      const file = require('./linux-engine.cjs').bundle
      const installed = await remote.installKernel(file, controller.signal)
      records.serverEngines ??= {}
      records.serverEngines[remote.key] = { ...installed, root: remote.profile.root }
      await writeHistory()
      return remote.descriptor()
    } finally {
      transfers.delete('lia-engine-install')
    }
  })
  route('server-disconnect', () => {
    if (
      transfers.size ||
      terminals.size ||
      batches.active?.connection ||
      [...running.values(), ...serialRuns.values()].some((item) => item.cpuKey !== 'local')
    )
      throw new Error('请等待服务器任务、命令或传输结束后再断开。')
    connection = null
    return true
  })
  route('server-list', async (directory) => {
    const remote = server()
    const root = remotePath(directory)
    const entries = await remote.invoke('list', [root], { timeout: 35000 })
    return {
      directory: root,
      entries: entries.map((entry) => (entry.directory ? entry : rememberRemote(remote, entry))),
    }
  })
  route('server-command', async (token, command) => {
    if (
      terminals.size ||
      typeof token !== 'string' ||
      !/^[a-f0-9-]{36}$/i.test(token) ||
      typeof command !== 'string' ||
      !command.trim() ||
      command.length > 12000 ||
      command.includes('\0')
    )
      throw new Error('请输入有效的 SSH 命令，或等待正在运行的命令。')
    const remote = server()
    const controller = new AbortController()
    terminals.set(token, controller)
    try {
      const { code } = await remote.terminal(command, {
        signal: controller.signal,
        limit: 8192,
        onOutput: (channel, text) => {
          if (text) push('server-command-output', { token, channel, text })
        },
      })
      return { code }
    } finally {
      terminals.delete(token)
    }
  })
  route('server-command-stop', (token) => terminals.get(token)?.abort())
  route('server-upload', async (directory) => {
    const remote = server()
    const root = remotePath(directory)
    remote.requireTransfer()
    const picked = await dialog.showOpenDialog(window, {
      title: translate('desktop.chooseAFileToUploadToThe'),
      properties: ['openFile'],
    })
    if (picked.canceled) return null
    if (remote !== connection) throw new Error('服务器连接已变化。')
    const file = picked.filePaths[0]
    const destination = path.posix.join(root, path.basename(file))
    const controller = new AbortController()
    transfers.set(destination, controller)
    try {
      await remote.upload(file, destination, { signal: controller.signal })
      return destination
    } finally {
      transfers.delete(destination)
    }
  })
  route('server-download', async (source) => {
    const remote = server()
    const file = remoteFiles.get(remote.key + remotePath(source))
    if (!file) throw new Error('请先在服务器文件列表中选中文件。')
    remote.requireTransfer()
    const picked = await dialog.showSaveDialog(window, {
      title: translate('desktop.saveServerFile'),
      defaultPath: file.name,
    })
    if (picked.canceled) return null
    if (remote !== connection) throw new Error('服务器连接已变化。')
    const controller = new AbortController()
    const temp = picked.filePath + '.' + randomUUID() + '.tmp'
    transfers.set(temp, controller)
    try {
      await remote.transfer('get', file.path, temp, { signal: controller.signal })
      await fs.rename(temp, picked.filePath)
      const result = await fileInfo(picked.filePath)
      if (/\.(gff3?|gtf)(?:\.gz)?$/i.test(result.name)) selectedGff.add(result.path)
      return result
    } finally {
      transfers.delete(temp)
      await fs.rm(temp, { force: true }).catch(() => {})
    }
  })
  route('scan-fasta', async (where, directory, fromSession) => {
    let root, result, remote
    const source = records.sessions[fromSession]?.files
    const file = source?.query || source?.target
    if (fromSession && (!file || (file.location || 'local') !== where))
      throw new Error('此任务的 FASTA 已变化。')
    if (where === 'server') {
      remote = server(file?.serverKey)
      root = remotePath(file ? path.posix.dirname(file.path) : directory)
      result = await remote.invoke('scan', [root])
      result.files = result.files.map((file) => rememberRemote(remote, file))
    } else {
      if (file) root = path.dirname(file.path)
      else if (directory && (await fs.stat(directory).catch(() => null))?.isDirectory())
        root = path.resolve(directory)
      else {
        const picked = await dialog.showOpenDialog(window, {
          title: translate('desktop.chooseADirectoryContainingFastaFiles'),
          properties: ['openDirectory'],
        })
        if (picked.canceled) return null
        root = picked.filePaths[0]
      }
      result = await scanFasta(root)
    }
    const id = randomUUID()
    scans.set(id, {
      root,
      serverKey: remote?.key,
      files: new Map(result.files.map((file) => [file.path, file])),
    })
    if (scans.size > 12) scans.delete(scans.keys().next().value)
    return { id, root, ...result }
  })
  route('batch-list', () => batches.list())
  route('batch-page', (id, offset) => batches.page(id, offset))
  route('batch-plan', async (request) => {
    const { schedule } = await prepareBatch(request)
    const { pending, ...preview } = schedule
    return preview
  })
  route('batch-start', async (request) => {
    const prepared = await prepareBatch(request)
    if (prepared.connection && transfers.has('lia-engine-install'))
      throw new Error('服务器内核正在安装。')
    if (
      isOccupied(
        prepared.connection?.key || 'local',
        prepared.pool.flatMap((core) => core.siblings)
      )
    )
      throw new Error('所选核心与运行中的任务重叠。')
    return batches.start(prepared)
  })
  route('batch-monitor', monitorBatch)
  route('batch-control', (id, action) => batches.control(id, action))
  route('choose-gff', async () => {
    const picked = await dialog.showOpenDialog(window, {
      title: translate('desktop.chooseGffGtfAnnotations'),
      properties: ['openFile'],
      filters: [{ name: 'GFF / GTF', extensions: ['gff', 'gff3', 'gtf', 'gz'] }],
    })
    if (picked.canceled) return null
    const file = await fileInfo(picked.filePaths[0])
    selectedGff.add(file.path)
    return file
  })
  const annotationMenus = new Map()
  route('gff-metadata', async (file) => {
    if (!selectedGff.has(file)) throw new Error('请先打开注释文件。')
    const stat = await fs.stat(file)
    const key = JSON.stringify([file, stat.size, stat.mtimeMs, stat.ctimeMs])
    if (!annotationMenus.has(key)) {
      const result = trackRequest('metadata', { file }).catch((error) => {
        annotationMenus.delete(key)
        throw error
      })
      annotationMenus.set(key, result)
      if (annotationMenus.size > 8) annotationMenus.delete(annotationMenus.keys().next().value)
    }
    return annotationMenus.get(key)
  })
  function annotationOptions(file, feature, range) {
    if (
      !selectedGff.has(file) ||
      typeof feature !== 'string' ||
      /[\r\n\t]/.test(feature) ||
      feature.length > 120
    )
      throw new Error('请选择注释文件和有效的要素类型。')
    return { feature: feature.trim(), region: gffRegion(range) }
  }
  route('index-annotation', (file, feature, range) => {
    const annotation = annotationOptions(file, feature, range)
    if (annotation.region) annotation.region.rebase = false
    return showTracked(file, null, annotation)
  })
  route('convert-gff', async (file, feature, range) => {
    const options = annotationOptions(file, feature, range)
    const choice = await dialog.showSaveDialog(window, {
      title: translate('desktop.saveBed'),
      defaultPath: path.basename(file).replace(/\.(gff3?|gtf)(?:\.gz)?$/i, '') + '.bed',
      filters: [{ name: 'BED', extensions: ['bed'] }],
    })
    if (choice.canceled) return null
    if (!/\.bed$/i.test(choice.filePath)) throw new Error('请使用 .bed 文件扩展名。')
    const result = await gffToBed(file, choice.filePath, options.feature, options.region)
    selectedTracks.add(result.path)
    return result
  })
  route('reveal-bed', (file) => {
    if (!selectedTracks.has(file)) throw new Error('找不到此 BED 文件。')
    shell.showItemInFolder(file)
  })
  route('sync-job', (id) => syncJob(findJob(id)))
  route('cancel-transfer', (id) => transfers.get(id)?.abort())
}

function fastaEntry(id) {
  const entry = fastaEntries.get(id)
  if (!entry) throw new Error('请先打开 FASTA。')
  return entry
}

async function pickFasta(input) {
  let file
  if (input?.job && ['query', 'target'].includes(input.side)) {
    const job = findJob(input.job)
    if (job[input.side].location === 'server') throw new Error('请选择或下载该组装的本机 FASTA。')
    file = job[input.side].path
  } else if (input?.comparison && ['query', 'target'].includes(input.side)) {
    file = comparisons.get(input.comparison)?.source[input.side]
    if (!file || !fasta.suffix.test(file))
      throw new Error('此结果未关联本机 FASTA，可在单组装浏览器手动打开。')
  } else if (input?.session && ['query', 'target'].includes(input.side)) {
    const selected = records.sessions[input.session]?.files[input.side]
    if (!selected || selected.location === 'server') throw new Error('请选择本机 FASTA。')
    file = selected.path
  } else if (input?.path && [...allowedInputs.values()].some((set) => set.has(input.path)))
    file = input.path
  else {
    const picked = await dialog.showOpenDialog(window, {
      title: translate('ui.chooseFasta'),
      properties: ['openFile'],
      filters: [{ name: 'FASTA', extensions: ['fa', 'fna', 'fasta', 'fas', 'fsa', 'gz'] }],
    })
    if (picked.canceled) return null
    file = picked.filePaths[0]
  }
  const info = await fileInfo(file)
  for (const entry of fastaEntries.values()) {
    if (
      entry.file.path === file &&
      entry.file.size === info.size &&
      entry.file.modified === info.modified
    )
      return { id: entry.id, ...entry.file }
  }
  const id = randomUUID()
  fastaEntries.set(id, { id, file: info })
  return { id, ...info }
}

function scanFastaWorker(file, bed, signal) {
  signal.throwIfAborted()
  return new Promise((resolve, reject) => {
    const worker = new Worker(path.join(__dirname, 'fasta-stats-worker.cjs'), {
      workerData: { file, bed },
    })
    const cancel = () => worker.postMessage('abort')
    signal.addEventListener('abort', cancel, { once: true })
    worker.once('message', ({ value, error, name }) => {
      if (error !== undefined) reject(Object.assign(new Error(error), { name }))
      else resolve(value)
    })
    worker.once('error', reject)
    worker.once('exit', (code) => {
      signal.removeEventListener('abort', cancel)
      reject(new Error('FASTA 统计已取消或中断 · ' + code))
    })
  })
}

async function fastaStats(id) {
  const entry = fastaEntry(id)
  if (entry.stats) return entry.stats
  if (fastaOperations.has(id)) throw new Error('FASTA 正在统计。')
  const controller = new AbortController()
  fastaOperations.set(id, controller)
  let bedTemp, cacheTemp
  try {
    const file = entry.file.path,
      stamp = JSON.stringify(await fingerprint(file))
    const key = createHash('sha256')
      .update('fasta-stats-v1\0' + stamp)
      .digest('hex')
    const base = path.join(parent, 'track-cache', key + '.fasta-stats')
    const bed = base + '.bed',
      cache = base + '.json'
    let stats
    try {
      const saved = JSON.parse(await fs.readFile(cache, 'utf8'))
      if (saved.stamp === stamp && saved.stats?.records?.length && saved.stats.totals) {
        if (saved.stats.totals.gaps && (await fs.stat(bed)).size === 0)
          throw new Error('Incomplete cache')
        stats = saved.stats
      }
    } catch {
      /* A cache miss is safe, including an interrupted first build. */
    }
    controller.signal.throwIfAborted()
    if (!stats) {
      if (!(await fastaHeader(file))) throw new Error('文件没有有效的 FASTA 标题。')
      bedTemp = base + '.' + id + '.bed.tmp'
      cacheTemp = base + '.' + id + '.json.tmp'
      stats = await scanFastaWorker(file, bedTemp, controller.signal)
      controller.signal.throwIfAborted()
      if (stamp !== JSON.stringify(await fingerprint(file)))
        throw new Error('FASTA 文件在统计期间发生变化，请重新打开。')
      try {
        if (stats.totals.gaps) await fs.rename(bedTemp, bed)
        await fs.writeFile(cacheTemp, JSON.stringify({ stamp, stats }), { flag: 'wx' })
        await fs.rename(cacheTemp, cache)
      } catch (error) {
        // Still offer the result if metadata persistence fails after a successful scan.
        if (
          stats.totals.gaps &&
          !(await fs.access(bed).then(
            () => true,
            () => false
          ))
        )
          throw error
      }
    }
    if (stats.totals.gaps) selectedTracks.add(bed)
    entry.stats = {
      ...stats,
      file: { id, ...entry.file },
      gapBed: stats.totals.gaps ? { path: bed, name: 'N 区段' } : null,
    }
    return entry.stats
  } finally {
    for (const file of [bedTemp, cacheTemp])
      if (file) await fs.rm(file, { force: true }).catch(() => {})
    fastaOperations.delete(id)
  }
}

function fastaRoutes() {
  route('fasta-pick', pickFasta)
  route('fasta-stats', fastaStats)
  route('fasta-preview', async (id) => {
    const entry = fastaEntry(id)
    if (entry.stats) return null
    const records = await fasta.readFastaIndex(entry.file.path)
    if (!records) return null
    entry.preview = records
    return {
      file: { id, ...entry.file },
      preview: true,
      records: records.map(({ name, length }) => ({ name, length })),
    }
  })
  route('fasta-cancel', (id) => fastaOperations.get(id)?.abort())
  route('fasta-export', async (id, kind) => {
    const entry = fastaEntry(id)
    if (!entry.stats || !['n', 'stats'].includes(kind)) throw new Error('请先完成统计。')
    const n = kind === 'n'
    if (n && !entry.stats.gapBed) throw new Error('此 FASTA 没有 N 区段。')
    const extension = n ? 'bed' : 'tsv'
    const result = await dialog.showSaveDialog(window, {
      title: translate('desktop.exportFastaStatistics'),
      defaultPath:
        entry.file.name.replace(fasta.suffix, '') + (n ? '.N-gaps.' : '.statistics.') + extension,
      filters: [{ name: extension.toUpperCase(), extensions: [extension] }],
    })
    if (result.canceled) return false
    if (path.resolve(result.filePath).toLowerCase() === path.resolve(entry.file.path).toLowerCase())
      throw new Error('请为统计结果使用不同的文件名。')
    if (n) await fs.copyFile(entry.stats.gapBed.path, result.filePath)
    else {
      const rows = entry.stats.records.map((row) =>
        [
          row.name,
          row.length,
          row.counts.A,
          row.counts.C,
          row.counts.G,
          row.counts.T,
          row.counts.U,
          row.counts.N,
          row.counts.other,
          row.gc == null ? '' : row.gc,
          row.gaps,
        ].join('\t')
      )
      await fs.writeFile(
        result.filePath,
        'sequence\tlength\tA\tC\tG\tT\tU\tN\tother\tGC_fraction\tN_runs\n' + rows.join('\n') + '\n',
        'utf8'
      )
    }
    return true
  })
  route('fasta-transform', async (id, options) => {
    const entry = fastaEntry(id)
    if (!['complement', 'reverse', 'revcomp', 'uppercase', 'extract'].includes(options?.operation))
      throw new Error('未知 FASTA 操作。')
    if (options.operation === 'extract') {
      const record = entry.stats?.records.find((item) => item.name === options.name)
      if (
        !record ||
        !Number.isSafeInteger(options.start) ||
        !Number.isSafeInteger(options.end) ||
        options.start < 0 ||
        options.end <= options.start ||
        options.end > record.length
      )
        throw new Error('请选择有效的提取区间。')
    }
    if (fastaOperations.has(id)) throw new Error('请等待当前 FASTA 操作完成。')
    const picked = await dialog.showSaveDialog(window, {
      title: translate('desktop.saveFasta'),
      defaultPath: entry.file.name.replace(fasta.suffix, '') + '.' + options.operation + '.fa',
      filters: [{ name: 'FASTA', extensions: ['fa', 'fasta', 'fna'] }],
    })
    if (picked.canceled) return null
    if (!/\.(?:fa|fasta|fna)$/i.test(picked.filePath))
      throw new Error('请选择 .fa、.fasta 或 .fna 文件名。')
    const controller = new AbortController()
    fastaOperations.set(id, controller)
    try {
      const result = await fasta.transform(
        entry.file.path,
        picked.filePath,
        options,
        controller.signal
      )
      for (const side of ['query', 'target']) {
        if (!allowedInputs.has(side)) allowedInputs.set(side, new Set())
        allowedInputs.get(side).add(picked.filePath)
      }
      return { ...(await fileInfo(picked.filePath)), ...result }
    } finally {
      fastaOperations.delete(id)
    }
  })
  route('fasta-window', async (id, region) => {
    const entry = fastaEntry(id)
    const { name, start, end } = region || {}
    const record = (entry.stats?.records || entry.preview)?.find((item) => item.name === name)
    if (
      !record ||
      !Number.isSafeInteger(start) ||
      !Number.isSafeInteger(end) ||
      start < 0 ||
      end <= start ||
      end > record.length ||
      end - start > 2000
    )
      throw new Error('请缩小到不超过 2,000 bp 的有效区间。')
    return fasta.windowSequence(entry.file.path, name, start, end)
  })
}

function routes() {
  ipcMain.on('locale-packs', (event) => {
    event.returnValue =
      event.sender === window?.webContents && event.senderFrame === window.webContents.mainFrame
        ? localePacks.map(({ code, name, messages }) => ({ code, name, messages }))
        : []
  })
  route('bootstrap', async () => ({
    ...historyData(),
    engines: await listEngines(),
    projectionEngines: await projections.available(projectionEnginesRoot, linuxProjectionFallback),
    taskPreferences: taskPreferences.read(records.taskPreferences),
    outputFallback: path.join(parent, 'runs'),
    compactWindowControls: process.platform === 'win32',
    maximized: window.isMaximized(),
  }))
  route('task-preferences-save', async (value) => {
    const next = taskPreferences.read(value)
    const checked = await taskPreferences.checkedDirectory(
      next.outputDirectory,
      path.join(parent, 'runs')
    )
    if (next.outputDirectory) next.outputDirectory = checked
    const previous = records.taskPreferences
    records.taskPreferences = next
    try {
      await writeHistory()
    } catch (error) {
      if (records.taskPreferences === next) records.taskPreferences = previous
      throw error
    }
    return next
  })
  route('output-directory-pick', async (value) => {
    const picked = await dialog.showOpenDialog(window, {
      title: translate('settings.outputDirectory'),
      defaultPath:
        typeof value === 'string' && path.isAbsolute(value) ? value : app.getPath('documents'),
      properties: ['openDirectory', 'createDirectory'],
    })
    if (picked.canceled) return null
    return taskPreferences.checkedDirectory(picked.filePaths[0], path.join(parent, 'runs'))
  })
  route('task-output-validate', (value) =>
    taskPreferences.checkedDirectory(value, path.join(parent, 'runs'))
  )
  route('set-interface-language', async (language) => {
    if (!languages.includes(language)) throw new Error('无法保存界面语言。')
    const previous = records.language
    records.language = language
    try {
      await writeHistory()
    } catch (error) {
      records.language = previous
      throw error
    }
    setLanguage(language)
  })
  route('window-action', (action) => {
    if (action === 'minimize') window.minimize()
    else if (action === 'maximize') {
      if (window.isMaximized()) window.unmaximize()
      else window.maximize()
    } else if (action === 'close') setImmediate(() => window.close())
    else throw new Error('无效的窗口操作')
  })
  route('topology', engine.topology)
  utilitiesRoutes()
  fastaRoutes()
  route('import-engine', async () => {
    const choice = await dialog.showOpenDialog(window, {
      title: translate('desktop.chooseAnAlignerDirectoryContainingLiaEngine'),
      properties: ['openDirectory'],
    })
    if (choice.canceled) return null
    const id = await registry.add(choice.filePaths[0], enginesRoot)
    return { id, engines: await listEngines() }
  })
  route('import-projection-engine', async () => {
    const choice = await dialog.showOpenDialog(window, {
      title: 'lia-projection.json',
      properties: ['openDirectory'],
    })
    if (choice.canceled) return null
    const id = await projections.add(choice.filePaths[0], projectionEnginesRoot)
    return {
      id,
      projectionEngines: await projections.available(
        projectionEnginesRoot,
        linuxProjectionFallback
      ),
    }
  })
  route('new-session', async (settings, names) => {
    const id = randomUUID()
    const clean = (value) =>
      String(value || '')
        .replace(/[\r\n]/g, ' ')
        .trim()
        .slice(0, 40)
    const left = clean(names?.query),
      right = clean(names?.target)
    const titleNumber = left && right ? null : (records.sequence = (records.sequence || 0) + 1)
    const title = titleNumber == null ? left + ' VS ' + right : '新建任务' + titleNumber
    records.sessions[id] = {
      id,
      title,
      titleNumber,
      keepDraft: true,
      settings: settings
        ? snapshot({ ...taskPreferences.read(records.taskPreferences), ...settings })
        : null,
      updated: Date.now(),
      jobs: [],
      files: {},
      locked: false,
    }
    await writeHistory()
    return records.sessions[id]
  })
  route('session-settings', async (id, settings) => {
    const session = records.sessions[id]
    if (!session) throw new Error('找不到对话')
    session.settings =
      session.series && settings.operation === 'align'
        ? { ...session.series.settings }
        : snapshot(settings)
    await writeHistory()
  })
  route('session-title', async (id, value, kind = 'session') => {
    const entry =
      kind === 'session' ? records.sessions[id] : kind === 'batch' ? records.batches[id] : null
    if (!entry) throw new Error('找不到任务')
    const title = String(value ?? '')
      .replace(/[\r\n]/g, ' ')
      .trim()
      .slice(0, 90)
    if (!title) throw new Error('请输入任务名称。')
    const changes =
      kind === 'batch'
        ? { title }
        : { title, titleNumber: null, customTitle: true, updated: Date.now() }
    const previous = Object.keys(changes).map((key) => [key, Object.hasOwn(entry, key), entry[key]])
    Object.assign(entry, changes)
    try {
      await writeHistory()
    } catch (error) {
      for (const [key, present, previousValue] of previous) {
        if (entry[key] !== changes[key]) continue
        if (present) entry[key] = previousValue
        else delete entry[key]
      }
      throw error
    }
    if (kind === 'batch') batches.publish(entry)
    return changes
  })
  route('history-pin', async (kind, id, pinned) => {
    const entry =
      kind === 'session' ? records.sessions[id] : kind === 'batch' ? records.batches[id] : null
    if (!entry || typeof pinned !== 'boolean') throw new Error('找不到任务')
    const before = entry.pinnedAt
    entry.pinnedAt = pinned ? before || Date.now() : null
    try {
      await writeHistory()
    } catch (error) {
      entry.pinnedAt = before
      throw error
    }
    if (kind === 'batch') batches.publish(entry)
    else push('history-changed', historyData())
  })
  route('history-delete', async (kind, id) => {
    const isBatch = kind === 'batch'
    const entry = isBatch ? records.batches[id] : kind === 'session' ? records.sessions[id] : null
    if (!entry) throw new Error('找不到任务')
    const sessions = isBatch
      ? Object.values(records.sessions).filter((s) => s.batchId === id)
      : [entry]
    // The queue owns its constituent sessions; removing one would break
    // its result links. Remove the queue as a unit when it is no longer active.
    if (
      (!isBatch && entry.batchId) ||
      (isBatch && batches.active?.batch.id === id) ||
      sessions.some(
        (s) =>
          s.launching ||
          running.has(s.id) ||
          serialRuns.has(s.id) ||
          serialSubmissions.has(s.id) ||
          s.jobs.some((j) => transfers.has(j.id))
      )
    )
      throw new Error('tasks.stopBeforeDeleting')
    if (isBatch) delete records.batches[id]
    for (const s of sessions) delete records.sessions[s.id]
    // Only the history is removed; input files, outputs and logs stay on disk.
    try {
      await writeHistory()
    } catch (error) {
      if (isBatch) records.batches[id] = entry
      for (const s of sessions) records.sessions[s.id] = s
      throw error
    }
    const removed = { sessionIds: sessions.map((s) => s.id), batchId: isBatch ? id : null }
    push('history-changed', { ...historyData(), removed })
    return removed
  })
  route('session-file', async (id, kind, file) => {
    const session = records.sessions[id]
    if (!session || !['query', 'target', 'raw'].includes(kind)) throw new Error('找不到输入')
    if ((session.launching && !session.series) || serialSubmissions.has(id))
      throw new Error('任务正在准备，请稍候。')
    if (kind !== 'raw' && session.locked && (!session.series || kind === 'query' || !file))
      throw new Error('参考 FASTA 已锁定。')
    const remote =
      file?.location === 'server' && kind !== 'raw'
        ? remoteFiles.get(file.serverKey + file.path)
        : null
    if (
      file &&
      !(remote && fastaName.test(remote.name)) &&
      !allowedInputs.get(kind)?.has(file.path) &&
      !(
        kind === 'raw' &&
        session.jobs.some(
          (job) => job.operation === 'align' && job.state === 'done' && job.output === file.path
        )
      )
    )
      throw new Error('请使用本机文件选择窗口选择输入。')
    if (kind !== 'raw' && (session.series || sessionAttachments(session).length > 2)) {
      if (!file) throw new Error('请通过附件列表移除目标。')
      const item = await allowedFasta(file, kind)
      applyAttachments(
        session,
        [...sessionAttachments(session), item],
        kind === 'query' ? inputKey(item) : session.reference
      )
    } else if (kind !== 'raw') {
      const prior = session.files[kind],
        item = remote || file
      const entries = sessionAttachments(session).slice()
      const index = entries.indexOf(prior)
      if (index >= 0) entries.splice(index, 1, ...(item ? [item] : []))
      else if (item) entries.push(item)
      session.attachments = entries
      session.files[kind] = item
    } else session.files[kind] = file
    session.updated = Date.now()
    await writeHistory()
    return session
  })
  route('session-attachments', async (id, change) => {
    const session = records.sessions[id]
    if (
      !session ||
      (session.locked && !session.series) ||
      (session.launching && !session.series) ||
      serialSubmissions.has(id)
    )
      throw new Error('当前任务的附件暂时无法修改。')
    const submitted = new Set((session.series?.items || []).map((item) => inputKey(item.file)))
    let files = sessionAttachments(session),
      reference = session.reference
    if (Array.isArray(change?.add)) {
      const additions = await Promise.all(change.add.map((file) => allowedFasta(file)))
      if ((session.locked && !session.series) || serialSubmissions.has(id))
        throw new Error('当前任务正在提交。')
      files = [...sessionAttachments(session), ...additions]
      reference = session.reference
    } else if (typeof change?.remove === 'string') {
      if (
        submitted.has(change.remove) ||
        (session.series && inputKey(session.series.reference) === change.remove)
      )
        throw new Error('已提交的 FASTA 已锁定。')
      files = files.filter((file) => inputKey(file) !== change.remove)
    } else if (typeof change?.reference === 'string') {
      if (session.series) throw new Error('参考 FASTA 已锁定。')
      if (!files.some((file) => inputKey(file) === change.reference))
        throw new Error('请选择已添加的参考 FASTA。')
      reference = change.reference
    } else throw new Error('无法识别附件操作。')
    applyAttachments(session, files, reference)
    session.updated = Date.now()
    await writeHistory()
    return session
  })
  route('choose-file', async (kind) => {
    const raw = kind === 'raw'
    const rawMaf = kind === 'raw-maf'
    const track = ['track', 'bed'].includes(kind)
    const multiple = kind === 'fasta'
    if (!raw && !rawMaf && !track && !multiple && !['query', 'target'].includes(kind))
      throw new Error('未知文件类型')
    const result = await dialog.showOpenDialog(window, {
      title: rawMaf
        ? 'MAF'
        : raw
          ? translate('desktop.chooseRawAlignmentDirectory')
          : track
            ? translate('desktop.chooseGenomeTrack')
            : translate('ui.chooseFasta'),
      properties: [raw ? 'openDirectory' : 'openFile', ...(multiple ? ['multiSelections'] : [])],
      filters: raw
        ? undefined
        : rawMaf
          ? [{ name: 'MAF / MAF.gz', extensions: ['maf', 'gz'] }]
          : track
            ? [
                {
                  name: translate('desktop.genomeTracks'),
                  extensions: kind === 'bed' ? ['bed'] : ['tsv', 'maf', 'paf', 'chain', 'gz'],
                },
              ]
            : [
                { name: 'FASTA', extensions: ['fa', 'fasta', 'fna', 'fas', 'fsa', 'gz'] },
                { name: translate('desktop.allFiles'), extensions: ['*'] },
              ],
    })
    if (result.canceled) return null
    if (multiple) {
      const files = await Promise.all(
        result.filePaths.map(async (path) => {
          const file = await fileInfo(path)
          if (!(await fastaHeader(path))) throw new Error(file.name + ' 不是可读的 FASTA 文件。')
          return file
        })
      )
      if (!allowedInputs.has(kind)) allowedInputs.set(kind, new Set())
      for (const file of files) allowedInputs.get(kind).add(file.path)
      return files
    }
    const file = result.filePaths[0]
    if (rawMaf && !downstreamS93.maf.test(file)) throw Error('请选择 .maf 或 .maf.gz 文件。')
    const slot = rawMaf ? 'raw' : kind
    if (!allowedInputs.has(slot)) allowedInputs.set(slot, new Set())
    allowedInputs.get(slot).add(file)
    if (track) selectedTracks.add(file)
    if (rawMaf) return { ...(await fileInfo(file)), sourceKind: 'maf' }
    if (!raw) return fileInfo(file)
    await fs.access(path.join(file, 'pairs.tsv'))
    return { path: file, name: path.basename(file), size: null }
  })
  route('run', (id, spec) =>
    spec.operation === 'align' ? submitSeries(id, spec) : startJob(id, spec)
  )
  route('cancel', (id) => {
    if (serialRuns.has(id)) stopSeries(id)
    else running.get(id)?.controller.abort()
    return true
  })
  route('open-job', async (id, kind) => {
    const job = findJob(id)
    const sidecar =
      job.state === 'done' &&
      !job.remote &&
      job.operation === 'align' &&
      ['maf', 'paf'].includes(job.outputFormat) &&
      kind === 'export-' + job.outputFormat
    const file = sidecar
      ? path.join(job.output, kind)
      : kind === 'log'
        ? job.log
        : kind === 'output'
          ? job.output
          : jobResults.artifactPath(job, kind)
    await fs.access(file)
    if (file === job.output || sidecar) {
      const error = await shell.openPath(file)
      if (error) throw new Error(error)
    } else shell.showItemInFolder(file)
  })
  route('export-command', async (id) => {
    const job = findJob(id)
    if (job.remote) throw new Error('只能导出本机任务的命令。')
    if ([downstreamS93.id, downstreamS93.legacyId].includes(job.projectionEngineId))
      throw Error('LIA Adaptive 构链暂不支持导出重跑命令。')
    if (job.projectionEngineId === 'ucsc-rbest')
      throw new Error('UCSC 构链尚不支持导出重跑命令。')
    const linux = ['linux', 'darwin'].includes(process.platform)
    const picked = await dialog.showSaveDialog(window, {
      defaultPath: 'LIA1.0.0-' + id.slice(0, 8) + (linux ? '.sh' : '.ps1'),
      filters: [
        {
          name: translate(linux ? 'desktop.shellCommand' : 'desktop.powershellCommand'),
          extensions: [linux ? 'sh' : 'ps1'],
        },
      ],
    })
    if (picked.canceled) return false
    const nextOutput = path.join(job.root, 'rerun-' + Date.now())
    if (linux) {
      await fs.writeFile(
        picked.filePath,
        linuxScript(job, nextOutput, process.execPath, __dirname, projectionEnginesRoot),
        { encoding: 'utf8', mode: 0o600 }
      )
      return true
    }
    const notes = '# 原始输出目录 ' + job.output + '\n# 导出命令使用新的输出目录，保留原结果。\n'
    await fs.writeFile(
      picked.filePath,
      '\ufeff' + notes + command(job, nextOutput) + '\nexit $LASTEXITCODE\n',
      'utf8'
    )
    return true
  })
  route('comparison-results', () =>
    Object.values(records.sessions)
      .flatMap((session) =>
        session.jobs
          .filter((job) => job.state === 'done')
          .map((job) => ({
            id: job.id,
            title: session.title,
            titleNumber: session.titleNumber,
            kind: job.operation,
            mode: job.operation === 'align' ? job.tier : job.projection,
            needsSync: Boolean(job.remote && !job.remote.assemblies),
            hostname: job.remote?.hostname,
            date: job.started,
          }))
      )
      .sort((a, b) => b.date - a.date)
  )
  route('comparison-raw-directory', async () => {
    const choice = await dialog.showOpenDialog(window, {
      title: translate('desktop.chooseAnR261S9RawAlignmentDirectory'),
      properties: ['openDirectory'],
    })
    if (choice.canceled) return null
    const file = choice.filePaths[0]
    if (!(await fs.stat(path.join(file, 'pairs.tsv'))).isFile())
      throw new Error('原始比对目录缺少 pairs.tsv')
    selectedTracks.add(file)
    selectedRawComparisons.add(file)
    return { path: file, name: path.basename(file) }
  })
  route('comparison-assembly', async () => {
    const choice = await dialog.showOpenDialog(window, {
      title: translate('desktop.chooseAFastaOrAssemblyLengthsFile'),
      properties: ['openFile'],
      filters: [
        {
          name: 'FASTA / FAI / chrom.sizes',
          extensions: ['fa', 'fna', 'fasta', 'fai', 'sizes', 'gz'],
        },
      ],
    })
    if (choice.canceled) return null
    const file = choice.filePaths[0]
    savedInputs.add(file)
    return { path: file, name: path.basename(file) }
  })
  route('comparison-load', prepareComparison)
  route('accept-dropped', async (paths, purpose) => {
    const items = []
    for (const raw of Array.isArray(paths) ? paths : []) {
      if (typeof raw !== 'string' || !raw.trim()) continue
      const full = path.resolve(raw)
      const stat = await fs.stat(full).catch(() => null)
      if (!stat) continue
      if (purpose === 'directory') {
        if (!stat.isDirectory()) continue
        items.push({ path: full, name: path.basename(full), isDirectory: true })
      } else if (purpose === 'comparison') {
        if (stat.isDirectory()) {
          if (!(await fs.stat(path.join(full, 'pairs.tsv')).catch(() => null))?.isFile()) continue
          selectedTracks.add(full)
          selectedRawComparisons.add(full)
          items.push({ path: full, name: path.basename(full), isDirectory: true })
        } else if (stat.isFile()) {
          selectedTracks.add(full)
          items.push({ path: full, name: path.basename(full), isDirectory: false })
        }
      } else if (purpose === 'bed') {
        if (!stat.isFile()) continue
        selectedTracks.add(full)
        items.push({ path: full, name: path.basename(full), isDirectory: false })
      } else {
        if (!stat.isFile()) continue
        savedInputs.add(full)
        items.push({ path: full, name: path.basename(full), isDirectory: false })
      }
    }
    return items
  })
  route('comparison-cancel', async (token) => {
    const task = imports.get(token)
    if (!task) return
    task.cancelled = true
    task.controller.abort()
    if (task.worker) await task.worker.terminate()
  })
  route('comparison-statistics', async (id, token) => {
    const entry = comparisons.get(id)
    if (!entry || typeof token !== 'string' || token.length > 128) throw new Error('统计请求无效')
    const cache = entry.database + '.stats-v1.json'
    try {
      return JSON.parse(await fs.readFile(cache, 'utf8'))
    } catch (error) {
      if (error.code !== 'ENOENT') throw error
    }
    if ([...statisticsTasks.values()].some((item) => item.id === id))
      throw new Error('这个结果正在统计')
    const temp = entry.database + '-' + randomUUID() + '.stats-building'
    const task = comparisonWorker('statistics', { ...entry, temp }, null, (progress) =>
      push('statistics-progress', { token, ...progress })
    )
    statisticsTasks.set(token, { id, worker: task.worker })
    try {
      const data = await task.result
      await fs.writeFile(cache, JSON.stringify(data), 'utf8')
      return data
    } finally {
      statisticsTasks.delete(token)
      await Promise.all(
        [temp, temp + '-journal'].map((file) => fs.rm(file, { force: true }).catch(() => {}))
      )
    }
  })
  route('comparison-statistics-cancel', async (token) => {
    if (statisticsTasks.has(token)) await statisticsTasks.get(token).worker.terminate()
  })
  route('comparison-query', async (id, action, region) => {
    const entry = comparisons.get(id)
    if (!entry || !['atlas', 'region', 'detail', 'pairs', 'identity', 'plot'].includes(action))
      throw new Error('无法读取该比较视图')
    if (action === 'atlas') return comparisonWorker(action, entry, region).result
    if (action !== 'identity')
      return comparisonReader.request(action, { db: entry.database }, region)
    const previous = identityTasks.get(id)
    if (previous) previous.worker.terminate().catch(() => {})
    const task = comparisonWorker(action, entry, region)
    identityTasks.set(id, task)
    try {
      return await task.result
    } finally {
      if (identityTasks.get(id) === task) identityTasks.delete(id)
    }
  })
  // The renderer can request named faces only, never an arbitrary file path.
  const plotFonts = new Map([
    ['Microsoft YaHei', ['msyh.ttc', 'MicrosoftYaHei']],
    ['Arial', ['arial.ttf']],
    ['Segoe UI', ['segoeui.ttf']],
    ['Times New Roman', ['times.ttf']],
    ['Georgia', ['georgia.ttf']],
    ['Nirmala UI', ['Nirmala.ttc', 'NirmalaUI']],
    ['Malgun Gothic', ['malgun.ttf']],
    ['Meiryo', ['meiryo.ttc', 'Meiryo']],
    ['SimSun', ['simsun.ttc', 'SimSun']],
    ['Segoe UI Symbol', ['seguisym.ttf']],
    ['Myanmar Text', ['mmrtext.ttf']],
    ['Ebrima', ['ebrima.ttf']],
  ])
  route('plot-font', async family => {
    if (process.platform !== 'win32' || !plotFonts.has(family)) return null
    const [name, face] = plotFonts.get(family)
    const file = path.join(process.env.SystemRoot || 'C:\\Windows', 'Fonts', name)
    const bytes = await fs.readFile(file).catch(() => null)
    return bytes ? { bytes, face } : null
  })
  route('comparison-export', async ({ type, data, assembly, monitor }) => {
    if (!['png', 'svg', 'pdf'].includes(type) || !data || data.length > 128 * 1024 * 1024)
      throw new Error('导出数据无效或过大')
    if (type === 'pdf') {
      if (!(data instanceof Uint8Array) || Buffer.from(data.subarray(0, 5)).toString() !== '%PDF-')
        throw new Error('PDF 内容无效')
    } else if (typeof data !== 'string') throw new Error('导出数据无效或过大')
    else if (type === 'png') {
      if (!data.startsWith('data:image/png;base64,') || /[^A-Za-z0-9+/=]/.test(data.slice(22)))
        throw new Error('PNG 内容无效')
    } else {
      const allowed = new Set(['svg', 'defs', 'clipPath', 'g', 'rect', 'path', 'text'])
      if (
        !data.startsWith('<svg ') ||
        !data.endsWith('</svg>') ||
        /<[^>]*\s(?:[a-z]+:)?(?:href|src|on[a-z]+)\s*=|<!|<\?/i.test(data)
      ) throw new Error('SVG 内容无效')
      for (const match of data.matchAll(/<\/?([a-zA-Z-]+)/g))
        if (!allowed.has(match[1])) throw new Error('SVG 内容无效')
    }
    const choice = await dialog.showSaveDialog(window, {
      defaultPath: (monitor ? 'LIA-resources.' : assembly ? 'LIA-assembly.' : 'LIA-comparison.') + type,
      filters: [{ name: type.toUpperCase(), extensions: [type] }],
    })
    if (choice.canceled) return false
    await fs.writeFile(choice.filePath, type === 'png' ? Buffer.from(data.slice(22), 'base64') : data)
    return true
  })
  route('index-track', async ({ jobId, file }) => {
    if (jobId) {
      const job = findJob(jobId)
      if (job.state !== 'done' || job.operation !== 'normalize')
        throw new Error('这次任务尚无比对链结果')
      return showTracked(jobResults.artifactPath(job, 'primary-edges.tsv'), job.query.path)
    }
    if (!file || !selectedTracks.has(file)) throw new Error('请先通过文件选择窗口选取轨道')
    return showTracked(file)
  })
  route('track-region', async (id, region) => {
    const source = tracks.get(id)
    if (!source) throw new Error('轨道尚未加载')
    if (region?.mode === 'preview' || region?.mode === 'prepared-preview') {
      if (source.annotation || source.input || source.size > 6 * 1024 * 1024) return null
      return previewTrackReader.request('region', source, region)
    }
    return trackRequest('region', source, region)
  })
  route('track-family', (id, featureId) => {
    const source = tracks.get(id)
    if (!source?.annotation) throw new Error('请先添加 GFF / GTF 注释。')
    return trackRequest('family', source, { id: featureId })
  })
}

const selectedTracks = new Set()
const selectedGff = new Set()
const selectedRawComparisons = new Set()
const allowedInputs = new Map()

async function cli(argv) {
  const options = Object.fromEntries(
    argv.flatMap((item, index) => (index % 2 ? [] : [[item.replace(/^--/, ''), argv[index + 1]]]))
  )
  const spec = {
    ...options,
    cpus: options.cpus?.split(',').map((cpu) => (/^\d+$/.test(cpu) ? Number(cpu) : NaN)) || [],
  }
  const data = app.getPath('userData')
  // Older exported scripts used an explicitly installed aligner's projector.
  const legacy =
    spec.operation === 'normalize' &&
    !spec.projectionEngineId &&
    spec.engineId &&
    spec.engineId !== 'bundled'
  const selected =
    spec.operation === 'normalize' && !legacy
      ? await projections.select(projections.installDir(data), spec, linuxProjectionFallback)
      : await registry.select(registry.installDir(data), spec.engineId || 'bundled')
  const { query, target } = await engine.validate(spec, selected)
  if (!options.output || !path.isAbsolute(options.output)) throw new Error('需要指定输出目录')
  const root = path.dirname(options.output)
  await fs.mkdir(root, { recursive: true })
  const job = {
    ...spec,
    query,
    target,
    root,
    output: options.output,
    payload: selected.payload,
    log: options.output + '.log',
  }
  await runLocal(job, selected, new AbortController(), () => {})
}

app
  .whenReady()
  .then(async () => {
    const cliAt = process.argv.indexOf('--run-cli')
    if (cliAt !== -1) {
      try {
        await cli(process.argv.slice(cliAt + 1))
        app.exit(0)
      } catch (error) {
        console.error(error.message)
        app.exit(1)
      }
      return
    }
    if (!app.requestSingleInstanceLock()) {
      app.quit()
      return
    }
    app.on('second-instance', () => {
      if (window) {
        if (window.isMinimized()) window.restore()
        window.focus()
      }
    })
    parent = app.getPath('userData')
    const writableLocales = path.join(parent, 'i18n')
    await fs.mkdir(writableLocales, { recursive: true })
    localePacks = require('./ui/i18n/pack-loader.cjs').readPacks(
      [path.join(__dirname, 'ui', 'i18n'), writableLocales],
      (file, error) => console.warn('Language pack ignored:', file, error)
    )
    installPacks(localePacks)
    enginesRoot = registry.installDir(parent)
    projectionEnginesRoot = projections.installDir(parent)
    await Promise.all(
      ['runs', 'track-cache', 'engines', 'projection-engines'].map((name) =>
        fs.mkdir(path.join(parent, name), { recursive: true })
      )
    )
    const trackCache = path.join(parent, 'track-cache')
    for (const entry of await fs.readdir(trackCache, { withFileTypes: true })) {
      if (entry.isFile() && /^[a-f0-9]{64}-[a-f0-9-]{36}\.building(?:-journal)?$/.test(entry.name))
        await fs.rm(path.join(trackCache, entry.name), { force: true })
    }
    try {
      records = JSON.parse(await fs.readFile(path.join(parent, 'conversations.log'), 'utf8'))
      for (const [id, session] of Object.entries(records.sessions)) {
        if (!Object.hasOwn(session, 'titleNumber')) {
          const numbered = /^新建(?:比对|任务)([1-9]\d*)$/.exec(session.title)
          session.titleNumber = numbered ? Number(numbered[1]) : null
        }
        if (
          !session.keepDraft &&
          !session.customTitle &&
          !session.pinnedAt &&
          !session.jobs.length &&
          !Object.values(session.files).some(Boolean) &&
          !session.attachments?.length
        ) {
          delete records.sessions[id]
          continue
        }
        delete session.launching
        session.locked = Boolean(session.series || session.jobs.length)
        for (const job of session.jobs)
          if (job.state === 'running') {
            job.state = 'failed'
            job.error = '上一次应用退出时任务尚未完成。'
          }
        if (['running', 'stopping'].includes(session.series?.state)) {
          session.series.state = 'interrupted'
          for (const item of session.series.items)
            if (['queued', 'running'].includes(item.state)) item.state = 'interrupted'
        }
        restorePairSeries(session)
      }
    } catch (error) {
      if (error.code !== 'ENOENT') throw error
      records = { sessions: {} }
    }
    setLanguage(records.language)
    batches = new BatchQueue(records, {
      save: writeHistory,
      notify: (batch) => push('batch-changed', batch),
      cancelPair: (id) => running.get(id)?.controller.abort(),
      cleanup: async ({ batch, connection: remote }) => {
        if (remote && batch.plan.files.some((file) => file.location !== 'server'))
          await remote.cleanupInputs(batch.id).catch((error) => push('app-error', error.message))
      },
      startPair: async (run, [query, target], params, cpus, id) => {
        const settings = {
          ...run.batch.plan.settings,
          tier: params.tier,
          load: params.load,
          ...(run.connection ? { serverCpus: cpus } : { cpus }),
        }
        const session = {
          id,
          batchId: run.batch.id,
          title: query.name + ' × ' + target.name,
          settings: snapshot(settings),
          updated: Date.now(),
          jobs: [],
          files: { query, target },
          locked: false,
        }
        records.sessions[id] = session
        try {
          const jobId = await startJob(
            id,
            { ...settings, query: query.path, target: target.path },
            run
          )
          await running.get(id)?.finished
          const job = findJob(jobId)
          return { jobId, state: job.state, error: job.errorLine || job.error }
        } catch (error) {
          if (!session.jobs.length) delete records.sessions[id]
          throw error
        }
      },
    })
    await writeHistory()
    routes()
    windowCreate()
  })
  .catch((error) => {
    dialog.showErrorBox('LIA', error.message)
    app.exit(1)
  })

app.on('window-all-closed', () => app.quit())

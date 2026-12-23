;(async () => {
  const {
    getLanguage,
    joinLabels,
    labelNode,
    setLanguage,
    sessionTitle,
    setText,
    translate,
    translateMessage,
  } = window.liaLocale
  const viewer = window.createLiaViewer

  const $ = (id) => document.getElementById(id)
  const icons = {
    sidebar: 'M4 5h16v14H4zM9 5v14',
    plus: 'M12 5v14M5 12h14',
    terminal: 'm5 7 5 5-5 5m8 0h6',
    track: 'M4 5h16M4 12h16M4 19h16M7 3v4m7 3v4m-4 3v4',
    file: 'M14 3H6a2 2 0 0 0-2 2v14a2 2 0 0 0 2 2h12a2 2 0 0 0 2-2V9zm0 0v6h6M8 14h8m-8 3h5',
    workflow: 'M7 5v14m10-14v14M4 8h6m4 8h6M4 15h6m4-6h6',
    levels: 'M5 18v-4m5 4v-7m5 7V8m5 10V5',
    chevron: 'm6 9 6 6 6-6',
    cpu: 'M6 6h12v12H6zm3 3h6v6H9zM9 3v3m6-3v3m-6 12v3m6-3v3M3 9h3m-3 6h3m12-6h3m-3 6h3',
    up: 'M12 19V5m-6 6 6-6 6 6',
    lock: 'M7 10V7a5 5 0 0 1 10 0v3M5 10h14v11H5z',
    chat: 'M4 4h16v12H9l-5 4z',
    folder: 'M3 7h7l2 2h9v10H3z',
    check: 'm5 12 4 4L19 6',
    edit: 'm4 16-1 5 5-1L20 8l-4-4ZM14 6l4 4',
    pin: 'm15 3 6 6-2 1-2 4v2l-1 1-4-4-6 6m6-6-4-4 1-1h2l4-2z',
    trash: 'M4 7h16M9 7V4h6v3M6 7l1 13h10l1-13M10 10v7m4-7v7',
    tools: 'M4 8h16v12H4zM8 8V5h8v3M4 13h16m-10-1v3h4v-3',
    queue: 'M4 6h11M4 12h11M4 18h7m7-5 3 3-3 3m-4-3h7',
    server: 'M4 4h16v7H4zm0 9h16v7H4zm3-6h.01m0 9h.01m4-9h6m-6 9h6',
    convert: 'M5 7h14m-4-4 4 4-4 4M19 17H5m4-4-4 4 4 4',
    settings: 'M4 7h16M4 12h16M4 17h16M8 5v4m8 1v4m-5 1v4',
  }
  function icon(name) {
    const span = document.createElement('span')
    span.className = 'ico'
    span.setAttribute('aria-hidden', 'true')
    span.innerHTML = '<svg viewBox="0 0 24 24"><path d="' + icons[name] + '"></path></svg>'
    return span
  }
  for (const node of document.querySelectorAll('[data-icon]'))
    node.replaceChildren(...icon(node.dataset.icon).childNodes)

  const fixedTiers = ['Lite', 'Medium', 'High', 'Max']
  const tierLabel = (tier) => (tier === 'Auto' ? translate('ui.auto') : tier)
  function autoAvailable(state = settings()) {
    return (
      state.operation === 'align' &&
      state.destination !== 'server' &&
      state.load === 'preload' &&
      engines.some((e) => e.id === (state.engineId || 'bundled') && e.auto && !e.error)
    )
  }
  const choices = () => (autoAvailable() ? [...fixedTiers, 'Auto'] : fixedTiers)
  const notes = [
    'tasks.forHighlySimilarSequences',
    'tasks.fasterLighterSearch',
    'tasks.defaultBalanceOfSpeedAndSensitivity',
    'tasks.mostThoroughSearchAndRefinement',
  ]
  const nativeProjectionId = 'lia-builtin'
  const modernProjectionId = 'lia-r261-s93'
  const legacyProjectionId = 'lia-r261-s91'
  const adaptiveProjectionIds = [modernProjectionId, legacyProjectionId]
  const downstreamProfiles = ['auto', 'Lite', 'Medium', 'High', 'Max']
  function downstreamSource(session) {
    const raw = session?.files?.raw
    return (
      raw &&
      session.jobs.find(
        (job) => job.operation === 'align' && job.state === 'done' && job.output === raw.path
      )
    )
  }
  const standaloneMaf = (session) => /\.maf(?:\.gz)?$/i.test(session?.files?.raw?.path || '')
  const automaticDownstream = (session) => ['Max', 'Auto'].includes(downstreamSource(session)?.tier)
  const ucscProjectionId = 'ucsc-rbest'
  const projectionName = (id) =>
    id === modernProjectionId
      ? 'LIA Adaptive'
      : id === nativeProjectionId
        ? 'LIA'
        : id === ucscProjectionId
          ? 'UCSC best-chain'
          : id
  function projectionText(zh, en) {
    return getLanguage() === 'zh-CN' ? zh : en
  }
  let projectionEngines = [
    {
      id: nativeProjectionId,
      name: 'LIA',
      methods: ['one-to-one', 'query-to-many', 'target-to-many'],
    },
  ]
  function projectionBackend(state) {
    const id =
      automaticDownstream(sessions[active]) || state.projectionEngineId === legacyProjectionId
        ? modernProjectionId
        : (state.projectionEngineId ?? nativeProjectionId)
    return (
      projectionEngines.find((engine) => engine.id === id) ?? {
        id,
        name: projectionName(id),
        methods: [],
      }
    )
  }
  function projectionRunnable(engine, method) {
    return Boolean(
      engine &&
      !engine.error &&
      engine.methods?.includes(method) &&
      (engine.id !== ucscProjectionId ||
        (engine.ready === true && engine.parameterSchema === 'ucsc-chain-v1'))
    )
  }
  const defaultUcsc = { linearGap: '', chainMinScore: 1000, netMinScore: 2000, netMinSpace: 1 }
  const ucscFields = {
    linearGap: 'ucsc-linear-gap',
    chainMinScore: 'ucsc-chain-min-score',
    netMinScore: 'ucsc-net-min-score',
    netMinSpace: 'ucsc-net-min-space',
  }
  function ucscOptionsValid(state) {
    const { linearGap, chainMinScore, netMinScore, netMinSpace } = {
      ...defaultUcsc,
      ...state.projectionParameters,
    }
    const within = (value, minimum) =>
      Number.isInteger(value) && value >= minimum && value <= 2147483647
    return (
      ['medium', 'loose'].includes(linearGap) &&
      within(chainMinScore, 0) &&
      within(netMinScore, 0) &&
      within(netMinSpace, 1)
    )
  }
  const projections = {
    'one-to-one': 'ui.oneToOne',
    'query-to-many': 'ui.queryToMultipleTargets',
    'target-to-many': 'ui.targetToMultipleQueries',
  }
  let sessions = {},
    engines = [],
    active = null,
    cpu = null
  let preview = null,
    drag = null,
    noticeTimer = null,
    sending = false,
    creating = false
  let batchHistory = [],
    activeTab = 'run',
    browserReturn = 'run'
  const saving = new Map()
  const syncing = new Set()
  const expandedSeries = new Set()
  const factoryPreferences = {
    outputDirectory: '',
    outputFormat: 'general',
    tier: 'High',
    load: 'preload',
  }
  let taskPreferences = { ...factoryPreferences },
    outputFallback = ''
  const draft = baseSettings()

  function message(text) {
    const notice = !$('utilities-view').hidden
      ? $('utilities-notice')
      : $('browser-view').hidden
        ? $('notice')
        : $('assembly-workspace').hidden
          ? $('browser-notice')
          : $('genome-notice')
    setText(notice, translateMessage(text))
    if (notice.id === 'utilities-notice') notice.hidden = !text
    clearTimeout(noticeTimer)
    noticeTimer = setTimeout(() => {
      setText(notice, '')
      if (notice.id === 'utilities-notice') notice.hidden = true
    }, 6500)
  }
  function safe(fn) {
    return async (event) => {
      try {
        await fn(event)
      } catch (error) {
        message(error.message)
      }
    }
  }

  function windowControls(maximized) {
    const button = $('window-maximize')
    button.setAttribute(
      'aria-label',
      maximized ? translate('tasks.restoreWindow') : translate('ui.maximize')
    )
    button.querySelector('.maximize-symbol').hidden = maximized
    button.querySelector('.restore-symbol').hidden = !maximized
  }
  for (const button of document.querySelectorAll('[data-window-action]')) {
    button.onclick = safe(() => lia.windowAction(button.dataset.windowAction))
  }
  lia.onWindowMaximized(windowControls)

  function settings() {
    return sessions[active]?.settings ?? draft
  }
  function baseSettings() {
    return {
      operation: 'align',
      tier: 'High',
      load: 'preload',
      projection: 'one-to-one',
      engineId: 'bundled',
      projectionEngineId: modernProjectionId,
      cpus: [...(cpu?.recommended || [])],
      destination: 'local',
      serverCpus: [],
      serverKey: null,
      ...taskPreferences,
    }
  }
  function newTaskSettings() {
    return {
      ...structuredClone(settings()),
      ...(active ? taskPreferences : structuredClone(draft)),
      operation: 'align',
    }
  }

  function enqueueSettings(id) {
    const values = structuredClone(sessions[id].settings)
    const task = (saving.get(id) || Promise.resolve())
      .catch(() => {})
      .then(() => lia.sessionSettings(id, values))
    saving.set(id, task)
    task
      .catch((error) => message(error.message))
      .finally(() => {
        if (saving.get(id) === task) saving.delete(id)
      })
  }
  function change(patch, render = true) {
    if (sending) return
    const series = sessions[active]?.series
    if (series && settings().operation === 'align' && patch.operation !== 'normalize') return
    if (series && patch.operation === 'align') patch = { ...series.settings }
    Object.assign(settings(), patch)
    if (active) enqueueSettings(active)
    if (render) composer()
  }
  function useSession(id) {
    if (!sessions[id]) return
    active = id
    sessions[id].settings ??= baseSettings()
    preview = null
    closePopovers()
    showTab('run')
    render()
  }
  function closePopovers(allowed) {
    for (const details of document.querySelectorAll('details.pop[open]'))
      if (details !== allowed) details.open = false
  }
  for (const details of document.querySelectorAll('details.pop'))
    details.addEventListener('toggle', () => {
      if (!details.open) {
        if (details.id === 'tier-menu') {
          resetStrengthPointer()
          renderStrength()
        }
        return
      }
      closePopovers(details)
      if (details.id === 'core-menu') refreshTaskCPU().catch((error) => message(error.message))
    })
  document.addEventListener('pointerdown', (event) => {
    if (!event.target.closest('details')) closePopovers()
  })
  document.addEventListener('keydown', (event) => {
    if (event.key === 'Escape') {
      const open = document.querySelector('details.pop[open]')
      if (open) {
        event.preventDefault()
        open.open = false
        open.querySelector('summary').focus()
      }
    }
    if (document.querySelector('dialog[open]')) return
    if (event.ctrlKey && event.key.toLowerCase() === 'n') {
      event.preventDefault()
      safe(create)()
    }
    if (event.ctrlKey && !event.shiftKey && !event.altKey && ['1', '2', '3'].includes(event.key)) {
      event.preventDefault()
      const [id, name] = tabs[+event.key - 1]
      if (activeTab !== name) showTab(name)
      $(id).focus({ preventScroll: true })
    }
    if (event.ctrlKey && event.key === 'Enter' && !$('run-view').hidden && !$('send').disabled)
      send()
  })
  const sidebarButton = $('toggle-history')
  const settingsButton = $('open-settings')
  const collapsedSettings = $('collapsed-settings')
  function sidebar(collapsed) {
    const restoreFocus = document.activeElement === sidebarButton
    document.querySelector('.shell').classList.toggle('history-collapsed', collapsed)
    $('history-sidebar').inert = collapsed
    const header = $(collapsed ? 'workspace-header' : 'history-header')
    if (sidebarButton.parentElement !== header) {
      if (collapsed) header.prepend(sidebarButton)
      else header.append(sidebarButton)
    }
    collapsedSettings.hidden = !collapsed
    const settingsHost = collapsed ? collapsedSettings : $('sidebar-settings')
    if (settingsButton.parentElement !== settingsHost) settingsHost.append(settingsButton)
    sidebarButton.setAttribute('aria-expanded', String(!collapsed))
    sidebarButton.setAttribute(
      'aria-label',
      collapsed ? translate('tasks.expandTaskHistory') : translate('ui.collapseTaskHistory')
    )
    sidebarButton.title = sidebarButton.getAttribute('aria-label')
    if (restoreFocus) sidebarButton.focus({ preventScroll: true })
    localStorage.setItem('lia-history-collapsed', String(collapsed))
  }
  sidebar(localStorage.getItem('lia-history-collapsed') === 'true')
  sidebarButton.onclick = () => sidebar(sidebarButton.getAttribute('aria-expanded') === 'true')
  const tabs = [
    ['run-tab', 'run'],
    ['view-tab', 'browser'],
    ['utilities-tab', 'utilities'],
  ]
  const moveTabIndicator = window.liaMotion.tabIndicator(document.querySelector('.tabs'))
  function showTab(which) {
    closePopovers()
    if (which === 'browser' && activeTab !== 'browser') browserReturn = activeTab
    activeTab = which
    for (const [id, name] of tabs) {
      const selected = name === which
      $(id).setAttribute('aria-selected', String(selected))
      $(id).tabIndex = selected ? 0 : -1
      $(name + '-view').hidden = !selected
    }
    moveTabIndicator()
    if (which === 'browser') moveSpaceIndicator()
    renderBrowserExit()
    renderHistory()
  }
  function renderBrowserExit() {
    const leave = $('exit-browser')
    const label =
      browserReturn === 'utilities'
        ? translate('tasks.backToUtilities')
        : translate('ui.backToTasks')
    setText(leave, browserReturn === 'utilities' ? translate('ui.back') : translate('ui.exit'))
    leave.setAttribute('aria-label', translate('tasks.exitBrowser', label))
    leave.title = label
  }
  for (const [id, name] of tabs) $(id).onclick = () => showTab(name)
  function renderTabTitles() {
    tabs.forEach(([id], index) => {
      $(id).title = $(id).textContent.trim() + ' (Ctrl+' + (index + 1) + ')'
    })
  }
  renderTabTitles()
  $('exit-browser').onclick = () => {
    const target = browserReturn
    showTab(target)
    $(target === 'utilities' ? 'utilities-tab' : 'run-tab').focus({ preventScroll: true })
  }
  let returnToComparison = false
  $('exit-genome').onclick = () => {
    if (!returnToComparison) return $('exit-browser').onclick()
    returnToComparison = false
    showBrowser('comparison')
    $('open-query-assembly').focus({ preventScroll: true })
  }
  const moveSpaceIndicator = window.liaMotion.tabIndicator(
    document.querySelector('.browser-space-switch'),
    'seg-indicator'
  )
  function showBrowser(kind) {
    showTab('browser')
    const single = kind === 'assembly'
    $('comparison-workspace').hidden = single
    $('assembly-workspace').hidden = !single
    $('comparison-space').setAttribute('aria-pressed', String(!single))
    $('genome-space').setAttribute('aria-pressed', String(single))
    moveSpaceIndicator()
  }
  $('comparison-space').onclick = () => showBrowser('comparison')
  $('genome-space').onclick = () => showBrowser('assembly')
  $('genome-empty-open').onclick = () => $('genome-open').click()
  tabs.forEach(([id], index) =>
    $(id).addEventListener('keydown', (event) => {
      const direction = ['ArrowLeft', 'ArrowRight'].indexOf(event.key)
      if (direction === -1 && !['Home', 'End'].includes(event.key)) return
      event.preventDefault()
      const next =
        event.key === 'Home'
          ? 0
          : event.key === 'End'
            ? tabs.length - 1
            : (index + (direction ? 1 : -1) + tabs.length) % tabs.length
      $(tabs[next][0]).click()
      $(tabs[next][0]).focus()
    })
  )
  const browser = viewer({
    message,
    show: () => showBrowser('comparison'),
    icon,
    prepareJob: prepareResult,
    convertTrack: (assembly) => utilities.convertTrack(assembly),
    browseAssembly: (id, track, focus) => {
      returnToComparison = true
      return genome
        .open({ comparison: id, side: 'query' }, { track, focus })
        .catch((error) => message(error.message))
    },
    visitBatch: (id) => utilities.openQueue(id),
    visitRun: ({ sessionId, jobId }) => {
      useSession(sessionId)
      requestAnimationFrame(() =>
        document
          .getElementById('run-' + jobId)
          ?.scrollIntoView({ block: 'center', behavior: 'instant' })
      )
    },
  })
  let batchSidebarFrame = 0
  const utilities = window.createLiaUtilities({
    beginExport: browser.beginExport,
    show: () => showTab('utilities'),
    message,
    localTopology: () => cpu,
    currentSettings: settings,
    engineName: (id) =>
      engines.find((engine) => engine.id === id)?.name || translate('tasks.defaultLocalAligner'),
    connectionChanged: () => {
      composer()
    },
    batchChanged: (list) => {
      batchHistory = list
      if (batchSidebarFrame) return
      batchSidebarFrame = requestAnimationFrame(() => {
        batchSidebarFrame = 0
        refreshBatchSidebar()
        renderContext()
      })
    },
    openSession: useSession,
    openTasks: () => showTab('run'),
    openResult: (id) => browser.openJob(id),
    currentFiles: editableFiles,
    useRemoteFiles,
    useBed: (side, file) =>
      side === 'assembly' ? genome.attach(file) : browser.addBed(side, file),
  })
  const genome = window.createLiaGenomeViewer({
    beginExport: browser.beginExport,
    message,
    show: () => showBrowser('assembly'),
    openFastaTool: (data) => fastaPanel.openInput(null, data),
    convertGff: (assembly) => utilities.convertTrack(assembly),
  })
  const fastaPanel = window.createLiaFastaPanel({
    message,
    openPanel: () => utilities.open('fasta'),
    openGenome: (data, focus) => {
      returnToComparison = false
      return genome.loadData(data, focus)
    },
    useFile: useLocalFasta,
  })

  const motionPreference = matchMedia('(prefers-reduced-motion: reduce)')
  function avatarAsset(running) {
    return running && !motionPreference.matches
      ? 'assets/lia-mark-breathing.svg'
      : 'assets/lia-mark.svg'
  }
  motionPreference.addEventListener('change', transcript)
  const settingsDialog = $('settings-dialog')
  const languageControl = $('interface-language')
  settingsButton.onclick = () => {
    languageControl.value = getLanguage()
    fillOutput('settings', taskPreferences)
    $('settings-tier').value = taskPreferences.tier
    $('settings-load').value = taskPreferences.load
    $('settings-notice').hidden = true
    settingsDialog.showModal()
  }
  $('close-settings').onclick = () => settingsDialog.close()
  function fillOutput(prefix, values) {
    const directory = $(prefix + '-output-directory')
    directory.value = values.outputDirectory ?? ''
    directory.placeholder = outputFallback
    $(prefix + '-output-format').value = values.outputFormat ?? 'general'
  }
  function readOutput(prefix) {
    const raw = $(prefix + '-output-directory').value
    return {
      outputDirectory: raw.trim() ? raw : '',
      outputFormat: $(prefix + '-output-format').value,
    }
  }
  function showPreferenceNotice(id, key) {
    const notice = $(id)
    if (key) setText(notice, translate(key))
    notice.hidden = !key
  }
  for (const [prefix, notice] of [
    ['settings', 'settings-notice'],
    ['task', 'task-output-notice'],
  ]) {
    $(prefix + '-choose-output').onclick = async () => {
      try {
        const selected = await lia.chooseOutputDirectory(
          $(prefix + '-output-directory').value || outputFallback
        )
        if (selected) $(prefix + '-output-directory').value = selected
        showPreferenceNotice(notice)
      } catch {
        showPreferenceNotice(notice, 'settings.outputDirectoryInvalid')
      }
    }
  }
  $('settings-reset').onclick = () => {
    fillOutput('settings', factoryPreferences)
    $('settings-tier').value = factoryPreferences.tier
    $('settings-load').value = factoryPreferences.load
    showPreferenceNotice('settings-notice')
  }
  $('settings-preferences-form').onsubmit = async (event) => {
    event.preventDefault()
    const button = event.submitter ?? event.currentTarget.querySelector('[type=submit]')
    if (button.disabled) return
    button.disabled = true
    try {
      const result = await lia.saveTaskPreferences({
        ...readOutput('settings'),
        tier: $('settings-tier').value,
        load: $('settings-load').value,
      })
      taskPreferences = result
      Object.assign(draft, taskPreferences)
      render()
      settingsDialog.close()
    } catch (error) {
      showPreferenceNotice(
        'settings-notice',
        error.message.includes('settings.outputDirectoryInvalid')
          ? 'settings.outputDirectoryInvalid'
          : 'settings.saveFailed'
      )
    } finally {
      button.disabled = false
    }
  }
  const taskOutputDialog = $('task-output-dialog')
  $('task-output-options').onclick = () => {
    closePopovers()
    fillOutput('task', settings())
    $('task-output-format').disabled = settings().operation !== 'align'
    showPreferenceNotice('task-output-notice')
    taskOutputDialog.showModal()
  }
  $('close-task-output').onclick = () => taskOutputDialog.close()
  $('task-output-form').onsubmit = async (event) => {
    event.preventDefault()
    const button = event.submitter ?? event.currentTarget.querySelector('[type=submit]')
    if (button.disabled) return
    button.disabled = true
    const target = active
    try {
      const options = readOutput('task')
      const directory = await lia.validateOutputDirectory(options.outputDirectory)
      if (target !== active) return taskOutputDialog.close()
      if (options.outputDirectory) options.outputDirectory = directory
      change(options)
      taskOutputDialog.close()
    } catch {
      showPreferenceNotice('task-output-notice', 'settings.outputDirectoryInvalid')
    } finally {
      button.disabled = false
    }
  }
  languageControl.onchange = async () => {
    const next = languageControl.value
    if (next === getLanguage()) return
    languageControl.disabled = true
    try {
      await lia.setInterfaceLanguage(next)
    } catch {
      languageControl.value = getLanguage()
      setText($('settings-notice'), translate('ui.languageSaveFailed'))
      $('settings-notice').hidden = false
      return
    } finally {
      languageControl.disabled = false
    }
    $('settings-notice').hidden = true
    setLanguage(next)
    window.liaMotion.refreshLanguage()
    sidebar(sidebarButton.getAttribute('aria-expanded') === 'false')
    windowControls(!$('window-maximize').querySelector('.restore-symbol').hidden)
    renderTabTitles()
    renderBrowserExit()
    moveTabIndicator()
    moveSpaceIndicator()
    utilities.refreshLanguage()
    browser.refreshLanguage()
    genome.refreshLanguage()
    fastaPanel.refreshLanguage()
    render()
    if (settingsDialog.open) languageControl.focus({ preventScroll: true })
  }
  function prepareResult(id, resume) {
    const job = Object.values(sessions)
      .flatMap((session) => session.jobs)
      .find((item) => item.id === id)
    if (!job?.remote || job.remote.assemblies || utilities.connection()?.key === job.remote.key)
      return true
    utilities.connect(
      translate('tasks.connectToToSyncAndOpenThis', job.remote.hostname),
      resume,
      job.remote.key
    )
    return false
  }
  function renderContext() {
    const batch = sessions[active]?.batchId
    const connection = utilities.connection()
    const onServer = remoteExecution()
    $('return-batch').hidden = !batch
    $('task-queue').hidden = !batchHistory.length
    $('task-server-status').hidden = !onServer && !connection
    const connected = onServer && connection?.key === settings().serverKey
    setText(
      $('task-server-status'),
      onServer
        ? connected
          ? translate('tasks.runOn', connection.hostname)
          : translate('tasks.reconnectToTaskServer')
        : connection
          ? translate('tasks.serverConnectedRunningLocally')
          : ''
    )
    $('composer-context').hidden = $('return-batch').hidden && $('task-server-status').hidden
  }
  let historyBatchRows = new Map(),
    historyBatchSignature = ''
  function batchName(batch) {
    return batch.title || batch.label.split(/[\\/]/).filter(Boolean).at(-1) || batch.label
  }
  function batchTitle(batch) {
    return translate('tasks.batch2', batchName(batch))
  }
  function batchSignature() {
    return JSON.stringify([
      getLanguage(),
      batchHistory.map(({ id, label, title, created, pinnedAt }) => [
        id,
        label,
        title,
        created,
        pinnedAt,
      ]),
    ])
  }
  function updateHistoryBatch(batch, row) {
    const { button, title, count } = row
    const ended = batch.counts.done + batch.counts.failed + batch.counts.cancelled
    const live = ['running', 'paused', 'stopping'].includes(batch.state)
    const progress = ended + '/' + batch.total
    if (row.remove && row.remove.disabled !== live) {
      row.remove.disabled = live
      row.remove.title = translate(live ? 'tasks.stopBeforeDeleting' : 'ui.deleteTask')
    }
    const hint =
      title.textContent +
      ' · ' +
      progress +
      (live ? translate('tasks.running') : translate('tasks.finished'))
    if (button.title !== hint) button.title = hint
    button.classList.toggle('is-live', live)
    if (count.textContent !== progress) count.textContent = progress
    if (live && !row.dot) {
      row.dot = el('i', 'history-live-dot')
      button.insertBefore(row.dot, count)
    } else if (!live && row.dot) {
      row.dot.remove()
      row.dot = null
    }
    const current = String(activeTab === 'utilities' && utilities.queueId() === batch.id)
    if (button.getAttribute('aria-current') !== current)
      button.setAttribute('aria-current', current)
  }
  function refreshBatchSidebar() {
    if (historyBatchSignature !== batchSignature()) return renderHistory()
    for (const batch of batchHistory) {
      const row = historyBatchRows.get(batch.id)
      if (row) updateHistoryBatch(batch, row)
    }
  }
  let deleteTarget = null
  const deleting = new Set()
  function historyActions(kind, entry, label, busy) {
    const make = (name, key, callback) => {
      const button = el('button', 'history-rename history-' + name)
      button.type = 'button'
      button.title = translate(key)
      button.setAttribute('aria-label', translate(key) + ': ' + label)
      button.append(icon(name))
      button.onclick = safe(callback)
      return button
    }
    const pin = make('pin', entry.pinnedAt ? 'ui.unpinTask' : 'ui.pinTask', () =>
      lia.historyPin(kind, entry.id, !entry.pinnedAt)
    )
    pin.setAttribute('aria-pressed', String(Boolean(entry.pinnedAt)))
    const remove = make('trash', 'ui.deleteTask', () => {
      deleteTarget = { kind, id: entry.id }
      setText($('delete-task-name'), label)
      $('delete-task-dialog').showModal()
    })
    remove.disabled = Boolean(busy || deleting.has(entry.id))
    if (busy) remove.title = translate('tasks.stopBeforeDeleting')
    return [pin, remove]
  }
  $('cancel-delete-task').onclick = () => $('delete-task-dialog').close()
  $('delete-task-dialog').addEventListener('close', () => {
    deleteTarget = null
  })
  $('delete-task-form').onsubmit = safe(async (event) => {
    event.preventDefault()
    const target = deleteTarget,
      confirm = $('confirm-delete-task')
    if (!target || deleting.has(target.id)) return
    deleting.add(target.id)
    confirm.disabled = true
    try {
      await saving.get(target.id)
      await lia.historyDelete(target.kind, target.id)
      $('delete-task-dialog').close()
    } catch (error) {
      $('delete-task-dialog').close()
      throw error
    } finally {
      deleting.delete(target.id)
      confirm.disabled = false
    }
  })
  function renderHistory() {
    historyBatchSignature = batchSignature()
    historyBatchRows.clear()
    const entries = [
      ...Object.values(sessions)
        .filter((session) => !session.batchId || active === session.id)
        .map((session) => ({ session, date: session.updated, pin: session.pinnedAt || 0 })),
      ...batchHistory.map((batch) => ({ batch, date: batch.created, pin: batch.pinnedAt || 0 })),
    ].sort((a, b) => b.pin - a.pin || b.date - a.date)
    const filterInput = $('history-filter')
    filterInput.hidden = entries.length < 8
    const query = filterInput.hidden ? '' : filterInput.value.trim().toLowerCase()
    const visible = query
      ? entries.filter(({ session, batch }) => {
          const label = batch ? batchTitle(batch) : sessionTitle(session)
          return label.toLowerCase().includes(query)
        })
      : entries
    $('history').replaceChildren(
      ...visible.map(({ session, batch }) => {
        const button = document.createElement('button')
        const title = document.createElement('span')
        button.className = 'history-btn'
        if (batch) {
          title.textContent = batchTitle(batch)
          button.classList.add('history-batch')
          const count = el('small', 'history-batch-count')
          button.append(icon('queue'), title, count)
          const row = { button, title, count, dot: null }
          historyBatchRows.set(batch.id, row)
          updateHistoryBatch(batch, row)
          button.onclick = () => utilities.openQueue(batch.id)
          const wrapper = el('div', 'history-entry history-batch-entry')
          const controls = historyActions(
            'batch',
            batch,
            title.textContent,
            ['running', 'paused', 'stopping'].includes(batch.state)
          )
          row.remove = controls[1]
          wrapper.append(
            button,
            historyRename('batch', batch, batchName(batch), title.textContent),
            ...controls
          )
          return wrapper
        }
        const running =
          session.jobs?.some((job) => job.state === 'running') || seriesActive(session)
        const label = sessionTitle(session)
        title.textContent = label
        button.title = label + (running ? translate('tasks.running') : '')
        if (running) button.classList.add('is-live')
        button.setAttribute('aria-current', String(activeTab === 'run' && active === session.id))
        button.append(icon('chat'), title)
        if (running) button.append(el('i', 'history-live-dot'))
        button.onclick = () => useSession(session.id)
        const row = el('div', 'history-entry')
        row.append(
          button,
          historyRename('session', session, label),
          ...(!session.batchId
            ? historyActions(
                'session',
                session,
                label,
                running || session.launching || session.jobs.some((job) => syncing.has(job.id))
              )
            : [])
        )
        return row
      })
    )
  }
  $('history-filter').oninput = renderHistory

  let renaming = null
  let renameTrigger = null
  function historyRename(kind, entry, value, label = value) {
    const button = el('button', 'history-rename history-edit')
    button.type = 'button'
    button.title = translate('ui.renameTask')
    if (renaming?.kind === kind && renaming.id === entry.id && $('rename-dialog').open)
      button.setAttribute('aria-expanded', 'true')
    button.setAttribute('aria-label', translate('tasks.renameTask', label))
    button.append(icon('edit'))
    button.onclick = () => openRename(kind, entry.id, value, button)
    return button
  }
  function openRename(kind, id, value, trigger) {
    renaming = { kind, id }
    renameTrigger = trigger
    trigger.setAttribute('aria-expanded', 'true')
    const input = $('task-name')
    input.value = value
    $('rename-dialog').showModal()
    input.select()
  }
  $('close-rename').onclick = () => $('rename-dialog').close()
  $('rename-dialog').addEventListener('close', () => {
    renameTrigger?.removeAttribute('aria-expanded')
    $('history')
      .querySelector('.history-rename[aria-expanded=true]')
      ?.removeAttribute('aria-expanded')
    renameTrigger = null
    renaming = null
  })
  $('rename-form').onsubmit = safe(async (event) => {
    event.preventDefault()
    const target = renaming
    const submit = $('rename-form').querySelector('button[type=submit]')
    if (!target || submit.disabled) return
    submit.disabled = true
    try {
      const changed = await lia.sessionTitle(target.id, $('task-name').value, target.kind)
      if (target.kind === 'session' && sessions[target.id])
        Object.assign(sessions[target.id], changed)
      if (target.kind === 'batch') {
        const batch = batchHistory.find((entry) => entry.id === target.id)
        if (batch) Object.assign(batch, changed)
      }
      if (renaming === target) $('rename-dialog').close()
      renderHistory()
    } finally {
      submit.disabled = false
    }
  })

  async function create() {
    if (creating) return
    closePopovers()
    creating = true
    try {
      if (!cpu) await refreshTopology().catch((error) => message(error.message))
      const defaults = newTaskSettings()
      const entry = await lia.newSession(defaults)
      sessions[entry.id] = entry
      useSession(entry.id)
      $('add-attachments').focus({ preventScroll: true })
      return entry.id
    } finally {
      creating = false
    }
  }
  $('new').onclick = safe(create)

  const strength = $('tier-menu').querySelector('.strength')
  const slider = $('tier-range')
  const sliderSurface = slider.closest('.slider')
  const sliderRail = sliderSurface.querySelector('.slider-rail')
  let sliderPointer = null
  let priorTierIndex = -1
  const tickEls = [...sliderSurface.querySelectorAll('.tier-ticks i')]

  function strengthPosition(fraction) {
    strength.style.setProperty('--phase', fraction * 100 + '%')
  }
  function renderStrength() {
    const tiers = choices()
    const current = settings().tier
    const tier = tiers.includes(preview) ? preview : current
    const index = Math.max(0, tiers.indexOf(tier))
    strength.style.setProperty('--tier-count', tiers.length)
    tickEls[4].hidden = tiers.length === 4
    slider.setAttribute('aria-valuemax', String(tiers.length - 1))
    setText($('tier-label'), tierLabel(current))
    setText($('tier-badge'), tierLabel(tier))
    setText($('tier-note'), tiers.includes(tier) && notes[index] ? translate(notes[index]) : '')
    $('tier-range').setAttribute('aria-valuenow', String(index))
    $('tier-range').setAttribute('aria-valuetext', tierLabel(tier))
    for (const [j, tick] of tickEls.entries()) {
      tick.style.left = (100 * j) / (tiers.length - 1) + '%'
      tick.classList.toggle('current', j === index)
    }
    if (priorTierIndex !== index && priorTierIndex !== -1 && $('tier-menu').open)
      window.liaMotion.tierTick($('tier-badge'), tickEls[index])
    priorTierIndex = index
    strengthPosition(index / (tiers.length - 1))
    for (const button of document.querySelectorAll('[data-tier]')) {
      if (button.dataset.tier === 'Auto') button.hidden = !tiers.includes('Auto')
      button.classList.toggle('active', button.dataset.tier === tier)
      button.setAttribute('aria-pressed', String(button.dataset.tier === tier))
    }
  }
  function previewAt(event) {
    const tiers = choices()
    const rail = sliderRail.getBoundingClientRect()
    const sample = window.liaMotion.tierSample(rail.left, rail.width, event.clientX, tiers.length)
    if (!sample) return
    const tier = tiers[sample.index]
    if (preview !== tier) {
      preview = tier
      renderStrength()
    }
  }
  function resetStrengthPointer() {
    sliderPointer = null
    preview = null
    sliderSurface.classList.remove('dragging-strength')
  }
  slider.onpointerdown = (event) => {
    if (event.button !== 0 || sliderPointer != null) return
    slider.focus({ preventScroll: true })
    sliderPointer = event.pointerId
    slider.setPointerCapture(sliderPointer)
    sliderSurface.classList.add('dragging-strength')
    previewAt(event)
  }
  slider.onpointermove = (event) => {
    if (event.pointerId === sliderPointer) previewAt(event)
  }
  slider.onpointerup = (event) => {
    if (event.pointerId !== sliderPointer) return
    previewAt(event)
    const tier = preview
    resetStrengthPointer()
    if (tier) change({ tier })
  }
  slider.onpointercancel = slider.onlostpointercapture = (event) => {
    if (event.pointerId === sliderPointer) {
      resetStrengthPointer()
      renderStrength()
    }
  }
  slider.onkeydown = (event) => {
    const direction = { ArrowLeft: -1, ArrowDown: -1, ArrowRight: 1, ArrowUp: 1 }[event.key]
    const tiers = choices()
    const max = tiers.length - 1
    const current = tiers.indexOf(settings().tier)
    const next =
      event.key === 'Home'
        ? 0
        : event.key === 'End'
          ? max
          : direction
            ? Math.max(0, Math.min(max, current + direction))
            : null
    if (next !== null) {
      event.preventDefault()
      change({ tier: tiers[next] })
    }
  }
  for (const node of document.querySelectorAll('[data-tier]'))
    node.onclick = () => {
      preview = null
      change({ tier: node.dataset.tier })
    }
  $('load').onclick = () => {
    const state = settings()
    const load = state.load === 'preload' ? 'low' : 'preload'
    change({ load })
  }
  for (const node of document.querySelectorAll('[data-operation]'))
    node.onclick = () => {
      const operation = node.dataset.operation
      change({ operation, ...(operation === 'normalize' ? { destination: 'local' } : {}) })
      closePopovers()
    }
  function projectionDisplay(name, version) {
    return [name, version].filter(Boolean).join(' · ')
  }
  function renderProjectionEngines(normal, state) {
    const menu = $('projection-engine-menu')
    const session = sessions[active],
      locked = normal && automaticDownstream(session)
    const external = normal && standaloneMaf(session) && !downstreamSource(session)
    menu.hidden = !normal || locked
    if (menu.hidden) menu.open = false
    const fixed = $('projection-engine-fixed')
    fixed.hidden = !locked
    setText(fixed, translate('ui.r261MaxAutomatic'))
    const profile = $('downstream-profile-menu')
    profile.hidden =
      !external ||
      !normal ||
      state.projection === 'one-to-one' ||
      projectionBackend(state).id !== modernProjectionId
    if (profile.hidden) profile.open = false
    const currentProfile = downstreamProfiles.includes(state.downstreamProfile)
      ? state.downstreamProfile
      : 'auto'
    const autoText = translate('ui.downstreamAuto')
    setText($('downstream-profile-value'), currentProfile === 'auto' ? autoText : currentProfile)
    const select = $('downstream-profile')
    select.options[0].textContent = autoText
    select.value = currentProfile
    setText($('downstream-profile-title'), translate('ui.downstreamProfile'))
    const addMaf = $('add-raw-maf')
    setText(addMaf, translate('ui.importRawMaf'))
    const ucscOptions = $('ucsc-options-menu')
    const current = projectionBackend(state)
    ucscOptions.hidden =
      locked ||
      !normal ||
      current.id !== ucscProjectionId ||
      !projectionRunnable(current, 'one-to-one')
    if (ucscOptions.hidden) ucscOptions.open = false
    if (!normal) return false
    const method = state.projection ?? 'one-to-one'
    const display = projectionDisplay(current.name, current.version)
    setText($('projection-engine-label'), display)
    menu
      .querySelector('summary')
      .setAttribute(
        'aria-label',
        projectionText('构链算法 · ', 'Chaining algorithm · ') + display
      )
    const actions = [...projectionEngines]
    if (!actions.some((engine) => engine.id === ucscProjectionId)) {
      actions.push({ id: ucscProjectionId, name: projectionName(ucscProjectionId), methods: [] })
    }
    const options = $('projection-engine-options')
    const focusedId = options.contains(document.activeElement)
      ? document.activeElement.dataset.projectionEngine
      : null
    const nodes = actions.map((engine) => {
      const button = document.createElement('button')
      button.type = 'button'
      button.dataset.projectionEngine = engine.id
      button.disabled = !engine.methods?.some((method) => projectionRunnable(engine, method))
      button.setAttribute('aria-pressed', String(current.id === engine.id))
      setText(button, projectionDisplay(engine.name ?? projectionName(engine.id), engine.version))
      button.onclick = () => {
        const next = projectionRunnable(engine, method)
          ? method
          : engine.methods.find((item) => projectionRunnable(engine, item))
        if (!next) return
        menu.open = false
        change({
          projectionEngineId: engine.id,
          projection: next,
          projectionParameters:
            engine.id === ucscProjectionId && current.id === engine.id
              ? state.projectionParameters
              : undefined,
        })
        menu.querySelector('summary').focus()
      }
      return button
    })
    options.replaceChildren(...nodes)
    if (focusedId && menu.open)
      nodes.find((node) => node.dataset.projectionEngine === focusedId && !node.disabled)?.focus()
    const hasUCSC = actions.some(
      (engine) => engine.id === ucscProjectionId && projectionRunnable(engine, 'one-to-one')
    )
    const note = $('projection-engine-note')
    note.hidden = hasUCSC
    setText($('ucsc-parameters-label'), projectionText('UCSC 参数', 'UCSC parameters'))
    $('ucsc-linear-gap').options[0].textContent = projectionText('请选择', 'Select a model')
    const importOption = $('import-projection-engine')
    importOption.hidden = typeof lia.importProjectionEngine !== 'function'
    setText(importOption, projectionText('载入构链模块…', 'Load chaining module…'))
    if (!ucscOptions.hidden) {
      const values = { ...defaultUcsc, ...state.projectionParameters }
      for (const [key, id] of Object.entries(ucscFields)) {
        const field = $(id)
        field.value = values[key] ?? ''
      }
    }
    setText(
      note,
      projectionText(
        '当前安装未配置可运行的 UCSC best-chain。',
        'UCSC best-chain is not configured in this installation.'
      )
    )
    for (const button of document.querySelectorAll('[data-projection]'))
      button.disabled = !projectionRunnable(current, button.dataset.projection)
    return Boolean(current.methods?.some((method) => projectionRunnable(current, method)))
  }
  $('import-projection-engine').onclick = safe(async () => {
    if (typeof lia.importProjectionEngine !== 'function') return
    closePopovers()
    const result = await lia.importProjectionEngine()
    if (!result || !Array.isArray(result.projectionEngines)) return
    projectionEngines = result.projectionEngines
    const engine = projectionEngines.find((item) => item.id === result.id)
    const method = engine?.methods?.find((item) => projectionRunnable(engine, item))
    if (settings().operation === 'normalize' && method) {
      change({ projectionEngineId: engine.id, projection: method, projectionParameters: undefined })
    } else composer()
  })
  for (const [key, id] of Object.entries(ucscFields))
    $(id).oninput = (event) => {
      const state = settings()
      if (
        state.operation !== 'normalize' ||
        projectionBackend(state).id !== ucscProjectionId ||
        !projectionRunnable(projectionBackend(state), 'one-to-one')
      )
        return
      const control = event.currentTarget
      const value =
        control.type !== 'number'
          ? control.value
          : control.validity.valid && Number.isFinite(control.valueAsNumber)
            ? control.valueAsNumber
            : null
      change(
        { projectionParameters: { ...defaultUcsc, ...state.projectionParameters, [key]: value } },
        false
      )
      updateSend()
    }
  for (const node of document.querySelectorAll('[data-projection]'))
    node.onclick = () => {
      change({ projection: node.dataset.projection })
      closePopovers()
    }
  function renderEngines() {
    const remote = remoteExecution()
    $('engine-menu').hidden = remote
    $('remote-engine-state').hidden = !remote
    if (remote) {
      const server = utilities.connection()
      const sameServer = server?.key === settings().serverKey
      const label = $('remote-engine-state')
      setText(label, translate('tasks.server', (sameServer && server.version) || 'LIA1.0.0'))
      label.title = sameServer
        ? [server.hostname, server.engine].filter(Boolean).join(' · ')
        : translate('tasks.taskServerDisconnected')
      label.classList.toggle('error', !sameServer || !server?.engineReady)
      return
    }
    const selected = engines.find((engine) => engine.id === settings().engineId) || engines[0]
    setText($('engine-name'), selected?.name || translate('tasks.chooseAligner'))
    $('engine-state').classList.toggle('error', Boolean(selected?.error))
    $('engine-state').setAttribute(
      'aria-label',
      [
        selected?.name || translate('tasks.aligner'),
        translate('tasks.switchAligner'),
        translateMessage(selected?.error),
      ]
        .filter(Boolean)
        .join(' · ')
    )
    $('engine-options').replaceChildren(
      ...engines.map((engine) => {
        const button = document.createElement('button')
        setText(button, engine.name + (selected?.id === engine.id ? ' ✓' : ''))
        button.disabled = Boolean(engine.error)
        if (engine.error) button.title = translateMessage(engine.error)
        button.onclick = () => {
          change({ engineId: engine.id })
          closePopovers()
        }
        return button
      })
    )
  }
  $('engine-import').onclick = safe(async () => {
    const result = await lia.importEngine()
    if (!result) return
    engines = result.engines
    change({ engineId: result.id })
    closePopovers()
  })

  async function refreshTopology() {
    const topology = await lia.topology()
    if (!cpu) {
      draft.cpus = topology.recommended.slice(0, 64)
    }
    cpu = topology
    renderCPU()
    utilities.localChanged()
  }
  function refreshTaskCPU() {
    return remoteExecution() ? utilities.refresh() : refreshTopology()
  }
  $('refresh').onclick = safe(refreshTaskCPU)
  function connectTask() {
    const required = remoteExecution() ? settings().serverKey : null
    closePopovers()
    utilities.connect(
      translate('tasks.afterConnectingYouWillReturnToThis'),
      () => {
        if (settings().operation === 'align') selectServer()
        $('core-menu').open = true
        $('core-menu').querySelector('summary').focus({ preventScroll: true })
      },
      required
    )
  }
  $('task-connect').onclick = connectTask
  $('task-server-status').onclick = connectTask
  $('remote-attachments').onclick = safe(async () => {
    closePopovers()
    await utilities.pickRemote()
  })
  $('task-fasta-tool').onclick = safe(async () => {
    closePopovers()
    const files = sessions[active]?.files
    const side = ['query', 'target'].find(
      (name) => files?.[name] && files[name].location !== 'server'
    )
    await fastaPanel.openInput(side ? { session: active, side } : null)
  })
  $('task-batch').onclick = safe(async () => {
    closePopovers()
    const files = sessions[active]?.files
    await utilities.fromTask(active, files?.query || files?.target)
  })
  $('task-queue').onclick = () => {
    if (batchHistory[0]) utilities.openQueue(batchHistory[0].id)
  }
  $('return-batch').onclick = () => {
    if (sessions[active]?.batchId) utilities.openQueue(sessions[active].batchId)
  }
  $('task-destination').onchange = () => {
    if ($('task-destination').value === 'local') change({ destination: 'local' })
    else selectServer()
  }
  function selectServer() {
    const server = utilities.connection()
    if (!server) return
    const state = settings()
    const valid = server.cores.flatMap((core) => core.threads.map((thread) => thread.id))
    const saved =
      state.serverKey === server.key
        ? (state.serverCpus || []).filter((id) => valid.includes(id))
        : []
    const chosen = saved.length ? saved : server.recommended
    change({
      destination: 'server',
      operation: 'align',
      serverKey: server.key,
      serverCpus: chosen.slice(0, 64),
    })
  }
  function remoteExecution() {
    return settings().destination === 'server' && settings().operation === 'align'
  }
  $('recommended').onclick = () => {
    const remote = remoteExecution()
    const cpus = (remote ? utilities.connection()?.recommended : cpu?.recommended) || []
    change({ [remote ? 'serverCpus' : 'cpus']: cpus.slice(0, 64) })
  }
  // Use a template for the hardware's digit count, independent of the load mode.
  const sampleCpuDigits = (count) => '8'.repeat(String(Math.max(1, count)).length)
  function renderCPU() {
    const remote = remoteExecution(),
      connection = utilities.connection()
    const destination = $('task-destination')
    setText(
      destination.options[1],
      connection ? connection.hostname : translate('ui.serverDisconnected')
    )
    destination.options[1].disabled = !connection || settings().operation === 'normalize'
    destination.value = remote ? 'server' : 'local'
    $('task-connect').hidden = Boolean(connection)
    $('cores').hidden = remote
    $('task-server-cpus').hidden = !remote || !connection
    $('recommended').disabled = remote && !connection
    setText(
      $('core-hint'),
      remote ? translate('tasks.clickToSelectLogicalCpus') : translate('ui.clickToCycleThrough01Or')
    )
    if (remote) {
      const selected = settings().serverKey === connection?.key ? settings().serverCpus || [] : []
      setText(
        $('cpu-label'),
        connection
          ? translate('tasks.serverThreads', selected.length)
          : translate('tasks.serverCores')
      )
      $('cpu-label-reserve').textContent = connection
        ? translate(
            'tasks.serverThreads',
            sampleCpuDigits(Math.max(connection.logical || 1, selected.length))
          )
        : translate('tasks.serverCores')
      setText(
        $('cpu-meta'),
        connection
          ? translate(
              'tasks.coresLogicalCpus',
              connection.hostname,
              connection.cores.length,
              connection.logical
            )
          : translate('tasks.reconnectToTheServerOrSwitchTo')
      )
      utilities.cpuPicker($('task-server-cpus'), connection, selected, (ids) => {
        if (ids.length > 64) {
          message(translate('tasks.aRunCanUseUpTo64'))
          return
        }
        change({ serverCpus: ids, serverKey: connection.key })
      })
      return
    }
    const chosen = settings().cpus
    setText(
      $('cpu-label'),
      chosen.length
        ? translate('tasks.coresThreads', cpuCount(chosen), chosen.length)
        : translate('ui.cores')
    )
    $('cpu-label-reserve').textContent = cpu
      ? translate(
          'tasks.coresThreads',
          sampleCpuDigits(Math.min(cpu.cores.length, 64)),
          sampleCpuDigits(Math.min(cpu.logical, 64))
        )
      : translate('ui.cores')
    if (!cpu) return
    setText(
      $('cpu-meta'),
      translate('tasks.availableCoresWindowsLogicalProcessors', cpu.cores.length, cpu.logical)
    )
    const grid = $('cores')
    if (
      grid.children.length !== cpu.cores.length ||
      [...grid.children].some((node, index) => node.dataset.id !== cpu.cores[index].id)
    ) {
      grid.replaceChildren(
        ...cpu.cores.map((core, index) => {
          const button = document.createElement('button')
          button.className = 'core'
          button.dataset.id = core.id
          button.dataset.index = index
          button.append(document.createElement('strong'), document.createElement('small'))
          button.onclick = (event) => {
            if (event.detail !== 0) return
            const level = (+button.dataset.state + 1) % (Math.min(2, core.threads.length) + 1)
            applyCore(core, level, true)
          }
          return button
        })
      )
    }
    cpu.cores.forEach((core, index) => {
      const button = grid.children[index]
      const selected = core.threads.filter((thread) => chosen.includes(thread.id)).length
      const sampled = core.threads.filter((thread) => thread.busy !== null)
      const utilization = sampled.length
        ? Math.round(sampled.reduce((n, t) => n + t.busy, 0) / sampled.length) + '%'
        : '—'
      const label =
        new Set(cpu.cores.map((c) => c.group)).size > 1
          ? core.group + ':' + core.core
          : String(index + 1).padStart(2, '0')
      setText(button.children[0], label)
      setText(button.children[1], selected + 'T · ' + utilization)
      button.dataset.state = selected
      button.title = translate('tasks.coreCpuUsage', label, utilization)
      button.setAttribute('aria-label', translate('tasks.coreThreadsSelected', label, selected))
    })
  }
  function cpuCount(threads) {
    return (
      cpu?.cores.filter((core) => core.threads.some((thread) => threads.includes(thread.id)))
        .length || threads.length
    )
  }
  function applyCore(core, level, save = false) {
    const own = core.threads.map((thread) => thread.id)
    const group = cpu.cores
      .filter((x) => x.group === core.group)
      .flatMap((x) => x.threads.map((y) => y.id))
    let ids = settings().cpus.filter((id) => !own.includes(id) && group.includes(id))
    const cpus = [...ids, ...own.slice(0, level)]
    if (cpus.length > 64) {
      message(translate('tasks.aRunCanUseUpTo64'))
      return
    }
    if (save) change({ cpus })
    else {
      settings().cpus = cpus
      renderCPU()
      updateSend()
    }
  }
  $('cores').onpointerdown = (event) => {
    const button = event.target.closest('.core')
    if (!button || event.button !== 0) return
    event.preventDefault()
    const core = cpu.cores[+button.dataset.index]
    const level = (+button.dataset.state + 1) % (Math.min(2, core.threads.length) + 1)
    drag = { level, seen: new Set([core.id]), id: event.pointerId, sessionId: active }
    $('cores').setPointerCapture(event.pointerId)
    applyCore(core, level)
  }
  $('cores').onpointermove = (event) => {
    if (!drag || drag.id !== event.pointerId || drag.sessionId !== active) return
    const button = document.elementFromPoint(event.clientX, event.clientY)?.closest('.core')
    if (!button || drag.seen.has(button.dataset.id)) return
    drag.seen.add(button.dataset.id)
    const core = cpu.cores[+button.dataset.index]
    applyCore(core, Math.min(drag.level, core.threads.length))
  }
  function saveDrag(event) {
    if (!drag || drag.id !== event.pointerId) return
    const { sessionId } = drag
    drag = null
    if (sessionId) enqueueSettings(sessionId)
  }
  $('cores').onpointerup = saveDrag
  $('cores').onpointercancel = saveDrag
  $('cores').onlostpointercapture = saveDrag

  function inputKey(file) {
    if (!file) return ''
    if (file.location === 'server') return JSON.stringify([file.serverKey, file.path])
    return navigator.platform.startsWith('Win')
      ? file.path.replaceAll('/', '\\').toLowerCase()
      : file.path
  }
  function attachments(session) {
    return session?.attachments || [session?.files.query, session?.files.target].filter(Boolean)
  }
  function pendingTargets(session) {
    const sent = new Set((session.series?.items || []).map((item) => inputKey(item.file)))
    return attachments(session).filter(
      (file) => inputKey(file) !== session.reference && !sent.has(inputKey(file))
    )
  }
  const seriesActive = (session) => ['running', 'stopping'].includes(session?.series?.state)
  function pairedFiles(session, normal) {
    if (normal && session?.series) {
      const source = session.jobs.find(
        (job) =>
          job.operation === 'align' &&
          job.state === 'done' &&
          job.output === session.files.raw?.path
      )
      if (source) return [source.query, source.target]
      const target = session.series.items[0]?.file
      if (target && session.series.items.every((item) => inputKey(item.file) === inputKey(target)))
        return [session.series.reference, target]
      return []
    }
    return [session?.files.query, session?.files.target]
  }

  function fileChip(kind, file, session, choice = false) {
    const chip = document.createElement('div')
    chip.className = 'file-chip'
    chip.title = file.path
    const info = document.createElement('span'),
      ready = document.createElement('small')
    info.className = 'info'
    const rawJob =
      kind === 'raw' &&
      session.jobs.find((job) => job.operation === 'align' && job.output === file.path)
    const label = rawJob ? translate('tasks.rawAlignment', rawJob.tier) : file.name
    // Size file chips to the actual name and state in the selected language.
    info.textContent = label
    const key = inputKey(file),
      reference = choice && key === session.reference
    const role =
      kind === 'raw' && /\.maf(?:\.gz)?$/i.test(file.path)
        ? 'MAF'
        : choice
          ? reference
            ? translate('tasks.fixedReference')
            : translate('tasks.candidateTarget')
          : translate(
              {
                query: 'tasks.query',
                target: 'tasks.target',
                raw: 'tasks.alignmentDirectory',
                pending: 'tasks.unsubmittedTarget',
              }[kind]
            )
    const location = file.location === 'server' ? translate('tasks.server2') : ''
    const state =
      !choice && kind !== 'pending'
        ? session.locked && kind !== 'raw'
          ? translate('tasks.locked')
          : translate('tasks.ready')
        : ''
    ready.textContent = joinLabels([role, location, state], '')
    info.append(ready)
    chip.append(
      icon(kind === 'raw' ? 'folder' : session.locked && kind !== 'pending' ? 'lock' : 'file'),
      info
    )
    if (choice) {
      const pick = document.createElement('button')
      pick.type = 'button'
      pick.className = 'attachment-reference'
      setText(pick, reference ? translate('tasks.reference') : translate('tasks.setAsReference'))
      pick.setAttribute('aria-label', translate('tasks.setAsReference2', file.name))
      pick.setAttribute('aria-pressed', String(reference))
      pick.onclick = safe(() => editAttachments(session.id, { reference: key }, 'reference', key))
      chip.classList.toggle('is-reference', reference)
      chip.append(pick)
    }
    if (kind === 'raw' || kind === 'pending' || !session.locked) {
      const remove = document.createElement('button')
      remove.type = 'button'
      setText(remove, '×')
      remove.setAttribute('aria-label', translate('tasks.remove', label))
      remove.onclick = safe(() =>
        choice || kind === 'pending'
          ? editAttachments(session.id, { remove: key })
          : setFile(session.id, kind, null)
      )
      chip.append(remove)
    }
    return chip
  }
  async function setFile(id, kind, file) {
    const entry = await lia.sessionFile(id, kind, file)
    const prior = sessions[id]
    sessions[id] = { ...entry, settings: prior.settings }
    if (id === active) render()
  }
  async function editAttachments(id, patch, focus, key) {
    const entry = await lia.sessionAttachments(id, patch)
    sessions[id] = { ...entry, settings: sessions[id].settings }
    if (id === active) {
      render()
      if (focus === 'reference') {
        const file = attachments(entry).find((file) => inputKey(file) === key)
        if (file)
          [...$('files').querySelectorAll('.attachment-reference')]
            .find(
              (button) =>
                button.getAttribute('aria-label') === translate('tasks.setAsReference2', file.name)
            )
            ?.focus()
      }
    }
  }
  async function choose(kind) {
    closePopovers()
    if (kind === 'raw-maf') {
      const file = await lia.chooseFile('raw-maf')
      if (!file) return
      if (!active || sessions[active]?.locked) {
        const entry = await lia.newSession(newTaskSettings())
        sessions[entry.id] = entry
        active = entry.id
      }
      change({
        operation: 'normalize',
        destination: 'local',
        projectionEngineId: modernProjectionId,
        downstreamProfile: 'auto',
        projection: 'one-to-one',
        projectionParameters: undefined,
      })
      await setFile(active, 'raw', file)
      useSession(active)
      return
    }
    const id = active || (await create())
    if (!id) return
    if (kind === 'fasta') {
      const files = await lia.chooseFile('fasta')
      if (files?.length) await editAttachments(id, { add: files })
      return
    }
    if ((kind === 'query' || kind === 'target') && sessions[id].locked) return
    const file = await lia.chooseFile(kind)
    if (file) await setFile(id, kind, file)
  }
  function editableFiles() {
    const session = sessions[active]
    return session?.series
      ? { query: session.series.reference, lockedReference: true }
      : !session?.locked
        ? session?.files || {}
        : {}
  }
  async function useRemoteFiles(files, additional = []) {
    if (!Object.keys(files).length && !additional.length) return
    if (sessions[active]?.series?.settings.destination === 'local')
      throw new Error(translate('tasks.thisSeriesRunsLocallyDownloadTheFasta'))
    if (!active || (sessions[active].locked && !sessions[active].series)) {
      const state = structuredClone(settings())
      const names = { query: files.query?.name, target: files.target?.name }
      const entry = await lia.newSession(state, names)
      sessions[entry.id] = entry
      active = entry.id
    }
    selectServer()
    const id = active
    for (const [kind, file] of Object.entries(files)) await setFile(id, kind, file)
    if (additional.length) await editAttachments(id, { add: additional })
    useSession(id)
  }
  async function useLocalFasta(side, file) {
    if (!active || (sessions[active].locked && (!sessions[active].series || side !== 'target'))) {
      const entry = await lia.newSession(newTaskSettings())
      sessions[entry.id] = entry
      active = entry.id
    }
    change({ operation: 'align' })
    await setFile(active, side, file)
    useSession(active)
  }
  for (const node of document.querySelectorAll('[data-file],[data-quick]'))
    node.onclick = safe(() => choose(node.dataset.file ?? node.dataset.quick))
  $('add-attachments').onclick = safe(() => choose('fasta'))
  $('swap-files').onclick = safe(async () => {
    const session = sessions[active]
    if (!session || session.locked || session.series || attachments(session).length !== 2) return
    const { query, target } = session.files
    if (!query || !target) return
    await setFile(active, 'query', target)
    await setFile(active, 'target', query)
    window.liaMotion.confirm($('files'))
  })

  function updateSend() {
    const session = sessions[active],
      state = settings()
    const normal = state.operation === 'normalize'
    const serial = session && !normal && (session.series || attachments(session).length > 2)
    const inputs = serial
      ? [session.files.query, ...pendingTargets(session)]
      : pairedFiles(session, normal)
    const ready = inputs.length >= 2 && inputs.every(Boolean)
    const engine = engines.find((item) => item.id === (state?.engineId || 'bundled'))
    const remote = utilities.connection(),
      onServer = remoteExecution()
    const chosen = onServer ? state.serverCpus || [] : state.cpus
    const chainingBackend = normal ? projectionBackend(state) : null
    const projectionMethod = state.projection ?? 'one-to-one'
    const canRun = normal
      ? projectionRunnable(chainingBackend, projectionMethod) &&
        !onServer &&
        inputs.every((file) => file?.location !== 'server')
      : onServer
        ? remote?.engineReady &&
          remote.writable &&
          remote.key === state.serverKey &&
          inputs.every((file) =>
            file?.location === 'server' ? file.serverKey === remote.key : remote.sftp
          )
        : engine && !engine.error && inputs.every((file) => file?.location !== 'server')
    const running = session?.jobs.some((job) => job.state === 'running')
    const invalidUCSC = chainingBackend?.id === ucscProjectionId && !ucscOptionsValid(state)
    const invalidAuto = !normal && state.tier === 'Auto' && !autoAvailable(state)
    $('send').disabled =
      invalidAuto ||
      !ready ||
      !chosen.length ||
      !canRun ||
      invalidUCSC ||
      sending ||
      chosen.length > 64 ||
      (normal && !session?.files.raw) ||
      (!serial && (running || seriesActive(session))) ||
      (serial && session.series?.state === 'stopping')
    const label = serial
      ? session.series
        ? translate('tasks.submitAdditionalTargets')
        : translate('tasks.startSerialAlignment')
      : translate('ui.submitTask')
    $('send').setAttribute('aria-label', label)
    const reason = invalidAuto
      ? translate('tasks.checkTheExecutionLocationInputFilesAnd')
      : normal && !projectionRunnable(chainingBackend, projectionMethod)
        ? translateMessage(chainingBackend?.error) ||
          projectionText('当前构链算法不可用。', 'This chaining algorithm is unavailable.')
        : invalidUCSC
          ? projectionText(
              '请检查 UCSC 参数并选择 linearGap。',
              'Check the UCSC parameters and select a linearGap model.'
            )
          : !chosen.length
            ? translate('tasks.selectAtLeast1CpuCore')
            : chosen.length > 64
              ? translate('tasks.aRunCanUseUpTo64')
              : ready && !canRun
                ? onServer
                  ? translate('tasks.theTaskServerIsDisconnectedOrNot')
                  : translate('tasks.checkTheExecutionLocationInputFilesAnd')
                : ''
    $('send').title = reason || label + ' (Ctrl+Enter)'
    if (reason && session && (ready || !chosen.length)) setText($('composer-label'), reason)
  }
  function composer() {
    const session = sessions[active]
    const state = settings()
    const normal = state.operation === 'normalize'
    const group = session && (session.series || attachments(session).length > 2)
    const locked = Boolean(session?.series && !normal)
    const last = session?.jobs.at(-1)
    setText($('task-label'), normal ? translate('ui.normalize') : translate('tasks.alignmentMode'))
    const chainingHelp = projectionText(
      '串联局部比对，按一对一或指定方向筛选。',
      'Chain local alignments and select one-to-one or directional mappings.'
    )
    document.querySelector('[data-operation=normalize]').title = chainingHelp
    $('task-label').title = normal ? chainingHelp : ''
    $('tier-menu').hidden = $('load').hidden = normal
    $('load').setAttribute('aria-pressed', String(state.load === 'low'))
    setText($('load-label'), state.load === 'low' ? 'Low' : 'Preload')
    $('projection-menu').hidden = !renderProjectionEngines(normal, state)
    setText(
      $('projection-label'),
      translate(projections[state.projection] ?? projections['one-to-one'])
    )
    $('export-command').disabled =
      !last ||
      Boolean(last.remote) ||
      [ucscProjectionId, ...adaptiveProjectionIds].includes(last.projectionEngineId)
    setText(
      $('composer-label'),
      !session
        ? translate('tasks.setParametersBeforeCreatingAnAlignmentOr')
        : normal
          ? translate('tasks.preparingRawAlignmentNormalization')
          : locked
            ? pendingTargets(session).length
              ? translate('tasks.unsentTargetsWillBeAddedToThe', pendingTargets(session).length)
              : translate('tasks.referenceAndSettingsAreLockedYouCan')
            : group
              ? session.reference
                ? translate('tasks.pairsSameSettingsRunInTheOrder', pendingTargets(session).length)
                : translate('tasks.chooseSetAsReferenceOnOneOf')
              : session.files.query && session.files.target
                ? translate('tasks.bothFastaFilesAreReadyPressCtrl')
                : session.files.query
                  ? translate('tasks.addOneTargetFastaToStartThe')
                  : session.files.target
                    ? translate('tasks.addOneQueryFastaToStartThe')
                    : translate('tasks.addOrDropFastaFiles')
    )
    $('add-attachments').hidden = normal || Boolean(session?.locked && !session.series)
    setText(
      $('add-attachments').lastElementChild,
      locked ? translate('tasks.addTargetFasta') : translate('ui.addFasta')
    )
    $('swap-files').hidden = Boolean(
      normal || group || session?.locked || !session?.files?.query || !session?.files?.target
    )
    const hasChainingPair = session?.series && pairedFiles(session, true).length === 2
    document.querySelector('[data-operation=normalize]').disabled = Boolean(
      group && (seriesActive(session) || !hasChainingPair)
    )
    for (const node of document.querySelectorAll('[data-file],[data-quick]')) {
      const kind = node.dataset.file ?? node.dataset.quick
      node.hidden = Boolean(group && ['query', 'target'].includes(kind))
      node.disabled =
        kind !== 'raw' && Boolean(session?.locked && (kind !== 'fasta' || !session.series))
    }
    const pairs = pairedFiles(session, normal)
    const visible =
      group && !normal
        ? (locked ? pendingTargets(session) : attachments(session)).map((file) =>
            fileChip('pending', file, session, !locked)
          )
        : [
            ['query', pairs[0]],
            ['target', pairs[1]],
            ['raw', normal && session?.files.raw],
          ]
            .filter(([, file]) => file)
            .map(([kind, file]) => fileChip(kind, file, session))
    $('files').replaceChildren(...visible)
    renderStrength()
    renderCPU()
    renderEngines()
    if (normal) $('engine-menu').hidden = $('remote-engine-state').hidden = true
    if (locked)
      $('tier-menu').hidden =
        $('load').hidden =
        $('core-menu').hidden =
        $('engine-menu').hidden =
        $('remote-engine-state').hidden =
          true
    else $('core-menu').hidden = false
    $('task-output-options').hidden = locked || remoteExecution()
    $('series-params').hidden = !locked
    if (locked) {
      const threads = state.destination === 'server' ? state.serverCpus : state.cpus
      setText(
        $('series-params'),
        joinLabels(
          [
            state.destination === 'server' ? translate('tasks.server3') : translate('ui.local'),
            state.tier,
            state.load === 'low' ? 'Low' : 'Preload',
            translate('tasks.threads', threads.length),
            translate('tasks.locked2'),
          ],
          ' · '
        )
      )
    }
    updateSend()
    renderContext()
  }
  $('export-command').onclick = safe(async () => {
    closePopovers()
    const job = sessions[active]?.jobs.at(-1)
    if (job && (await lia.exportCommand(job.id))) message(translate('tasks.commandExported'))
  })
  async function send() {
    if ($('send').disabled) return
    closePopovers()
    const id = active,
      state = structuredClone(settings()),
      session = sessions[id]
    sending = true
    updateSend()
    try {
      await saving.get(id)
      const [query, target] = pairedFiles(session, state.operation === 'normalize')
      const projectionParameters =
        state.operation === 'normalize' && state.projectionEngineId === ucscProjectionId
          ? { ...defaultUcsc, ...state.projectionParameters }
          : undefined
      await lia.run(id, {
        ...state,
        projectionParameters,
        query: query?.path,
        target: target?.path,
        raw: session.files.raw?.path,
      })
      window.liaMotion.taskSent($('send'))
    } catch (error) {
      message(error.message)
    } finally {
      sending = false
      updateSend()
    }
  }
  $('downstream-profile').onchange = (event) => {
    const value = event.target.value
    if (downstreamProfiles.includes(value)) change({ downstreamProfile: value })
    $('downstream-profile-menu').open = false
    $('downstream-profile-menu').querySelector('summary').focus()
  }
  $('send').onclick = send

  function el(tag, cls, value) {
    const node = document.createElement(tag)
    if (cls) node.className = cls
    if (value) setText(node, value)
    return node
  }
  function action(text, work, symbol) {
    const btn = el('button', 'target-button')
    if (symbol) btn.append(icon(symbol))
    btn.append(document.createTextNode(text))
    btn.onclick = safe(work)
    return btn
  }
  function duration(sec) {
    if (sec >= 3600)
      return translate('tasks.hMin', Math.floor(sec / 3600), Math.floor((sec % 3600) / 60))
    if (sec >= 60) return translate('tasks.minS', Math.floor(sec / 60), Math.floor(sec % 60))
    return sec < 1 ? translate('tasks.1S') : translate('tasks.s', Math.floor(sec))
  }
  function updateClocks() {
    for (const node of document.querySelectorAll('[data-job-clock]')) {
      const job = sessions[active]?.jobs.find((item) => item.id === node.dataset.jobClock)
      if (!job) continue
      const elapsed = (Date.now() - job.started) / 1000
      const time = translate('tasks.elapsed', duration(elapsed))
      const p = job.progress
      const sampled =
        Number.isFinite(p?.remaining) && p?.at ? p.remaining - (Date.now() - p.at) / 1000 : null
      const left = p?.phase === 'finalizing' ? null : sampled
      const phase = translate(
        p?.phase === 'preparing'
          ? 'desktop.preparingTheTask'
          : p?.phase === 'finalizing'
            ? 'tasks.finalizingResults'
            : 'tasks.running2'
      )
      if (Number.isInteger(p?.total) && p.total > 0 && p.done < p.total)
        setText(
          node,
          translate(
            'tasks.sequencePairs',
            time,
            p.done,
            p.total,
            left > 0 ? translate('tasks.aboutLeft', duration(Math.ceil(left))) : ''
          )
        )
      else if (left > 0)
        setText(node, translate('tasks.aboutLeft2', time, duration(Math.ceil(left))))
      else setText(node, joinLabels([time, phase], ' · '))
    }
  }
  setInterval(updateClocks, 1000)
  function renderJobProgress(track, progress) {
    const determinate =
      Number.isInteger(progress?.total) && progress.total > 0 && Number.isInteger(progress.done)
    track.classList.toggle('indeterminate', !determinate)
    track.firstElementChild.style.width = determinate
      ? Math.min(100, (progress.done * 100) / progress.total) + '%'
      : ''
  }
  function seriesSummary(session) {
    const { series } = session
    const bubble = el('section', 'user-msg series-message'),
      details = el('details', 'series-attachments')
    details.open = expandedSeries.has(session.id)
    details.ontoggle = () => {
      if (!details.isConnected) return
      if (details.open) expandedSeries.add(session.id)
      else expandedSeries.delete(session.id)
    }
    const header = el('summary', 'series-summary'),
      stack = el('span', 'attachment-stack')
    stack.setAttribute('aria-hidden', 'true')
    const files = [series.reference, ...series.items.map((item) => item.file)]
    files.slice(0, 3).forEach((file, index) => {
      const dot = el('span', 'attachment-dot')
      dot.append(icon(index === 0 ? 'lock' : 'file'))
      stack.append(dot)
    })
    if (files.length > 3)
      stack.append(el('span', 'attachment-dot attachment-remainder', '+' + (files.length - 3)))
    const finished = series.items.filter(
      (item) => !['queued', 'running'].includes(item.state)
    ).length
    header.append(
      stack,
      el(
        'strong',
        '',
        translate('tasks.1ToTargets', series.items.length === 1 ? '1' : 'N', series.items.length)
      ),
      icon('chevron')
    )
    const rows = el('ol', 'series-detail')
    const status = {
      queued: translate('tasks.queued'),
      running: translate('tasks.running2'),
      done: translate('tasks.completed'),
      failed: translate('tasks.failed'),
      cancelled: translate('tasks.canceled'),
      interrupted: translate('tasks.interrupted'),
    }
    const line = (file, label, index, error) => {
      const row = el('li', 'series-file-line')
      row.style.setProperty('--attachment-index', Math.min(index, 6))
      row.append(
        icon(index === 0 ? 'lock' : 'file'),
        el('span', 'series-file-name', file.name),
        el('small', '', label)
      )
      row.title = file.path + (error ? ' · ' + translateMessage(error) : '')
      return row
    }
    rows.append(line(series.reference, translate('tasks.fixedReference'), 0))
    rows.append(
      ...series.items.map((item, index) =>
        line(item.file, index + 1 + ' · ' + status[item.state], index + 1, item.error)
      )
    )
    details.append(header, rows)
    const footer = el('div', 'series-message-footer')
    footer.append(
      el(
        'span',
        '',
        translate(
          'tasks.finished2',
          finished,
          series.items.length,
          series.state === 'interrupted'
            ? translate('tasks.runInterrupted')
            : translate('tasks.runningInOrder')
        )
      )
    )
    if (seriesActive(session)) {
      const stop = action(
        series.state === 'stopping' ? translate('tasks.canceling') : translate('tasks.cancelQueue'),
        () => lia.cancel(session.id)
      )
      stop.disabled = series.state === 'stopping'
      footer.append(stop)
    }
    bubble.append(details, footer)
    return bubble
  }
  function transcript() {
    const session = sessions[active],
      jobs = session?.jobs || []
    $('welcome').hidden = Boolean(jobs.length || session?.series)
    const content = jobs.map((job) => {
      const normal = job.operation === 'normalize'
      const label = normal ? translate('ui.normalize') : translate('tasks.alignment')
      const exchange = el('section', 'exchange')
      exchange.id = 'run-' + job.id
      const itemIndex = session.series?.items.findIndex((item) => item.jobId === job.id) ?? -1
      const user = el(
        'div',
        'user-msg',
        normal
          ? job.raw
            ? translate('tasks.normalize', job.raw.split(/[\\/]/).at(-1))
            : translate('tasks.normalizeThisResult')
          : translate('tasks.align', job.query.name, job.target.name)
      )
      const response = el('div', 'response')
      const content = el('div', 'reply-content'),
        header = el('div', 'reply-title')
      const running = job.state === 'running'
      if (running) header.append(el('i', 'spinner'))
      else if (job.state === 'done') header.append(icon('check'))
      const status = {
        running: translate('tasks.started', label),
        done: translate('tasks.completed2', label),
        cancelled: translate('tasks.canceled'),
        failed: translate('tasks.failed2', label),
      }
      const noKentChains =
        job.state === 'done' &&
        job.projectionEngineId === ucscProjectionId &&
        ['no_alignments', 'no_chains'].includes(job.projectionResultState)
      header.append(
        el('b', '', noKentChains ? translate('tasks.ucscNoChains') : status[job.state]),
        el(
          'time',
          '',
          new Date(job.started).toLocaleTimeString(getLanguage(), {
            hour: '2-digit',
            minute: '2-digit',
          })
        )
      )
      const fixedProfile = adaptiveProjectionIds.includes(job.projectionEngineId)
        ? job.downstreamProfile === 'auto'
          ? translate('ui.downstreamAuto')
          : job.downstreamProfile
        : null
      const parts = [
        (normal && projectionDisplay(job.projectionEngineName, job.projectionEngineVersion)) ||
          job.engineName ||
          'LIA1.0.0',
        translate('tasks.coresThreads2', job.coreCount || cpuCount(job.cpus), job.cpus.length),
      ]
      if (fixedProfile) parts.push(fixedProfile)
      if (job.remote) parts.unshift(job.remote.hostname)
      if (normal) parts.push(translate(projections[job.projection]))
      else parts.push(tierLabel(job.tier), job.load === 'low' ? 'Low' : 'Preload')
      content.append(header)
      if (itemIndex >= 0)
        content.append(el('div', 'series-result-target', itemIndex + 1 + ' · ' + job.target.name))
      content.append(el('div', 'reply-meta', parts.join(' · ')))
      if (noKentChains) content.append(el('div', 'reply-meta', translate('tasks.ucscNoChainsHint')))
      const actions = el('div', 'reply-actions')
      if (running) {
        const track = el('div', 'progressline')
        track.append(el('span'))
        renderJobProgress(track, job.progress)
        const timer = el('div', 'reply-meta')
        timer.dataset.jobClock = job.id
        content.append(track, timer)
        const sessionId = active
        actions.append(action(translate('ui.cancel'), () => lia.cancel(sessionId)))
      } else {
        if (job.duration != null)
          content.append(
            el('div', 'reply-meta', translate('tasks.duration', duration(job.duration)))
          )
        if (job.state === 'failed')
          content.append(
            el(
              'div',
              'reply-error',
              (job.exitCode == null ? '' : translate('tasks.exitCode', job.exitCode)) +
                (translateMessage(job.errorLine || job.error) || translate('tasks.seeTheRunLog'))
            )
          )
        if (job.state === 'done' && job.remote && !job.remote.assemblies) {
          const root = el('div', 'reply-meta', job.remote.root)
          root.title = job.remote.root
          content.append(root)
          if (syncing.has(job.id)) {
            actions.append(action(translate('tasks.cancelSync'), () => lia.cancelTransfer(job.id)))
            content.append(
              el('div', 'reply-meta', translate('tasks.syncingAlignmentFilesAndAssemblyLengths'))
            )
          } else {
            actions.append(
              action(
                translate('tasks.syncAndOpenInBrowser'),
                () => browser.openJob(job.id),
                'track'
              )
            )
            actions.append(
              action(
                translate('tasks.syncResultsToThisComputer'),
                async () => {
                  const sync = async () => {
                    syncing.add(job.id)
                    transcript()
                    try {
                      await lia.syncJob(job.id)
                    } finally {
                      syncing.delete(job.id)
                      transcript()
                    }
                  }
                  if (prepareResult(job.id, sync)) await sync()
                },
                'folder'
              )
            )
          }
        } else if (job.state === 'done') {
          actions.append(
            action(
              translate('tasks.openResultsFolder'),
              () => lia.openJob(job.id, 'output'),
              'folder'
            )
          )
          if (normal) {
            const kent = job.projectionEngineId === ucscProjectionId
            const hasChain = job.projectionResultState === 'complete'
            const files = kent
              ? [
                  'ucsc-chain.json',
                  'target.chrom.sizes',
                  'query.chrom.sizes',
                  ...(hasChain ? ['best.chain', 'best.net'] : []),
                ]
              : adaptiveProjectionIds.includes(job.projectionEngineId)
                ? [
                    'primary.maf',
                    'primary-edges.tsv',
                    'primary.chain',
                    'projection.json',
                    'selection.json',
                  ]
                : ['primary.maf', 'primary-edges.tsv', 'projection.json']
            for (const name of files) actions.append(action(name, () => lia.openJob(job.id, name)))
            if (!kent || hasChain)
              actions.append(
                action(translate('tasks.openInBrowser'), () => browser.openJob(job.id))
              )
          } else {
            if (!job.remote && ['maf', 'paf'].includes(job.outputFormat))
              actions.append(
                action(
                  job.outputFormat.toUpperCase(),
                  () => lia.openJob(job.id, 'export-' + job.outputFormat),
                  'folder'
                )
              )
            actions.append(action('pairs.tsv', () => lia.openJob(job.id, 'pairs.tsv')))
            actions.append(action(translate('tasks.openInBrowser'), () => browser.openJob(job.id)))
            if (
              !seriesActive(session) &&
              (!job.remote || (job.query.location !== 'server' && job.target.location !== 'server'))
            )
              actions.append(
                action(translate('tasks.normalizeThisResult'), async () => {
                  const id = active
                  await setFile(id, 'raw', {
                    path: job.output,
                    name: translate('tasks.rawAlignment', job.tier),
                  })
                  if (id === active)
                    change({
                      operation: 'normalize',
                      destination: 'local',
                      projectionEngineId: modernProjectionId,
                      downstreamProfile: 'auto',
                    })
                })
              )
          }
        }
        actions.append(action(translate('tasks.runLog'), () => lia.openJob(job.id, 'log')))
        if (
          !job.remote &&
          ![ucscProjectionId, ...adaptiveProjectionIds].includes(job.projectionEngineId)
        )
          actions.append(action(translate('tasks.exportCommand'), () => lia.exportCommand(job.id)))
      }
      content.append(actions)
      const badge = el('span', 'reply-tag')
      const logo = el('img')
      logo.src = avatarAsset(job.state === 'running')
      logo.alt = 'LIA'
      logo.width = 29
      logo.height = 29
      badge.append(logo)
      response.append(badge, content)
      if (itemIndex < 0) exchange.append(user)
      exchange.append(response)
      return exchange
    })
    if (session?.series) content.unshift(seriesSummary(session))
    $('messages').replaceChildren(...content)
    updateClocks()
  }
  function render() {
    renderHistory()
    composer()
    transcript()
  }
  function scrollLatest() {
    $('transcript').scrollTo({
      top: $('transcript').scrollHeight,
      behavior: matchMedia('(prefers-reduced-motion: reduce)').matches ? 'instant' : 'smooth',
    })
  }
  lia.onHistory((data) => {
    const removed = data.removed
    if (removed) {
      for (const id of removed.sessionIds) {
        delete sessions[id]
        expandedSeries.delete(id)
      }
      if (removed.batchId) utilities.forgetQueue(removed.batchId)
      if (active && !sessions[active]) {
        active = null
        const next = Object.values(sessions)
          .filter((s) => !s.batchId)
          .sort((a, b) => b.updated - a.updated)[0]
        if (next) useSession(next.id)
        else showTab('run')
      }
    }
    const priorLength = sessions[active]?.jobs.length || 0
    for (const [id, incoming] of Object.entries(data.sessions)) {
      const prior = sessions[id]
      const state = prior?.settings || incoming.settings
      const settings =
        incoming.series && state?.operation !== 'normalize'
          ? { ...incoming.series.settings }
          : state
      sessions[id] = { ...incoming, settings }
    }
    render()
    const jobs = sessions[active]?.jobs || []
    if (jobs.length > priorLength) {
      $('run-' + jobs.at(-1).id)?.classList.add('exchange-enter')
      scrollLatest()
    }
  })
  lia.onProgress(({ sessionId, id, ...progress }) => {
    const job = sessions[sessionId]?.jobs.find((item) => item.id === id)
    if (!job) return
    job.progress = progress
    if (active !== sessionId) return
    const track = $('run-' + id)?.querySelector('.progressline')
    if (track) renderJobProgress(track, progress)
    updateClocks()
  })
  lia.onError(message)

  try {
    const data = await lia.bootstrap()
    taskPreferences = { ...factoryPreferences, ...data.taskPreferences }
    outputFallback = data.outputFallback || ''
    Object.assign(draft, taskPreferences)
    $('window-controls').hidden = !data.compactWindowControls
    document.body.classList.toggle('compact-window-controls', data.compactWindowControls === true)
    windowControls(data.maximized)
    sessions = data.sessions
    engines = data.engines
    if (Array.isArray(data.projectionEngines)) projectionEngines = data.projectionEngines
    const existing = Object.values(sessions)
      .filter((session) => !session.batchId)
      .sort((a, b) => b.updated - a.updated)[0]
    if (existing) useSession(existing.id)
    else render()
    if (!cpu) await refreshTopology()
  } catch (error) {
    message(error.message)
  }

  function wireDrop(target, label, handler) {
    if (!target || typeof lia.filePath !== 'function') return
    let depth = 0
    const clear = () => {
      depth = 0
      target.classList.remove('drop-active')
      delete target.dataset.dropLabel
    }
    target.addEventListener('dragenter', (event) => {
      if (!event.dataTransfer?.types?.includes('Files')) return
      event.preventDefault()
      if (++depth === 1) {
        target.dataset.dropLabel = translate(label)
        target.classList.add('drop-active')
      }
    })
    target.addEventListener('dragover', (event) => {
      if (!event.dataTransfer?.types?.includes('Files')) return
      event.preventDefault()
      event.dataTransfer.dropEffect = 'copy'
    })
    target.addEventListener('dragleave', () => {
      if (--depth <= 0) clear()
    })
    target.addEventListener(
      'drop',
      safe(async (event) => {
        if (!event.dataTransfer?.files?.length) return
        event.preventDefault()
        clear()
        const paths = [...event.dataTransfer.files]
          .map((file) => lia.filePath(file))
          .filter(Boolean)
        if (paths.length) await handler(paths)
      })
    )
  }
  const fastaExt = /\.(?:fa|fasta|fna|fas|fsa)(?:\.gz)?$/i
  const bedExt = /\.bed(?:\.gz)?$/i
  wireDrop($('run-view'), 'tasks.dropToAddFastaToTheCurrent', async (paths) => {
    const fastaPaths = paths.filter((p) => fastaExt.test(p))
    if (!fastaPaths.length) {
      message(translate('tasks.dropAFastaFileFaFastaFna'))
      return
    }
    const accepted = await lia.acceptDropped(fastaPaths, 'fasta')
    if (!accepted.length) return
    const id = active || (await create())
    if (!id) return
    if (sessions[id].locked && !sessions[id].series) {
      message(translate('tasks.thisTaskIsLockedCreateANew'))
      return
    }
    await editAttachments(id, { add: accepted })
    window.liaMotion.confirm($('files'))
  })
  wireDrop($('comparison-workspace'), 'tasks.dropToImportAnAlignmentOrBed', async (paths) => {
    const bedPaths = paths.filter((p) => bedExt.test(p))
    if (bedPaths.length && bedPaths.length === paths.length) {
      const accepted = await lia.acceptDropped(bedPaths, 'bed')
      if (accepted[0]) await browser.addBed('query', accepted[0].path)
      return
    }
    const accepted = await lia.acceptDropped([paths[0]], 'comparison')
    if (!accepted[0]) {
      message(translate('tasks.dropAPafMafChainTsvRaw'))
      return
    }
    await browser.openDropped(accepted[0])
  })
  wireDrop($('assembly-workspace'), 'tasks.dropToOpenAFastaOrAdd', async (paths) => {
    const first = paths[0]
    if (bedExt.test(first)) {
      const accepted = await lia.acceptDropped([first], 'bed')
      if (accepted[0]) await genome.attach(accepted[0].path)
      return
    }
    const accepted = await lia.acceptDropped([first], 'fasta')
    if (!accepted[0]) {
      message(translate('tasks.dropAFastaOrBedFile'))
      return
    }
    await genome.open({ path: accepted[0].path })
  })
  wireDrop($('utility-fasta'), 'tasks.dropToAnalyzeThisFasta', async (paths) => {
    const accepted = await lia.acceptDropped([paths[0]], 'fasta')
    if (!accepted[0]) {
      message(translate('tasks.dropAFastaFile'))
      return
    }
    await fastaPanel.openInput({ path: accepted[0].path })
  })
})()

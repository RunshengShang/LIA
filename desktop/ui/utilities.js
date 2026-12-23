;(() => {
  const { getLanguage, translate, translateMessage, setText } = window.liaLocale
  const $ = (id) => document.getElementById(id)
  const number = (value) => value.toLocaleString(getLanguage())
  const fasta = /\.(?:fa|fasta|fna|fas|fsa)(?:\.gz)?$/i
  const gff = /\.(?:gff3?|gtf)(?:\.gz)?$/i
  const activeStates = new Set(['running', 'paused', 'stopping'])
  const status = {
    queued: 'utilities.waitingToDispatch',
    running: 'utilities.running',
    done: 'utilities.complete',
    failed: 'tasks.failed',
    cancelled: 'tasks.canceled',
  }
  const size = (n) =>
    n < 1024
      ? n + ' B'
      : n < 1048576
        ? (n / 1024).toFixed(1) + ' KB'
        : n < 1073741824
          ? (n / 1048576).toFixed(1) + ' MB'
          : (n / 1073741824).toFixed(1) + ' GB'

  function element(tag, text, className) {
    const node = document.createElement(tag)
    setText(node, text ?? '')
    if (className) node.className = className
    return node
  }

  function cpuPicker(grid, topology, chosen, onSelect) {
    const threads =
      topology?.cores.flatMap((core, index) =>
        core.threads.map((thread) => ({ ...thread, core: core.id, index }))
      ) || []
    let dragging = null
    const commit = (next) => onSelect(threads.map((item) => item.id).filter((id) => next.has(id)))
    grid.replaceChildren(
      ...threads.map((thread) => {
        const button = element('button', thread.logical ?? thread.id)
        button.type = 'button'
        button.dataset.threadId = String(thread.id)
        const label = translate('utilities.cpuCore', thread.logical ?? thread.id, thread.index + 1)
        button.setAttribute('aria-label', label)
        button.title = translate(
          'utilities.dragToSelect',
          label + (thread.busy == null ? '' : translate('utilities.utilization', thread.busy))
        )
        button.setAttribute('aria-pressed', String(chosen.includes(thread.id)))
        button.onclick = (event) => {
          if (event.detail !== 0) return
          const next = new Set(chosen)
          if (next.has(thread.id)) next.delete(thread.id)
          else next.add(thread.id)
          commit(next)
          const pickers = [...grid.querySelectorAll('button')]
          pickers[threads.indexOf(thread)]?.focus({ preventScroll: true })
        }
        return button
      })
    )
    grid.onpointerdown = (event) => {
      const button = event.target.closest('button[data-thread-id]')
      if (!button || event.button !== 0) return
      event.preventDefault()
      const id = threads.find((t) => String(t.id) === button.dataset.threadId)?.id
      if (id == null) return
      const next = new Set(chosen)
      const adding = !next.has(id)
      if (adding) next.add(id)
      else next.delete(id)
      button.setAttribute('aria-pressed', String(adding))
      dragging = { id: event.pointerId, adding, next, seen: new Set([button.dataset.threadId]) }
      grid.setPointerCapture(event.pointerId)
    }
    grid.onpointermove = (event) => {
      if (!dragging || dragging.id !== event.pointerId) return
      const button = document
        .elementFromPoint(event.clientX, event.clientY)
        ?.closest('button[data-thread-id]')
      if (!button || !grid.contains(button) || dragging.seen.has(button.dataset.threadId)) return
      dragging.seen.add(button.dataset.threadId)
      const id = threads.find((t) => String(t.id) === button.dataset.threadId)?.id
      if (id == null) return
      if (dragging.adding) dragging.next.add(id)
      else dragging.next.delete(id)
      button.setAttribute('aria-pressed', String(dragging.adding))
    }
    const finish = (event) => {
      if (!dragging || dragging.id !== event.pointerId) return
      const { next } = dragging
      dragging = null
      commit(next)
    }
    grid.onpointerup = finish
    grid.onpointercancel = finish
    grid.onlostpointercapture = finish
  }

  function pairAt(length, mode, index) {
    if (mode === '1vn') return [0, index + 1]
    const offset = (row) => (row * (2 * length - row - 1)) / 2
    let low = 0,
      high = length - 1
    while (high - low > 1) {
      const middle = Math.floor((low + high) / 2)
      if (offset(middle) <= index) low = middle
      else high = middle
    }
    return [low, low + 1 + index - offset(low)]
  }

  // Take one immutable snapshot for the dialog while live polling continues.
  window.createLiaResourcePlot = (samples) => {
    const series = [
      ['#a44d35', 'ui.systemCpu', (sample) => sample.cpu],
      ['#627550', 'ui.systemMemory', (sample) =>
        sample.memoryTotal > 0 && sample.memoryUsed != null
          ? (100 * sample.memoryUsed) / sample.memoryTotal : null],
    ]
    function draw(ctx, width, height) {
      ctx.lineWidth = 1
      ctx.strokeStyle = '#ede2d4'
      for (const y of [1, height / 2, height - 1]) {
        ctx.beginPath()
        ctx.moveTo(0, y)
        ctx.lineTo(width, y)
        ctx.stroke()
      }
      for (const [color, , value] of series) {
        ctx.strokeStyle = color
        ctx.lineWidth = 2
        ctx.beginPath()
        let started = false, drawable = false
        samples.forEach((sample, index) => {
          const percent = value(sample)
          if (!Number.isFinite(percent)) {
            started = false
            return
          }
          const x = ((index + 40 - samples.length) * width) / 39
          const y = height - (Math.max(0, Math.min(100, percent)) * (height - 3)) / 100 - 1
          if (!started) ctx.moveTo(Math.max(0, x - 3), y)
          started = drawable = true
          ctx.lineTo(x, y)
        })
        if (drawable) ctx.stroke()
      }
    }
    const frame = (legend) => ({ width: 880, height: legend ? 240 : 202 })
    function figure(style) {
      const { width, height } = frame(style.legend)
      const ctx = new window.VectorSurface(width, height, style)
      ctx.fillStyle = '#fff'
      ctx.fillRect(0, 0, width, height)
      ctx.fillStyle = '#222'
      ctx.fillText(translate('ui.recentSystemCpuAndMemoryUsage'), 20, 29, 555)
      ctx.textAlign = 'right'
      const time = sample => new Date(sample.at).toLocaleTimeString(getLanguage(), { hour12: false })
      ctx.fillText(time(samples[0]) + ' – ' + time(samples.at(-1)), width - 20, 29, 260)
      for (const [text, y] of [['100%', 57], ['50%', 122], ['0%', 187]])
        ctx.fillText(text, 48, y, 42)
      ctx.save()
      ctx.translate(58, 52)
      draw(ctx, 800, 132)
      ctx.restore()
      ctx.textAlign = 'left'
      if (style.legend) series.forEach(([color, key], i) => {
        const x = 58 + i * 230
        ctx.fillStyle = color
        ctx.fillRect(x, 214, 18, 3)
        ctx.fillStyle = '#222'
        ctx.fillText(translate(key), x + 24, 219, 190)
      })
      return { svg: ctx.svg(), width, height }
    }
    return { kind: 'monitor', draw, frame, figure }
  }
  window.createLiaUtilities = ({
    beginExport,
    show,
    message,
    localTopology,
    currentSettings,
    engineName,
    connectionChanged,
    batchChanged,
    openSession,
    openTasks,
    openResult,
    currentFiles,
    useRemoteFiles,
    useBed,
  }) => {
    let panel = 'home',
      server = null,
      defaultProfile = null,
      sftp = null,
      terminal = null
    let scan = null,
      selected = new Set(),
      reference = '',
      referenceFile = null,
      overrides = {},
      previewOffset = 0,
      runOffset = 0
    let history = [],
      visibleRun = '',
      runRefresh = null,
      pageRequest = 0,
      cpuByDestination = {}
    let annotation = null,
      bed = null,
      busy = new Set()
    let connectionRequest = null,
      picker = null,
      trackConversion = null,
      batchEngineId = null,
      batchOrigin = null
    let jobEditor = null,
      resources = null,
      gffInfo = null
    let concurrencyPlan = null
    let monitoring = false
    const jobOverrides = new Map(),
      checkedJobs = new Set()
    const layout = {
      home: $('tools-home'),
      batch: $('utility-batch'),
      server: $('utility-server'),
      format: $('utility-format'),
      fasta: $('utility-fasta'),
    }
    const report = (error) => {
      const notice = document.querySelector('dialog[open] .workflow-notice')
      if (notice) setText(notice, translateMessage(error.message))
      else message(error.message)
    }
    const action = (label, work, className = 'text-button') => {
      const node = element('button', label, className)
      node.type = 'button'
      node.onclick = () => Promise.resolve().then(work).catch(report)
      return node
    }
    const assign = (id, label) => {
      setText($(id), label ?? '')
    }
    const on = (id, work) => {
      $(id).onclick = () => Promise.resolve().then(work).catch(report)
    }
    async function operation(id, label, work) {
      if (busy.has(id)) return
      const button = $(id)
      busy.add(id)
      button.disabled = true
      const notice = button.closest('dialog')?.querySelector('.workflow-notice')
      if (notice) setText(notice, '')
      const restore = window.liaMotion.busyButton(button, label)
      try {
        return await work()
      } finally {
        busy.delete(id)
        button.disabled = false
        restore()
        renderBatchBudget()
        renderFormat()
        renderServerEngine()
      }
    }
    for (const button of document.querySelectorAll('[data-workflow-close]'))
      button.onclick = () => button.closest('dialog').close()

    function open(which = 'home', focus = true, preserveScroll = false) {
      panel = which
      for (const [name, node] of Object.entries(layout)) node.hidden = name !== which
      show()
      if (!preserveScroll) $('utilities-view').scrollTop = 0
      if (which === 'batch') {
        renderBatch()
        if (visibleRun) refreshRun().catch(report)
      }
      if (focus) {
        const target =
          which === 'home'
            ? document.querySelector('.utility-card')
            : layout[which].querySelector('h1')
        target.focus({ preventScroll: true })
      }
    }
    for (const button of document.querySelectorAll('[data-utility]'))
      button.onclick = () => {
        if (button.dataset.utility === 'batch' && !visibleRun && !scan) {
          const active = history.find((batch) => activeStates.has(batch.state))
          if (active) return openQueue(active.id)
          if (!batchEngineId) seedSettings(currentSettings())
        }
        open(button.dataset.utility)
      }

    function serverOptions() {
      for (const id of ['batch-source', 'batch-destination']) {
        const control = $(id)
        control.options[1].disabled = !server
        setText(control.options[1], server ? server.hostname : translate('ui.serverDisconnected'))
        if (!server && control.value === 'server') control.value = 'local'
      }
      $('home-server-light').classList.toggle('live', Boolean(server))
      $('batch-connect').hidden = Boolean(server)
      assign('home-server', server?.hostname || translate('ui.serverDisconnected'))
      assign(
        'home-server-note',
        server ? translate('utilities.coresLogicalCpus', server.cores.length, server.logical) : ''
      )
    }

    function updateConnection(data) {
      if (server?.key !== data?.key) delete cpuByDestination.server
      server = data
      $('server-form').hidden = Boolean(server)
      $('server-workspace').hidden = !server
      serverOptions()
      if (server) {
        assign('server-hostname', server.hostname)
        assign(
          'server-summary',
          [
            translate('utilities.coresLogicalCpus2', server.cores.length, server.logical),
            server.directory,
            server.engineReady && server.writable
              ? translate('utilities.r261S9Available')
              : translate('utilities.availableToInstallUnderLiaEngine'),
            server.sftp
              ? translate('utilities.sftpAvailable')
              : translate('utilities.sftpUnavailable'),
          ].join(' · ')
        )
        if (!$('sftp-path').value) $('sftp-path').value = server.directory
        if (!$('batch-path').value) $('batch-path').value = server.directory
      }
      renderServerEngine()
      connectionChanged(server)
      if (panel === 'batch') renderBatch()
    }

    function renderProfileHelp() {
      assign(
        'server-auth-help',
        $('server-profile').value === 'saved'
          ? translate('utilities.usesLocalWindowsEncryptedCredentialsAndA')
          : translate('utilities.usesAKeyOrAgentConfiguredIn')
      )
    }
    function populateProfile() {
      const useSaved = $('server-profile').value === 'saved'
      const profile = useSaved ? defaultProfile : {}
      for (const [field, key] of Object.entries({
        host: 'host',
        user: 'user',
        port: 'port',
        root: 'root',
        engine: 'engine',
        python: 'enginePython',
      })) {
        const input = $('server-' + field)
        input.value = profile[key] || (field === 'port' ? 22 : '')
        input.readOnly = useSaved && ['host', 'user', 'port'].includes(field)
      }
      renderProfileHelp()
    }
    $('server-profile').onchange = populateProfile
    populateProfile()
    lia
      .serverDefaults()
      .then((profile) => {
        if (!profile) return
        defaultProfile = profile
        $('server-profile').add(
          new Option(translate('utilities.saved', profile.user, profile.host), 'saved'),
          0
        )
        if (!$('server-host').value) {
          $('server-profile').value = 'saved'
          populateProfile()
        }
      })
      .catch(report)
    const connectDialog = $('server-connect-dialog')
    function connect(purpose, complete, expected = null) {
      if (server) {
        if (expected && server.key !== expected) {
          message(translate('utilities.connectedToInServerConnectionSwitchTo', server.hostname))
          return
        }
        return Promise.resolve().then(complete).catch(report)
      }
      connectionRequest = { complete, expected }
      assign('server-connect-purpose', purpose)
      assign('server-connect-notice', '')
      $('server-connect-slot').append($('server-form'))
      if (!connectDialog.open) connectDialog.showModal()
    }
    connectDialog.onclose = () => {
      if (connectDialog.open) return
      connectionRequest = null
      $('server-form-slot').append($('server-form'))
    }
    $('server-form').onsubmit = (event) => {
      event.preventDefault()
      operation('server-connect', 'utilities.connecting', async () => {
        const field = (name) => $('server-' + name).value.trim()
        const request = connectionRequest
        if (
          request?.expected &&
          request.expected !== JSON.stringify([field('host'), +field('port'), field('user')])
        )
          throw new Error(translate('utilities.thisWorkflowNeedsTheOriginalServerChoose'))
        const data = await lia.serverConnect({
          kind: field('profile'),
          host: field('host'),
          user: field('user'),
          port: +field('port'),
          root: field('root'),
          engine: field('engine'),
          enginePython: field('python'),
        })
        updateConnection(data)
        if (connectDialog.open && request === connectionRequest) {
          $('server-form-slot').append($('server-form'))
          connectDialog.close()
          await request?.complete()
          return
        }
        if (!$('server-sftp').hidden) await browseServer($('sftp-path').value)
      }).catch(report)
    }
    on('server-refresh', () => refresh())
    on('server-disconnect', async () => {
      await lia.serverDisconnect()
      updateConnection(null)
      sftp = null
      assign('sftp-label', translate('ui.directoryContents'))
      $('sftp-files').replaceChildren()
      $('sftp-path').value = ''
      assign('server-output', translate('ui.enterACommandBelowServerOutputWill'))
    })
    async function refresh() {
      if (server) updateConnection(await lia.serverRefresh())
    }
    function terminalAppend(text) {
      const output = $('server-output')
      setText(
        output,
        (output.textContent + text.replace(/\x1b\[[0-?]*[ -/]*[@-~]/g, '')).slice(-70000)
      )
      output.scrollTop = output.scrollHeight
    }
    lia.onServerOutput(({ token, text }) => {
      if (token === terminal) terminalAppend(text)
    })
    $('ssh-form').onsubmit = (event) => {
      event.preventDefault()
      const command = $('ssh-command').value.trim()
      if (!command || terminal) return
      operation('ssh-send', 'utilities.running2', async () => {
        const token = (terminal = crypto.randomUUID())
        $('ssh-stop').hidden = false
        terminalAppend('\n$ ' + command + '\n')
        try {
          const result = await lia.serverCommand(token, command)
          terminalAppend(translate('utilities.exitCode', result.code))
          if ($('ssh-command').value.trim() === command) $('ssh-command').value = ''
        } catch (error) {
          terminalAppend('\n[' + translateMessage(error.message) + ']\n')
        } finally {
          terminal = null
          $('ssh-stop').hidden = true
        }
      }).catch(report)
    }
    $('ssh-command').onkeydown = (event) => {
      if (event.ctrlKey && event.key === 'Enter') {
        event.preventDefault()
        $('ssh-form').requestSubmit()
      }
    }
    on('ssh-clear', () => assign('server-output', ''))
    on('ssh-stop', () => lia.serverCommandStop(terminal))

    const moveServerIndicator = window.liaMotion.tabIndicator(
      document.querySelector('.utility-switch'),
      'seg-indicator'
    )
    async function serverMode(mode) {
      for (const button of document.querySelectorAll('[data-server-mode]'))
        button.setAttribute('aria-pressed', String(button.dataset.serverMode === mode))
      moveServerIndicator()
      $('server-ssh').hidden = mode !== 'ssh'
      $('server-sftp').hidden = mode !== 'sftp'
      $('server-engine-page').hidden = mode !== 'engine'
      if (mode === 'sftp' && server && !sftp) await browseServer($('sftp-path').value)
    }
    for (const button of document.querySelectorAll('[data-server-mode]'))
      button.onclick = () => serverMode(button.dataset.serverMode).catch(report)
    function renderServerEngine() {
      const available = server?.engineReady && server.engine
      assign(
        'server-kernel-current',
        available
          ? (server.version || 'LIA1.0.0') + ' · ' + server.engine
          : translate('utilities.noEngineConfigured')
      )
      const quote = (value) => "'" + String(value).replaceAll("'", "'\"'\"'") + "'"
      const command = available
        ? [server.enginePython, server.engine].filter(Boolean).map(quote).join(' ')
        : ''
      const example = command
        ? command +
          ' --query query.fa --target target.fa --output result --search-mode High --threads 4'
        : ''
      $('server-kernel-command').dataset.command = example
      assign(
        'server-kernel-command',
        command
          ? command + ' --help\n' + example
          : translate('utilities.installOrConfigureAnEngineToSee')
      )
      $('copy-server-command').disabled = !available
      $('server-install-engine').disabled =
        !server?.sftp || !server?.writable || busy.has('server-install-engine')
    }
    on('server-install-engine', () =>
      operation('server-install-engine', 'utilities.installingAndVerifying', async () => {
        const installed = await lia.serverInstallEngine()
        $('server-engine').value = installed.engine
        $('server-python').value = installed.enginePython
        updateConnection(installed)
        message(translate('utilities.theLiaEngineWasInstalledAndIts'))
      })
    )
    on('copy-server-command', async () => {
      await navigator.clipboard.writeText($('server-kernel-command').dataset.command)
      window.liaMotion.copied($('copy-server-command'))
      message(translate('utilities.alignmentCommandCopied'))
    })
    async function browseServer(directory) {
      const before = server
      const result = await lia.serverList(directory)
      if (server?.key !== before?.key) return
      sftp = result
      $('sftp-path').value = result.directory
      $('sftp-up').disabled = result.directory === '/'
      $('sftp-upload').disabled = !server.sftp
      renderSftp()
    }
    function renderSftp() {
      const result = sftp
      if (!result) return
      assign('sftp-label', translate('utilities.items', number(result.entries.length)))
      $('sftp-files').replaceChildren(
        ...result.entries.map((file) => {
          const row = element('div', '', 'utility-file-row')
          const label = file.directory
            ? action(file.name, () => browseServer(file.path), 'utility-remote-name')
            : element('span', file.name, 'utility-remote-name')
          label.title = file.path
          const actions = element('div', '', 'utility-actions')
          if (file.directory) {
            actions.append(action(translate('ui.batchAlignment'), () => scanRemote(file.path)))
          } else {
            actions.append(element('small', size(file.size)))
            if (fasta.test(file.name))
              actions.append(
                action(translate('utilities.addToAlignment'), () =>
                  pickRemote({ directory: result.directory, preselected: file })
                )
              )
            if (server.sftp)
              actions.append(
                action(translate('utilities.download'), async () => {
                  const result = await lia.serverDownload(file.path)
                  if (!result) return
                  if (gff.test(result.name)) {
                    setAnnotation(result)
                    open('format')
                  } else message(translate('utilities.saved2', result.name))
                })
              )
          }
          row.append(label, actions)
          return row
        })
      )
      if (!result.entries.length)
        $('sftp-files').append(
          element('p', translate('utilities.thisDirectoryIsEmpty'), 'utility-empty')
        )
    }
    $('sftp-form').onsubmit = (event) => {
      event.preventDefault()
      browseServer($('sftp-path').value).catch(report)
    }
    on('sftp-up', () => browseServer(sftp.directory.replace(/\/[^/]+\/?$/, '') || '/'))
    on('sftp-upload', () =>
      operation('sftp-upload', 'utilities.uploading', async () => {
        const directory = sftp?.directory || $('sftp-path').value
        if (await lia.serverUpload(directory)) {
          await browseServer(directory)
          message(translate('utilities.fileUploaded'))
        }
      })
    )
    on('sftp-batch', () => scanRemote(sftp?.directory || $('sftp-path').value))
    async function scanRemote(directory) {
      visibleRun = ''
      batchOrigin = { label: 'utilities.backToServerDirectory', open: () => open('server') }
      $('batch-source').value = $('batch-destination').value = 'server'
      $('batch-path').value = directory
      open('batch')
      await scanFolder()
    }

    const pickerDialog = $('remote-fasta-dialog')
    function directoryOf(file) {
      return file.path.slice(0, file.path.lastIndexOf('/')) || '/'
    }
    function pickRemote({ directory, preselected, forReference } = {}) {
      const expected =
        !forReference &&
        Object.values(currentFiles()).find((file) => file?.location === 'server')?.serverKey
      return connect(
        forReference
          ? translate('utilities.connectToChooseAQueryFasta')
          : translate('utilities.connectToChooseBothTheQueryAnd'),
        async () => {
          const prior = forReference ? {} : currentFiles()
          const changes = {}
          if (preselected) changes[prior.query ? 'target' : 'query'] = preselected
          const remoteInput = [prior.query, prior.target].find(
            (file) => file?.serverKey === server.key
          )
          picker = {
            prior,
            changes,
            additional: new Map(),
            entries: [],
            directory: null,
            busy: false,
            forReference,
          }
          $('remote-fasta-target').parentElement.hidden = Boolean(
            forReference || prior.lockedReference
          )
          assign(
            'remote-fasta-title',
            forReference
              ? translate('utilities.chooseQueryReference')
              : translate('ui.addServerFasta2')
          )
          assign(
            'remote-fasta-confirm',
            forReference ? translate('utilities.useThisReference') : translate('ui.addToTask')
          )
          assign(
            'remote-fasta-help',
            server.hostname +
              (forReference
                ? translate('utilities.selectOneFixedQuery')
                : translate('utilities.addTheSelectedFilesToTheTask'))
          )
          assign('remote-fasta-notice', '')
          $('remote-fasta-filter').value = ''
          $('remote-fasta-path').value =
            directory ||
            (remoteInput && directoryOf(remoteInput)) ||
            sftp?.directory ||
            server.directory
          renderPicker()
          pickerDialog.showModal()
          await browsePicker($('remote-fasta-path').value)
        },
        expected || null
      )
    }
    async function browsePicker(directory) {
      const request = picker
      if (!request) return
      const id = (request.requestId || 0) + 1
      request.requestId = id
      assign('remote-fasta-notice', translate('utilities.readingDirectory'))
      try {
        const result = await lia.serverList(directory)
        if (picker !== request || request.requestId !== id) return
        request.directory = result.directory
        request.entries = result.entries.filter((file) => file.directory || fasta.test(file.name))
        $('remote-fasta-path').value = result.directory
        assign('remote-fasta-notice', '')
        renderPicker()
      } catch (error) {
        if (picker === request && request.requestId === id) report(error)
      }
    }
    function renderPicker() {
      if (!picker) return
      for (const side of ['query', 'target']) {
        const file = picker.changes[side] || picker.prior[side]
        assign('remote-fasta-' + side, file?.name || translate('ui.noneSelected'))
        $('remote-fasta-' + side).title = file?.path || ''
      }
      $('remote-fasta-confirm').disabled =
        picker.busy || (!Object.keys(picker.changes).length && !picker.additional.size)
      if (picker.additional.size)
        assign(
          'remote-fasta-confirm',
          translate('utilities.addToTaskAdditionalFiles', picker.additional.size)
        )
      else
        assign(
          'remote-fasta-confirm',
          picker.forReference ? translate('utilities.useThisReference') : translate('ui.addToTask')
        )
      $('remote-fasta-up').disabled = !picker.directory || picker.directory === '/'
      const filter = $('remote-fasta-filter').value.toLocaleLowerCase()
      const list = $('remote-fasta-list')
      list.replaceChildren(
        ...picker.entries
          .filter((file) => file.name.toLocaleLowerCase().includes(filter))
          .map((file) => {
            const row = element('div', '', 'utility-file-row')
            const name = file.directory
              ? action(file.name + ' /', () => browsePicker(file.path), 'utility-remote-name')
              : element('span', file.name, 'utility-remote-name')
            name.title = file.path
            row.append(name)
            if (!file.directory) {
              const actions = element('div', '', 'utility-actions')
              for (const [side, label] of [
                ['query', translate('utilities.setAsQuery')],
                ['target', translate('utilities.setAsTarget')],
              ]) {
                if (picker.forReference && side === 'target') continue
                if (picker.prior.lockedReference) continue
                const button = action(label, () => {
                  picker.changes[side] = file
                  assign('remote-fasta-' + side, file.name)
                  $('remote-fasta-' + side).title = file.path
                  $('remote-fasta-confirm').disabled = false
                  for (const entry of list.querySelectorAll('[data-pick-side="' + side + '"]'))
                    entry.setAttribute('aria-pressed', String(entry === button))
                })
                button.dataset.pickSide = side
                button.setAttribute(
                  'aria-pressed',
                  String((picker.changes[side] || picker.prior[side])?.path === file.path)
                )
                actions.append(button)
              }
              if (!picker.forReference) {
                const selected = picker.additional.has(file.path)
                const add = action(
                  selected
                    ? translate('utilities.removeFromList')
                    : translate('utilities.addToList'),
                  () => {
                    if (picker.additional.has(file.path)) picker.additional.delete(file.path)
                    else picker.additional.set(file.path, file)
                    renderPicker()
                  }
                )
                add.setAttribute('aria-pressed', String(selected))
                add.disabled =
                  picker.prior.lockedReference && picker.prior.query?.path === file.path
                actions.append(add)
              }
              row.append(actions)
            }
            return row
          })
      )
      if (picker.directory && !list.children.length)
        list.append(
          element('p', translate('utilities.noFoldersOrFastaFilesFound'), 'utility-empty')
        )
    }
    pickerDialog.onclose = () => {
      if (!pickerDialog.open) picker = null
    }
    $('remote-fasta-form').onsubmit = (event) => {
      event.preventDefault()
      browsePicker($('remote-fasta-path').value)
    }
    $('remote-fasta-filter').oninput = renderPicker
    on('remote-fasta-up', () => browsePicker(picker.directory.replace(/\/[^/]+\/?$/, '') || '/'))
    on('remote-fasta-confirm', async () => {
      const request = picker
      if (!request || request.busy) return
      request.busy = true
      $('remote-fasta-confirm').disabled = true
      try {
        if (request.forReference) await request.forReference(request.changes.query)
        else await useRemoteFiles(request.changes, [...request.additional.values()])
        pickerDialog.close()
      } finally {
        request.busy = false
        if (picker === request && pickerDialog.open) $('remote-fasta-confirm').disabled = false
      }
    })

    const mode = () => document.querySelector('[name=batch-mode]:checked').value
    const destination = () => $('batch-destination').value
    function targetFiles() {
      const files = (scan?.files || []).filter((file) => selected.has(file.path))
      if ($('batch-order').value === 'large')
        files.sort((a, b) => b.size - a.size || a.label.localeCompare(b.label))
      return files
    }
    function queryFile() {
      return scan?.files.find((file) => file.path === reference) || referenceFile
    }
    function pairFiles() {
      const files = targetFiles()
      if (mode() === 'nvn') return files
      const query = queryFile()
      return query
        ? [
            query,
            ...files.filter((file) => file.path !== query.path || file.location !== query.location),
          ]
        : []
    }
    const pairTotal = (length) =>
      mode() === '1vn' ? Math.max(0, length - 1) : (length * (length - 1)) / 2
    const topology = () => (destination() === 'server' ? server : localTopology())
    function batchCPUs() {
      const where = destination()
      const known = topology()
      if (!known) return []
      return cpuByDestination[where] ?? known.recommended
    }
    function changeBatchCPU(ids) {
      cpuByDestination[destination()] = ids
      invalidatePlan()
      renderBatchCPU()
    }
    function renderBatchCPU() {
      cpuPicker($('batch-cpus'), topology(), batchCPUs(), changeBatchCPU)
      renderBatchBudget()
    }
    function renderBatchBudget() {
      const cpus = batchCPUs()
      const settings = defaultParameters()
      const cores =
        topology()?.cores.filter((core) =>
          core.threads.some((thread) => cpus.includes(thread.id))
        ) || []
      const available =
        Boolean(topology()) &&
        (destination() === 'local' || (server.engineReady && server.writable))
      const fits =
        cpus.length > 0 &&
        Number.isInteger(settings.cores) &&
        settings.cores > 0 &&
        $('batch-concurrency').validity.valid
      const needsSftp =
        destination() === 'server' &&
        ($('batch-source').value === 'local' ||
          (mode() === '1vn' && queryFile()?.location !== 'server')) &&
        !server?.sftp
      const invalidSource =
        scan?.where !== $('batch-source').value ||
        (scan?.where === 'server' && (scan.key !== server?.key || destination() !== 'server')) ||
        (mode() === '1vn' &&
          queryFile()?.location === 'server' &&
          (queryFile().serverKey !== server?.key || destination() !== 'server'))
      assign(
        'batch-budget',
        !available
          ? translate('utilities.chooseAnAvailableAlignerAndExecutionLocation')
          : needsSftp
            ? translate('utilities.localFastaFilesWillBeUploadedOver')
            : translate(
                'utilities.selectedPhysicalCoresLogicalCpus',
                cores.length,
                cpus.length,
                fits
                  ? translate('ui.sentenceEnd')
                  : translate('utilities.checkTheCoreAndConcurrencySettings')
              )
      )
      const ready =
        !invalidSource && available && !needsSftp && fits && pairTotal(pairFiles().length) > 0
      $('batch-calculate').disabled = !ready || busy.has('batch-calculate')
      $('batch-start').disabled =
        !ready ||
        busy.has('batch-start') ||
        busy.has('batch-calculate') ||
        history.some((item) => activeStates.has(item.state))
      assign(
        'batch-engine-note',
        translate(
          'utilities.aligner',
          destination() === 'server'
            ? 'LIA1.0.0'
            : engineName(batchEngineId || currentSettings().engineId)
        )
      )
    }
    let rowScan = null,
      rowLocale,
      displayedFiles = []
    const fileRows = new Map()
    function renderFiles() {
      const language = getLanguage(),
        text = $('batch-filter').value.toLocaleLowerCase()
      if (rowScan !== scan || rowLocale !== language) {
        fileRows.clear()
        displayedFiles = []
        rowScan = scan
        rowLocale = language
      }
      const matches = (scan?.files || []).filter((file) =>
        file.label.toLocaleLowerCase().includes(text)
      )
      const container = $('batch-files')
      const unchanged =
        displayedFiles.length === matches.length &&
        matches.every((file, i) => file === displayedFiles[i]) &&
        container.childElementCount === matches.length
      const fragment = unchanged ? null : document.createDocumentFragment()
      for (const file of matches) {
        let item = fileRows.get(file.path)
        if (!item) {
          const row = element('div', '', 'utility-file-row')
          const label = element('label'),
            checkbox = element('input')
          const name = element('span', file.label, 'utility-filename')
          name.title = file.path
          checkbox.type = 'checkbox'
          checkbox.onchange = () => {
            if (checkbox.checked) selected.add(file.path)
            else selected.delete(file.path)
            resetPreview()
            renderSelection()
          }
          label.append(checkbox, name)
          row.append(label, element('small', size(file.size)))
          item = { row, checkbox }
          fileRows.set(file.path, item)
        }
        const checked = selected.has(file.path)
        if (item.checkbox.checked !== checked) item.checkbox.checked = checked
        if (fragment) fragment.append(item.row)
      }
      if (fragment) container.replaceChildren(fragment)
      displayedFiles = matches
    }
    function invalidatePlan() {
      concurrencyPlan = null
      $('batch-waves').hidden = true
      $('batch-waves').replaceChildren()
    }
    function resetPreview() {
      overrides = {}
      previewOffset = 0
      invalidatePlan()
    }
    function renderSelection() {
      const files = (scan?.files || []).filter((file) => selected.has(file.path))
      if (!reference || !queryFile()) reference = files[0]?.path || ''
      const select = $('batch-reference')
      const inFolder = (scan?.files || []).map((file) => new Option(file.label, file.path))
      if (referenceFile && !inFolder.some((option) => option.value === referenceFile.path))
        inFolder.unshift(
          new Option(
            translate('utilities.selectedSeparately', referenceFile.label || referenceFile.name),
            referenceFile.path
          )
        )
      const placeholder = new Option(translate('ui.chooseAQueryFasta'), '')
      placeholder.disabled = true
      select.replaceChildren(
        placeholder,
        new Option(translate('ui.chooseLocalFasta'), '@local'),
        new Option(translate('ui.chooseServerFasta'), '@server'),
        ...inFolder
      )
      select.value = reference || ''
      $('batch-reference-field').hidden = mode() !== '1vn'
      assign(
        'batch-file-count',
        translate('utilities.selected', number(files.length), number(scan?.files.length || 0))
      )
      renderPreview()
      renderBatchBudget()
    }
    function table(rows, last, container) {
      const table = element('table'),
        head = element('thead'),
        body = element('tbody'),
        heading = element('tr')
      heading.append(
        ...[
          translate('ui.order'),
          translate('tasks.query'),
          translate('tasks.target'),
          translate('utilities.settings'),
          last,
        ].map((label) => element('th', label))
      )
      head.append(heading)
      for (const row of rows) {
        const tr = element('tr')
        for (const [index, text] of [
          number(row.position + 1),
          row.query,
          row.target,
          row.config,
        ].entries()) {
          const td = element('td', text)
          if (text) td.title = text
          if (!index && row.check) td.prepend(row.check)
          tr.append(td)
        }
        const td = element('td')
        if (row.error) td.title = row.error
        td.append(...row.actions)
        tr.append(td)
        body.append(tr)
      }
      table.append(head, body)
      container.replaceChildren(table)
    }
    function pages(prefix, offset, total) {
      $(prefix + '-pages').hidden = total <= 12
      $(prefix + '-prev').disabled = offset < 12
      $(prefix + '-next').disabled = offset + 12 >= total
      assign(prefix + '-page', Math.floor(offset / 12) + 1 + ' / ' + Math.ceil(total / 12))
    }
    function move(position, next) {
      const previousValue = overrides[position] ?? position
      overrides[position] = overrides[next] ?? next
      overrides[next] = previousValue
      for (const index of [position, next]) if (overrides[index] === index) delete overrides[index]
      previewOffset = Math.floor(next / 12) * 12
      invalidatePlan()
      renderPreview()
      $('batch-preview')
        .querySelector('[data-position="' + next + '"]')
        ?.focus({ preventScroll: true })
    }
    function defaultParameters() {
      const load = $('batch-load').value
      return {
        tier: $('batch-tier').value,
        load,
        cores: +$('batch-threads').value,
        perCore: +$('batch-smt').value,
      }
    }
    function pairKey(query, target) {
      return JSON.stringify([
        mode(),
        ...(mode() === 'nvn' ? [query.path, target.path].sort() : [query.path, target.path]),
      ])
    }
    function validJobIndex(key, files) {
      const [kind, query, target] = JSON.parse(key)
      if (kind !== mode()) return null
      const a = files.get(query),
        b = files.get(target)
      if (a == null || b == null || a === b) return null
      if (kind === '1vn') return a === 0 ? b - 1 : null
      const low = Math.min(a, b),
        high = Math.max(a, b)
      return (low * (2 * files.size - low - 1)) / 2 + high - low - 1
    }
    function activeChecked() {
      const files = new Map(pairFiles().map((file, index) => [file.path, index]))
      return [...checkedJobs].filter((key) => validJobIndex(key, files) != null)
    }
    function jobLabel(settings) {
      return settings
        ? translate(
            'utilities.coresThreads',
            settings.tier,
            settings.cores,
            settings.cores * settings.perCore,
            settings.load === 'low' ? ' · Low' : ''
          )
        : '—'
    }
    function cpuLabels(ids, local) {
      if (!local || !localTopology()) return ids.join(', ')
      const cores = localTopology().cores
      const multi = new Set(cores.map((core) => core.group)).size > 1
      const labels = new Map(
        cores.flatMap((core) =>
          core.threads.map((thread) => [
            thread.id,
            (multi ? core.group + ':' : '') + thread.logical,
          ])
        )
      )
      return ids.map((id) => labels.get(id) ?? id).join(', ')
    }
    function updateCheckCount() {
      const count = activeChecked().length
      assign(
        'batch-checked',
        count
          ? translate('utilities.pairsSelectedOpenAnyPairSSettings', number(count))
          : translate('utilities.selectPairsThenOpenAPairS')
      )
      $('batch-uncheck').disabled = !count
    }
    function renderPreview() {
      const files = pairFiles(),
        total = pairTotal(files.length)
      assign('batch-total', total ? translate('utilities.items', number(total)) : '')
      const target = $('batch-preview')
      $('batch-check-toolbar').hidden = !total
      if (total) {
        const rows = Array.from({ length: Math.min(12, total - previewOffset) }, (_, index) => {
          const position = index + previewOffset
          const [query, target] = pairAt(files.length, mode(), overrides[position] ?? position).map(
            (i) => files[i]
          )
          const key = pairKey(query, target)
          const check = element('input')
          check.type = 'checkbox'
          check.checked = checkedJobs.has(key)
          check.dataset.pair = key
          check.setAttribute('aria-label', translate('utilities.selectVs', query.name, target.name))
          check.onchange = () => {
            if (check.checked) checkedJobs.add(key)
            else checkedJobs.delete(key)
            updateCheckCount()
          }
          const up = action(translate('utilities.moveUp'), () => move(position, position - 1)),
            down = action(translate('utilities.moveDown'), () => move(position, position + 1))
          up.disabled = position === 0
          down.disabled = position === total - 1
          up.dataset.position = position
          const edit = action(translate('utilities.settings'), () =>
            editJob({ key, query, target })
          )
          return {
            position,
            query: query.label || query.name,
            target: target.label || target.name,
            check,
            config: jobLabel(jobOverrides.get(key) || defaultParameters()),
            actions: [edit, up, down],
          }
        })
        table(rows, translate('ui.operation'), target)
      } else
        target.replaceChildren(
          element('p', translate('utilities.chooseAQueryReferenceAndTargetFasta'), 'utility-empty')
        )
      pages('batch-preview', previewOffset, total)
      updateCheckCount()
    }
    function renderBatch() {
      $('batch-draft').hidden = Boolean(visibleRun)
      $('batch-live').hidden = !visibleRun
      $('batch-origin').hidden = !batchOrigin || Boolean(visibleRun)
      assign('batch-origin', translate(batchOrigin?.label))
      const source = $('batch-source').value
      const found = scan?.where === source && (source === 'local' || scan.key === server?.key)
      $('batch-path-field').hidden = source !== 'server'
      if (!busy.has('batch-scan'))
        assign(
          'batch-scan',
          source === 'server'
            ? translate('utilities.scanDirectory')
            : translate('ui.chooseDirectory')
        )
      $('batch-folder').hidden = $('batch-file-section').hidden = !found
      $('batch-drop-zone').hidden = found || source === 'server'
      assign('batch-folder', scan?.root || '')
      $('batch-skipped').hidden = !scan?.unreadable.length
      assign(
        'batch-skipped',
        scan?.unreadable.length
          ? translate(
              'utilities.skippedUnrecognizedOrUnreadableFiles',
              number(scan.unreadable.length)
            )
          : ''
      )
      $('batch-skipped').title = scan?.unreadable.join('\n') || ''
      if ($('batch-destination').value !== 'server' && source === 'server' && server)
        $('batch-destination').value = 'server'
      $('batch-destination').options[0].disabled = source === 'server'
      renderFiles()
      renderSelection()
      renderBatchCPU()
    }
    async function scanFolder({ sessionId, file, directory } = {}) {
      await operation('batch-scan', 'utilities.scanning', async () => {
        const where = $('batch-source').value,
          key = server?.key
        const result = await lia.scanFasta(where, directory || $('batch-path').value, sessionId)
        if (!result) return
        if ($('batch-source').value !== where || (where === 'server' && key !== server?.key)) return
        scan = { ...result, where, key }
        if (file) {
          referenceFile = file
          reference = file.path
        } else if (!referenceFile) reference = ''
        if (where === 'server') $('batch-path').value = result.root
        selected = new Set(scan.files.map((file) => file.path))
        $('batch-filter').value = ''
        resetPreview()
        renderBatch()
        if (!scan.files.length) message(translate('utilities.noFastaFilesFoundInTheSelected'))
      })
      renderBatch()
    }
    on('batch-scan', () => scanFolder())
    const dropZone = $('batch-drop-zone')
    dropZone.onclick = () => $('batch-scan').click()
    if (typeof lia.filePath === 'function') {
      let dropDepth = 0
      dropZone.addEventListener('dragenter', (event) => {
        if (!event.dataTransfer?.types?.includes('Files')) return
        event.preventDefault()
        if (++dropDepth === 1) dropZone.classList.add('is-over')
      })
      dropZone.addEventListener('dragover', (event) => {
        if (!event.dataTransfer?.types?.includes('Files')) return
        event.preventDefault()
        event.dataTransfer.dropEffect = 'copy'
      })
      dropZone.addEventListener('dragleave', () => {
        if (--dropDepth <= 0) {
          dropDepth = 0
          dropZone.classList.remove('is-over')
        }
      })
      dropZone.addEventListener('drop', (event) => {
        if (!event.dataTransfer?.files?.length) return
        event.preventDefault()
        dropDepth = 0
        dropZone.classList.remove('is-over')
        const paths = [...event.dataTransfer.files].map((f) => lia.filePath(f)).filter(Boolean)
        if (!paths.length) return
        lia
          .acceptDropped(paths, 'directory')
          .then((dirs) => {
            if (!dirs[0]) {
              message(translate('utilities.dropADirectoryContainingFastaFiles'))
              return
            }
            return scanFolder({ directory: dirs[0].path })
          })
          .catch(report)
      })
    }
    on('batch-connect', () =>
      connect(translate('utilities.connectToScanAServerDirectoryOr'), () => {})
    )
    $('batch-path').onkeydown = (event) => {
      if (event.key === 'Enter') scanFolder().catch(report)
    }
    $('batch-source').onchange = () => {
      scan = null
      selected.clear()
      if (!referenceFile) reference = ''
      resetPreview()
      renderBatch()
    }
    $('batch-filter').oninput = renderFiles
    on('batch-all', () => {
      selected = new Set(scan.files.map((file) => file.path))
      resetPreview()
      renderBatch()
    })
    on('batch-none', () => {
      selected.clear()
      resetPreview()
      renderBatch()
    })
    for (const radio of document.querySelectorAll('[name=batch-mode]'))
      radio.onchange = () => {
        resetPreview()
        renderSelection()
      }
    $('batch-reference').onchange = async (event) => {
      const value = event.target.value
      const selectReference = (file) => {
        if (file) {
          reference = file.path
          referenceFile = file
          if (file.location === 'server') $('batch-destination').value = 'server'
          resetPreview()
        }
        renderBatch()
      }
      try {
        if (value === '@local') return selectReference(await lia.chooseFile('query'))
        if (value === '@server') {
          renderSelection()
          return await pickRemote({ forReference: selectReference })
        }
        reference = value
        if (value !== referenceFile?.path) referenceFile = null
        resetPreview()
        renderSelection()
      } catch (error) {
        report(error)
        renderSelection()
      }
    }
    $('batch-order').onchange = () => {
      resetPreview()
      renderPreview()
    }
    $('batch-destination').onchange = () => {
      invalidatePlan()
      renderBatchCPU()
    }
    const parameterChange = () => {
      invalidatePlan()
      renderPreview()
      renderBatchBudget()
    }
    $('batch-load').onchange = parameterChange
    $('batch-threads').oninput = $('batch-concurrency').oninput = parameterChange
    $('batch-smt').onchange =
      $('batch-tier').onchange =
      $('batch-strategy').onchange =
        parameterChange
    on('batch-recommend', () => changeBatchCPU(topology()?.recommended || []))
    on('batch-cpu-all', () =>
      changeBatchCPU(
        topology()?.cores.flatMap((core) => core.threads.map((thread) => thread.id)) || []
      )
    )
    on('batch-preview-prev', () => {
      previewOffset -= 12
      renderPreview()
    })
    on('batch-preview-next', () => {
      previewOffset += 12
      renderPreview()
    })
    function seedSettings(settings) {
      batchEngineId = settings.engineId || 'bundled'
      $('batch-tier').value = settings.tier
      $('batch-load').value = settings.load
      $('batch-threads').value = 1
      $('batch-smt').value = '1'
      $('batch-concurrency').value = ''
      if (settings.cpus.length) cpuByDestination.local = [...settings.cpus]
      if (settings.serverKey === server?.key && settings.serverCpus?.length)
        cpuByDestination.server = [...settings.serverCpus]
      $('batch-destination').value =
        settings.destination === 'server' && server ? 'server' : 'local'
    }
    function fromTask(sessionId, file) {
      const settings = { ...currentSettings() }
      const start = async () => {
        visibleRun = ''
        batchOrigin = {
          label: 'utilities.backToCurrentTask',
          open: () => (sessionId ? openSession(sessionId) : openTasks()),
        }
        runOffset = 0
        scan = null
        reference = ''
        referenceFile = null
        jobOverrides.clear()
        checkedJobs.clear()
        selected.clear()
        resetPreview()
        seedSettings(settings)
        const where = file?.location || 'local'
        $('batch-source').value = where
        if (where === 'server') $('batch-destination').value = 'server'
        document.querySelector('[name=batch-mode][value="1vn"]').checked = true
        setHistory()
        open('batch')
        await scanFolder(file ? { sessionId, file } : {})
      }
      if (file?.location === 'server')
        return connect(
          translate('utilities.scanTheServerDirectoryContainingTheCurrent'),
          start,
          file.serverKey
        )
      return start()
    }
    function openQueue(id) {
      const same = panel === 'batch' && id === visibleRun
      if (id !== visibleRun) runOffset = 0
      visibleRun = id
      setHistory()
      open('batch', true, same)
    }
    on('batch-origin', () => batchOrigin?.open())
    function queueId() {
      return panel === 'batch' ? visibleRun : ''
    }
    function forgetQueue(id) {
      history = history.filter((item) => item.id !== id)
      if (visibleRun === id) {
        visibleRun = ''
        runOffset = 0
        ++pageRequest
        if (panel === 'batch') renderBatch()
      }
      setHistory()
    }
    function batchRequest() {
      const where = destination(),
        cpus = batchCPUs()
      const index = new Map(pairFiles().map((file, i) => [file.path, i]))
      const parameters = {}
      for (const [key, value] of jobOverrides) {
        const position = validJobIndex(key, index)
        if (position != null) parameters[position] = value
      }
      return {
        scanId: scan.id,
        files: targetFiles().map((file) => file.path),
        reference,
        order: overrides,
        parameters,
        mode: mode(),
        concurrency: Number($('batch-concurrency').value) || null,
        defaults: defaultParameters(),
        strategy: $('batch-strategy').value,
        settings: {
          engineId: batchEngineId || currentSettings().engineId,
          destination: where,
          cpus: where === 'local' ? cpus : [],
          serverCpus: where === 'server' ? cpus : [],
          serverKey: server?.key,
        },
      }
    }
    on('batch-check-page', () => {
      for (const check of $('batch-preview').querySelectorAll('input[data-pair]'))
        checkedJobs.add(check.dataset.pair)
      renderPreview()
    })
    on('batch-uncheck', () => {
      checkedJobs.clear()
      renderPreview()
    })
    const jobDialog = $('batch-job-dialog')
    function editJob(entry) {
      jobEditor = entry
      const settings = jobOverrides.get(entry.key) || defaultParameters()
      assign('batch-job-pair', entry.query.name + ' × ' + entry.target.name)
      assign('batch-job-notice', '')
      $('batch-job-tier').value = settings.tier
      $('batch-job-load').value = settings.load
      $('batch-job-cores').value = settings.cores
      $('batch-job-smt').value = settings.perCore
      const count = activeChecked().length
      assign('batch-job-apply', translate('utilities.applyToSelectedPairs', number(count)))
      $('batch-job-apply').disabled = !count
      $('batch-job-reset').disabled = !jobOverrides.has(entry.key)
      jobDialog.showModal()
    }
    function saveJob(keys) {
      const input = $('batch-job-cores')
      if (!input.checkValidity()) {
        input.reportValidity()
        return
      }
      const settings = {
        tier: $('batch-job-tier').value,
        load: $('batch-job-load').value,
        cores: +input.value,
        perCore: +$('batch-job-smt').value,
      }
      for (const key of keys) jobOverrides.set(key, settings)
      jobDialog.close()
      parameterChange()
    }
    on('batch-job-save', () => saveJob([jobEditor.key]))
    on('batch-job-apply', () => saveJob(activeChecked()))
    on('batch-job-reset', () => {
      jobOverrides.delete(jobEditor.key)
      jobDialog.close()
      parameterChange()
    })
    on('batch-calculate', () =>
      operation('batch-calculate', 'utilities.calculating', async () => {
        const request = batchRequest()
        const stamp = JSON.stringify(request)
        const result = await lia.batchPlan(request)
        if (!scan || stamp !== JSON.stringify(batchRequest())) return
        concurrencyPlan = { result, local: request.settings.destination === 'local' }
        renderPlan()
      })
    )
    function renderPlan() {
      if (!concurrencyPlan) return
      const { result, local } = concurrencyPlan
      const area = $('batch-waves')
      area.hidden = false
      area.replaceChildren(
        element(
          'p',
          translate(
            'utilities.jobsCoresLogicalCpusUpToAt',
            number(result.total),
            result.cores,
            result.threads,
            result.limit
          ),
          'utility-help'
        ),
        ...result.waves.map((wave, index) => {
          const block = element('div', '', 'batch-wave')
          block.append(
            element(
              'b',
              index
                ? translate('utilities.nextDispatchExample', index + 1)
                : translate('utilities.firstDispatch')
            ),
            ...wave.map((item) => {
              const line = element('div', '', 'batch-wave-entry')
              line.append(
                element('span', item.query + ' × ' + item.target),
                element('small', jobLabel(item) + ' · CPU ' + cpuLabels(item.cpus, local))
              )
              return line
            })
          )
          return block
        })
      )
    }
    on('batch-start', () =>
      operation('batch-start', 'utilities.starting', async () => {
        const data = await lia.batchStart(batchRequest())
        visibleRun = data.id
        runOffset = 0
        setHistory(data)
        renderBatch()
        renderRun(data)
        $('batch-live').scrollIntoView({ block: 'start' })
      })
    )

    let batchMenuKey = null,
      batchDispatchBlocked = null
    function setHistory(batch) {
      if (batch)
        history = [batch, ...history.filter((item) => item.id !== batch.id)].sort(
          (a, b) => b.created - a.created
        )
      const select = $('batch-history')
      const key = JSON.stringify([
        getLanguage(),
        history.map((item) => [item.id, item.mode, item.label, item.title, item.created]),
      ])
      if (key !== batchMenuKey) {
        batchMenuKey = key
        select.replaceChildren(
          new Option(translate('ui.newQueue'), ''),
          ...history.map(
            (item) =>
              new Option(
                (item.mode === '1vn' ? '1vN' : 'NvN') +
                  ' · ' +
                  (item.title || item.label.split(/[\\/]/).filter(Boolean).at(-1) || item.label) +
                  ' · ' +
                  new Date(item.created).toLocaleString(getLanguage(), {
                    month: 'numeric',
                    day: 'numeric',
                    hour: '2-digit',
                    minute: '2-digit',
                  }),
                item.id
              )
          )
        )
      }
      select.value = visibleRun
      const dispatchBlocked = history.some((item) => activeStates.has(item.state))
      if (!batch || dispatchBlocked !== batchDispatchBlocked) renderBatchBudget()
      batchDispatchBlocked = dispatchBlocked
      $('home-batch').hidden = !history.length
      batchChanged(history)
    }
    function renderRun(data) {
      if (data.id !== visibleRun) return
      const counts = data.counts,
        ended = counts.done + counts.failed + counts.cancelled
      const state = {
        running: translate('utilities.dispatching'),
        paused: translate('utilities.dispatchPaused'),
        stopping: translate('utilities.canceling'),
        cancelled: translate('utilities.batchCanceled'),
        finished: translate('utilities.queueFinished'),
        interrupted: translate('utilities.queueInterrupted'),
      }
      const live = $('batch-live')
      if (
        live.dataset.queue === data.id &&
        activeStates.has(live.dataset.state) &&
        data.state === 'finished'
      )
        window.liaMotion.confirm($('batch-live-title'))
      live.dataset.queue = data.id
      live.dataset.state = data.state
      assign('batch-live-title', state[data.state])
      const capacity = data.pool
        ? translate(
            'utilities.coresLogicalCpusConcurrencyLimit',
            data.pool.cores,
            data.pool.threads,
            data.concurrency
          )
        : translate('utilities.jobsThreads', data.tier, data.concurrency, data.threads)
      const local = data.destination === '本机'
      assign(
        'batch-live-meta',
        (local ? translate('ui.local') : data.destination) + ' · ' + capacity
      )
      $('batch-pause').hidden = !['running', 'paused'].includes(data.state)
      $('batch-stop').hidden = $('batch-pause').hidden
      assign(
        'batch-pause',
        data.state === 'paused'
          ? translate('utilities.resumeDispatch')
          : translate('ui.pauseDispatch')
      )
      if (getLanguage() === 'en') {
        $('batch-pause').setAttribute(
          'aria-label',
          data.state === 'paused' ? 'Resume dispatching batch jobs' : 'Pause dispatching batch jobs'
        )
        $('batch-stop').setAttribute('aria-label', 'Cancel batch')
      } else {
        $('batch-pause').removeAttribute('aria-label')
        $('batch-stop').removeAttribute('aria-label')
      }
      $('batch-progress').max = data.total
      $('batch-progress').value = ended
      $('batch-progress-track').style.setProperty('--batch-progress', ended / data.total)
      assign(
        'batch-live-count',
        [
          translate('utilities.finished', number(ended), number(data.total)),
          translate('utilities.running3', counts.running),
          translate('utilities.completed', counts.done),
          translate('utilities.failed', counts.failed),
          translate('utilities.canceled', counts.cancelled),
        ].join(' · ')
      )
      table(
        data.items.map((item) => {
          const actions = [
            element('span', translate(status[item.state] || item.state), 'utility-state'),
          ]
          if (item.state === 'done' && item.jobId)
            actions.push(action(translate('utilities.openResult'), () => openResult(item.jobId)))
          if (item.jobId)
            actions.push(action(translate('utilities.viewTask'), () => openSession(item.sessionId)))
          else if (item.error)
            actions.push(action(translate('utilities.viewDetails'), () => message(item.error)))
          const config = item.parameters
            ? jobLabel(item.parameters)
            : translate('utilities.threads', data.tier, data.threads)
          return {
            ...item,
            config: config + (item.cpus?.length ? ' · CPU ' + cpuLabels(item.cpus, local) : ''),
            actions,
          }
        }),
        translate('utilities.jobStatus'),
        $('batch-results')
      )
      pages('batch-live', data.offset, data.total)
      if (resources?.id !== data.id) {
        resources = {
          id: data.id,
          samples: [],
          noteKey: 'ui.samplesIncludeOtherProcessesOnTheExecution',
        }
        drawMonitor()
      }
      $('batch-monitor').hidden = !activeStates.has(data.state) && !resources.samples.length
      if (activeStates.has(data.state)) pollMonitor()
    }
    function drawMonitor() {
      const samples = resources?.samples || []
      assign(
        'batch-monitor-note',
        translate(resources?.noteKey || 'ui.samplesIncludeOtherProcessesOnTheExecution')
      )
      const latest = samples.at(-1)
      const percent = (value) => (value == null ? '—' : value + '%')
      assign('batch-host-cpu', percent(latest?.cpu))
      assign('batch-pool-cpu', percent(latest?.poolCpu))
      assign(
        'batch-host-memory',
        latest ? size(latest.memoryUsed) + ' / ' + size(latest.memoryTotal) : '—'
      )
      assign('batch-active-cores', latest ? translate('comparison.cores', latest.allocated) : '—')
      assign(
        'batch-monitor-time',
        latest
          ? new Date(latest.at).toLocaleTimeString(getLanguage(), { hour12: false })
          : translate('utilities.waitingForSamples')
      )
      const canvas = $('batch-monitor-chart')
      const ctx = canvas.getContext('2d')
      const { width, height } = canvas
      ctx.clearRect(0, 0, width, height)
      window.createLiaResourcePlot(samples).draw(ctx, width, height)
      $('batch-monitor-export').disabled = !samples.length
    }
    $('batch-monitor-export').onclick = () => {
      if (resources?.samples.length) beginExport(window.createLiaResourcePlot(resources.samples))
    }
    let lastPoll = 0
    async function pollMonitor() {
      if (
        monitoring ||
        !visibleRun ||
        panel !== 'batch' ||
        $('utilities-view').hidden ||
        !activeStates.has($('batch-live').dataset.state) ||
        Date.now() - lastPoll < 2300
      )
        return
      const id = visibleRun
      monitoring = true
      lastPoll = Date.now()
      try {
        const sample = await lia.batchMonitor(id)
        if (!sample || resources?.id !== id) return
        resources.samples = [...resources.samples.slice(-39), sample]
        resources.noteKey = 'utilities.terracottaShowsSystemCpuUseAndGreen'
        drawMonitor()
      } catch (error) {
        if (resources?.id === id) {
          resources.noteKey = 'utilities.samplingFailedRetryingAutomatically'
          drawMonitor()
        }
      } finally {
        monitoring = false
      }
    }
    setInterval(pollMonitor, 2500)
    async function refreshRun() {
      if (!visibleRun || panel !== 'batch') return
      const request = ++pageRequest
      const data = await lia.batchPage(visibleRun, runOffset)
      if (request === pageRequest) renderRun(data)
    }
    lia.onBatch((batch) => {
      setHistory(batch)
      if (batch.id !== visibleRun || panel !== 'batch') return
      if (runRefresh !== null) return
      runRefresh = setTimeout(() => {
        runRefresh = null
        refreshRun().catch(report)
      }, 90)
    })
    lia
      .batchList()
      .then((list) => {
        history = list
        setHistory()
      })
      .catch(report)
    $('batch-history').onchange = () => {
      visibleRun = $('batch-history').value
      runOffset = 0
      renderBatch()
      refreshRun().catch(report)
    }
    on('home-batch', () => {
      visibleRun = history[0]?.id || ''
      runOffset = 0
      setHistory()
      open('batch')
    })
    on('batch-live-prev', async () => {
      runOffset -= 12
      await refreshRun()
    })
    on('batch-live-next', async () => {
      runOffset += 12
      await refreshRun()
    })
    on('batch-pause', () =>
      lia.batchControl(visibleRun, $('batch-live').dataset.state === 'paused' ? 'resume' : 'pause')
    )
    on('batch-stop', () => lia.batchControl(visibleRun, 'cancel'))

    const trackDialog = $('track-gff-dialog')
    function convertTrack(assembly) {
      trackConversion = {
        previous: {
          feature: $('gff-feature').value,
          crop: $('gff-crop').checked,
          expanded: $('gff-advanced').open,
        },
      }
      $('gff-feature').value = ''
      $('gff-crop').checked = false
      $('gff-advanced').open = false
      $('track-gff-side').replaceChildren(
        ...(assembly.assembly
          ? [new Option(assembly.assembly, 'assembly')]
          : [
              new Option(translate('utilities.querySide', assembly.query), 'query'),
              new Option(translate('utilities.targetSide', assembly.target), 'target'),
            ])
      )
      $('track-gff-side-field').hidden = Boolean(assembly.assembly)
      assign(
        'track-gff-context',
        assembly.assembly
          ? translate('utilities.clickAGeneToExpandItsAssociated', assembly.assembly)
          : translate('utilities.queryAnnotationsAreSharedByTheRegion')
      )
      assign('track-gff-notice', '')
      $('track-gff-slot').append($('gff-input-panel'))
      renderFormat()
      trackDialog.showModal()
    }
    trackDialog.onclose = () => {
      if (trackDialog.open) return
      if (trackConversion?.previous) {
        $('gff-feature').value = trackConversion.previous.feature
        $('gff-crop').checked = trackConversion.previous.crop
        $('gff-advanced').open = trackConversion.previous.expanded
      }
      trackConversion = null
      $('gff-input-slot').append($('gff-input-panel'))
      if (!busy.has('gff-convert')) assign('gff-convert', translate('ui.convertAndSaveBed'))
      renderFormat()
    }
    function renderFormat() {
      const direct = Boolean(trackConversion)
      if (!busy.has('gff-convert'))
        assign(
          'gff-convert',
          direct ? translate('utilities.addAnnotations') : translate('ui.convertAndSaveBed')
        )
      assign(
        'gff-crop-label',
        direct
          ? translate('utilities.loadSelectedIntervalOnly')
          : translate('ui.exportSelectedIntervalOnly')
      )
      assign('gff-file', annotation?.name || translate('ui.supportsGffGff3GtfAndGzFiles'))
      $('gff-file').title = annotation?.path || ''
      const region = gffRange()
      $('gff-custom-feature-field').hidden = $('gff-feature').value !== '@custom'
      $('gff-region-fields').hidden = !$('gff-crop').checked
      $('gff-rebase-field').hidden = direct
      $('gff-sequence-custom-field').hidden = $('gff-sequence').value !== '@custom'
      $('gff-convert').disabled =
        !annotation ||
        busy.has('gff-convert') ||
        region === false ||
        ($('gff-feature').value === '@custom' && !$('gff-custom-feature').value.trim())
      const base = region?.rebase
        ? translate('utilities.theExportedBedStartsAt0Original')
        : translate('ui.featuresOverlappingTheIntervalAreClippedTo')
      assign(
        'gff-range-hint',
        region === false ? translate('utilities.chooseAChromosomeAndEnterAValid') : base
      )
      $('gff-result').hidden = !bed
      if (!bed) return
      assign('gff-result-name', bed.name)
      const range = bed.region
      assign(
        'gff-result-detail',
        [
          translate('utilities.annotations', number(bed.rows)),
          range
            ? range.sequence +
              ' ' +
              number(range.start) +
              '–' +
              (range.end ? number(range.end) : translate('utilities.end'))
            : '',
          range?.rebase ? translate('utilities.cropStartResetTo1') : '',
          bed.clipped
            ? translate('utilities.clippedFeaturesAtTheBoundary', number(bed.clipped))
            : '',
          bed.filtered ? translate('utilities.skippedFeaturesByType', number(bed.filtered)) : '',
        ]
          .filter(Boolean)
          .join(' · ')
      )
      assign(
        'gff-query',
        range?.rebase
          ? translate('utilities.addToQuerySideAtOriginalCoordinates')
          : translate('ui.addToQueryTrack')
      )
      assign(
        'gff-target',
        range?.rebase
          ? translate('utilities.addToTargetSideAtOriginalCoordinates')
          : translate('ui.addToTargetTrack')
      )
      $('gff-result-name').title = bed.path
    }
    function gffRange() {
      if (!$('gff-crop').checked) return null
      const sequence =
        $('gff-sequence').value === '@custom'
          ? $('gff-sequence-custom').value.trim()
          : $('gff-sequence').value
      const read = (id) =>
        $(id)
          .value.trim()
          .replace(/[,，\s]/g, '')
      const from = read('gff-start'),
        to = read('gff-end')
      const start = Number(from),
        end = to ? Number(to) : null
      if (
        !sequence ||
        !/^\d+$/.test(from) ||
        !Number.isSafeInteger(start) ||
        start < 1 ||
        (to && (!/^\d+$/.test(to) || !Number.isSafeInteger(end) || end < start))
      )
        return false
      return { sequence, start, end, rebase: !trackConversion && $('gff-rebase').checked }
    }
    function renderGffChoices() {
      const feature = $('gff-feature'),
        sequence = $('gff-sequence')
      const selectedType = feature.value,
        selectedSequence = sequence.value
      const types = [
        ...new Set(['gene', 'mRNA', 'transcript', 'exon', 'CDS', ...(gffInfo?.types || [])]),
      ]
      feature.replaceChildren(
        new Option(translate('ui.allTypes'), ''),
        ...types.map((type) => new Option(type, type)),
        new Option(translate('ui.customType'), '@custom')
      )
      feature.value = selectedType
      sequence.replaceChildren(
        new Option(translate('ui.chooseChromosome'), ''),
        ...(gffInfo?.sequences || []).map((name) => new Option(name, name)),
        new Option(translate('ui.enterNameManually'), '@custom')
      )
      sequence.value = [...sequence.options].some((option) => option.value === selectedSequence)
        ? selectedSequence
        : ''
    }
    let readingChoices
    function setAnnotation(source) {
      annotation = source
      bed = null
      gffInfo = null
      renderGffChoices()
      renderFormat()
      readChoices()
    }
    // Unfiltered imports should never decompress the entire annotation twice.
    function readChoices() {
      const source = annotation
      if (!source || !$('gff-advanced').open || gffInfo || readingChoices === source) return
      readingChoices = source
      lia
        .gffMetadata(source.path)
        .then((info) => {
          if (annotation !== source) return
          gffInfo = info
          renderGffChoices()
          renderFormat()
        })
        .catch((error) => {
          if (annotation === source) report(error)
        })
        .finally(() => {
          if (readingChoices === source) readingChoices = null
        })
    }
    $('gff-advanced').ontoggle = readChoices
    for (const id of ['gff-feature', 'gff-crop', 'gff-sequence', 'gff-rebase'])
      $(id).onchange = renderFormat
    for (const id of ['gff-custom-feature', 'gff-sequence-custom', 'gff-start', 'gff-end'])
      $(id).oninput = renderFormat
    on('gff-choose', async () => {
      const source = await lia.chooseGff()
      if (source) setAnnotation(source)
    })
    on('gff-convert', () =>
      operation(
        'gff-convert',
        trackConversion ? 'utilities.readingAnnotations' : 'fasta.converting',
        async () => {
          const request = trackConversion
          const side = $('track-gff-side').value
          const range = gffRange()
          if (range === false) throw new Error(translate('utilities.checkTheCropInterval'))
          const feature =
            $('gff-feature').value === '@custom'
              ? $('gff-custom-feature').value.trim()
              : $('gff-feature').value
          if (request) {
            const source = annotation
            const index = await lia.indexAnnotation(source.path, feature, range)
            if (request !== trackConversion || !trackDialog.open) return
            await useBed(side, { name: source.name, index, range, complete: !feature })
            trackDialog.close()
            return
          }
          const result = await lia.convertGff(annotation.path, feature, range)
          if (!result) return
          bed = { ...result, source: annotation.path, feature }
          requestAnimationFrame(() => window.liaMotion.confirm($('gff-result')))
        }
      )
    )
    on('gff-reveal', () => lia.revealBed(bed.path))
    async function addConvertedTrack(side) {
      const file = bed
      const index = await lia
        .indexAnnotation(file.source, file.feature, file.region)
        .catch(() => null)
      await useBed(
        side,
        index ? { ...file, index, range: file.region, complete: !file.feature } : file
      )
    }
    on('gff-query', () => addConvertedTrack('query'))
    on('gff-target', () => addConvertedTrack('target'))

    function refreshLanguage() {
      updateConnection(server)
      renderProfileHelp()
      const saved = $('server-profile').querySelector('[value=saved]')
      if (saved && defaultProfile)
        setText(saved, translate('utilities.saved', defaultProfile.user, defaultProfile.host))
      renderSftp()
      if (!sftp) assign('sftp-label', translate('ui.directoryContents'))
      renderGffChoices()
      renderFormat()
      setHistory()
      renderPlan()
      if (visibleRun) refreshRun().catch(report)
      if (resources) drawMonitor()
    }

    function operationHelpState() {
      const l = $('batch-live')
      return {
        panel,
        batchState:
          panel === 'batch' && visibleRun && visibleRun === l.dataset.queue
            ? l.dataset.state
            : undefined,
        hasScan: panel === 'batch' ? Boolean(scan) : undefined,
        hasPlan: panel === 'batch' ? Boolean(concurrencyPlan) : undefined,
        serverConnected: Boolean(server),
        sftpOpen: panel === 'server' ? !$('server-sftp').hidden : undefined,
        fastaOutput: panel === 'fasta' ? !$('fasta-output').hidden : undefined,
      }
    }
    return {
      open,
      refresh,
      refreshLanguage,
      cpuPicker,
      connect,
      pickRemote,
      convertTrack,
      fromTask,
      openQueue,
      queueId,
      forgetQueue,
      operationHelpState,
      connection: () => server,
      localChanged: () => {
        if (panel === 'batch') renderBatchCPU()
      },
    }
  }
})()

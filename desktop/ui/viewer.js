window.createLiaViewer = (() => {
  const { getLanguage, sessionTitle, translate, setText, labelNode } = window.liaLocale
  const $ = (id) => document.getElementById(id)
  const formatInteger = new Intl.NumberFormat('en-US').format
  const fmt = (n) => formatInteger(Math.round(n))
  const clamp = (n, a, b) => Math.max(a, Math.min(n, b))
  const loci = new Set(['pair', 'tracks', 'identity'])
  const palettes = {
    standard: { forward: '#397366', reverse: '#a84b3b', strength: 1.25, dash: [] },
    contrast: { forward: '#124959', reverse: '#a13518', strength: 1.75, dash: [] },
    blue: {
      forward: '#084d91',
      reverse: '#4c80bd',
      strength: 1.55,
      dash: [4, 2],
      background: '#ffffff',
      band: '#f1f6fb',
      grid: '#d8e4ee',
      border: '#9bb2c9',
      bar: '#bbd1e5',
    },
    accessible: { forward: '#0072b2', reverse: '#b84b00', strength: 1.7, dash: [4, 2] },
  }
  const rgb = (hex) => [1, 3, 5].map((i) => parseInt(hex.slice(i, i + 2), 16)).join(',')
  const bedColors = { query: '#704388', target: '#6b5415' }
  const peakColors = { exon: '#4c65a3', utr: '#91cbea', noncoding: '#e9abc4', unknown: '#d8cfd2' }
  const peakLabels = {
    exon: 'comparison.exon',
    utr: 'UTR',
    noncoding: 'comparison.otherConservedRegions',
    unknown: 'comparison.unclassifiedConservedPeaks',
  }
  const projections = {
    'one-to-one': 'ui.oneToOne',
    'query-to-many': 'ui.queryToMultipleTargets',
    'target-to-many': 'ui.targetToMultipleQueries',
  }
  const projectionLabel = (value) => translate(projections[value] || value)
  const paletteRgb = new Map(
    Object.values(palettes)
      .flatMap((p) => [p.forward, p.reverse])
      .map((color) => [color, rgb(color)])
  )
  function units(n) {
    for (const [k, label] of [
      [1e9, 'Gb'],
      [1e6, 'Mb'],
      [1e3, 'kb'],
      [1, 'bp'],
    ])
      if (n >= k) return Number((n / k).toFixed(2)) + ' ' + label
    return '0 bp'
  }
  const at = (s, a, b) => s.name + ':' + fmt(a + 1) + '-' + fmt(b)
  function el(tag, text, cls) {
    const node = document.createElement(tag)
    if (text != null) setText(node, text)
    if (cls) node.className = cls
    return node
  }
  function makeDemo() {
    let rng = 7181
    const random = () => (rng = (Math.imul(rng, 1664525) + 1013904223) >>> 0) / 4294967296
    const sides = [
      [172, 148, 137, 112, 89, 65, 50, 36],
      [162, 139, 129, 103, 87, 76, 59, 48, 37],
    ].map((a) => {
      let offset = 0
      return a.map((v, i) => ({
        id: i + 1,
        name: 'chr' + (i + 1),
        length: v * 1e6,
        offset: (offset += v * 1e6) - v * 1e6,
        exact: 1,
      }))
    })
    const [query, target] = sides,
      totals = sides.map((s) => s.at(-1).offset + s.at(-1).length)
    const plans = [
      [1, 2, 1],
      [1, 6, 1],
      [2, 1, 1],
      [2, 5, -1],
      [3, 4, -1],
      [3, 1, 1],
      [4, 7, 1],
      [4, 3, 1],
      [5, 5, 1],
      [5, 3, -1],
      [6, 3, 1],
      [6, 8, -1],
      [7, 6, 1],
      [7, 7, -1],
      [8, 9, 1],
      [4, 8, -1],
      [3, 8, -1],
      [2, 3, 1],
      [5, 6, 1],
      [6, 2, -1],
      [7, 1, 1],
      [8, 6, 1],
    ]
    const blocks = [],
      pairs = []
    for (const [k, [q, t, s]] of plans.entries()) {
      const Q = query[q - 1].length,
        T = target[t - 1].length
      const length = 0.12 + random() * 0.64,
        a0 = 0.05 + random() * (0.9 - length),
        c0 = 0.04 + random() * (0.9 - length)
      let n = 0,
        weight = 0
      for (let i = 0; i < 100; i++) {
        if (random() < 0.12) continue
        const a = Math.floor(Q * (a0 + (length * i) / 100)),
          c = Math.floor(T * (c0 + (length * (s > 0 ? i : 99 - i)) / 100))
        const size = Math.floor((Math.min(Q, T) * length * (0.24 + random() * 0.57)) / 100)
        blocks.push({
          id: blocks.length + 1,
          q,
          t,
          a,
          b: a + size,
          c,
          d: c + size,
          s,
          paired: size,
        })
        n++
        weight += size
      }
      pairs.push({ q, t, n, weight, paired: weight, plus: s > 0 ? n : 0, minus: s < 0 ? n : 0 })
    }
    pairs.sort((a, b) => b.weight - a.weight)
    return {
      meta: {
        id: 'demo',
        kind: 'demo',
        query,
        target,
        totals,
        blocks: blocks.length,
        paired: blocks.reduce((n, b) => n + b.paired, 0),
        known: blocks.length,
        pairs: pairs.length,
      },
      overview: { grid: 384, density: [], longest: blocks, pairs },
      blocks,
    }
  }

  return function viewer({
    message,
    show,
    visitRun,
    visitBatch,
    prepareJob,
    convertTrack,
    browseAssembly,
  }) {
    const canvas = $('track-canvas'),
      dialog = $('comparison-dialog')
    let ctx = canvas.getContext('2d')
    let meta,
      overview,
      wholeOriginal,
      demo,
      which = 'atlas',
      q,
      t,
      scope,
      crop,
      region,
      pairs,
      selected = null,
      hits = [],
      geo
    const savedTracks = new Map()
    let beds = {},
      annotations = {},
      pendingBeds = {},
      identity = null,
      peakData = null,
      identityFailed = false
    const selection = $('plot-palette')
    let paletteKey = Object.hasOwn(palettes, localStorage.getItem('lia-plot-palette'))
      ? localStorage.getItem('lia-plot-palette')
      : 'standard'
    const palette = () => palettes[paletteKey]
    const directionColor = (s) => (s > 0 ? palette().forward : palette().reverse)
    const color = (s, a) =>
      'rgba(' + paletteRgb.get(directionColor(s)) + ',' + Math.min(1, a * palette().strength) + ')'
    function applyPalette() {
      selection.value = paletteKey
      const view = $('browser-view')
      view.style.setProperty('--synteny-forward', palette().forward)
      view.style.setProperty('--synteny-reverse', palette().reverse)
      view.dataset.plotPalette = paletteKey
      $('orientation-style').hidden = which === 'identity' || !palette().dash.length
    }
    applyPalette()
    selection.onchange = () => {
      if (!Object.hasOwn(palettes, selection.value)) return
      paletteKey = selection.value
      localStorage.setItem('lia-plot-palette', paletteKey)
      applyPalette()
      draw()
    }
    let token = null,
      version = 0,
      timer = null,
      gesture = null,
      brush = null,
      atlasToken = 0,
      atlasPending = false,
      operationViewEpoch = 0,
      regionScope = null
    let viewportFrame = 0,
      paintedMode = null,
      menuContext = null
    const seq = (side, id) => meta[side].find((s) => s.id === id)
    const indexes = { query: new Map(), target: new Map() }
    const atId = (side, id) => indexes[side].get(id)
    const strand = () => Number($('plot-strand').value)
    let customMinimum = 10000
    const minimum = () =>
      !$('length-enabled').checked
        ? 0
        : $('plot-length').value === 'custom'
          ? customMinimum
          : Number($('plot-length').value)
    const matches = (block, min = minimum()) =>
      (block.paired ?? Math.min(block.b - block.a, block.d - block.c)) >= min
    const short = (text) => (text.length > 10 ? text.slice(0, 3) + '…' + text.slice(-6) : text)
    let comparisonProgress
    function state(phase, count = 0) {
      comparisonProgress = { phase, count }
      const labels = {
        query: translate('comparison.readingQueryAssembly', units(count)),
        target: translate('comparison.readingTargetAssembly', units(count)),
        blocks: translate('comparison.indexingAlignmentRecords', fmt(count)),
        summaries: translate('comparison.buildingGenomeWideDensityAndChromosomePairs'),
        start: translate('comparison.checkingAlignmentInput'),
        atlas: translate('comparison.loadingGenomeOverview'),
        transfer: translate('comparison.syncingServerResultsAndAssemblyLengths'),
      }
      $('comparison-progress').hidden = false
      setText($('comparison-progress-text'), labels[phase])
    }
    lia.onComparisonProgress((e) => {
      if (e.token === token) state(e.phase, e.value)
    })
    $('cancel-comparison').onclick = async () => {
      const id = token
      token = null
      $('comparison-progress').hidden = true
      if (id) await lia.comparisonCancel(id)
    }
    async function load(request) {
      dialog.close()
      if (request.jobId && !prepareJob(request.jobId, () => load(request))) return
      show()
      const old = token
      const id = crypto.randomUUID()
      token = id
      if (old) await lia.comparisonCancel(old)
      state('start')
      try {
        const data = await lia.comparisonLoad({ ...request, token: id })
        if (token !== id) return
        state('atlas')
        const atlas = await lia.comparisonQuery(data.id, 'atlas', {})
        if (token !== id) return
        demo = null
        open(data, atlas)
      } catch (e) {
        if (token === id) message(e.message)
      } finally {
        if (token === id) {
          token = null
          $('comparison-progress').hidden = true
        }
      }
    }
    function dialogFor(title, note, children, confirm) {
      setText($('comparison-dialog-title'), title)
      setText($('comparison-dialog-note'), note)
      $('comparison-dialog-content').replaceChildren(...children)
      $('import-comparison-confirm').hidden = !confirm
      $('import-comparison-confirm').onclick = confirm || null
      if (!dialog.open) dialog.showModal()
    }
    $('existing-comparison').onclick = async () => {
      try {
        const items = (await lia.comparisonResults()).map((item) => {
          const b = el('button', null, 'compare-result')
          b.type = 'button'
          const detail =
            (item.kind === 'align'
              ? translate('comparison.raw')
              : translate('comparison.normalized')) + projectionLabel(item.mode)
          b.append(
            el('span', sessionTitle(item)),
            el(
              'small',
              detail +
                (item.needsSync ? translate('comparison.syncBeforeOpening', item.hostname) : '')
            )
          )
          b.onclick = () => load({ jobId: item.id })
          return b
        })
        dialogFor(
          translate('comparison.existingAlignmentResults'),
          translate('comparison.chooseACompletedResultFromATask'),
          items.length
            ? items
            : [el('p', translate('comparison.noCompletedAlignmentsYet'), 'empty-note')]
        )
      } catch (e) {
        message(e.message)
      }
    }
    async function chooseComparison(raw) {
      try {
        const file = await (raw ? lia.comparisonRawDirectory() : lia.chooseFile('track'))
        if (!file) return
        const req = { file: file.path, raw }
        const options = ['query', 'target'].map((axis, i) => {
          const b = el(
            'button',
            i
              ? translate('comparison.chooseTargetFastaChromSizes')
              : translate('comparison.chooseQueryFastaChromSizes'),
            'compare-result'
          )
          b.type = 'button'
          b.onclick = async () => {
            const f = await lia.comparisonAssembly()
            if (f) {
              req[axis] = f.path
              setText(b, f.name)
            }
          }
          return b
        })
        dialogFor(
          file.name,
          translate('comparison.provideBothAssemblyLengthsToIncludeSequences'),
          options,
          () => load(req)
        )
      } catch (e) {
        message(e.message)
      }
    }
    $('load-track').onclick = () => chooseComparison(false)
    $('load-raw-comparison').onclick = () => chooseComparison(true)
    $('demo').onclick = () => {
      demo = makeDemo()
      open(demo.meta, demo.overview)
    }
    const vectorDialog = $('vector-dialog')
    // The batch monitor can open this dialog while the entire browser tab is hidden.
    document.body.append(vectorDialog)
    let customPlot = null
    let exportId = 0
    let loadedVersion = -1
    function beginExport(plot = null) {
      customPlot = plot
      const sampled = !plot && (which === 'atlas'
        ? meta.blocks > overview.longest.length && overview.density.length
        : which === 'pair' && region?.bins?.length)
      $('vector-preview-option').hidden = !sampled
      $('vector-preview').checked = false
      $('vector-status').hidden = true
      $('save-vector').disabled = false
      updatePngDimensions()
      vectorDialog.showModal()
    }
    vectorDialog.addEventListener('close', () => {
      exportId++
      customPlot = null
    })
    async function plotForExport() {
      if (which !== 'atlas' && which !== 'pair') return null
      const whole = which === 'atlas'
      if ($('vector-preview').checked) return { preview: true }
      if (meta.id === 'demo' || (whole ? meta.blocks === overview.longest.length : region?.rows))
        return { preview: false }
      const request = whole ? { ...crop, whole } : { ...scope, q: q.id, t: t.id }
      const result = await lia.comparisonQuery(meta.id, 'plot', {
        ...request, min: minimum(), strand: strand(),
      })
      if (result.overflow)
        throw new Error(translate('desktop.exportDataIsInvalidOrTooLarge') + ' · ' +
          translate('ui.zoomIn') + ' / ' + translate('ui.filterByLength') + ' / ' + translate('ui.sampledDensity'))
      return result
    }
    function exportFrame(legend) {
      if (customPlot) return customPlot.frame(legend)
      const plotWidth = canvas.clientWidth,
        plotHeight = canvas.clientHeight,
        footer = legend ? 24 : 0
      if (which !== 'tracks')
        return { plotWidth, plotHeight, x: 0, y: 0, width: plotWidth, height: plotHeight + footer }
      const { x1, yq, yt } = trackAxes(plotWidth, plotHeight)
      const hasSubset = region?.bins || (region?.rows || region?.top || []).length > 900
      const top = yq - (beds.query ? 35 : 21),
        bottom = yt + 43 + (hasSubset ? 18 : 0)
      return {
        plotWidth,
        plotHeight,
        x: 0,
        y: top,
        width: x1 + 10,
        height: bottom - top + footer,
      }
    }
    function updatePngDimensions() {
      const png = $('vector-type').value === 'PNG'
      $('png-options').hidden = !png
      if (png) {
        const scale = Number($('png-scale').value)
        const { width, height } = exportFrame($('vector-legend').checked)
        setText(
          $('png-pixels'),
          translate('comparison.pixels', fmt(width * scale), fmt(height * scale))
        )
      }
    }
    for (const id of ['vector-type', 'png-scale', 'vector-legend'])
      $(id).onchange = updatePngDimensions
    $('export-view').onclick = () => {
      if (meta) beginExport()
    }
    $('save-vector').onclick = async () => {
      const type = $('vector-type').value.toLowerCase()
      const style = {
        font: $('vector-font').value.trim().slice(0, 80) || 'Microsoft YaHei',
        size: clamp(Number($('vector-size').value) || 11, 7, 28),
        width: clamp(Number($('vector-width').value) || 1, 0.3, 4),
        legend: $('vector-legend').checked,
      }
      const id = ++exportId
      const current = () => vectorDialog.open && exportId === id
      const plot = customPlot
      $('save-vector').disabled = true
      $('vector-status').hidden = false
      setText($('vector-status'), translate('comparison.loadingCurrentView'))
      try {
        const geometry = plot ? null : await plotForExport()
        if (!current()) return
        if (!plot && loci.has(which) && loadedVersion !== version)
          throw new Error(translate('comparison.loadingCurrentView'))
        const { svg, width, height } = plot ? plot.figure(style) : figure(style, geometry)
        const data = type === 'png'
          ? await rasterize(svg, width, height, Number($('png-scale').value))
          : type === 'pdf' ? await window.liaVectorPdf(svg) : svg
        if (!current()) return
        const saved = await lia.comparisonExport({
          type, data, width, height, assembly: plot?.kind === 'assembly', monitor: plot?.kind === 'monitor',
        })
        if (!current()) return
        $('vector-status').hidden = true
        if (saved) {
          vectorDialog.close()
          message(translate('comparison.comparisonFigureExported'))
        }
      } catch (e) {
        if (current()) setText($('vector-status'), e.message)
      } finally {
        if (current()) $('save-vector').disabled = false
      }
    }
    function figure(style, geometry) {
      const { plotWidth, plotHeight, x, y, width, height } = exportFrame(style.legend)
      const previous = { ctx, geo, hits }
      const vector = new window.VectorSurface(width, height, style)
      ctx = vector
      hits = []
      try {
        ctx.fillStyle = '#fff'
        ctx.fillRect(0, 0, width, height)
        ctx.save()
        ctx.translate(-x, -y)
        if (which === 'tracks') tracks(plotWidth, plotHeight)
        else if (which === 'identity') identityChart(plotWidth, plotHeight)
        else dot(plotWidth, plotHeight, geometry)
        ctx.restore()
        ctx.font = '11px sans-serif'
        if (style.legend && which === 'identity') {
          ctx.fillStyle = '#423022'
          ctx.font = '11px sans-serif'
          if (identity?.kind === 'exact') {
            const keys = peakLegendKeys()
            const span = (width - 26) / keys.length
            let x = 13
            for (const key of keys) {
              const text = translate(peakLabels[key])
              ctx.fillStyle = peakColors[key]
              ctx.fillRect(x, height - 19, 12, 7)
              ctx.fillStyle = '#423022'
              ctx.fillText(text, x + 16, height - 12, span - 25)
              x += Math.min(span, ctx.measureText(text).width + 36)
            }
          } else
            ctx.fillText(
              identity?.kind === 'blocks'
                ? translate('comparison.blockAverageIdentity')
                : translate('comparison.noDisplayableIdentityData'),
              13,
              height - 12,
              width - 26
            )
        } else if (style.legend) {
          const y = height - 12
          const sides = which === 'tracks' ? ['query', 'target'].filter(side => beds[side]) : []
          const span = (width - 26) / (2 + sides.length)
          let x = 13
          function keyLabel(text) {
            ctx.fillStyle = '#423022'
            ctx.fillText(text, x + 16, y, span - 25)
            x += Math.min(span, ctx.measureText(text).width + 36)
          }
          for (const direction of [1, -1]) {
            ctx.strokeStyle = directionColor(direction)
            ctx.lineWidth = 2
            ctx.setLineDash(direction < 0 ? palette().dash : [])
            line(x, y - 3, x + 12, y - 3)
            keyLabel(translate(direction > 0 ? 'ui.forward' : 'ui.reverse'))
          }
          for (const side of sides) {
            ctx.fillStyle = bedColors[side]
            ctx.fillRect(x, y - 7, 11, 6)
            keyLabel(trackLabel(side))
          }
        }
        return { svg: vector.svg(), width, height }
      } finally {
        ;({ ctx, geo, hits } = previous)
      }
    }
    async function rasterize(svg, width, height, scale) {
      const scaled = svg.replace(
        'width="' + width + '" height="' + height + '"',
        'width="' + width * scale + '" height="' + height * scale + '"'
      )
      const image = new Image(),
        url = URL.createObjectURL(new Blob([scaled], { type: 'image/svg+xml' }))
      try {
        image.src = url
        await image.decode()
        const output = document.createElement('canvas')
        output.width = width * scale
        output.height = height * scale
        output.getContext('2d').drawImage(image, 0, 0, output.width, output.height)
        return output.toDataURL('image/png')
      } finally {
        URL.revokeObjectURL(url)
      }
    }
    const statsDialog = $('statistics-dialog'),
      statisticsCache = new Map()
    let pendingStats = null,
      statsError = null
    const percentage = (value) => (value == null ? '—' : (100 * value).toFixed(2) + '%')
    const bp = (value) => (value == null ? '—' : fmt(value) + ' bp')
    const count = (value) => (value == null ? '—' : fmt(value))
    function statisticsRows() {
      const ready = statisticsCache.get(meta.id),
        report = ready?.projection || meta.summary
      const waiting = pendingStats?.id === meta.id
      const content = $('statistics-content')
      const table = el('table', null, 'stats-table'),
        body = el('tbody')
      function row(name, ...values) {
        const tr = el('tr')
        tr.append(el('th', name), ...values.map((value) => el('td', value)))
        body.append(tr)
      }
      row(
        translate('comparison.recordsBeforeFiltersCurrent'),
        count(report?.before) + ' / ' + count(meta.blocks)
      )
      row(
        translate('comparison.summedPairedColumnsBeforeFiltersCurrent'),
        bp(report?.beforePaired) +
          ' / ' +
          bp(ready?.matchedColumns ?? (meta.known === meta.blocks ? meta.paired : null))
      )
      if (report?.mutual != null) {
        row(
          translate('comparison.initialReciprocalFinalOneToOnePaired'),
          bp(report.mutual) +
            ' · ' +
            percentage(report.afterPaired ? report.mutual / report.afterPaired : null)
        )
        row(translate('comparison.additionalNonconflictingPairedColumns'), bp(report.rescued))
      }
      if (ready) {
        row(translate('comparison.summedBlockSpansQueryTarget'), ready.span.map(bp).join(' / '))
        for (const [i, name] of [translate('tasks.query'), translate('tasks.target')].entries()) {
          const axis = ready.axis[i]
          row(
            translate('comparison.redundantMapping', name),
            axis ? bp(axis.repeat) + ' · ' + percentage(axis.overlapRate) : '—'
          )
          row(
            translate('comparison.nonredundantCoverage', name),
            axis
              ? bp(axis.unique) +
                  ' · ' +
                  (axis.completeAssembly
                    ? percentage(axis.coverageRate)
                    : translate('comparison.fullAssemblyLengthRequired'))
              : '—'
          )
        }
        if (ready.assessedRecords !== ready.records)
          row(
            translate('comparison.recordsEligibleForCoverageCalculations'),
            count(ready.assessedRecords) +
              ' / ' +
              count(ready.records) +
              ' · ' +
              bp(ready.measuredPairedColumns)
          )
      }
      table.append(body)
      const note = ready
        ? translate('comparison.redundantMappingUsesUniqueCoveredBasesAs')
        : translate('comparison.coverageAndRedundantMappingUseActualPaired')
      content.replaceChildren(table, el('p', note, 'stats-note'))
      if (waiting) content.append(el('p', pendingStats.text, 'stats-progress'))
      if (statsError?.id === meta.id) content.append(el('p', statsError.message, 'stats-progress'))
      $('stop-statistics').hidden = !waiting
      $('run-statistics').hidden = Boolean(ready) || waiting || meta.kind === 'demo'
      if (meta.kind === 'demo')
        content.append(
          el('p', translate('comparison.theSimulatedExampleIsForExploringThe'), 'stats-note')
        )
    }
    $('comparison-statistics').onclick = () => {
      if (meta) {
        statisticsRows()
        statsDialog.showModal()
      }
    }
    lia.onStatisticsProgress(({ token, phase, value }) => {
      if (pendingStats?.token !== token) return
      pendingStats.text =
        phase === 'merge'
          ? translate('comparison.mergingCoveredIntervalsOnBothSides')
          : translate('comparison.countingPairedColumnsRecords', fmt(value))
      if (meta?.id === pendingStats.id && statsDialog.open) statisticsRows()
    })
    $('run-statistics').onclick = async () => {
      if (pendingStats) {
        message(translate('comparison.fullStatisticsAreAlreadyRunning'))
        return
      }
      const request = {
        id: meta.id,
        token: crypto.randomUUID(),
        text: translate('comparison.preparingCoverageStatistics'),
      }
      pendingStats = request
      statsError = null
      statisticsRows()
      try {
        statisticsCache.set(request.id, await lia.comparisonStatistics(request.id, request.token))
      } catch (e) {
        if (pendingStats === request)
          statsError = {
            id: request.id,
            message: e.message.replace(/^Error invoking remote method '[^']+': Error: /, ''),
          }
      } finally {
        if (pendingStats === request) pendingStats = null
        if (statsDialog.open) statisticsRows()
      }
    }
    $('stop-statistics').onclick = async () => {
      const request = pendingStats
      pendingStats = null
      if (request) await lia.cancelStatistics(request.token)
      if (statsDialog.open) statisticsRows()
    }
    $('show-density').onchange = () => {
      $('density-control').hidden = $('density-switch').hidden || !$('show-density').checked
      draw()
    }
    $('density-opacity').oninput = draw
    $('visit-run').onclick = () => {
      if (meta?.run?.sessionId) visitRun(meta.run)
    }
    $('visit-batch').onclick = () => {
      if (meta?.run?.batchId) visitBatch(meta.run.batchId)
    }
    function runTitle(run) {
      if (!run) return ''
      const time = run.duration == null ? '' : translate('tasks.s', run.duration.toFixed(1))
      const files = run.files.map((file) =>
        translate(
          'comparison.bytes',
          file.name,
          fmt(file.size),
          file.modified ? ' · ' + new Date(file.modified).toLocaleString(getLanguage()) : ''
        )
      )
      return (
        [
          run.engine,
          run.kernel,
          run.tier,
          run.load,
          projectionLabel(run.projection),
          run.cores && translate('comparison.cores', run.cores),
          translate('tasks.threads', run.threads),
          time,
        ]
          .filter(Boolean)
          .join(' · ') +
        '\n' +
        files.join('\n')
      )
    }
    const comparisonTitle = (data) =>
      data.kind === 'demo' ? translate('comparison.demoComparisonAB') : sessionTitle(data)
    const assemblyName = (data, side) =>
      data.kind === 'demo'
        ? translate(side === 'query' ? 'comparison.demoAssemblyA' : 'comparison.demoAssemblyB')
        : (data[side + 'Name'] ??
          translate(side === 'query' ? 'desktop.queryAssembly' : 'desktop.targetAssembly'))
    function renderSummary(data) {
      $('visit-run').title = runTitle(data.run)
      setText(
        $('comparison-source'),
        comparisonTitle(data) +
          ' · ' +
          {
            raw: translate('comparison.rawAlignment'),
            projection: translate('comparison.normalized').replace(/\s*·\s*$/, ''),
            external:
              data.run?.engine === 'UCSC best-chain'
                ? 'UCSC best-chain'
                : translate('ui.importAlignment'),
            demo: translate('comparison.simulatedData'),
          }[data.kind] +
          (data.mode ? ' · ' + projectionLabel(data.mode) : '')
      )
      $('assembly-summary').replaceChildren(
        ...[
          [
            translate('comparison.xAxisQuery'),
            assemblyName(data, 'query'),
            translate(
              'comparison.sequences',
              (data.query.every((s) => s.exact) ? '' : '≥ ') + units(data.totals[0]),
              fmt(data.query.length)
            ),
          ],
          [
            translate('comparison.yAxisTarget'),
            assemblyName(data, 'target'),
            translate(
              'comparison.sequences',
              (data.target.every((s) => s.exact) ? '' : '≥ ') + units(data.totals[1]),
              fmt(data.target.length)
            ),
          ],
          [
            translate('comparison.comparisonSize'),
            translate('comparison.alignmentRecords', fmt(data.blocks)),
            data.known === data.blocks
              ? translate('comparison.pairedColumnsMayOverlap', units(data.paired))
              : translate('comparison.matchedSequencePairs', fmt(data.pairs)),
          ],
        ].map(([a, b, c]) => {
          const card = el('div', null, 'assembly-card'),
            title = el('b', b)
          title.title = b
          card.append(el('small', a), title, el('span', c))
          return card
        })
      )
    }
    function open(data, atlas) {
      meta = data
      operationViewEpoch++
      overview = atlas
      wholeOriginal = atlas
      atlasToken++
      atlasPending = false
      $('length-enabled').checked = false
      q = null
      t = null
      scope = null
      region = null
      pairs = null
      selected = null
      beds = savedTracks.get(data.id) || {}
      annotations = {}
      identity = null
      peakData = null
      updateBedButtons()
      $('visit-run').hidden = !data.run?.sessionId
      $('visit-batch').hidden = !data.run?.batchId
      $('open-query-assembly').hidden = data.kind === 'demo'
      crop = wholeRange()
      $('track-empty').hidden = true
      $('track-data').hidden = false
      renderSummary(data)
      for (const [id, search, side] of [
        ['compare-q', 'search-q', 'query'],
        ['compare-t', 'search-t', 'target'],
      ]) {
        indexes[side] = new Map(meta[side].map((s) => [s.id, s]))
        $(search).value = ''
        $(search).hidden = meta[side].length <= 150
        $(search).oninput = () => rebuildMenu(id, search, side)
        rebuildMenu(id, search, side)
      }
      mode('atlas')
      for (const [side, file] of Object.entries(pendingBeds)) {
        delete pendingBeds[side]
        attachBed(side, file).catch((error) => message(error.message))
      }
    }
    function rebuildMenu(id, search, side) {
      const pick = side === 'query' ? q : t
      const match = $(search).value.trim().toLowerCase()
      const list = meta[side]
        .filter((s) => !match || s.name.toLowerCase().includes(match))
        .slice(0, 150)
      if (pick && !list.includes(pick)) list.unshift(pick)
      $(id).replaceChildren(
        ...list.map((s) => {
          const o = el('option', s.name)
          o.value = s.id
          return o
        })
      )
      if (pick) {
        $(id).value = pick.id
        $(id).title = pick.name
      } else $(id).removeAttribute('title')
    }
    function wholeRange() {
      return { a: 0, b: meta.totals[0], c: 0, d: meta.totals[1] }
    }
    function choose(a, b, view = 'tracks', range) {
      if (q !== a || t !== b) {
        pairs = null
        region = null
        selected = null
        annotations = {}
      }
      q = a
      t = b
      scope = range || { a: 0, b: q.length, c: 0, d: t.length }
      mode(view)
    }
    const moveModeIndicator = window.liaMotion.tabIndicator(
      document.querySelector('.compare-tabs'),
      'seg-indicator'
    )
    let baseStatus = ''
    function setStatus(text) {
      baseStatus = text
      setText($('region-status'), text)
    }
    function mode(view) {
      if (!meta) return
      if (loci.has(view) && !scope) {
        const p = overview.pairs[0]
        return choose(
          atId('query', p?.q) || meta.query[0],
          atId('target', p?.t) || meta.target[0],
          view
        )
      }
      if (viewportFrame) {
        cancelAnimationFrame(viewportFrame)
        viewportFrame = 0
      }
      which = view
      clearZoom()
      clearTimeout(timer)
      canvas.dataset.mode = which
      if (which !== 'identity') {
        identity = null
        identityFailed = false
      }
      $('identity-settings').hidden = $('identity-description').hidden = which !== 'identity'
      $('plot-settings').open = false
      $('plot-palette-control').hidden = which === 'identity'
      $('comparison-length-filter').hidden = which === 'identity'
      $('density-switch').hidden = which !== 'atlas' && which !== 'pair'
      $('density-control').hidden = $('density-switch').hidden || !$('show-density').checked
      $('comparison-orientation-legend').hidden = which === 'identity'
      $('identity-legend').hidden = which !== 'identity'
      $('orientation-style').hidden = which === 'identity' || !palette().dash.length
      $('track-identity').hidden = which !== 'tracks' && which !== 'identity'
      $('track-identity').setAttribute('aria-pressed', String(which === 'identity'))
      for (const b of tabs) {
        const active = b.dataset.compareMode === (which === 'identity' ? 'tracks' : which)
        b.setAttribute('aria-selected', String(active))
        b.tabIndex = active ? 0 : -1
        if (active) {
          $('compare-panel').setAttribute('aria-labelledby', b.id)
          const key = which === 'atlas' ? 'ui.wholeGenomeComparisonPlotDragToSelect' :
            which === 'identity' ? 'ui.localSimilarity' : b.dataset.i18n
          canvas.dataset.i18nAriaLabel = key
          canvas.setAttribute('aria-label', translate(key))
        }
      }
      moveModeIndicator()
      const local = loci.has(which)
      $('atlas-hint').hidden = which !== 'atlas'
      $('local-plot-hint').hidden = !local
      $('whole-controls').hidden = local
      $('pair-controls').hidden = !local
      $('position-form').hidden = !local
      if (local) {
        positions()
        fetchRegion()
      } else {
        version++
        renderWholeStatus()
      }
      inspector()
      draw()
    }
    function renderWholeStatus() {
      $('export-view').disabled = atlasPending
      setStatus(translate(atlasPending ? 'comparison.updatingLengthFilter' : 'comparison.genomeWideBinsMajorBlocksOverlaid'))
    }
    const tabs = Array.from(document.querySelectorAll('[data-compare-mode]'))
    for (const [i, button] of tabs.entries()) {
      button.onclick = () => mode(button.dataset.compareMode)
      button.onkeydown = (event) => {
        const next = {
          ArrowRight: (i + 1) % tabs.length,
          ArrowLeft: (i + tabs.length - 1) % tabs.length,
          Home: 0,
          End: tabs.length - 1,
        }[event.key]
        if (next === undefined || event.altKey || event.ctrlKey || event.metaKey) return
        event.preventDefault()
        tabs[next].focus()
        tabs[next].click()
      }
    }
    $('track-identity').onclick = () => mode(which === 'identity' ? 'tracks' : 'identity')
    $('identity-window').onchange = () => {
      if (which === 'identity') fetchRegion()
    }
    for (const id of ['identity-threshold', 'identity-axis', 'identity-fill', 'identity-guide'])
      $(id).onchange = () => {
        renderPeakLegend()
        draw()
      }
    document.addEventListener('pointerdown', (event) => {
      const settings = $('plot-settings')
      if (settings.open && !settings.contains(event.target)) settings.open = false
    })
    $('plot-settings').onkeydown = (event) => {
      if (event.key === 'Escape') {
        $('plot-settings').open = false
        $('plot-settings').querySelector('summary').focus()
      }
    }
    function positions() {
      $('position').value = at(q, scope.a, scope.b)
      $('target-position').value = at(t, scope.c, scope.d)
      if (!menuContext || menuContext.meta !== meta || menuContext.q !== q || menuContext.t !== t) {
        rebuildMenu('compare-q', 'search-q', 'query')
        rebuildMenu('compare-t', 'search-t', 'target')
        menuContext = { meta, q, t }
      }
    }
    function flushViewport() {
      if (viewportFrame) cancelAnimationFrame(viewportFrame)
      viewportFrame = 0
      if (!scope || paintedMode !== which || !loci.has(which)) return
      positions()
      draw()
    }
    let inspectorContext = null
    function inspector() {
      const local = loci.has(which)
      const all = (local && pairs) || overview.pairs
      const filterEl = $('pair-filter')
      filterEl.hidden = all.length <= 10
      const term = filterEl.hidden ? '' : filterEl.value.trim().toLowerCase()
      const language = getLanguage()
      const prior = inspectorContext
      if (!selected || !local) $('track-detail').hidden = true
      if (
        prior &&
        prior.meta === meta &&
        prior.source === all &&
        prior.local === local &&
        prior.term === term &&
        prior.q === q &&
        prior.t === t &&
        prior.language === language
      )
        return
      inspectorContext = { meta, source: all, local, term, q, t, language }
      const list = term
        ? all.filter((p) => {
            const a = atId('query', p.q),
              b = atId('target', p.t)
            return (a.name + ' ' + b.name).toLowerCase().includes(term)
          })
        : all
      setText(
        $('inspector-title'),
        local ? translate('comparison.sequencesMatching', q.name) : translate('ui.chromosomePairs')
      )
      setText(
        $('inspector-count'),
        term
          ? translate('comparison.pairs', fmt(list.length), fmt(all.length))
          : local
            ? translate('comparison.showingPairs', fmt(all.length))
            : translate('comparison.pairs', fmt(all.length), fmt(meta.pairs))
      )
      $('pair-list').replaceChildren(
        ...list.map((p) => {
          const a = atId('query', p.q),
            b = atId('target', p.t)
          const button = el('button', null, 'pair-card')
          if (a === q && b === t) button.setAttribute('aria-current', 'true')
          button.title = a.name + ' ↔ ' + b.name
          const bar = el('span'),
            plus = el('i'),
            minus = el('i')
          plus.style.width = (100 * p.plus) / p.n + '%'
          minus.style.width = (100 * p.minus) / p.n + '%'
          bar.append(plus, minus)
          button.append(
            el('b', a.name + ' ↔ ' + b.name),
            el(
              'small',
              translate(
                'comparison.records',
                fmt(p.n),
                p.paired != null ? units(p.paired) : translate('comparison.columnCountUnavailable')
              )
            ),
            bar
          )
          button.onclick = () => choose(a, b)
          return button
        })
      )
      if (!list.length)
        $('pair-list').append(
          el(
            'p',
            term
              ? translate('comparison.noMatchingChromosomePairs')
              : translate('comparison.noCorrespondingSequencesFound'),
            'empty-note'
          )
        )
    }
    $('pair-filter').oninput = inspector
    async function fetchRegion() {
      if (!loci.has(which) || !scope) return
      $('export-view').disabled = true
      const id = ++version,
        data = meta,
        shortIdentity = which === 'identity',
        r = { ...scope, q: q.id, t: t.id, strand: strand(), min: shortIdentity ? 0 : minimum() }
      setText($('region-status'), translate('comparison.loadingCurrentView'))
      if (shortIdentity) {
        identity = null
        identityFailed = false
        peakData = null
        renderPeakLegend()
        draw()
      }
      try {
        const blocks =
          data.id === 'demo'
            ? {
                rows: demo.blocks.filter(
                  (b) =>
                    b.q === r.q &&
                    b.t === r.t &&
                    b.b > r.a &&
                    b.a < r.b &&
                    b.d > r.c &&
                    b.c < r.d &&
                    (!r.strand || b.s === r.strand) &&
                    matches(b, r.min)
                ),
              }
            : lia.comparisonQuery(data.id, 'region', r)
        const linked =
          pairs ||
          (data.id === 'demo'
            ? overview.pairs.filter((p) => p.q === r.q)
            : lia.comparisonQuery(data.id, 'pairs', { side: 0, id: r.q }))
        const overlay = async (side, sequence, start, end) => {
          const track = beds[side],
            offset = track?.offset || 0
          if (!track || end <= offset) return { rows: [] }
          const data = await lia.trackRegion(track.index.id, {
            mode: track.index.features ? 'overview' : null,
            sequence,
            start: Math.max(0, start - offset),
            end: end - offset,
          })
          if (!offset) return data
          return {
            ...data,
            binStart: Math.max(start, offset),
            binEnd: end,
            rows: data.rows.map((row) => ({
              ...row,
              start: row.start + offset,
              end: row.end + offset,
            })),
          }
        }
        const score = shortIdentity
          ? data.id === 'demo'
            ? { kind: 'demo' }
            : lia.comparisonQuery(data.id, 'identity', {
                ...r,
                window: +$('identity-window').value,
              })
          : null
        const classes = async () => {
          const track = beds.query,
            name = q.name
          if (!shortIdentity || !track?.index.features || r.b - r.a > 1e6 || r.d - r.c > 1e6)
            return null
          if (!track.index.sequences.some((sequence) => sequence.name === name)) return null
          const result = await lia.trackRegion(track.index.id, {
            mode: 'peaks',
            sequence: name,
            start: r.a,
            end: r.b,
          })
          const boundaries = track.range
            ? [track.range.start - 1, track.range.end ?? r.b]
            : [r.a, r.b]
          return {
            rows: result.rows,
            coverage: track.complete && result.hasCoding ? boundaries : null,
          }
        }
        const [dataRows, rel, queryBed, targetBed, profile, classesInRange] = await Promise.all([
          blocks,
          linked,
          overlay('query', q.name, r.a, r.b),
          overlay('target', t.name, r.c, r.d),
          score,
          classes(),
        ])
        if (id !== version) return
        loadedVersion = id
        $('export-view').disabled = false
        region = dataRows
        regionScope = r
        pairs = rel
        annotations = { query: queryBed, target: targetBed }
        identity = profile
        peakData = classesInRange
        if (shortIdentity) renderPeakLegend()
        renderRegionStatus()
        inspector()
        draw()
      } catch (e) {
        if (id === version) {
          if (shortIdentity) identityFailed = true
          message(e.message)
        }
      }
    }
    function renderRegionStatus() {
      if (!region) {
        setStatus(translate('comparison.loadingCurrentView'))
        return
      }
      const counts = Object.keys(beds).map((side) =>
        translate(
          'comparison.annotations',
          side === 'query' ? translate('tasks.query') : translate('tasks.target'),
          fmt(annotations[side]?.total ?? 0)
        )
      )
      const profile = identity
      const identityLabel =
        profile?.kind === 'exact'
          ? translate(
              'comparison.bpWindowBpScorable',
              fmt(profile.window),
              fmt(profile.aligned),
              fmt(profile.span),
              profile.points.length > 0 && profile.points.every((point) => point.identity === 1)
                ? translate('comparison.allWindowsAt100')
                : ''
            )
          : profile?.kind === 'blocks'
            ? translate('comparison.blockAverageIdentityProvidedByTheInput')
            : profile
              ? translate('comparison.noSlidingWindowIdentityInThisInterval')
              : ''
      setStatus(
        identityLabel ||
          translate(
            'comparison.records2',
            fmt(region.count ?? region.rows.length),
            region.bins
              ? translate(
                  which === 'tracks'
                    ? 'comparison.onlyASubsetOfBlocksIsDrawn'
                    : 'comparison.denseRegionsAreAggregatedIntoBins'
                )
              : translate('comparison.coordinatesOnBothSides'),
            counts.length ? ' · ' + counts.join(' / ') : '',
            Object.values(annotations).some((x) => x.bins?.length)
              ? translate('comparison.denseAnnotationsZoomIn')
              : ''
          )
      )
    }
    function bounds(a, b, length) {
      const size = clamp(Math.round(b - a), 1, length),
        lo = clamp(Math.round(a), 0, length - size)
      return [lo, lo + size]
    }
    function windowAt(r, fetch = true) {
      const [a, b] = bounds(r.a, r.b, q.length),
        [c, d] = bounds(r.c, r.d, t.length)
      scope = { a, b, c, d }
      version++
      $('export-view').disabled = true
      clearTimeout(timer)
      if (fetch) {
        if (viewportFrame) cancelAnimationFrame(viewportFrame)
        viewportFrame = 0
        positions()
        draw()
        fetchRegion()
      } else {
        if (!viewportFrame) {
          paintedMode = which
          viewportFrame = requestAnimationFrame(flushViewport)
        }
        timer = setTimeout(() => {
          if (viewportFrame) flushViewport()
          fetchRegion()
        }, 150)
      }
    }
    function pan(m) {
      if (!scope) return
      const x = ((scope.b - scope.a) * m) / 3,
        y = ((scope.d - scope.c) * m) / 3
      windowAt({ a: scope.a + x, b: scope.b + x, c: scope.c + y, d: scope.d + y })
    }
    function zoom(f, x = 0.5, y = 0.5, fetch = true) {
      if (!scope) return
      const shift = (scope.b - scope.a) * (1 - f),
        rise = (scope.d - scope.c) * (1 - f)
      windowAt(
        {
          a: scope.a + x * shift,
          b: scope.b - (1 - x) * shift,
          c: scope.c + y * rise,
          d: scope.d - (1 - y) * rise,
        },
        fetch
      )
    }
    $('previous').onclick = () => pan(-1)
    $('next').onclick = () => pan(1)
    $('out').onclick = () => zoom(2)
    $('in').onclick = () => zoom(0.5)
    $('full-pair').onclick = () => choose(q, t, which)
    $('overview').onclick = () => {
      crop = wholeRange()
      draw()
    }
    $('compare-q').onchange = (e) => choose(atId('query', +e.target.value), t, which)
    $('compare-t').onchange = (e) => choose(q, atId('target', +e.target.value), which)
    $('plot-strand').onchange = () =>
      loci.has(which) ? fetchRegion() : draw()
    async function updateLengthFilter() {
      if (!meta) return
      const id = ++atlasToken,
        value = minimum(),
        data = meta
      atlasPending = Boolean(value)
      if (loci.has(which)) fetchRegion()
      else renderWholeStatus()
      if (!value) {
        overview = wholeOriginal
        inspector()
        draw()
        return
      }
      try {
        const filtered =
          data.id === 'demo'
            ? { ...wholeOriginal, longest: wholeOriginal.longest.filter((b) => matches(b, value)) }
            : await lia.comparisonQuery(data.id, 'atlas', { min: value })
        if (id !== atlasToken || meta !== data) return
        overview = filtered
      } catch (e) {
        if (id !== atlasToken || meta !== data) return
        $('length-enabled').checked = false
        overview = wholeOriginal
        if (loci.has(which)) fetchRegion()
        message(e.message)
      }
      // Refresh the data in place. A threshold edit must keep the options
      // panel open and must not reset a user's selection or change tabs.
      atlasPending = false
      if (!loci.has(which)) {
        renderWholeStatus()
        inspector()
        draw()
      }
    }
    $('length-enabled').onchange = updateLengthFilter
    $('plot-length').onchange = () => {
      const custom = $('plot-length').value === 'custom'
      $('custom-chain-length').hidden = !custom
      if (custom) {
        const input = $('chain-min-bp')
        input.value = String(customMinimum)
        input.focus()
        input.select()
      }
      if ($('length-enabled').checked) updateLengthFilter()
    }
    function commitCustomLength() {
      const input = $('chain-min-bp')
      if (!input.reportValidity() || !Number.isSafeInteger(input.valueAsNumber)) return
      if (customMinimum === input.valueAsNumber) return
      customMinimum = input.valueAsNumber
      if ($('length-enabled').checked && $('plot-length').value === 'custom') updateLengthFilter()
    }
    $('chain-min-bp').onchange = commitCustomLength
    $('chain-min-bp').onkeydown = (event) => {
      if (event.key === 'Enter') {
        event.preventDefault()
        commitCustomLength()
      }
    }
    $('position-form').onsubmit = (e) => {
      e.preventDefault()
      try {
        function read(id, side) {
          const v = $(id).value.trim().replace(/,/g, ''),
            m = v.match(/^(.+):(\d+)[-–](\d+)$/)
          const s = seq(side, meta[side].find((i) => i.name === (m ? m[1] : v))?.id)
          const a = m ? +m[2] - 1 : 0,
            b = m ? +m[3] : s?.length
          if (
            !s ||
            !Number.isSafeInteger(a) ||
            !Number.isSafeInteger(b) ||
            a < 0 ||
            b <= a ||
            b > s.length
          )
            throw new Error(translate('comparison.invalidCoordinatesOrOutsideTheSequenceBounds'))
          return [s, a, b]
        }
        const [a, x0, x1] = read('position', 'query'),
          [b, y0, y1] = read('target-position', 'target')
        choose(a, b, which, { a: x0, b: x1, c: y0, d: y1 })
      } catch (err) {
        message(err.message)
      }
    }
    const bedButtons = { query: $('add-bed'), target: $('add-target-bed') }
    function trackLabel(side) {
      const track = beds[side]
      if (!track?.index.features)
        return translate(side === 'query' ? 'comparison.queryBed' : 'comparison.targetBed')
      const format = /\.gtf(?:\.gz)?$/i.test(track.name) ? 'GTF' : 'GFF'
      return translate(side === 'query' ? 'comparison.query' : 'comparison.target', format)
    }
    function updateBedButtons() {
      for (const [side, button] of Object.entries(bedButtons)) {
        const label = side === 'query' ? translate('ui.querySide') : translate('ui.targetSide')
        const track = beds[side]
        const addLabel = translate(side === 'query' ? 'ui.queryBed' : 'ui.targetBed')
        const loadedLabel =
          track &&
          translate(
            'comparison.loaded',
            track.index.features
              ? label + ' · ' + translate('comparison.annotations2')
              : addLabel.replace(/^＋\s*/, '')
          )
        const compact = ['en', 'zh-CN'].includes(getLanguage()) && track
        const compactLabels =
          getLanguage() === 'en'
            ? ['Query track ✓', 'Target track ✓']
            : ['查询轨道 ✓', '目标轨道 ✓']
        const visibleLabel = compact
          ? compactLabels[side === 'query' ? 0 : 1]
          : loadedLabel || addLabel
        setText(button, visibleLabel)
        button.title = track
          ? loadedLabel + ' — ' + track.name
          : translate('comparison.addAnnotationsTo', label)
        if (track)
          button.setAttribute(
            'aria-label',
            compact ? visibleLabel + ' — ' + button.title : button.title
          )
        else button.removeAttribute('aria-label')
      }
    }
    for (const [side, button] of Object.entries(bedButtons))
      button.onclick = async () => {
        try {
          const f = await lia.chooseFile('bed')
          if (f) await attachBed(side, f)
        } catch (e) {
          message(e.message)
        }
      }
    $('convert-track-gff').onclick = () => {
      if (meta)
        convertTrack({ query: assemblyName(meta, 'query'), target: assemblyName(meta, 'target') })
    }
    $('open-query-assembly').onclick = () => {
      if (meta)
        browseAssembly(
          meta.id,
          beds.query,
          q && scope ? { name: q.name, start: scope.a, end: scope.b } : null
        )
    }
    async function attachBed(side, file) {
      const originalMeta = meta
      const index = file.index || (await lia.indexTrack({ file: file.path }))
      if (meta !== originalMeta) return
      const names = new Set(meta[side].map((sequence) => sequence.name))
      if (!index.sequences.some((sequence) => names.has(sequence.name)))
        throw new Error(translate('comparison.annotationSequenceNamesDoNotMatchThe'))
      const offset = !index.features && file.region?.rebase ? file.region.start - 1 : 0
      beds[side] = { ...file, index, offset }
      savedTracks.set(meta.id, beds)
      updateBedButtons()
      mode(which === 'identity' ? 'identity' : 'tracks')
      if (window.liaTrackBounds.trackBoundsWarning(meta[side], index.sequences, offset))
        message(translate('comparison.annotationsBeyondInputLength'))
    }
    async function addBed(side, file) {
      show()
      if (!meta) {
        pendingBeds[side] = file
        message(
          translate(
            'comparison.selectedItWillBeAddedToThe',
            file.name,
            side === 'query' ? translate('tasks.query') : translate('tasks.target')
          )
        )
        return
      }
      await attachBed(side, file)
    }
    function peakLegendKeys() {
      if (!$('identity-fill').checked) return []
      const usable = new Set(scope ? peakBands(scope).map((band) => band.kind) : [])
      return Object.keys(peakColors).filter((kind) => usable.has(kind))
    }
    const axisFloor = () => Number($('identity-axis').querySelector('input:checked').value)
    function renderPeakLegend() {
      const threshold = $('identity-threshold').value
      const scale = translate('comparison.yAxis100HighlightThreshold', axisFloor(), threshold)
      setText(
        $('identity-description'),
        beds.query?.index.features
          ? translate('comparison.queryAnnotations', scale, beds.query.name)
          : translate('comparison.addQueryGffGtfToColorBy', scale)
      )
      $('identity-legend').replaceChildren(
        ...(identity?.kind === 'exact'
          ? peakLegendKeys().map((kind) => {
              const item = el('span'),
                swatch = el('i')
              swatch.style.background = peakColors[kind]
              swatch.setAttribute('aria-hidden', 'true')
              item.append(swatch, labelNode(translate(peakLabels[kind])))
              return item
            })
          : [])
      )
    }

    function clipped(x, y, w, h, paint) {
      ctx.save()
      ctx.beginPath()
      ctx.rect(x, y, w, h)
      ctx.clip()
      paint()
      ctx.restore()
    }
    function line(x0, y0, x1, y1) {
      ctx.beginPath()
      ctx.moveTo(x0, y0)
      ctx.lineTo(x1, y1)
      ctx.stroke()
    }
    function label(value, x, y, align = 'center', maxWidth) {
      ctx.fillStyle = ctx.isVector ? '#222222' : '#655341'
      ctx.textAlign = align
      if (maxWidth) ctx.fillText(value, x, y, maxWidth)
      else ctx.fillText(value, x, y)
    }
    function tickLabel(value, x, y, left, right) {
      const maxWidth = Math.min(76, right - left)
      const half = Math.min(maxWidth, ctx.measureText(value).width) / 2
      label(value, clamp(x, left + half, right - half), y, 'center', maxWidth)
    }
    function ticks(a, b, steps) {
      const k = 10 ** Math.floor(Math.log10((b - a) / steps))
      const step = Math.max(1, k * ([1, 2, 5, 10].find((z) => z * k >= (b - a) / steps) || 10)),
        values = []
      for (let u = Math.ceil(a / step) * step; u < b; u += step) values.push(u)
      if (!values.length) values.push(a)
      return values
    }
    const tick = (v, s) =>
      s >= 2e6 ? Number(((v + 1) / 1e6).toFixed(s >= 1e8 ? 0 : 2)) + ' Mb' : fmt(v + 1)
    const rasters = new WeakMap()
    function raster(bins, grid, s) {
      if (!rasters.has(bins)) rasters.set(bins, new Map())
      const variants = rasters.get(bins)
      const key = paletteKey + ':' + s
      if (variants.has(key)) return variants.get(key)
      const image = document.createElement('canvas')
      image.width = image.height = grid
      const surface = image.getContext('2d')
      let max = 1
      for (const cell of bins) if (!s || cell.s === s) max = Math.max(max, cell.w)
      for (const cell of bins) {
        if (s && s !== cell.s) continue
        surface.fillStyle = color(
          cell.s,
          0.045 + 0.79 * (Math.log1p(cell.w) / Math.log1p(max)) ** 2.45
        )
        surface.fillRect(cell.x, grid - 1 - cell.y, 1, 1)
      }
      variants.set(key, image)
      return image
    }
    function dot(w, h, geometry) {
      const whole = which === 'atlas',
        r = whole ? crop : scope
      const x0 = 112,
        x1 = w - 17,
        y0 = 15,
        y1 = h - 50
      const yTitleRight = 36,
        yLabelLeft = 40,
        yLabelRight = x0 - 6,
        yLabelWidth = yLabelRight - yLabelLeft
      const colors = palette(),
        gridColor = ctx.isVector ? '#dddddd' : colors.grid || '#d7c9b6'
      const X = (v) => x0 + ((v - r.a) / (r.b - r.a)) * (x1 - x0),
        Y = (v) => y1 - ((v - r.c) / (r.d - r.c)) * (y1 - y0)
      geo = { x0, x1, y0, y1, r, dot: true, whole }
      ctx.font = '10px Consolas'
      ctx.lineWidth = 0.85
      if (whole) {
        clipped(x0, y0, x1 - x0, y1 - y0, () => {
          for (const [i, s] of meta.query.entries()) {
            if (s.offset + s.length < r.a || s.offset > r.b) continue
            if (!ctx.isVector && !(i % 2)) {
              ctx.fillStyle = colors.band || '#f5eee2'
              ctx.fillRect(X(s.offset), y0, X(s.offset + s.length) - X(s.offset), y1 - y0)
            }
            ctx.strokeStyle = gridColor
            line(X(s.offset), y0, X(s.offset), y1)
          }
          for (const s of meta.target)
            if (s.offset >= r.c && s.offset <= r.d) {
              ctx.strokeStyle = gridColor
              line(x0, Y(s.offset), x1, Y(s.offset))
            }
        })
        let xPrev = -Infinity,
          yPrev = -Infinity
        for (const s of meta.query) {
          if (s.offset + s.length <= r.a || s.offset >= r.b) continue
          const x = (X(Math.max(s.offset, r.a)) + X(Math.min(s.offset + s.length, r.b))) / 2
          const labelX = Math.min(w - 36, x)
          if (labelX - xPrev >= 72) {
            label(s.name.length <= 12 ? s.name : short(s.name), labelX, y1 + 15, 'center', 68)
            xPrev = labelX
          }
        }
        clipped(yLabelLeft, 0, yLabelWidth, y1 + 10, () => {
          for (const s of [...meta.target].reverse()) {
            if (s.offset + s.length <= r.c || s.offset >= r.d) continue
            const y = (Y(Math.max(s.offset, r.c)) + Y(Math.min(s.offset + s.length, r.d))) / 2
            if (y - yPrev >= 13) {
              const name = s.name.length <= 12 ? s.name : short(s.name)
              label(name, yLabelRight, y + 3, 'right', yLabelWidth)
              yPrev = y
            }
          }
        })
      } else {
        ctx.strokeStyle = ctx.isVector ? '#dddddd' : colors.grid || '#eee6d9'
        for (const u of ticks(r.a, r.b, Math.max(2, (x1 - x0) / 100))) {
          line(X(u), y0, X(u), y1)
          tickLabel(tick(u, r.b - r.a), X(u), y1 + 15, x0 - 38, w - 4)
        }
        for (const u of ticks(r.c, r.d, Math.max(2, (y1 - y0) / 55))) {
          line(x0, Y(u), x1, Y(u))
          label(tick(u, r.d - r.c), yLabelRight, Y(u) + 3, 'right', yLabelWidth)
        }
      }
      const S = strand()
      clipped(x0, y0, x1 - x0, y1 - y0, () => {
        const bins = whole
          ? overview.density
          : regionScope &&
              r.a === regionScope.a &&
              r.b === regionScope.b &&
              r.c === regionScope.c &&
              r.d === regionScope.d
            ? region?.bins
            : null
        const grid = whole ? overview.grid : region?.grid
        if (bins?.length && (geometry ? geometry.preview : $('show-density').checked)) {
          const loX = whole ? 0 : r.a,
            hiX = whole ? meta.totals[0] : r.b
          const loY = whole ? 0 : r.c,
            hiY = whole ? meta.totals[1] : r.d
          const alpha = Number($('density-opacity').value) / 100
          const bounds = [X(loX), Y(hiY), X(hiX) - X(loX), Y(loY) - Y(hiY)]
          if (ctx.isVector) ctx.density(bins, grid, ...bounds, S, alpha, palette())
          else {
            ctx.save()
            ctx.imageSmoothingEnabled = false
            ctx.globalAlpha = alpha
            ctx.drawImage(raster(bins, grid, S), ...bounds)
            ctx.restore()
          }
        }
        // Short records are round-capped strokes at their actual coordinates,
        // not rectangles at a density-bin midpoint. Batch like styles in SVG.
        ctx.lineCap = 'round'
        const total = geometry?.count ?? (whole ? overview.longest.length : region?.count)
        const thickness = total > 80000 ? 0.78 : total > 10000 ? 1.04 : 1.38
        const batches = new Map()
        function flush(batch) {
          if (!batch.lines.length) return
          ctx.strokeStyle = batch.color
          ctx.lineWidth = batch.width
          ctx.setLineDash(batch.dash)
          ctx.beginPath()
          for (const [a, b, c, d] of batch.lines) {
            ctx.moveTo(a, b)
            ctx.lineTo(c, d)
          }
          ctx.stroke()
          batch.lines.length = 0
        }
        function segment(id, a, b, c, d, s, record) {
          if (b <= r.a || a >= r.b || d <= r.c || c >= r.d) return
          const A = X(a), B = Y(s > 0 ? c : d), C = X(b), D = Y(s > 0 ? d : c)
          const active = !whole && selected?.id === id
          const stroke = active ? '#7f5a28' : color(s, whole ? 0.75 : 0.8)
          const dash = s < 0 ? palette().dash : []
          const width = active ? 2.5 : thickness
          if (ctx.isVector) {
            const key = active ? 0 : s
            if (!batches.has(key)) batches.set(key, { color: stroke, width, dash, lines: [] })
            const batch = batches.get(key)
            batch.lines.push([A, B, C, D])
            if (batch.lines.length === 512) flush(batch)
          } else {
            ctx.strokeStyle = stroke
            ctx.lineWidth = width
            if (palette().dash.length) ctx.setLineDash(dash)
            line(A, B, C, D)
            if (!whole) hits.push({
              x0: Math.min(A, C), x1: Math.max(A, C),
              y0: Math.min(B, D), y1: Math.max(B, D),
              line: [A, B, C, D], block: record,
            })
          }
        }
        if (geometry?.chunks) {
          for (const chunk of geometry.chunks)
            for (let i = 0; i < chunk.length; i += 6)
              segment(chunk[i], chunk[i + 1], chunk[i + 2], chunk[i + 3], chunk[i + 4], chunk[i + 5])
        } else {
          const blocks = whole ? overview.longest : region?.rows || region?.top
          for (const b of blocks || []) {
            if ((S && S !== b.s) || !matches(b)) continue
            const u = whole ? atId('query', b.q).offset : 0,
              v = whole ? atId('target', b.t).offset : 0
            segment(b.id, b.a + u, b.b + u, b.c + v, b.d + v, b.s, b)
          }
        }
        for (const batch of batches.values()) flush(batch)
      })
      ctx.lineWidth = 1
      ctx.strokeStyle = ctx.isVector ? '#b6b6b6' : colors.border || '#bba98e'
      ctx.strokeRect(x0 + 0.5, y0 + 0.5, x1 - x0, y1 - y0)
      ctx.font = '12px "Microsoft YaHei UI",sans-serif'
      label(whole ? assemblyName(meta, 'query') : q.name, (x0 + x1) / 2, h - 9, 'center', x1 - x0)
      clipped(0, y0, yTitleRight, y1 - y0, () => {
        ctx.translate(27, (y0 + y1) / 2)
        ctx.rotate(-Math.PI / 2)
        label(whole ? assemblyName(meta, 'target') : t.name, 0, 0, 'center', y1 - y0 - 8)
      })
      if (!whole && region && (region.count ?? region.rows?.length) === 0) {
        ctx.font = '13px "Microsoft YaHei UI",sans-serif'
        label(
          translate('comparison.noDisplayableAlignmentsWithinTheseTwoIntervals'),
          (x0 + x1) / 2,
          (y0 + y1) / 2
        )
      }
    }
    function trackAxes(w, h) {
      return { x0: 116, x1: w - 17, yq: Math.round(h * 0.23), yt: Math.round(h * 0.69) }
    }
    function tracks(w, h) {
      const { x0, x1, yq, yt } = trackAxes(w, h),
        y0 = 29,
        y1 = h - 32,
        r = scope,
        Ymid = (yq + yt) / 2
      const X = (v) => x0 + ((v - r.a) * (x1 - x0)) / (r.b - r.a),
        T = (v) => x0 + ((v - r.c) * (x1 - x0)) / (r.d - r.c)
      geo = { x0, x1, y0, y1, r, tracks: true }
      if (!ctx.isVector) {
        ctx.fillStyle = palette().band || '#f5eee2'
        ctx.fillRect(0, 0, x0 - 7, h)
      }
      for (const [name, a, b, y, project] of [
        [translate('comparison.query', q.name), r.a, r.b, yq, X],
        [translate('comparison.target', t.name), r.c, r.d, yt, T],
      ]) {
        ctx.strokeStyle = ctx.isVector ? '#b6b6b6' : palette().grid || '#d6c7b2'
        line(x0, y, x1, y)
        ctx.font = '10px Consolas'
        for (const u of ticks(a, b, Math.max(2, (x1 - x0) / 105))) {
          const x = project(u)
          line(x, y, x, y + 4)
          const unitsLabel = b - a >= 2e6 ? tick(u, b - a) : fmt(u + 1) + ' bp'
          tickLabel(unitsLabel, x, y === yt ? y + 16 : y - 6, x0 - 12, x1 + 6)
        }
        ctx.font = '11px "Microsoft YaHei UI",sans-serif'
        label(name, 9, y + 5, 'left', x0 - 18)
      }
      const blocks = region?.rows || region?.top || [],
        S = strand()
      function ribbon(b, opacity, hit) {
        if (!matches(b) || (S && S !== b.s) || b.a >= r.b || b.b <= r.a || b.c >= r.d || b.d <= r.c)
          return
        const A = X(b.a),
          B = X(b.b),
          C = T(b.c),
          D = T(b.d)
        const first = b.s > 0 ? C : D,
          last = b.s > 0 ? D : C
        ctx.fillStyle = color(b.s, opacity)
        ctx.beginPath()
        ctx.moveTo(A, yq + 13)
        ctx.lineTo(B, yq + 13)
        ctx.bezierCurveTo(B, Ymid, last, Ymid, last, yt - 13)
        ctx.lineTo(first, yt - 13)
        ctx.bezierCurveTo(first, Ymid, A, Ymid, A, yq + 13)
        ctx.closePath()
        ctx.fill()
        // Preserve the true widths at both ends. Give tapered ribbons a
        // visible centre stroke without inflating either genomic interval.
        if (Math.min(B - A, D - C) < 1.6) {
          ctx.strokeStyle = color(b.s, Math.min(0.65, opacity + 0.12))
          ctx.lineWidth = 1.15
          ctx.setLineDash(b.s < 0 ? palette().dash : [])
          ctx.beginPath()
          ctx.moveTo((A + B) / 2, yq + 13)
          ctx.bezierCurveTo((A + B) / 2, Ymid, (C + D) / 2, Ymid, (C + D) / 2, yt - 13)
          ctx.stroke()
        } else if (palette().dash.length && hit && opacity > 0.14) {
          ctx.strokeStyle = color(b.s, 0.54)
          ctx.lineWidth = 1.0
          ctx.setLineDash(b.s < 0 ? palette().dash : [])
          ctx.stroke()
        }
        ctx.fillStyle = color(b.s, Math.min(1, opacity + 0.42))
        for (const [start, end, y] of [
          [A, B, yq + 7],
          [C, D, yt - 12],
        ]) {
          const left = Math.max(x0, start),
            right = Math.min(x1, end)
          ctx.fillRect(left, y, Math.max(1, right - left), 5)
          if (hit) hits.push({ x0: left, x1: right, y0: y, y1: y + 5, block: b })
        }
      }
      clipped(x0, y0, x1 - x0, h - y0, () => {
        const displayed =
          blocks.length > 900
            ? blocks
                .toSorted((a, b) => (b.paired ?? b.b - b.a) - (a.paired ?? a.b - a.a))
                .slice(0, 900)
            : blocks
        for (const b of displayed) {
          const active = selected?.id === b.id
          const dense = displayed.length > 250
          const alpha = b.chain != null ? (active ? 0.38 : dense ? 0.12 : 0.20) :
            active ? 0.68 : dense ? 0.22 : 0.33
          ribbon(b, alpha, true)
        }
        for (const [side, project, y] of [
          ['query', X, yq - 24],
          ['target', T, yt + 23],
        ]) {
          const layer = annotations[side]
          if (!layer) continue
          const bins = layer.bins
          if (bins?.length) {
            const counts = bins.map(([a, b]) => a + b)
            const origin = layer.binStart == null ? x0 : clamp(project(layer.binStart), x0, x1)
            const end = layer.binEnd == null ? x1 : clamp(project(layer.binEnd), x0, x1)
            const maximum = Math.max(1, ...counts),
              step = (end - origin) / counts.length
            ctx.fillStyle = bedColors[side]
            counts.forEach((n, i) => {
              if (n)
                ctx.fillRect(
                  origin + i * step,
                  y + 6 - (6 * Math.log1p(n)) / Math.log1p(maximum),
                  step + 0.3,
                  (6 * Math.log1p(n)) / Math.log1p(maximum)
                )
            })
          }
          for (const b of layer.rows) {
            const A = clamp(project(b.start), x0, x1),
              B = clamp(project(b.end), x0, x1)
            if (B <= A) continue
            ctx.fillStyle = bedColors[side]
            ctx.fillRect(A, y, Math.max(2, B - A), 6)
            hits.push({ x0: A, x1: B, y0: y - 2, y1: y + 9, annotation: b, side })
          }
        }
        if (selected?.segments && !selected.truncated)
          for (const [a, c, n] of selected.segments)
            ribbon({ ...selected, a, b: a + n, c, d: c + n }, 0.7, false)
      })
      ctx.font = '11px "Microsoft YaHei UI",sans-serif'
      if (!ctx.isVector) {
        if (beds.query) label(trackLabel('query'), 9, yq - 18, 'left', x0 - 18)
        if (beds.target) label(trackLabel('target'), 9, yt + 29, 'left', x0 - 18)
        label(translate('comparison.alignmentLinks'), 9, Ymid, 'left')
      }
      label(
        translate('comparison.queryTarget', units(r.b - r.a), units(r.d - r.c)),
        x0,
        yt + 34,
        'left',
        x1 - x0
      )
      if (region?.bins || blocks.length > 900)
        label(
          translate('comparison.onlyASubsetOfBlocksIsDrawn'),
          x0,
          ctx.isVector ? yt + 51 : h - 11,
          'left',
          x1 - x0
        )
      if (region && (region.count ?? blocks.length) === 0)
        label(
          translate('comparison.noDisplayableAlignmentsWithinTheseTwoIntervals'),
          (x0 + x1) / 2,
          Ymid
        )
    }
    function peakBands(r) {
      const events = new Map([
        [r.a, []],
        [r.b, []],
      ])
      function span(start, end, kind) {
        const a = Math.max(start, r.a),
          b = Math.min(end, r.b)
        if (a >= b) return
        if (!events.has(a)) events.set(a, [])
        if (!events.has(b)) events.set(b, [])
        events.get(a).push([kind, 1])
        events.get(b).push([kind, -1])
      }
      for (const row of peakData?.rows || []) span(row.start, row.end, row.kind)
      if (peakData?.coverage) span(...peakData.coverage, 'noncoding')
      const counts = { utr: 0, cds: 0, exon: 0, 'inferred-utr': 0, noncoding: 0 },
        bands = []
      let start = r.a
      for (const [end, changes] of [...events].sort((a, b) => a[0] - b[0])) {
        const utr = counts.utr || (!counts.cds && counts['inferred-utr'])
        const kind = utr
          ? 'utr'
          : counts.cds || counts.exon
            ? 'exon'
            : counts.noncoding
              ? 'noncoding'
              : 'unknown'
        if (end > start) {
          const previous = bands.at(-1)
          if (previous?.kind === kind) previous.end = end
          else bands.push({ start, end, kind })
        }
        for (const [name, change] of changes) counts[name] += change
        start = end
      }
      return bands
    }
    function paintPeaks(runs, bands, X, Y, threshold) {
      const areas = window.liaIdentityGeometry.identityPeakAreas(runs, bands, threshold)
      const base = Y(threshold)
      for (const { kind, points } of areas) {
        ctx.fillStyle =
          'rgba(' + rgb(peakColors[kind]) + ',' + (kind === 'unknown' ? 0.48 : 0.5) + ')'
        ctx.beginPath()
        ctx.moveTo(X(points[0][0]), base)
        for (const [at, fraction] of points) ctx.lineTo(X(at), Y(fraction))
        ctx.lineTo(X(points.at(-1)[0]), base)
        ctx.closePath()
        ctx.fill()
      }
    }
    const geneKinds = new Set(['gene', 'mrna', 'lncrna'])
    function queryGeneLayout(rows, X, left, right, maxLanes) {
      const laneEnds = [],
        genes = []
      for (const row of rows) {
        if (!geneKinds.has(row.kind)) continue
        const begin = clamp(X(row.start), left, right),
          end = clamp(X(row.end), left, right)
        if (end <= begin) continue
        const name = row.info?.gene || row.target || row.info?.id || ''
        const halfWidth = Math.min(50, name.length * 3.5, (right - left) / 2)
        const center = clamp((begin + end) / 2, left + halfWidth, right - halfWidth)
        const start = Math.min(begin, center - halfWidth),
          finish = Math.max(end, center + halfWidth)
        const freeLane = laneEnds.findIndex((previous) => previous + 6 <= start)
        const lane = freeLane === -1 ? laneEnds.length : freeLane
        if (lane >= maxLanes) continue
        laneEnds[lane] = finish
        genes.push({ begin, end, name, center, lane, strand: row.strand })
      }
      return { genes, lanes: laneEnds.length }
    }
    function drawQueryAnnotations(track, genes, bands, X, left, right, top, bottom) {
      ctx.font = '11px sans-serif'
      for (const { begin, end, name, center, lane, strand } of genes) {
        const y = top + 13 + lane * 22
        if (name) label(name, center, y - 6, 'center', 100)
        ctx.strokeStyle = '#62676d'
        ctx.lineWidth = 1.2
        line(begin, y, end, y)
        if (strand === '+' || strand === '-') {
          const tip = strand === '+' ? end : begin,
            flank = tip + (strand === '+' ? -1 : 1) * Math.min(6, (end - begin) / 2)
          ctx.fillStyle = '#62676d'
          ctx.beginPath()
          ctx.moveTo(tip, y)
          ctx.lineTo(flank, y - 3)
          ctx.lineTo(flank, y + 3)
          ctx.closePath()
          ctx.fill()
        }
      }
      const exonic = bands.filter((row) => row.kind === 'exon' || row.kind === 'utr')
      const features = exonic.length ? exonic : track.rows.filter((row) => !geneKinds.has(row.kind))
      for (const feature of features) {
        const begin = clamp(X(feature.start), left, right),
          end = clamp(X(feature.end), left, right)
        if (end <= begin) continue
        ctx.fillStyle = peakColors[feature.kind] || '#8d729a'
        ctx.fillRect(begin, bottom, end - begin, 7)
      }
      if (!exonic.length && track.bins?.length) {
        const begin = clamp(X(track.binStart ?? scope.a), left, right),
          end = clamp(X(track.binEnd ?? scope.b), left, right)
        const width = (end - begin) / track.bins.length
        ctx.fillStyle = '#8d729a'
        track.bins.forEach(([forward, reverse], index) => {
          if (forward || reverse) ctx.fillRect(begin + index * width, bottom, width, 7)
        })
      }
    }
    function identityChart(w, h) {
      const queryTrack = beds.query && annotations.query
      const r = scope,
        x0 = 57,
        x1 = w - 44,
        top = ctx.isVector ? 15 : 29,
        y1 = h - 57
      if (!r || x1 <= x0) return
      const X = (position) => x0 + ((position - r.a) * (x1 - x0)) / (r.b - r.a)
      const bands = peakBands(r)
      const { genes, lanes } = queryGeneLayout(
        queryTrack?.rows || [],
        X,
        x0,
        x1,
        Math.max(1, Math.floor((y1 - top - 100) / 22))
      )
      const y0 = top + (queryTrack ? 19 + 22 * lanes : 0)
      if (y1 <= y0) return
      geo = { x0, x1, y0, y1, r, tracks: true }
      if (queryTrack) drawQueryAnnotations(queryTrack, genes, bands, X, x0, x1, top, y0 - 12)
      const floor = axisFloor() / 100,
        threshold = +$('identity-threshold').value / 100
      const Y = (fraction) => y1 - ((fraction - floor) * (y1 - y0)) / (1 - floor)
      if (!ctx.isVector) {
        ctx.fillStyle = '#fcfaf7'
        ctx.fillRect(x0, y0, x1 - x0, y1 - y0)
      }
      ctx.font = '11px sans-serif'
      const step = floor === 0.9 ? 0.025 : floor === 0.75 ? 0.05 : floor === 0.5 ? 0.1 : 0.25
      for (let mark = floor; mark < 1 + 1e-6; mark += step) {
        const y = Y(mark)
        ctx.lineWidth = 0.8
        ctx.strokeStyle = ctx.isVector ? '#dddddd' : '#e9e0d4'
        line(x0, y, x1, y)
        label(Number((mark * 100).toFixed(1)) + '%', x0 - 8, y + 4, 'right')
      }
      for (let i = 0; i <= 4; i++)
        label(
          fmt(r.a + 1 + Math.round(((r.b - r.a - 1) * i) / 4)),
          x0 + ((x1 - x0) * i) / 4,
          y1 + 18,
          i === 0 ? 'left' : i === 4 ? 'right' : 'center'
        )
      label(translate('comparison.queryCoordinates', q.name), x0, y1 + 38, 'left', x1 - x0)
      if (identity?.kind === 'exact') {
        const points = identity.points
        const runs = window.liaIdentityGeometry.identityGeometry(points, identity.step)
        const fill = $('identity-fill').checked
        if (!ctx.isVector && !queryTrack && points.some((p) => Number.isFinite(p.identity)))
          label(translate('comparison.identityPeakGuide'), x0, y0 - 12, 'left', x1 - x0)
        if ($('identity-guide').checked && threshold >= floor) {
          const y = Y(threshold)
          ctx.strokeStyle = '#a88d98'
          ctx.lineWidth = 1
          ctx.setLineDash([3, 4])
          line(x0, y, x1, y)
          ctx.setLineDash([])
          label(fmt(threshold * 100) + '%', x1 + 3, y + 4, 'left')
        }
        clipped(x0, y0 - 2, x1 - x0, y1 - y0 + 3, () => {
          if (fill) paintPeaks(runs, bands, X, Y, Math.max(threshold, floor))
          ctx.strokeStyle = '#5b5551'
          ctx.lineWidth = 1.05
          ctx.lineJoin = 'round'
          ctx.lineCap = 'round'
          ctx.beginPath()
          for (const run of runs) {
            ctx.moveTo(X(run[0].at), Y(run[0].identity))
            for (const p of run.slice(1)) ctx.lineTo(X(p.at), Y(p.identity))
          }
          if (runs.length) ctx.stroke()
        })
        if (!identity.points.some((point) => point.identity != null))
          label(
            translate('comparison.tooFewScorableAlignedBasesInThis'),
            (x0 + x1) / 2,
            (y0 + y1) / 2,
            'center'
          )
      } else if (identity?.kind === 'blocks') {
        ctx.strokeStyle = '#76513f'
        ctx.lineWidth = 2
        ctx.setLineDash([4, 3])
        clipped(x0, y0 - 2, x1 - x0, y1 - y0 + 3, () => {
          for (const block of identity.blocks)
            line(X(block.start), Y(block.identity), X(block.end), Y(block.identity))
        })
        ctx.setLineDash([])
      } else {
        const note =
          {
            zoom: translate('comparison.zoomBothSidesTo1MbOr'),
            empty: translate('comparison.noAlignmentsOverlapThisInterval'),
            'no-sequence': translate('comparison.slidingWindowIdentityNeedsBothQueryAnd'),
            'no-columns': translate('comparison.thisAlignmentFormatHasNoPositionResolved'),
            demo: translate('comparison.theDemoAssembliesDoNotContainBases'),
          }[identity?.kind] || translate('comparison.readingAlignmentAndSequences')
        label(note, (x0 + x1) / 2, (y0 + y1) / 2, 'center')
      }
    }
    function draw() {
      if (!meta || canvas.clientWidth < 40) return
      const w = canvas.clientWidth,
        h = canvas.clientHeight,
        dpr = Math.min(2, devicePixelRatio || 1)
      const pixelsWide = Math.round(w * dpr),
        pixelsHigh = Math.round(h * dpr)
      if (canvas.width !== pixelsWide) canvas.width = pixelsWide
      if (canvas.height !== pixelsHigh) canvas.height = pixelsHigh
      // Reset the drawing state and pixels without reallocating the backing store.
      ctx.reset()
      ctx.setTransform(dpr, 0, 0, dpr, 0, 0)
      hits = []
      ctx.fillStyle = palette().background || '#fffefa'
      ctx.fillRect(0, 0, w, h)
      if (which === 'tracks') tracks(w, h)
      else if (which === 'identity') identityChart(w, h)
      else dot(w, h)
      drawBrush()
    }

    function nearby(side, p) {
      const xs = meta[side]
      let l = 0,
        r = xs.length
      while (l < r) {
        const i = (l + r) >> 1
        if (xs[i].offset <= p) l = i + 1
        else r = i
      }
      return xs[clamp(l - 1, 0, xs.length - 1)]
    }
    function point(e) {
      const box = canvas.getBoundingClientRect()
      return {
        x: clamp(e.clientX - box.left, geo.x0, geo.x1),
        y: clamp(e.clientY - box.top, geo.y0, geo.y1),
      }
    }
    function coordinates(point) {
      const u = (point.x - geo.x0) / (geo.x1 - geo.x0),
        v = geo.tracks ? u : (geo.y1 - point.y) / (geo.y1 - geo.y0)
      return [geo.r.a + u * (geo.r.b - geo.r.a), geo.r.c + v * (geo.r.d - geo.r.c)]
    }
    function drawBrush() {
      const node = $('selection-outline')
      node.hidden = !brush
      if (!brush) return
      const { a, b } = brush
      Object.assign(node.style, {
        left: Math.min(a.x, b.x) + 'px',
        top: Math.min(a.y, b.y) + 'px',
        width: Math.abs(a.x - b.x) + 'px',
        height: Math.abs(a.y - b.y) + 'px',
      })
    }
    function clearZoom() {
      brush = null
      $('zoom-confirm').hidden = true
      drawBrush()
    }
    function promptZoom() {
      const [a, c] = coordinates(brush.a),
        [b, d] = coordinates(brush.b)
      const r = { a: Math.min(a, b), b: Math.max(a, b), c: Math.min(c, d), d: Math.max(c, d) }
      if (r.a === r.b || r.c === r.d) {
        clearZoom()
        draw()
        return
      }
      const rect = $('zoom-confirm')
      setText(
        $('zoom-coordinates'),
        translate('comparison.queryTarget2', units(r.b - r.a), units(r.d - r.c))
      )
      rect.style.left = clamp(brush.b.x + 8, 8, canvas.clientWidth - 225) + 'px'
      rect.style.top = clamp(brush.b.y + 8, 8, canvas.clientHeight - 102) + 'px'
      rect.hidden = false
      $('confirm-zoom').onclick = () => {
        clearZoom()
        if (which === 'atlas') {
          const q1 = nearby('query', r.a),
            q2 = nearby('query', Math.max(r.a, r.b - 1))
          const t1 = nearby('target', r.c),
            t2 = nearby('target', Math.max(r.c, r.d - 1))
          if (q1 === q2 && t1 === t2) {
            const [a, b] = bounds(r.a - q1.offset, r.b - q1.offset, q1.length)
            const [c, d] = bounds(r.c - t1.offset, r.d - t1.offset, t1.length)
            choose(q1, t1, 'tracks', { a, b, c, d })
          } else {
            crop = r
            mode('atlas')
          }
        } else windowAt(r)
        canvas.focus({ preventScroll: true })
      }
      $('confirm-zoom').focus({ preventScroll: true })
    }
    $('cancel-zoom').onclick = () => {
      clearZoom()
      draw()
      canvas.focus({ preventScroll: true })
    }
    $('zoom-confirm').onkeydown = (e) => {
      if (e.key === 'Escape') $('cancel-zoom').click()
    }
    function detail(block) {
      selected = block
      const view = $('track-detail'),
        a = atId('query', block.q),
        b = atId('target', block.t)
      const facts = [block.s > 0 ? translate('ui.forward') : translate('ui.reverse')]
      if (block.paired != null) facts.push(translate('comparison.pairedColumns', fmt(block.paired)))
      if (block.identity != null)
        facts.push(translate('comparison.identity', (block.identity * 100).toFixed(2)))
      if (block.score != null) facts.push(translate('comparison.score', fmt(block.score)))
      if (block.sourceId) facts.push('Chain ' + block.sourceId)
      view.replaceChildren(
        el(
          'b',
          meta.kind === 'demo'
            ? translate('comparison.simulatedBlock')
            : block.label || translate('comparison.alignmentBlock')
        ),
        el('span', at(a, block.a, block.b)),
        el('span', at(b, block.c, block.d)),
        el('small', facts.join(' · '))
      )
      view.hidden = false
      if (which !== 'tracks') {
        const jump = el('button', translate('comparison.viewInBothTracks'), 'compare-control')
        jump.onclick = () => {
          const e = (block.b - block.a) * 0.09,
            f = (block.d - block.c) * 0.09
          const [x0, x1] = bounds(block.a - e, block.b + e, a.length),
            [y0, y1] = bounds(block.c - f, block.d + f, b.length)
          choose(a, b, 'tracks', { a: x0, b: x1, c: y0, d: y1 })
          detail(block)
        }
        view.append(jump)
      } else if (block.chain != null && meta.id !== 'demo') {
        const id = meta.id
        lia
          .comparisonQuery(id, 'detail', { id: block.id, a: scope.a, b: scope.b })
          .then((x) => {
            if (meta.id !== id || selected?.id !== block.id) return
            selected = { ...block, ...x }
            view.append(
              el(
                'small',
                x.truncated
                  ? translate('comparison.tooManyChainBlocksForThisView')
                  : translate('comparison.blocksInChainShownInSolidColor', fmt(x.segments.length))
              )
            )
            draw()
          })
          .catch((e) => message(e.message))
      }
      draw()
    }
    function closest(p) {
      function distance(hit) {
        if (!hit.line) return 0
        const [x, y, u, v] = hit.line,
          dx = u - x,
          dy = v - y,
          L = dx * dx + dy * dy
        const f = L ? clamp(((p.x - x) * dx + (p.y - y) * dy) / L, 0, 1) : 0
        return Math.hypot(p.x - x - f * dx, p.y - y - f * dy)
      }
      const local = hits.filter(
        (h) => p.x >= h.x0 - 5 && p.x <= h.x1 + 5 && p.y >= h.y0 - 5 && p.y <= h.y1 + 5
      )
      const h = local.sort((a, b) => distance(a) - distance(b))[0]
      return h && distance(h) <= 11 ? h : null
    }
    function click(p) {
      if (which === 'atlas') {
        const [x, y] = coordinates(p)
        choose(nearby('query', x), nearby('target', y))
        return
      }
      const hit = closest(p)
      if (hit?.block) detail(hit.block)
      else if (hit?.annotation) {
        const node = $('track-detail')
        node.hidden = false
        setText(
          node,
          (hit.side === 'query' ? translate('tasks.query') : translate('tasks.target')) +
            ' · ' +
            hit.annotation.target +
            ' · ' +
            at(hit.side === 'query' ? q : t, hit.annotation.start, hit.annotation.end)
        )
      }
    }
    canvas.onpointerdown = (e) => {
      if (!geo || gesture || e.button !== 0) return
      const box = canvas.getBoundingClientRect()
      if (
        e.clientX - box.left < geo.x0 ||
        e.clientX - box.left > geo.x1 ||
        e.clientY - box.top < geo.y0 ||
        e.clientY - box.top > geo.y1
      )
        return
      e.preventDefault()
      clearZoom()
      if (viewportFrame) flushViewport()
      else draw()
      const p = point(e)
      const pan = e.shiftKey && loci.has(which)
      gesture = {
        start: p,
        last: p,
        pan,
        id: e.pointerId,
        original: pan && { ...scope },
        moved: false,
      }
      canvas.setPointerCapture(e.pointerId)
    }
    canvas.onpointermove = (e) => {
      if (!gesture) {
        if (!geo || !meta) return
        const box = canvas.getBoundingClientRect()
        const cx = e.clientX - box.left,
          cy = e.clientY - box.top
        if (cx < geo.x0 || cx > geo.x1 || cy < geo.y0 || cy > geo.y1) {
          if (baseStatus && $('region-status').textContent !== baseStatus)
            setText($('region-status'), baseStatus)
          return
        }
        const [x, y] = coordinates({ x: cx, y: cy })
        if (which === 'atlas') {
          const a = nearby('query', x),
            b = nearby('target', y)
          if (a && b)
            setText(
              $('region-status'),
              a.name +
                ':' +
                fmt(Math.max(1, Math.round(x - a.offset))) +
                ' × ' +
                b.name +
                ':' +
                fmt(Math.max(1, Math.round(y - b.offset)))
            )
        } else if (which === 'pair' || which === 'tracks') {
          setText(
            $('region-status'),
            q.name +
              ':' +
              fmt(Math.max(1, Math.round(x))) +
              ' × ' +
              t.name +
              ':' +
              fmt(Math.max(1, Math.round(y)))
          )
        } else if (which === 'identity') {
          setText($('region-status'), q.name + ':' + fmt(Math.max(1, Math.round(x))))
        }
        return
      }
      if (gesture.id !== e.pointerId) return
      const p = point(e),
        g = gesture,
        dx = p.x - g.start.x,
        dy = p.y - g.start.y
      g.last = p
      if (!g.moved && Math.hypot(dx, dy) < 4) return
      g.moved = true
      if (!g.pan) {
        brush =
          geo.tracks
            ? { a: { x: g.start.x, y: geo.y0 }, b: { x: p.x, y: geo.y1 } }
            : { a: g.start, b: p }
        drawBrush()
      } else {
        canvas.classList.add('dragging')
        const s = g.original,
          w = geo.x1 - geo.x0,
          h = geo.y1 - geo.y0
        const x = (-dx * (s.b - s.a)) / w,
          y = geo.tracks ? (-dx * (s.d - s.c)) / w : (dy * (s.d - s.c)) / h
        windowAt({ a: s.a + x, b: s.b + x, c: s.c + y, d: s.d + y }, false)
      }
    }
    canvas.onpointerleave = () => {
      if (!gesture && baseStatus) setText($('region-status'), baseStatus)
    }
    canvas.onpointerup = (e) => {
      if (!gesture || gesture.id !== e.pointerId) return
      const g = gesture
      gesture = null
      canvas.classList.remove('dragging')
      if (g.pan && viewportFrame) flushViewport()
      if (brush) promptZoom()
      else if (!g.pan && !g.moved) click(g.last)
    }
    canvas.onlostpointercapture = (e) => {
      if (gesture?.id !== e.pointerId) return
      gesture = null
      canvas.classList.remove('dragging')
      clearZoom()
    }
    canvas.addEventListener(
      'wheel',
      (e) => {
        if (!geo || !loci.has(which)) return
        e.preventDefault()
        const p = point(e),
          x = (p.x - geo.x0) / (geo.x1 - geo.x0),
          y = geo.tracks ? x : (geo.y1 - p.y) / (geo.y1 - geo.y0)
        zoom(e.deltaY < 0 ? 0.8 : 1.25, x, y, false)
      },
      { passive: false }
    )
    canvas.onkeydown = (e) => {
      const keys = {
        ArrowLeft: () => pan(-1),
        ArrowRight: () => pan(1),
        '+': () => zoom(0.5),
        '-': () => zoom(2),
      }
      if (loci.has(which) && keys[e.key]) {
        e.preventDefault()
        keys[e.key]()
      }
    }
    let frame = 0
    new ResizeObserver(() => {
      if (!frame)
        frame = requestAnimationFrame(() => {
          frame = 0
          draw()
        })
    }).observe(canvas)
    function refreshLanguage() {
      if (token && comparisonProgress) state(comparisonProgress.phase, comparisonProgress.count)
      if (!meta) return
      renderSummary(meta)
      updateBedButtons()
      moveModeIndicator()
      if (loci.has(which)) renderRegionStatus()
      else renderWholeStatus()
      if (which === 'identity') renderPeakLegend()
      inspector()
      if (selected && loci.has(which) && !$('track-detail').hidden) detail(selected)
      draw()
    }
    function profileHelpState() {
      if (!meta || which !== 'identity') return null
      if (identityFailed) return { kind: 'error' }
      if (!identity) return { kind: 'reading' }
      if (identity.kind === 'exact') {
        if (!identity.points.some((point) => point.identity != null)) return { kind: 'too-few' }
        return {
          kind: 'exact',
          aligned: identity.aligned,
          span: identity.span,
          window: identity.window,
        }
      }
      if (identity.kind === 'blocks' && identity.reason)
        return { kind: identity.reason === 'no-sequence' ? 'blocks-sequence' : 'blocks-columns' }
      return { kind: identity.kind }
    }
    function operationHelpState() {
      return {
        hasPlot: Boolean(meta),
        view: which,
        selected: selected ? 'block' : meta ? 'plot' : 'none',
        queryAnnotation: Boolean(beds.query),
        targetAnnotation: Boolean(beds.target),
        origin: meta?.kind,
        fromBatch: Boolean(meta?.run?.batchId),
        canReturnToRun: Boolean(meta?.run?.sessionId),
        hasZoomBox: Boolean($('zoom-confirm') && !$('zoom-confirm').hidden),
        comparisonLoading: !$('comparison-progress').hidden && Boolean(token),
        viewEpoch: operationViewEpoch,
      }
    }
    return {
      beginExport,
      profileHelpState,
      operationHelpState,
      openJob: (jobId) => load({ jobId }),
      openDropped: (item) => load(item.isDirectory ? { raw: item.path } : { file: item.path }),
      addBed,
      refreshLanguage,
    }
  }
})()

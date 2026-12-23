window.createLiaGenomeViewer = ({ message, show, openFastaTool, convertGff, beginExport }) => {
  const { translate, translateMessage, setText, labelNode } = window.liaLocale
  const { readBedViewport } = window.liaTrackBounds
  const controls = new Map()
  const $ = (id) =>
    controls.get(id) || (controls.set(id, document.getElementById(id)), controls.get(id))
  const number = new Intl.NumberFormat('en-US').format
  const canvas = $('genome-chart')
  const tooltip = $('genome-tooltip')
  canvas.style.transform = 'translateZ(0)'
  const ctx = canvas.getContext('2d', { alpha: false, desynchronized: true })
  let layoutWidth = 0,
    layoutHeight = 160
  const featureLabels = {
    gene: 'gene',
    lncrna: 'lncRNA',
    mrna: 'assembly.transcript',
    exon: 'exon',
    cds: 'CDS',
    utr: 'UTR',
    other: 'assembly.otherFeatures',
  }
  const layerName = (layer) =>
    layer.kind === 'n'
      ? translate('ui.nRuns')
      : layer.kind === 'overview'
        ? translate('assembly.genesAnnotations')
        : layer.name
  const displayKind = (row) =>
    row.kind === 'gene' && /(?:lnc|linc|long.non.coding)/i.test(row.info?.biotype || '')
      ? 'lncrna'
      : row.kind
  const colorCache = new Map()
  function trackColor(kind) {
    if (!colorCache.has(kind))
      colorCache.set(
        kind,
        getComputedStyle(canvas)
          .getPropertyValue('--genome-' + kind)
          .trim()
      )
    return colorCache.get(kind)
  }
  let stats,
    sequence,
    start = 0,
    end = 0,
    generation = 0,
    tracks = [],
    layers = [],
    shownN = true,
    loading = false
  let hits = [],
    overview = [],
    selected,
    hovered,
    hoverTimer,
    focusIndex = -1
  let basesLabel,
    statusLabel,
    lastLegend = '',
    lastTrackStatus
  let pending,
    reading = false,
    readTimer,
    drawFrame = 0
  const viewCache = new Map()
  // Store only complete snapshots of visible BED lanes. Endpoint preparation
  // happens in the track worker; navigation never builds it on the UI thread.
  const previews = new Map(),
    previewSkipped = new Map()
  const maxPreviewRows = 130000,
    maxPreviewLanes = 8
  let previewRows = 0,
    warmActive = false,
    warmTimer = 0
  function previewKey(track, name) {
    return track.id + '|' + name
  }
  function scheduleWarm() {
    if (warmActive || warmTimer) return
    warmTimer = setTimeout(() => {
      warmTimer = 0
      if (!stats || !sequence) return
      const name = sequence.name,
        owner = stats.file.id
      const visible = tracks.filter(
        (track) => (track.kind !== 'n' || shownN) && !track.annotation && !track.offset
      )
      for (const key of previews.keys()) {
        if (!visible.some((track) => previewKey(track, name) === key)) {
          previewRows -= previews.get(key).rows.length
          previews.delete(key)
        }
      }
      const next = visible.find((track) => {
        const key = previewKey(track, name)
        const size = track.counts?.get(name)
        const cap = track.kind === 'n' ? 4096 : 65000
        return (
          Number.isSafeInteger(size) &&
          size > 0 &&
          size <= cap &&
          size + previewRows <= maxPreviewRows &&
          !previews.has(key) &&
          previewSkipped.get(track.id) !== name
        )
      })
      if (!next || previews.size >= maxPreviewLanes) return
      warmActive = true
      const key = previewKey(next, name)
      lia
        .trackRegion(next.id, {
          mode: 'prepared-preview',
          sequence: name,
          start: 0,
          end: 1,
          limit: next.kind === 'n' ? 4096 : 65000,
        })
        .then((snapshot) => {
          if (stats?.file.id !== owner || sequence?.name !== name) return
          if (
            !snapshot?.rows?.length ||
            (!snapshot.lanes?.[0]?.starts?.length && !snapshot.lanes?.[1]?.starts?.length)
          ) {
            previewSkipped.set(next.id, name)
            return
          }
          if (previewRows + snapshot.rows.length <= maxPreviewRows) {
            previews.set(key, snapshot)
            previewRows += snapshot.rows.length
          }
        })
        .catch(() => {
          if (stats?.file.id === owner) previewSkipped.set(next.id, name)
        })
        .finally(() => {
          warmActive = false
          scheduleWarm()
        })
    }, 30)
  }
  function quickBed(track, name, a, b) {
    if (track.offset || track.annotation) return null
    if (track.counts && !track.counts.has(name))
      return { ...track, rows: [], bins: [], total: 0, binStart: a, binEnd: b }
    const preview = previews.get(previewKey(track, name))
    if (!preview) return null
    const data = readBedViewport(preview, a, b)
    return data ? { ...track, ...data, binStart: a, binEnd: b } : null
  }
  const requestDraw = () => {
    if (!drawFrame)
      drawFrame = requestAnimationFrame(() => {
        drawFrame = 0
        draw()
      })
  }

  const assign = (id, text) => {
    setText($(id), text)
  }
  const act = (id, fn) => {
    $(id).onclick = () =>
      Promise.resolve()
        .then(fn)
        .catch((error) => message(error.message))
  }
  function region(name, a, b) {
    const selected = stats?.records.find((record) => record.name === name)
    if (
      !selected ||
      !Number.isSafeInteger(a) ||
      !Number.isSafeInteger(b) ||
      a < 0 ||
      b <= a ||
      b > selected.length
    )
      throw new Error(translate('assembly.invalidCoordinatesOrOutsideTheSequenceBounds'))
    const unchanged = sequence === selected
    if (!unchanged) closeSelection()
    sequence = selected
    start = a
    end = b
    if (!unchanged) $('genome-sequence').value = name
    $('genome-position').value = name + ':' + number(a + 1) + '-' + number(b)
    const slider = $('genome-overview')
    if (!unchanged) {
      slider.min = 0
      slider.max = selected.length
    }
    slider.value = Math.round((a + b) / 2)
    const highlight = $('genome-overview-range')
    highlight.style.left = (100 * a) / selected.length + '%'
    highlight.style.width = (100 * (b - a)) / selected.length + '%'
    if (!unchanged)
      assign(
        'genome-seq-summary',
        number(selected.length) +
          ' bp · N ' +
          (selected.counts ? number(selected.counts.N) : '—') +
          ' · GC ' +
          (selected.gc == null ? '—' : (100 * selected.gc).toFixed(2) + '%')
      )
    const readBases = $('genome-read-bases'),
      disabled = b - a > 2000
    if (readBases.disabled !== disabled) readBases.disabled = disabled
    const label = disabled
      ? 'ui.zoomInToAnIntervalOf2'
      : 'assembly.fastaBasesAreAvailableForThisInterval'
    if (basesLabel !== label) {
      basesLabel = label
      assign('genome-bases', translate(label))
    }
    fetch()
  }
  async function loadData(data, focus) {
    show()
    const same = stats?.file.id === data.file.id && !stats?.preview
    if (!same) {
      stats = data
      tracks = []
      layers = []
      viewCache.clear()
      previews.clear()
      previewSkipped.clear()
      previewRows = 0
      closeSelection()
      canvas.style.height = ''
      layoutHeight = 160
      shownN = true
      $('genome-n-toggle').setAttribute('aria-pressed', 'true')
      $('genome-sequence').replaceChildren(
        ...data.records.map(
          (record) => new Option(record.name + ' · ' + number(record.length) + ' bp', record.name)
        )
      )
      $('genome-empty').hidden = true
      $('genome-data').hidden = false
      $('genome-export').hidden = false
      assign(
        'genome-file-label',
        translate('comparison.sequences', data.file.name, number(data.records.length))
      )
      $('genome-n-toggle').hidden = !data.gapBed
      $('genome-utilities').disabled = Boolean(data.preview)
    }
    const selected =
      data.records.find((record) => record.name === focus?.name) ||
      (same && sequence) ||
      data.records.reduce(
        (longest, row) => (row.length > longest.length ? row : longest),
        data.records[0]
      )
    if (focus?.focus) {
      const margin = Math.max(80, (focus.end - focus.start) * 2)
      region(
        selected.name,
        Math.max(0, focus.start - margin),
        Math.min(selected.length, focus.end + margin)
      )
    } else if (focus?.name === selected.name && focus.start < selected.length)
      region(selected.name, focus.start, Math.min(selected.length, focus.end))
    else if (!same) region(selected.name, 0, selected.length)
    if (!data.preview) assign('genome-status', '')
    if (!same && data.gapBed) {
      const index = await lia.indexTrack({ file: data.gapBed.path })
      if (stats !== data) return
      tracks.unshift({
        id: index.id,
        name: 'N',
        kind: 'n',
        offset: 0,
        counts: new Map(index.sequences.map((s) => [s.name, s.count])),
      })
      fetch()
    }
  }
  async function open(input, context = {}) {
    if (loading) return
    const file = await lia.fastaPick(input)
    if (!file) return
    show()
    loading = true
    $('genome-open').disabled = true
    const restore = window.liaMotion.busyButton($('genome-open'), 'assembly.reading')
    statusLabel = 'assembly.readingSequenceLengthsAndNRuns'
    assign('genome-status', translate(statusLabel))
    try {
      const quick = await lia.fastaPreview?.(file.id)
      const full = lia.fastaStats(file.id)
      if (quick) {
        try {
          await loadData(quick, context.focus)
        } catch (error) {
          await full.catch(() => {})
          throw error
        }
      }
      const data = await full
      if (quick && stats === quick) {
        // Preserve any user navigation or annotation while the scan was running.
        const compatible =
          data.records.length === quick.records.length &&
          data.records.every(
            (row, i) => row.name === quick.records[i].name && row.length === quick.records[i].length
          )
        if (compatible) {
          stats = data
          $('genome-utilities').disabled = false
          $('genome-n-toggle').hidden = !data.gapBed
          assign('genome-status', '')
          if (data.gapBed) {
            const index = await lia.indexTrack({ file: data.gapBed.path })
            if (stats !== data) return
            tracks.unshift({ id: index.id, name: 'N', kind: 'n', offset: 0 })
          }
          const prior = sequence
          sequence = data.records.find((row) => row.name === prior.name)
          assign(
            'genome-seq-summary',
            number(sequence.length) +
              ' bp · N ' +
              number(sequence.counts.N) +
              ' · GC ' +
              (sequence.gc == null ? '—' : (100 * sequence.gc).toFixed(2) + '%')
          )
          fetch()
        } else {
          const record = data.records.find((row) => row.name === sequence.name)
          await loadData(
            data,
            record && start < record.length ? { name: record.name, start, end } : context.focus
          )
        }
      } else if (!quick) await loadData(data, context.focus)
      else return
      if (context.track) await attach(context.track)
    } catch (error) {
      if (stats?.preview && stats.file.id === file.id) {
        stats = null
        sequence = null
        tracks = []
        layers = []
        overview = []
        generation++
        pending?.resolve()
        pending = null
        $('genome-data').hidden = true
        $('genome-export').hidden = true
        $('genome-empty').hidden = false
      }
      assign('genome-status', translateMessage(error.message))
    } finally {
      statusLabel = null
      loading = false
      $('genome-open').disabled = false
      restore()
    }
  }
  function shift(scale, fraction) {
    if (!sequence) return
    const width = Math.max(1, Math.min(sequence.length, Math.round((end - start) * scale)))
    const center = start + (end - start) * fraction
    const a = Math.max(0, Math.min(sequence.length - width, Math.round(center - width / 2)))
    if (a !== start || a + width !== end) region(sequence.name, a, a + width)
  }
  function renderTracks(immediate = false) {
    const detail = []
    if (selected?.rows)
      for (const kind of Object.keys(featureLabels)) {
        const lanes = []
        for (const row of selected.rows.filter(
          (row) => row.kind === kind && row.end > start && row.start < end
        )) {
          let lane = lanes.find((entry) => entry.end <= row.start)
          if (!lane) {
            lane = { rows: [], end: 0 }
            lanes.push(lane)
          }
          lane.rows.push(row)
          lane.end = Math.max(lane.end, row.end)
        }
        for (const [i, lane] of lanes.entries())
          detail.push({
            name: i ? '' : translate(featureLabels[kind]),
            kind,
            source: selected.layer.source,
            parent: selected.row,
            rows: lane.rows,
            total: lane.rows.length,
            bins: [],
          })
      }
    layers = overview.flatMap((layer) =>
      selected?.layer.id === layer.id ? [layer, ...detail] : [layer]
    )
    const legend = $('genome-track-legend')
    const entries = new Map()
    for (const layer of layers) {
      if (layer.kind === 'overview') {
        const visible = new Set(layer.rows.map(displayKind))
        for (const kind of Object.keys(featureLabels)) {
          if (visible.has(kind) || (kind === 'gene' && layer.bins.length))
            entries.set(kind, translate(featureLabels[kind]))
        }
      } else
        entries.set(
          layer.kind,
          featureLabels[layer.kind]
            ? translate(featureLabels[layer.kind])
            : layer.kind === 'bed'
              ? translate('assembly.bedInterval')
              : layerName(layer)
        )
    }
    if (legend.hidden === Boolean(entries.size)) legend.hidden = !entries.size
    const signature = JSON.stringify(Array.from(entries))
    if (signature !== lastLegend) {
      lastLegend = signature
      legend.replaceChildren(
        ...Array.from(entries, ([kind, label]) => {
          const item = document.createElement('li'),
            swatch = document.createElement('span')
          item.dataset.kind = kind
          swatch.style.backgroundColor = 'var(--genome-' + kind + ')'
          swatch.setAttribute('aria-hidden', 'true')
          item.append(swatch, labelNode(label))
          return item
        })
      )
    }
    const height = Math.max(
      160,
      86 + layers.reduce((height, layer) => height + (layer.name ? 28 : 16), 0)
    )
    if (height !== layoutHeight) {
      layoutHeight = height
      canvas.style.height = height + 'px'
    }
    const status = overview
      .map(
        (layer) =>
          layerName(layer) +
          ' ' +
          number(layer.total) +
          (layer.bins.length ? translate('assembly.zoomInToSeeIndividualRecords') : '')
      )
      .join(' · ')
    const description = selected
      ? selected.row.target +
        (selected.rows
          ? selected.rows.length
            ? translate('assembly.associatedFeatures', number(selected.rows.length))
            : translate('assembly.noAssociatedFeatures')
          : translate('assembly.loadingDetails')) +
        (selected.truncated ? translate('assembly.showingTheFirst1000Features') : '')
      : ''
    const trackStatus = [status, description].filter(Boolean).join(' · ')
    if (lastTrackStatus !== trackStatus) {
      lastTrackStatus = trackStatus
      assign('genome-track-status', trackStatus)
    }
    const dismiss = $('genome-close-gene')
    if (dismiss.hidden === Boolean(selected)) dismiss.hidden = !selected
    if (immediate) {
      if (drawFrame) cancelAnimationFrame(drawFrame)
      drawFrame = 0
      draw()
    } else requestDraw()
  }
  function fetch() {
    const id = ++generation
    hits = []
    focusIndex = -1
    hideTooltip()
    pending?.resolve()
    pending = null
    const active = tracks.filter((track) => track.kind !== 'n' || shownN)
    const name = sequence.name,
      a = start,
      b = end
    const key = JSON.stringify([
      stats.file.id,
      name,
      a,
      b,
      active.map((track) => [track.id, track.offset]),
    ])
    const cached = viewCache.get(key)
    const local = active.map((track) => quickBed(track, name, a, b))
    if (local?.length && local.every(Boolean)) {
      overview = local
      renderTracks(true)
      return Promise.resolve()
    }
    if (cached || !active.length) {
      if (cached) {
        viewCache.delete(key)
        viewCache.set(key, cached)
      }
      overview = cached || []
      renderTracks(true)
      return Promise.resolve()
    }
    // Keep the chart and track geometry stable, but never draw old bins for a new locus.
    overview = active.map(
      (track, i) =>
        local[i] || {
          ...track,
          source: track.annotation ? track.name : null,
          kind: track.annotation ? 'overview' : track.kind,
          rows: [],
          bins: [],
          total: 0,
        }
    )
    renderTracks()
    lastTrackStatus = null
    assign('genome-track-status', translate('assembly.readingRegionTracks'))
    return new Promise((resolve) => {
      pending = { id, key, name, a, b, active, local, resolve }
      scheduleRead()
    })
  }

  function scheduleRead() {
    if (reading || readTimer || !pending) return
    readTimer = true
    queueMicrotask(() => {
      readTimer = null
      const task = pending
      if (!task) return
      pending = null
      readViewport(task)
    })
  }

  async function readViewport({ id, key, name, a, b, active, local, resolve }) {
    reading = true
    try {
      const groups = await Promise.all(
        active.map(async (track, i) => {
          if (local[i]) return local[i]
          if (track.annotation) {
            const result = await lia.trackRegion(track.id, {
              mode: 'overview',
              sequence: name,
              start: a,
              end: b,
            })
            return {
              id: track.id,
              name: track.name,
              source: track.name,
              kind: 'overview',
              binStart: a,
              binEnd: b,
              ...result,
            }
          }
          let data = { rows: [], total: 0, bins: [] }
          if (b > track.offset) {
            const start = Math.max(0, a - track.offset),
              end = b - track.offset
            const result = await lia.trackRegion(track.id, { sequence: name, start, end })
            data = {
              ...result,
              rows: track.offset
                ? result.rows.map((row) => ({
                    ...row,
                    start: row.start + track.offset,
                    end: row.end + track.offset,
                  }))
                : result.rows,
              binStart: start + track.offset,
              binEnd: end + track.offset,
            }
          }
          return { ...track, ...data }
        })
      )
      if (id !== generation) return
      viewCache.set(key, groups)
      while (viewCache.size > 8) viewCache.delete(viewCache.keys().next().value)
      overview = groups
      renderTracks(true)
      scheduleWarm()
    } catch (error) {
      if (id === generation) {
        lastTrackStatus = null
        assign('genome-track-status', translateMessage(error.message))
      }
    } finally {
      reading = false
      resolve()
      scheduleRead()
    }
  }
  function draw() {
    if (!sequence || layoutWidth < 80) return
    const w = layoutWidth,
      h = layoutHeight,
      dpr = Math.min(2, devicePixelRatio || 1, 16000 / h)
    const pixelsWide = Math.round(w * dpr),
      pixelsHigh = Math.round(h * dpr)
    if (canvas.width !== pixelsWide) canvas.width = pixelsWide
    if (canvas.height !== pixelsHigh) canvas.height = pixelsHigh
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0)
    hits = []
    paint(ctx, w, h)
  }
  function paint(ctx, w, h) {
    ctx.fillStyle = ctx.isVector ? '#fff' : '#fffdfa'
    ctx.fillRect(0, 0, w, h)
    ctx.font = '12px sans-serif'
    ctx.fillStyle = '#56483b'
    const left = Math.min(154, w * 0.29),
      right = w - 17
    const scale = (right - left) / (end - start)
    const X = (pos) => Math.max(left, Math.min(right, left + (pos - start) * scale))
    const steps = Math.min(4, end - start - 1)
    for (let i = 0; i <= steps; i++) {
      const base = start + (steps ? Math.round(((end - start - 1) * i) / steps) : 0)
      const x = X(base + 0.5)
      ctx.fillStyle = '#e8dfd3'
      ctx.fillRect(x, 27, 1, h - 35)
      ctx.fillStyle = '#645649'
      ctx.textAlign = i === steps && steps ? 'right' : i === 0 && steps ? 'left' : 'center'
      ctx.fillText(number(base + 1), x, 20)
    }
    ctx.fillStyle = '#ded7cc'
    ctx.fillRect(left, 37, right - left, 5)
    ctx.textAlign = 'left'
    ctx.fillStyle = '#4d4034'
    ctx.fillText(translate('assembly.referenceSequence'), 7, 43, left - 12)
    let y = 37
    layers.forEach((layer) => {
      y += layer.name ? 28 : 16
      ctx.fillStyle = ctx.isVector ? '#f6f6f6' : '#fbf4ea'
      ctx.fillRect(left, y - (layer.name ? 8 : 4), right - left, layer.name ? 20 : 15)
      ctx.fillStyle = '#4d4034'
      ctx.fillText(layerName(layer), 7, y + 5, left - 12)
      ctx.fillStyle = trackColor(layer.kind === 'overview' ? 'gene' : layer.kind)
      if (layer.bins.length) {
        const values = layer.bins.map((pair) => pair[0] + pair[1])
        const maximum = Math.max(1, ...values)
        const origin = X(layer.binStart),
          span = X(layer.binEnd) - origin
        for (const [i, count] of values.entries()) {
          if (!count) continue
          const bar = (16 * Math.log1p(count)) / Math.log1p(maximum)
          ctx.fillRect(
            origin + (span * i) / values.length,
            y + 8 - bar,
            Math.max(0.6, span / values.length),
            bar
          )
        }
      } else
        for (const row of layer.rows) {
          const x = X(row.start),
            width = Math.max(1.5, X(row.end) - x)
          if (layer.kind === 'overview') ctx.fillStyle = trackColor(displayKind(row))
          else if (selected || hovered) ctx.fillStyle = trackColor(layer.kind)
          ctx.fillRect(x, y, width, 8)
          if (layer.kind === 'overview' && width >= 20 && ['+', '-'].includes(row.strand)) {
            const tip = row.strand === '-' ? x + 2 : x + width - 2,
              back = row.strand === '-' ? tip + 4 : tip - 4
            ctx.beginPath()
            ctx.moveTo(back, y + 1)
            ctx.lineTo(tip, y + 4)
            ctx.lineTo(back, y + 7)
            ctx.strokeStyle = '#fffdfa'
            ctx.stroke()
          }
          if (
            (selected?.row.id === row.id && selected?.layer.id === layer.id) ||
            (!ctx.isVector && hovered?.row === row && hovered.layer === layer)
          ) {
            ctx.strokeStyle = '#392c23'
            ctx.strokeRect(x - 0.5, y - 0.5, width + 1, 9)
          }
          if (layer.kind === 'overview' && width > 39 && row.target) {
            ctx.fillStyle = '#4d4034'
            ctx.fillText(row.info?.gene || row.target, x, y - 3, width)
          }
          if (!ctx.isVector) hits.push({ x, y, width, row, layer })
        }
    })
  }
  const legendItems = () => Array.from($('genome-track-legend').children)
  function frame(legend) {
    const width = Math.ceil(layoutWidth)
    const columns = Math.max(1, Math.floor(width / 155))
    const lines = legend ? Math.ceil(legendItems().length / columns) : 0
    return { width, height: layoutHeight + 32 + lines * 24, columns }
  }
  function figure(style) {
    if (!sequence || reading || loading || pending || layoutWidth < 80)
      throw new Error(translate('assembly.readingRegionTracks'))
    const { width, height, columns } = frame(style.legend)
    const surface = new window.VectorSurface(width, height, style)
    surface.fillStyle = '#fff'
    surface.fillRect(0, 0, width, height)
    surface.fillStyle = '#292725'
    surface.fillText(sequence.name + '  ' + number(start + 1) + '–' + number(end) + ' bp', 8, 22, width - 16)
    surface.save()
    surface.translate(0, 32)
    paint(surface, width, layoutHeight)
    surface.restore()
    if (style.legend) legendItems().forEach((item, i) => {
      const x = 8 + (i % columns) * 155
      const y = layoutHeight + 47 + Math.floor(i / columns) * 24
      surface.fillStyle = trackColor(item.dataset.kind)
      surface.fillRect(x, y - 7, 12, 7)
      surface.fillStyle = '#292725'
      const label = item.querySelector('.i18n-text') || item
      surface.fillText(label.textContent, x + 17, y, 129)
    })
    return { svg: surface.svg(), width, height }
  }
  $('genome-export').onclick = () => beginExport({ kind: 'assembly', frame, figure })
  async function attach(file) {
    if (!stats) throw new Error(translate('assembly.openAnAssemblyFirst'))
    const prior = stats
    const index = file.index || (await lia.indexTrack({ file: file.path }))
    if (stats !== prior) return
    const names = new Set(stats.records.map((row) => row.name))
    if (!index.sequences.some((record) => names.has(record.name)))
      throw new Error(translate('assembly.theAnnotationSequenceNamesDoNotMatch'))
    const offset = !index.features && file.region?.rebase ? file.region.start - 1 : 0
    if (!tracks.some((track) => track.id === index.id && track.offset === offset)) {
      tracks.push({
        id: index.id,
        name: file.name,
        kind: 'bed',
        annotation: Boolean(index.features),
        offset,
        counts: new Map(index.sequences.map((s) => [s.name, s.count])),
      })
    }
    await fetch()
  }
  act('genome-open', () => open())
  act('genome-utilities', () => openFastaTool(stats))
  act('genome-add-gff', () => convertGff({ assembly: stats.file.name }))
  act('genome-add-bed', async () => {
    const file = await lia.chooseFile('bed')
    if (file) await attach(file)
  })
  act('genome-n-toggle', () => {
    shownN = !shownN
    $('genome-n-toggle').setAttribute('aria-pressed', String(shownN))
    return fetch()
  })
  $('genome-sequence').onchange = (event) => {
    const row = stats.records.find((value) => value.name === event.target.value)
    region(row.name, 0, row.length)
  }
  function submitPosition() {
    try {
      const raw = $('genome-position').value.trim(),
        match = /^(.+):([\d,]+)[-–]([\d,]+)$/.exec(raw)
      if (match)
        region(
          match[1],
          Number(match[2].replaceAll(',', '')) - 1,
          Number(match[3].replaceAll(',', ''))
        )
      else {
        const row = stats.records.find((value) => value.name === raw)
        if (!row) throw new Error(translate('assembly.enterASequenceNameOrSequenceStart'))
        region(row.name, 0, row.length)
      }
    } catch (error) {
      message(error.message)
    }
  }
  $('genome-position-form').onsubmit = (event) => {
    event.preventDefault()
    submitPosition()
  }
  $('genome-position').onkeydown = (event) => {
    if (event.key !== 'Enter' || event.isComposing || event.keyCode === 229) return
    event.preventDefault()
    submitPosition()
  }
  $('genome-overview').onchange = (event) =>
    shift(1, (Number(event.target.value) - start) / (end - start))
  act('genome-full', () => region(sequence.name, 0, sequence.length))
  act('genome-left', () => shift(1, 0))
  act('genome-right', () => shift(1, 1))
  act('genome-out', () => shift(2, 0.5))
  act('genome-in', () => shift(0.5, 0.5))
  act('genome-read-bases', async () => {
    const id = generation
    basesLabel = 'assembly.readingFasta'
    assign('genome-bases', translate(basesLabel))
    const text = await lia.fastaWindow(stats.file.id, { name: sequence.name, start, end })
    if (id === generation) {
      basesLabel = null
      assign('genome-bases', text.match(/.{1,80}/g).join('\n'))
    }
  })
  function hitAt(event) {
    const rect = canvas.getBoundingClientRect(),
      x = event.clientX - rect.left,
      y = event.clientY - rect.top
    return hits.reduce(
      (nearest, item) =>
        x >= item.x - 2 &&
        x <= item.x + item.width + 2 &&
        y >= item.y - 5 &&
        y <= item.y + 12 &&
        (!nearest || item.width < nearest.width)
          ? item
          : nearest,
      null
    )
  }
  function hideTooltip() {
    clearTimeout(hoverTimer)
    if (!tooltip.hidden) tooltip.hidden = true
    hovered = null
    if (canvas.style.cursor) canvas.style.cursor = ''
  }
  function closeSelection() {
    selected = null
    hideTooltip()
  }
  function showTooltip(hit, x) {
    clearTimeout(hoverTimer)
    if (hovered?.row === hit.row && hovered.layer === hit.layer && !tooltip.hidden) return
    hovered = hit
    const { layer, row } = hit,
      info = row.info || {},
      ancestor = layer.parent?.info || {}
    const locus = sequence.name + ':' + (row.start + 1) + '-' + row.end
    assign('genome-tooltip-title', info.gene || row.target || layerName(layer))
    assign('genome-copy-status', '')
    const fields = [
      [translate('assembly.type'), layer.source ? row.relation : layerName(layer)],
      [translate('assembly.geneName'), info.gene || ancestor.gene],
      [translate('assembly.accession'), info.accession],
      [
        translate('assembly.transcriptId'),
        info.transcript !== info.accession ? info.transcript : null,
      ],
      [translate('assembly.proteinId'), info.protein !== info.accession ? info.protein : null],
      ['GeneID', info.geneId || ancestor.geneId],
      [translate('assembly.featureId'), info.id],
      [translate('ui.coordinates'), locus],
      [
        translate('assembly.strand'),
        row.strand === '+'
          ? translate('assembly.forward')
          : row.strand === '-'
            ? translate('assembly.reverse')
            : '',
      ],
      [translate('assembly.biotype'), info.biotype || ancestor.biotype],
      [translate('assembly.product'), info.product],
      [translate('assembly.databaseCrossReference'), info.cross?.join(', ')],
      [translate('assembly.annotationFile'), layer.source],
    ]
    $('genome-tooltip-fields').replaceChildren(
      ...fields
        .filter(([, value]) => value)
        .flatMap(([label, value]) => {
          const term = document.createElement('dt'),
            data = document.createElement('dd'),
            text = document.createElement('span'),
            button = document.createElement('button')
          setText(term, label)
          setText(text, value)
          button.type = 'button'
          button.className = 'genome-copy'
          setText(button, '⧉')
          button.title = translate('assembly.copy', label)
          button.setAttribute('aria-label', button.title)
          button.onclick = async () => {
            try {
              await navigator.clipboard.writeText(value)
              setText(button, '✓')
              assign('genome-copy-status', translate('assembly.copied', label))
            } catch (error) {
              message(error.message)
            }
          }
          data.append(text, button)
          return [term, data]
        })
    )
    tooltip.hidden = false
    const rect = canvas.getBoundingClientRect(),
      y = rect.top + hit.y
    const anchor = x ?? rect.left + hit.x
    const side =
      anchor + tooltip.offsetWidth + 22 <= innerWidth
        ? anchor + 14
        : anchor - tooltip.offsetWidth - 14
    tooltip.style.left = Math.max(8, side) + 'px'
    tooltip.style.top =
      Math.max(
        8,
        y + tooltip.offsetHeight + 22 <= innerHeight ? y + 15 : y - tooltip.offsetHeight - 8
      ) + 'px'
    requestDraw()
  }
  function deferHide() {
    clearTimeout(hoverTimer)
    hoverTimer = setTimeout(() => {
      if (!tooltip.contains(document.activeElement)) {
        hideTooltip()
        requestDraw()
      }
    }, 220)
  }
  async function select(hit) {
    if (hit.layer.kind !== 'overview') return
    hideTooltip()
    if (selected?.row.id === hit.row.id && selected?.layer.id === hit.layer.id) {
      closeSelection()
      renderTracks()
      return
    }
    const selection = { row: hit.row, layer: hit.layer }
    selected = selection
    renderTracks()
    try {
      const result = await lia.trackFamily(hit.layer.id, hit.row.id)
      if (selected === selection) {
        Object.assign(selection, result)
        renderTracks()
      }
    } catch (error) {
      if (selected === selection) {
        closeSelection()
        renderTracks()
        message(error.message)
      }
    }
  }
  act('genome-close-gene', () => {
    closeSelection()
    renderTracks()
    canvas.focus()
  })
  canvas.onpointermove = (event) => {
    const hit = hitAt(event)
    if (!hit) {
      if (hovered) deferHide()
      return
    }
    canvas.style.cursor = hit.layer.kind === 'overview' ? 'pointer' : 'default'
    showTooltip(hit, event.clientX)
  }
  canvas.onpointerleave = deferHide
  tooltip.onpointerenter = () => clearTimeout(hoverTimer)
  tooltip.onpointerleave = deferHide
  tooltip.onfocusout = deferHide
  canvas.onclick = (event) => {
    const hit = hitAt(event)
    if (hit) select(hit)
  }
  const escape = (event) => {
    if (event.key === 'Escape') {
      hideTooltip()
      requestDraw()
      canvas.focus()
    }
  }
  tooltip.onkeydown = escape
  canvas.onkeydown = (event) => {
    if (event.key === 'Escape') {
      escape(event)
      return
    }
    if (event.key === 'ArrowDown' || event.key === 'ArrowUp') {
      event.preventDefault()
      if (!hits.length) return
      focusIndex = (focusIndex + (event.key === 'ArrowDown' ? 1 : -1) + hits.length) % hits.length
      showTooltip(hits[focusIndex])
      return
    }
    if (event.key === 'Enter' && hovered) {
      event.preventDefault()
      select(hovered)
      return
    }
    const parameters = { ArrowLeft: [1, 0], ArrowRight: [1, 1], '+': [0.5, 0.5], '-': [2, 0.5] }[
      event.key
    ]
    if (parameters) {
      event.preventDefault()
      shift(...parameters)
    }
  }
  new ResizeObserver((entries) => {
    layoutWidth = entries[0].contentRect.width
    requestDraw()
  }).observe(canvas)
  function refreshLanguage() {
    if (statusLabel) assign('genome-status', translate(statusLabel))
    if (!stats) return
    assign(
      'genome-file-label',
      translate('comparison.sequences', stats.file.name, number(stats.records.length))
    )
    if (basesLabel) assign('genome-bases', translate(basesLabel))
    hideTooltip()
    renderTracks()
  }
  return { open, loadData, attach, refreshLanguage }
}

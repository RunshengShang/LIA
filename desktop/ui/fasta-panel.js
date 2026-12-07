window.createLiaFastaPanel = ({ message, openPanel, openGenome, useFile }) => {
  const { getLanguage, translate, translateMessage, setText } = window.liaLocale
  const $ = (id) => document.getElementById(id)
  const number = (value) => value.toLocaleString(getLanguage())
  const percent = (value) => (value == null ? '—' : (value * 100).toFixed(2) + '%')
  let current,
    stats,
    output,
    busy = false
  let transformRevision = 0
  function clearOutput() {
    transformRevision += 1
    output = null
    $('fasta-output').hidden = true
  }
  const fill = (id, value) => {
    setText($(id), value)
  }
  function node(tag, value) {
    const item = document.createElement(tag)
    if (value != null) item.textContent = String(value)
    return item
  }
  function button(label, work) {
    const item = node('button', label)
    item.type = 'button'
    item.className = 'text-button'
    item.onclick = () =>
      Promise.resolve()
        .then(work)
        .catch((error) => message(error.message))
    return item
  }
  function action(id, work) {
    $(id).onclick = () =>
      Promise.resolve()
        .then(work)
        .catch((error) => message(error.message))
  }
  function table(columns, rows, target) {
    const table = node('table'),
      head = node('thead'),
      body = node('tbody'),
      header = node('tr')
    header.append(
      ...columns.map((label) => {
        const cell = node('th', label)
        cell.scope = 'col'
        return cell
      })
    )
    head.append(header)
    for (const cells of rows) {
      const row = node('tr')
      for (const value of cells) {
        const cell = node('td')
        if (value instanceof HTMLElement) cell.append(value)
        else cell.textContent = String(value)
        row.append(cell)
      }
      body.append(row)
    }
    table.append(head, body)
    $(target).replaceChildren(table)
  }
  function renderRows() {
    const filter = $('fasta-filter').value.toLowerCase()
    const records =
      stats?.records.filter((record) => record.name.toLowerCase().includes(filter)) || []
    table(
      [
        translate('ui.sequence'),
        translate('fasta.lengthBp'),
        'GC',
        'A',
        'C',
        'G',
        'T',
        'U',
        'N',
        translate('fasta.other'),
        '',
      ],
      records
        .slice(0, 200)
        .map((record) => [
          record.name,
          number(record.length),
          percent(record.gc),
          ...['A', 'C', 'G', 'T', 'U', 'N', 'other'].map((key) => number(record.counts[key])),
          button(translate('fasta.location'), () =>
            openGenome(stats, { name: record.name, start: 0, end: record.length })
          ),
        ]),
      'fasta-records'
    )
    if (records.length > 200)
      $('fasta-records').append(
        node('p', translate('fasta.showingTheFirst200RecordsFilterSequences'))
      )
  }
  function render() {
    $('fasta-details').hidden = !stats
    $('fasta-empty').hidden = Boolean(stats || busy)
    $('fasta-output').hidden = !output
    if (output)
      fill(
        'fasta-output-label',
        translate('fasta.recordsBp', output.name, number(output.records), number(output.bases))
      )
    if (!stats) return
    const { totals, examples } = stats
    $('fasta-summary').replaceChildren(
      ...[
        [translate('fasta.records'), number(stats.records.length)],
        [translate('fasta.totalLength'), number(totals.length) + ' bp'],
        ['GC', percent(totals.gc)],
        [translate('fasta.nBases'), number(totals.counts.N)],
      ].map(([label, value]) => {
        const card = node('div')
        card.append(node('small', label), node('b', value))
        return card
      })
    )
    $('fasta-export-n').disabled = !totals.gaps
    fill(
      'fasta-gap-summary',
      totals.gaps
        ? translate(
            'fasta.nRunsBases',
            number(totals.gaps),
            number(totals.counts.N),
            totals.gaps > examples.length
              ? translate('fasta.showingTheFirstRuns', examples.length)
              : ''
          )
        : translate('fasta.noNBasesFound')
    )
    $('fasta-gaps').hidden = !totals.gaps
    table(
      [
        translate('ui.sequence'),
        translate('ui.start1Based'),
        translate('ui.endInclusive'),
        translate('fasta.lengthBp'),
        '',
      ],
      examples.map((gap) => [
        gap.name,
        number(gap.start + 1),
        number(gap.end),
        number(gap.end - gap.start),
        button(translate('fasta.goToNRun'), () => openGenome(stats, { ...gap, focus: true })),
      ]),
      'fasta-gaps'
    )
    renderRows()
    const prior = $('fasta-extract-name').value
    $('fasta-extract-name').replaceChildren(
      ...stats.records.map((record) => new Option(record.name, record.name))
    )
    if (stats.records.some((record) => record.name === prior)) $('fasta-extract-name').value = prior
  }
  async function work(id, label, fn) {
    if (busy) return
    busy = true
    const restore = window.liaMotion.busyButton($(id), label)
    $('fasta-open').disabled = $('fasta-transform').disabled = true
    $('fasta-stop').hidden = false
    try {
      return await fn()
    } catch (error) {
      const text = error.message.replace(/^Error invoking remote method '[^']+': Error: /, '')
      setStatus(/aborted|取消/i.test(text) ? 'fasta.operationStopped' : text)
      if (!/aborted|取消/i.test(text)) throw error
    } finally {
      restore()
      busy = false
      $('fasta-open').disabled = $('fasta-transform').disabled = false
      $('fasta-stop').hidden = true
    }
  }
  async function openInput(input, known) {
    openPanel()
    if (known) {
      current = known.file
      stats = known
      output = null
      fill('fasta-file-label', current.name)
      setStatus('fasta.statisticsComplete')
      render()
      return
    }
    return work('fasta-open', 'assembly.reading', async () => {
      const selected = await lia.fastaPick(input)
      if (!selected) return
      current = selected
      stats = null
      output = null
      fill('fasta-file-label', current.name)
      setStatus('fasta.scanningSequencesAndNRuns')
      render()
      stats = await lia.fastaStats(current.id)
      setStatus('fasta.statisticsComplete')
      render()
    })
  }
  action('fasta-open', () => openInput())
  action('fasta-empty-open', () => openInput())
  action('fasta-stop', () => {
    if (current) return lia.fastaCancel(current.id)
  })
  action('fasta-export-stats', () => lia.fastaExport(current.id, 'stats'))
  action('fasta-export-n', () => lia.fastaExport(current.id, 'n'))
  action('fasta-to-genome', () => openGenome(stats))
  $('fasta-filter').oninput = renderRows
  $('fasta-operation').onchange = () => {
    clearOutput()
    const value = $('fasta-operation').value
    $('fasta-extract').hidden = value !== 'extract'
    $('fasta-alphabet-field').hidden = !['complement', 'revcomp'].includes(value)
  }
  for (const id of ['fasta-alphabet', 'fasta-extract-name']) $(id).onchange = clearOutput
  for (const id of ['fasta-extract-start', 'fasta-extract-end']) $(id).oninput = clearOutput
  action('fasta-transform', () =>
    work('fasta-transform', 'fasta.converting', async () => {
      const operation = $('fasta-operation').value
      const name = $('fasta-extract-name').value
      const sequence = stats.records.find((record) => record.name === name)
      const parse = (id) =>
        Number(
          $(id)
            .value.trim()
            .replace(/[,，\s]/g, '')
        )
      const start = parse('fasta-extract-start') - 1
      const end = $('fasta-extract-end').value.trim()
        ? parse('fasta-extract-end')
        : sequence?.length
      const revision = transformRevision
      const result = await lia.fastaTransform(current.id, {
        operation,
        alphabet: $('fasta-alphabet').value,
        name,
        start,
        end,
      })
      if (!result || revision !== transformRevision) return
      output = result
      setStatus('fasta.statisticsComplete')
      render()
      window.liaMotion.confirm($('fasta-output'))
    })
  )
  action('fasta-use-query', () => output && useFile('query', output))
  action('fasta-use-target', () => output && useFile('target', output))
  action('fasta-open-output', async () => {
    if (!output) return
    const file = await lia.fastaPick({ path: output.path })
    await openGenome(await lia.fastaStats(file.id))
  })
  let status = null
  function setStatus(value) {
    status = value
    fill('fasta-status', translateMessage(status))
  }
  function refreshLanguage() {
    if (status !== null) setStatus(status)
    render()
  }
  return { openInput, refreshLanguage }
}

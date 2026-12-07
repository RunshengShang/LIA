;(() => {
  // Index length is the farthest feature end for imported BED/GFF/GTF.
  // Only compare against known input lengths, not lower bounds inferred from alignments.
  function trackBoundsWarning(input, indexed, offset = 0) {
    if (!Number.isSafeInteger(offset) || offset < 0) return false
    const exact = new Map(
      input
        .filter(
          (s) =>
            (s.exact === 1 || s.exact === true) && Number.isSafeInteger(s.length) && s.length > 0
        )
        .map((s) => [s.name, s.length])
    )
    return indexed.some(
      (s) =>
        exact.has(s.name) &&
        s.count > 0 &&
        Number.isSafeInteger(s.length) &&
        s.length > exact.get(s.name) - offset
    )
  }
  function lowerBound(count, before) {
    let a = 0,
      b = count
    while (a < b) {
      const m = (a + b) >>> 1
      if (before(m)) a = m + 1
      else b = m
    }
    return a
  }
  // The preview contains every BED interval for this sequence. Sorted start/end
  // endpoints give an exact density count without walking every visible row.
  function makeBedViewport(rows) {
    let reverseCount = 0
    for (const row of rows) if (row.strand === '-') reverseCount++
    const lanes = [rows.length - reverseCount, reverseCount].map((n) => ({
      starts: new Uint32Array(n),
      ends: new Uint32Array(n),
    }))
    const at = [0, 0],
      maxEnd = new Uint32Array(rows.length)
    let max = 0
    for (const [i, row] of rows.entries()) {
      const strand = row.strand === '-' ? 1 : 0,
        k = at[strand]++
      lanes[strand].starts[k] = row.start
      lanes[strand].ends[k] = row.end
      maxEnd[i] = max = Math.max(max, row.end)
    }
    for (const lane of lanes) lane.ends.sort()
    return { rows, lanes, maxEnd }
  }
  function readBedViewport(view, start, end) {
    const { rows, lanes, maxEnd } = view
    const limit = lowerBound(rows.length, (i) => rows[i].start < end)
    const total =
      limit -
      lanes.reduce(
        (sum, lane) => sum + lowerBound(lane.ends.length, (i) => lane.ends[i] <= start),
        0
      )
    if (total <= 2200) {
      const begin = lowerBound(limit, (i) => maxEnd[i] <= start)
      // Many long nested intervals could make this walk expensive. Leave that
      // case to the interval index; do not hide any real overlaps.
      if (limit - begin > 10000) return null
      const visible = []
      for (let i = begin; i < limit; i++) if (rows[i].end > start) visible.push(rows[i])
      return { rows: visible, total, bins: [] }
    }
    const step = (end - start) / 200
    const bins = Array.from({ length: 200 }, (_, bin) =>
      lanes.map(({ starts, ends }) => {
        const firstAfter = lowerBound(
          starts.length,
          (i) => starts[i] < end && Math.floor((starts[i] - start) / step) <= bin
        )
        const complete = lowerBound(ends.length, (i) => Math.ceil((ends[i] - start) / step) <= bin)
        return Math.max(0, firstAfter - complete)
      })
    )
    return { rows: [], total, bins }
  }
  const api = { trackBoundsWarning, makeBedViewport, readBedViewport }
  if (typeof module === 'object') module.exports = api
  else window.liaTrackBounds = api
})()

;(() => {
  // Preserve all scored values. Separate runs at unscorable windows or a missing sample.
  function identityGeometry(points, step) {
    const scored = (p) =>
      p &&
      Number.isFinite(p.at) &&
      Number.isFinite(p.identity) &&
      p.identity >= 0 &&
      p.identity <= 1
    const runs = []
    let run = []
    const close = () => {
      if (run.length) runs.push(run)
      run = []
    }
    for (const p of points) {
      if (!scored(p)) {
        close()
        continue
      }
      const distance = p.at - run.at(-1)?.at
      if (
        run.length &&
        (!Number.isFinite(step) || step <= 0 || distance <= 0 || distance > step * 1.01)
      )
        close()
      run.push(p)
    }
    close()
    // A one-window run gets a short cap, not a full-window estimate or a connection
    // to the next measurable interval. Never draw beyond the viewport.
    return runs.map((r) =>
      r.length !== 1
        ? r
        : [
            { ...r[0], at: r[0].at - (step > 0 ? step * 0.3 : 0) },
            { ...r[0], at: r[0].at + (step > 0 ? step * 0.3 : 0) },
          ]
    )
  }

  // Clip the display fill at exact linear threshold crossings and annotation boundaries.
  // A polygon is kept continuous only within the same run and annotation class.
  function identityPeakAreas(runs, bands, threshold) {
    const result = []
    let j = 0
    for (const run of runs) {
      let area = null
      for (let i = 1; i < run.length; i++) {
        const a = run[i - 1],
          b = run[i]
        if (b.at <= a.at || Math.max(a.identity, b.identity) <= threshold) {
          area = null
          continue
        }
        const slope = (b.identity - a.identity) / (b.at - a.at)
        const cross = slope ? a.at + (threshold - a.identity) / slope : a.at
        const lo = a.identity < threshold ? cross : a.at,
          hi = b.identity < threshold ? cross : b.at
        if (a.identity < threshold) area = null
        while (bands[j]?.end <= lo) j++
        for (let k = j; k < bands.length && bands[k].start < hi; k++) {
          const band = bands[k],
            left = Math.max(band.start, lo),
            right = Math.min(band.end, hi)
          if (right <= left) continue
          const v0 = Math.max(threshold, a.identity + slope * (left - a.at)),
            v1 = Math.max(threshold, a.identity + slope * (right - a.at))
          if (!area || area.kind !== band.kind || Math.abs(area.points.at(-1)[0] - left) > 1e-7) {
            area = { kind: band.kind, points: [[left, v0]] }
            result.push(area)
          }
          area.points.push([right, v1])
        }
        if (b.identity < threshold) area = null
      }
    }
    return result
  }
  const exported = { identityGeometry, identityPeakAreas }
  if (typeof module === 'object') module.exports = exported
  if (typeof window === 'object') window.liaIdentityGeometry = exported
})()

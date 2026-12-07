'use strict'
const { test } = require('node:test')
const a = require('node:assert/strict')
const { identityGeometry: G, identityPeakAreas: A } = require('../ui/identity-geometry.js')
const s = (v) => v.map((identity, i) => ({ at: i * 10, identity }))
test('a sparse view retains every continuous peak, leaving genuine gaps blank', () => {
  const r = G(s([0.96, null, 0.91, 0.89, null, 0.62, 0.97]), 10)
  a.deepEqual(
    r.map((x) => x.map((p) => [p.at, p.identity])),
    [
      [
        [-3, 0.96],
        [3, 0.96],
      ],
      [
        [20, 0.91],
        [30, 0.89],
      ],
      [
        [50, 0.62],
        [60, 0.97],
      ],
    ]
  )
  const area = A(r, [{ start: 0, end: 60, kind: 'exon' }], 0.7)
  a.equal(area.length, 3)
  a.deepEqual(area[1].points, [
    [20, 0.91],
    [30, 0.89],
  ])
  a.ok(area[2].points[0][0] > 50 && area[2].points[0][0] < 60)
  a.equal(area[2].points[0][1], 0.7)
})
test('areas split by annotation and close at threshold with no per-edge seams', () => {
  const r = G(s([0.65, 0.8, 0.85, 0.9, 0.66]), 10)
  const area = A(
    r,
    [
      { start: 0, end: 15, kind: 'exon' },
      { start: 15, end: 50, kind: 'utr' },
    ],
    0.7
  )
  a.deepEqual(
    area.map((x) => x.kind),
    ['exon', 'utr']
  )
  a.ok(area[0].points[0][0] > 0)
  a.equal(area[0].points.at(-1)[0], 15)
  a.equal(area[1].points[0][0], 15)
  a.equal(area[1].points.at(-1)[1], 0.7)
  a.ok(area[1].points.length >= 4)
})
test('measured zero remains in its own run, never replacing missing data', () => {
  const r = G(s([null, 0, null, 0.9, null]), 10)
  a.deepEqual(
    r.map((x) => x.map((p) => [p.at, p.identity])),
    [
      [
        [7, 0],
        [13, 0],
      ],
      [
        [27, 0.9],
        [33, 0.9],
      ],
    ]
  )
  a.equal(
    G(
      [
        { at: 10, identity: 0.9 },
        { at: 30, identity: 0.91 },
      ],
      10
    ).length,
    2
  )
})

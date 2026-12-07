'use strict'
const { test } = require('node:test')
const a = require('node:assert/strict')
const { trackBoundsWarning } = require('../ui/track-bounds.js')
const seq = { name: 'Z', length: 141070, exact: 1 }
const last = { name: 'Z', count: 1, length: 141070 }
test('only warns when known input length is exceeded, including partial overlap', () => {
  a.equal(trackBoundsWarning([seq], [{ ...last, length: 1 }]), false)
  a.equal(trackBoundsWarning([seq], [last]), false)
  a.equal(trackBoundsWarning([seq], [{ ...last, length: 141071 }]), true)
  a.equal(trackBoundsWarning([seq], [{ ...last, length: 141075 }]), true)
  a.equal(trackBoundsWarning([{ ...seq, exact: 0 }], [{ ...last, length: 141071 }]), false)
  a.equal(trackBoundsWarning([seq], [{ ...last, name: 'not Z', length: 141071 }]), false)
})
test('honors region rebase offset without modifying the indexed extent', () => {
  const track = { ...last, length: 70 }
  a.equal(trackBoundsWarning([seq], [track], 141000), false)
  a.equal(trackBoundsWarning([seq], [track], 141001), true)
  a.equal(track.length, 70)
})

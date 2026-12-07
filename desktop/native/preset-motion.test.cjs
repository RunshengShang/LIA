'use strict'
const { test } = require('node:test')
const assert = require('node:assert/strict')
const vm = require('node:vm')
const fs = require('node:fs')
const path = require('node:path')
const source = fs.readFileSync(path.join(__dirname, '../ui/motion.js'), 'utf8')
function api(reduce) {
  const window = { liaLocale: {} }
  vm.runInNewContext(source, { window, matchMedia: () => ({ matches: reduce }) })
  return window.liaMotion
}
test('four detents track continuously and clamp outside rail', () => {
  const f = api(false).tierSample
  assert.equal(f(100, 300, 99).phase, 0)
  assert.equal(f(100, 300, 401).phase, 1)
  assert.equal(f(100, 300, 149).index, 0)
  assert.equal(f(100, 300, 151).index, 1)
  assert.equal(f(100, 300, 251).index, 2)
  assert.equal(f(100, 300, 351).index, 3)
  assert.equal(f(0, 0, 0), null)
  assert.equal(f(0, 10, NaN), null)
})
test('detent and submit feedback are localized to nodes and respect reduced motion', () => {
  const calls = [],
    old = { id: 'lia-tier-badge', cancel: () => calls.push('cancel') }
  function node(name) {
    return {
      getAnimations: () => [old],
      animate: (frames, opts) => {
        calls.push([name, frames.length, opts.duration])
        return {}
      },
    }
  }
  const badge = node('badge'),
    tick = node('tick'),
    ico = node('send')
  api(true).tierTick(badge, tick)
  api(true).taskSent({ querySelector: () => ico })
  assert.deepEqual(calls, ['cancel'])
  api(false).tierTick(badge, tick)
  api(false).taskSent({ querySelector: () => ico })
  assert.deepEqual(calls, [
    'cancel',
    'cancel',
    ['badge', 2, 135],
    ['tick', 3, 165],
    ['send', 4, 360],
  ])
})
test('a shared selection indicator updates geometry once and keeps focus on the actual choice', () => {
  const frames = [],
    observed = [],
    classes = new Set(),
    hidden = []
  const indicator = {
    style: {},
    classList: { add: (name) => classes.add(name) },
    setAttribute: (...args) => hidden.push(args),
  }
  let choice = { offsetWidth: 61, offsetHeight: 24, offsetLeft: 64, offsetTop: 0 }
  const list = {
    classList: { add: (name) => classes.add(name) },
    prepend: (node) => assert.equal(node, indicator),
    querySelector: (selector) => {
      assert.match(selector, /aria-pressed/)
      return choice
    },
  }
  const window = { liaLocale: {} }
  class ResizeObserver {
    constructor(fn) {
      this.fn = fn
    }
    observe(node) {
      observed.push([node, this.fn])
    }
  }
  vm.runInNewContext(source, {
    window,
    document: { createElement: () => indicator },
    ResizeObserver,
    requestAnimationFrame: (fn) => frames.push(fn),
  })
  const move = window.liaMotion.tabIndicator(list, 'tier-choice-indicator')
  assert.equal(indicator.className, 'tier-choice-indicator')
  assert.deepEqual(hidden, [['aria-hidden', 'true']])
  assert.equal(indicator.style.transform, 'translate(64px,0px)')
  assert.equal(frames.length, 1)
  assert.deepEqual([...classes], ['has-tab-indicator'])
  frames[0]()
  choice = { ...choice, offsetLeft: 128 }
  move()
  assert.equal(indicator.style.transform, 'translate(128px,0px)')
  assert.equal(frames.length, 1)
  choice = { offsetWidth: 0 }
  observed[0][1]()
  assert.equal(indicator.style.transform, 'translate(128px,0px)')
  assert.ok(classes.has('motion-ready'))
})

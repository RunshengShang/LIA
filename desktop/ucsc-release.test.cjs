'use strict'
const test = require('node:test')
const assert = require('node:assert/strict')
const { releaseForApp, checkRelease } = require('./ucsc-release.cjs')
const registry = require('./projection-registry.cjs')
test('a package without the official payload does not expose UCSC as runnable', async () => {
  await assert.rejects(releaseForApp(), /No tested|requires the tested/)
  const choices = await registry.available('/tmp/lia-unconfigured-test-projection-root', null)
  assert.ok(!choices.some((x) => x.id === 'ucsc-rbest' && x.ready))
  const spec = {
    operation: 'normalize',
    projection: 'one-to-one',
    projectionEngineId: 'ucsc-rbest',
    projectionParameters: {
      linearGap: 'medium',
      chainMinScore: 1000,
      netMinScore: 2000,
      netMinSpace: 1,
    },
  }
  await assert.rejects(registry.select(null, spec, null), /No tested|requires the tested/)
  await assert.rejects(
    registry.select(null, { ...spec, destination: 'server' }, null),
    /only run chaining jobs locally/
  )
})
test('third-party package cannot be accepted with missing digest pins or invalid method', async () => {
  const release = { platform: 'linux-x64', version: 'v479', methods: ['one-to-one'], hashes: {} }
  await assert.rejects(checkRelease('/tmp/not-used', release), /No tested/)
  await assert.rejects(
    checkRelease('/tmp/not-used', { ...release, methods: ['unknown'] }),
    /No tested/
  )
})

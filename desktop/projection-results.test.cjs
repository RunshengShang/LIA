'use strict'
const assert = require('node:assert/strict')
const test = require('node:test')
const path = require('node:path')
const { projectionResult, comparisonOutput, artifactPath } = require('./projection-results.cjs')
const output = path.resolve('results')
const kent = { output, operation: 'normalize', projectionEngineId: 'ucsc-rbest' }
test('loaded raw and LIA native output records preserve existing artifact and viewer contracts', () => {
  const raw = { output, operation: 'align' },
    native = { output, operation: 'normalize', projectionEngineId: 'lia-builtin' }
  assert.deepEqual(comparisonOutput(raw), { kind: 'raw', file: output })
  assert.equal(artifactPath(raw, 'pairs.tsv'), path.join(output, 'pairs.tsv'))
  assert.deepEqual(comparisonOutput(native), {
    kind: 'projection',
    file: path.join(output, 'primary-edges.tsv'),
    report: path.join(output, 'projection.json'),
  })
  assert.throws(() => artifactPath(native, 'best.chain'))
})
test('a Kent chain opens as a gapped external format without fabricated LIA projection stats', () => {
  const full = { ...kent, projectionResultState: 'complete' }
  assert.deepEqual(comparisonOutput(full), {
    kind: 'external',
    file: path.join(output, 'best.chain'),
  })
  assert.equal(artifactPath(full, 'best.net'), path.join(output, 'best.net'))
  assert.equal(artifactPath(full, 'target.chrom.sizes'), path.join(output, 'target.chrom.sizes'))
  assert.throws(() => artifactPath(full, 'primary.maf'))
  assert.throws(() => artifactPath(full, 'primary-edges.tsv'))
  assert.throws(() => artifactPath(full, '../../unsafe.txt'))
})
test('unpopulated Kent tasks retain status and lengths without a pretend chain', () => {
  for (const state of ['no_alignments', 'no_chains', undefined]) {
    const job = { ...kent, projectionResultState: state }
    assert.deepEqual(projectionResult(job).artifacts, [
      'ucsc-chain.json',
      'target.chrom.sizes',
      'query.chrom.sizes',
    ])
    assert.throws(() => comparisonOutput(job), /没有可加载/)
    assert.throws(() => artifactPath(job, 'best.chain'))
  }
})

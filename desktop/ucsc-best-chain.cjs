'use strict'
// Staged invocation of Kent tools, not a reimplementation of their scoring.
// In all inputs and published results, the UCSC target is LIA's query/horizontal side.
const path = require('node:path')
const fs = require('node:fs/promises')
const { createReadStream } = require('node:fs')
const { createInterface } = require('node:readline')
const { spawn } = require('node:child_process')
const TOOLS = [
  'axtChain',
  'chainSort',
  'chainPreNet',
  'chainNet',
  'netSyntenic',
  'netChainSubset',
  'chainStitchId',
  'chainSwap',
]
const METHODS = ['one-to-one', 'query-to-many', 'target-to-many']
const RANGES = {
  chainMinScore: [0, 2147483647],
  netMinScore: [0, 2147483647],
  netMinSpace: [1, 2147483647],
}
function validateParameters(value) {
  if (
    !value ||
    typeof value !== 'object' ||
    Array.isArray(value) ||
    Object.keys(value).sort().join(',') !== 'chainMinScore,linearGap,netMinScore,netMinSpace' ||
    !['medium', 'loose'].includes(value.linearGap)
  )
    throw new Error('UCSC best-chain needs a gap model and explicit chain/net thresholds.')
  for (const [k, [lo, hi]] of Object.entries(RANGES)) {
    if (!Number.isInteger(value[k]) || value[k] < lo || value[k] > hi)
      throw new Error('Invalid UCSC best-chain parameter: ' + k)
  }
  return { ...value }
}
function plan({
  method,
  parameters,
  converter,
  tools,
  query,
  target,
  raw,
  stage,
  discard = '/dev/null',
}) {
  const p = validateParameters(parameters)
  if (!METHODS.includes(method)) throw new Error('Invalid UCSC best-chain method.')
  if (
    ![converter, query, target, raw, stage, discard, ...TOOLS.map((k) => tools?.[k])].every(
      (x) => typeof x === 'string' && path.isAbsolute(x)
    )
  )
    throw new Error('UCSC best-chain requires explicit paths to all tools and inputs.')
  const f = (...parts) => path.join(stage, ...parts)
  const prep = f('prepared'),
    tSizes = f('prepared', 'target.chrom.sizes'),
    qSizes = f('prepared', 'query.chrom.sizes')
  const result = { steps: [], primary: f('best.chain'), net: f('best.net') }
  let seq = 0
  function run(tool, args, chainOutput = null) {
    result.steps.push({
      name: tool,
      exe: tool === 'prepare' ? converter : tools[tool],
      args,
      chainOutput,
    })
  }
  function swap(src, dst) {
    const tmp = f('step-' + ++seq + '.chain')
    run('chainSwap', [src, tmp], tmp)
    run('chainSort', [tmp, dst], dst)
  }
  function net(src, t, q, minScore, minSpace, out) {
    const n = ++seq,
      pre = f('prenet-' + n + '.chain'),
      uns = f('raw-net-' + n + '.net')
    run('chainPreNet', [src, t, q, pre], pre)
    run('chainNet', ['-minSpace=' + minSpace, '-minScore=' + minScore, pre, t, q, uns, discard])
    run('netSyntenic', [uns, out])
  }
  function subset(n, src, dst) {
    const rawSubset = f('subset-' + ++seq + '.chain')
    run('netChainSubset', ['-verbose=0', n, src, rawSubset], rawSubset)
    run('chainStitchId', [rawSubset, dst], dst)
  }
  run('prepare', [raw, query, target, prep])
  const all = f('all-unsorted.chain'),
    sorted = f('all.chain')
  run(
    'axtChain',
    [
      '-psl',
      '-faT',
      '-faQ',
      '-linearGap=' + p.linearGap,
      '-minScore=' + p.chainMinScore,
      f('prepared', 'alignments.psl'),
      query,
      target,
      all,
    ],
    all
  )
  run('chainSort', [all, sorted], sorted)
  if (method === 'query-to-many') {
    const s = f('target-side-sorted.chain'),
      n = f('target-side-best.net'),
      c = f('target-side-best.chain')
    swap(sorted, s)
    net(s, qSizes, tSizes, p.netMinScore, p.netMinSpace, n)
    subset(n, s, c)
    swap(c, result.primary)
    result.net = n
    result.netAxis = 'lia-target'
  } else if (method === 'target-to-many') {
    net(sorted, tSizes, qSizes, p.netMinScore, p.netMinSpace, result.net)
    subset(result.net, sorted, result.primary)
    result.netAxis = 'lia-query'
  } else {
    // doRecipBest.pl begins with target-best .over.chain, not all chains.
    const n = f('query-side-best.net'),
      c = f('query-side-best.chain'),
      reversed = f('query-direction.chain')
    net(sorted, tSizes, qSizes, p.netMinScore, p.netMinSpace, n)
    subset(n, sorted, c)
    swap(c, reversed)
    const reciprocalNet = f('reverse-reciprocal.net'),
      reciprocalChain = f('reverse-reciprocal.chain')
    net(reversed, qSizes, tSizes, 0, 1, reciprocalNet)
    subset(reciprocalNet, reversed, reciprocalChain)
    swap(reciprocalChain, result.primary)
    net(result.primary, tSizes, qSizes, 0, 1, result.net)
    result.netAxis = 'lia-query'
  }
  return result
}

function invoke({ exe, args }, stage, signal, logFd, linuxAffinity) {
  signal.throwIfAborted()
  return new Promise((resolve, reject) => {
    const env = Object.fromEntries(
      Object.entries(process.env).filter(([k]) => !/^(?:LD_|DYLD_)/i.test(k))
    )
    env.LC_ALL = 'C'
    env.TMPDIR = stage
    const command = linuxAffinity ? '/usr/bin/taskset' : exe
    const argv = linuxAffinity ? ['-c', linuxAffinity.join(','), exe, ...args] : args
    const child = spawn(command, argv, {
      cwd: stage,
      env,
      shell: false,
      stdio: ['ignore', logFd, logFd],
      signal,
    })
    child.once('error', reject)
    child.once('close', (code) => {
      if (signal.aborted) return reject(signal.reason || new Error('Canceled'))
      if (code !== 0)
        return reject(
          new Error('UCSC best-chain command failed: ' + path.basename(exe) + ' (' + code + ')')
        )
      resolve()
    })
  })
}
async function hasRecords(file, token) {
  const stream = createReadStream(file, { encoding: 'utf8' })
  const reader = createInterface({ input: stream, crlfDelay: Infinity })
  try {
    for await (const line of reader) if (line.trimStart().startsWith(token + ' ')) return true
    return false
  } finally {
    reader.close()
    stream.destroy()
  }
}
async function runWorkflow(config, { signal, logFd, linuxAffinity }) {
  // Tool paths are selected internally by a trusted runner/registry, not passed from renderer.
  const { stage, version, method, parameters } = config
  const pipeline = plan(config)
  if (typeof version !== 'string' || !version.trim() || version.length > 100)
    throw new Error('UCSC tool version is required.')
  async function regular(file) {
    const st = await fs.lstat(file)
    if (!st.isFile()) throw new Error('Expected regular UCSC file: ' + path.basename(file))
    return st
  }
  let state = 'complete',
    stoppedAfter = null
  for (const step of pipeline.steps) {
    await invoke(step, stage, signal, logFd, linuxAffinity)
    if (step.name === 'prepare') {
      const p = await regular(path.join(stage, 'prepared', 'alignments.psl'))
      if (p.size === 0) {
        state = 'no_alignments'
        stoppedAfter = step.name
        break
      }
    }
    if (step.chainOutput) {
      await regular(step.chainOutput)
      if (!(await hasRecords(step.chainOutput, 'chain'))) {
        state = 'no_chains'
        stoppedAfter = step.name
        break
      }
    }
  }
  signal.throwIfAborted()
  const sourceSet =
    state === 'complete'
      ? [
          [pipeline.primary, 'best.chain'],
          [pipeline.net, 'best.net'],
        ]
      : []
  for (const name of ['target.chrom.sizes', 'query.chrom.sizes'])
    sourceSet.push([path.join(stage, 'prepared', name), name])
  // Caller atomically publishes a staged result directory on success.
  const out = path.join(stage, 'deliver')
  await fs.mkdir(out)
  for (const [src, name] of sourceSet) {
    await regular(src)
    await fs.copyFile(src, path.join(out, name))
  }
  const metadata = {
    method: 'ucsc-best-chain',
    projection: method,
    kentVersion: version,
    parameters: validateParameters(parameters),
    projectionAxis: 'lia-query',
    netAxis: pipeline.netAxis,
    state,
    stoppedAfter,
    files: sourceSet.map((x) => x[1]),
  }
  await fs.writeFile(path.join(out, 'ucsc-chain.json'), JSON.stringify(metadata, null, 2) + '\n', {
    flag: 'wx',
  })
  return { out, metadata }
}
module.exports = { TOOLS, METHODS, validateParameters, plan, runWorkflow, hasRecords }

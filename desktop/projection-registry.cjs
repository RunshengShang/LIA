'use strict'
const fs = require('node:fs/promises')
const { constants, createReadStream } = require('node:fs')
const { createHash } = require('node:crypto')
const path = require('node:path')
const modes = Object.freeze(['one-to-one', 'query-to-many', 'target-to-many'])
const builtinId = 'lia-builtin'
const s93 = require('./downstream-s93.cjs')
const kentId = 'ucsc-rbest'
const { releaseForApp } = require('./ucsc-release.cjs')
const { validateParameters } = require('./ucsc-best-chain.cjs')
function kentMeta(kent) {
  return {
    id: kentId,
    name: 'UCSC best-chain',
    version: kent.version,
    kind: 'ucsc-kent',
    ready: true,
    parameterSchema: 'ucsc-chain-v1',
    methods: [...kent.methods],
    payload: { kent },
  }
}
const platform =
  process.platform === 'darwin' && ['x64', 'arm64'].includes(process.arch)
    ? `darwin-${process.arch}`
    : process.arch === 'x64' ? { linux: 'linux-x64', win32: 'windows-x64' }[process.platform] : null
const basename = platform === 'windows-x64' ? 'lia-project.exe' : 'lia-project'
const manifestName = 'lia-projection.json'
const runtime = path.join(__dirname, 'runtime')
const installDir = (parent) => path.join(parent, 'projection-engines')
const meta = (id, name, version, extra) => ({
  id,
  name,
  version,
  kind: 'lia-native',
  methods: [...modes],
  ...extra,
})
const builtinName = 'LIA Projection'
const builtinVersion = 'LIA1.0.0'
const idPattern = /^lia-proj-[a-f0-9]{32}$/
const maxExecutable = 128 * 1024 * 1024
const fix = '归一化模块不可用，请重新选择或导入原来的版本。'

async function regular(file, limit) {
  const stat = await fs.lstat(file)
  if (!stat.isFile() || stat.size < 1 || stat.size > limit)
    throw new Error('归一化模块包含无效文件。')
  return stat
}
async function readHeader(file, at, size) {
  const fd = await fs.open(file, 'r')
  try {
    const bytes = Buffer.alloc(size)
    if ((await fd.read(bytes, 0, size, at)).bytesRead !== size)
      throw new Error('归一化程序头无效。')
    return bytes
  } finally {
    await fd.close()
  }
}
async function verifyNative(file, kind) {
  const { size } = await regular(file, maxExecutable)
  if (kind === 'windows-x64') {
    const b = await readHeader(file, 0, 64),
      offset = b.readUInt32LE(60)
    if (b.toString('ascii', 0, 2) !== 'MZ' || offset < 64 || offset > size - 24)
      throw new Error('归一化程序不是 Windows x64 PE。')
    const pe = await readHeader(file, offset, 24)
    if (
      pe.readUInt32LE(0) !== 0x4550 ||
      pe.readUInt16LE(4) !== 0x8664 ||
      (pe.readUInt16LE(22) & 0x2000) !== 0
    )
      throw new Error('归一化程序不是可运行的 Windows x64 PE。')
  } else if (kind === 'linux-x64') {
    const elf = await readHeader(file, 0, 64)
    if (
      elf.toString('hex', 0, 4) !== '7f454c46' ||
      elf[4] !== 2 ||
      elf[5] !== 1 ||
      elf.readUInt16LE(18) !== 62 ||
      ![2, 3].includes(elf.readUInt16LE(16))
    )
      throw new Error('归一化程序不是 Linux x86-64 ELF。')
  } else if (kind === 'darwin-x64' || kind === 'darwin-arm64') {
    const header = await readHeader(file, 0, 32)
    const cpu = kind === 'darwin-arm64' ? 0x0100000c : 0x01000007
    if (header.readUInt32LE(0) !== 0xfeedfacf || header.readUInt32LE(4) !== cpu ||
        header.readUInt32LE(12) !== 2)
      throw new Error('归一化程序不是当前架构的 macOS 可执行文件。')
  } else throw new Error('当前平台不支持此独立归一化模块。')
  await fs.access(file, constants.X_OK)
}
async function inspect(dir) {
  const f = path.join(dir, manifestName)
  await regular(f, 16384)
  const m = JSON.parse(await fs.readFile(f, 'utf8'))
  if (
    !m ||
    Array.isArray(m) ||
    Object.keys(m).sort().join(',') !== 'abi,executable,name,platform,version' ||
    m.abi !== 1 ||
    m.platform !== platform ||
    !platform ||
    m.executable !== basename ||
    typeof m.name !== 'string' ||
    !m.name.trim() ||
    m.name.length > 48 ||
    /[\u0000-\u001f\u007f-\u009f]/u.test(m.name) ||
    typeof m.version !== 'string' ||
    !/^[a-z0-9][a-z0-9._+-]{0,39}$/i.test(m.version)
  )
    throw new Error('归一化模块需要当前平台、ABI 1 清单和有效的版本号。')
  const executable = path.join(dir, basename)
  await verifyNative(executable, platform)
  const fixed = { abi: 1, name: m.name.trim(), version: m.version, platform, executable: basename }
  const hash = createHash('sha256').update(JSON.stringify(fixed)).update('\0')
  for await (const chunk of createReadStream(executable)) hash.update(chunk)
  return {
    ...meta('lia-proj-' + hash.digest('hex').slice(0, 32), fixed.name, fixed.version),
    manifest: fixed,
    payload: { projectionExecutable: executable },
  }
}
async function builtin(linux) {
  const native = require('./linux-engine.cjs').projectionBinary
  try {
    await verifyNative(native, platform)
    return meta(builtinId, builtinName, builtinVersion, {
      payload: { projectionExecutable: native },
    })
  } catch (error) {
    if (error.code !== 'ENOENT') throw error
    if (!linux) throw new Error(fix)
    const legacy = await linux.inspect()
    return meta(builtinId, builtinName, builtinVersion, { payload: legacy.payload })
  }
}
function projectionId(spec) {
  const id = spec.projectionEngineId ?? builtinId
  if (id !== builtinId && id !== kentId && id !== s93.id && !idPattern.test(id))
    throw new Error('未知的归一化模块。')
  return id
}
async function select(root, spec, linux) {
  const id = projectionId(spec)
  let selected
  if (id === builtinId) selected = await builtin(linux)
  else if (id === s93.id) selected = await s93.inspect()
  else if (id === kentId) {
    if (spec.operation !== 'normalize' || spec.destination === 'server')
      throw new Error('UCSC best-chain is local normalization only.')
    validateParameters(spec.projectionParameters)
    selected = kentMeta(await releaseForApp())
  } else {
    if (!root) throw new Error(fix)
    try {
      selected = await inspect(path.join(root, id))
    } catch (error) {
      if (error.code === 'ENOENT') throw new Error(fix)
      throw error
    }
    if (selected.id !== id) throw new Error('归一化模块内容已变化，请重新导入原版本。')
  }
  if (
    spec.projectionEngineVersion !== undefined &&
    spec.projectionEngineVersion !== selected.version
  )
    throw new Error('归一化模块版本与原任务不符。')
  if (!selected.methods.includes(spec.projection)) throw new Error('无效的归一化方式')
  return selected
}
async function available(root, linux) {
  let first
  try {
    first = await builtin(linux)
  } catch (error) {
    first = meta(builtinId, builtinName, builtinVersion, { error: error.message })
  }
  const entries = await fs.readdir(root, { withFileTypes: true }).catch((error) => {
    if (error.code === 'ENOENT') return []
    throw error
  })
  const modules = await Promise.all(
    entries
      .filter((e) => e.isDirectory() && idPattern.test(e.name))
      .map(async (e) => {
        try {
          const value = await inspect(path.join(root, e.name))
          return value.id === e.name ? value : null
        } catch {
          return null
        }
      })
  )
  const kent = await releaseForApp().then(kentMeta, () => null)
  const modern = await s93
    .inspect()
    .catch((error) => ({
      id: s93.id,
      name: 'LIA Adaptive',
      version: s93.version,
      methods: [...modes],
      error: error.message,
    }))
  return [modern, first, ...modules.filter(Boolean), ...(kent ? [kent] : [])].map(
    ({ payload, manifest, ...data }) => data
  )
}
async function add(source, root) {
  const initial = await inspect(source)
  await fs.mkdir(root, { recursive: true })
  const stage = await fs.mkdtemp(path.join(root, 'staging-'))
  try {
    const bin = path.join(stage, basename)
    await fs.copyFile(initial.payload.projectionExecutable, bin, constants.COPYFILE_EXCL)
    if (platform !== 'windows-x64') await fs.chmod(bin, 0o700)
    await fs.writeFile(path.join(stage, manifestName), JSON.stringify(initial.manifest) + '\n', {
      flag: 'wx',
    })
    const verified = await inspect(stage)
    if (verified.id !== initial.id) throw new Error('导入时归一化模块文件已变化。')
    const destination = path.join(root, verified.id)
    try {
      await fs.rename(stage, destination)
    } catch (error) {
      if (!['EEXIST', 'EPERM', 'ENOTEMPTY'].includes(error.code)) throw error
      const present = await inspect(destination)
      if (present.id !== verified.id) throw new Error(fix)
    }
    return verified.id
  } finally {
    await fs.rm(stage, { recursive: true, force: true })
  }
}

module.exports = {
  add,
  available,
  select,
  projectionId,
  manifestName,
  basename,
  platform,
  builtinId,
  installDir,
  modes,
}

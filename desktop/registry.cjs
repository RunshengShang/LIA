const fs = require('node:fs/promises')
const { createReadStream } = require('node:fs')
const { createHash, randomUUID } = require('node:crypto')
const path = require('node:path')
const names = ['lite', 'medium', 'high', 'max', 'project']
const bundled = path.join(__dirname, 'runtime')
const current = require('./linux-engine.cjs')
const linux = ['linux', 'darwin'].includes(process.platform) ? current : null

async function inspect(dir) {
  const manifest = JSON.parse(await fs.readFile(path.join(dir, 'lia-engine.json'), 'utf8'))
  if (
    manifest.abi !== 1 ||
    manifest.platform !== 'windows-x64' ||
    typeof manifest.name !== 'string' ||
    !manifest.name.trim() ||
    manifest.name.length > 48
  )
    throw new Error('比对器版本清单不兼容。需要 Windows x64、ABI 1。')
  const payload = {}
  for (const name of names) {
    const file = manifest.kernels?.[name]
    // Legacy ABI 1 aligners may include projection; independently updated aligners need not.
    if (name === 'project' && file === undefined) continue
    if (typeof file !== 'string' || !/^[\w.-]+\.exe$/i.test(file))
      throw new Error('比对器清单缺少有效的 ' + name + ' 程序')
    const full = path.join(dir, file)
    const info = await fs.lstat(full).catch((error) => {
      if (error.code === 'ENOENT')
        throw new Error(
          '识别到 ' + manifest.name + '，请把编译好的 Windows 程序与版本清单放在一起。'
        )
      throw error
    })
    if (!info.isFile()) throw new Error('比对器程序必须是本地文件')
    const fd = await fs.open(full)
    try {
      const header = Buffer.alloc(64)
      await fd.read(header, 0, header.length, 0)
      if (header.toString('ascii', 0, 2) !== 'MZ')
        throw new Error(file + ' 不是 Windows 可执行文件')
      const pe = Buffer.alloc(6)
      await fd.read(pe, 0, pe.length, header.readUInt32LE(60))
      if (pe.readUInt32LE() !== 0x4550 || pe.readUInt16LE(4) !== 0x8664)
        throw new Error(file + ' 不是 Windows x64 程序')
    } finally {
      await fd.close()
    }
    payload[name] = full
  }
  return { name: manifest.name, payload, dir }
}

async function available(root) {
  if (linux) {
    try {
      return [{ id: 'bundled', ...(await linux.inspect()) }]
    } catch {
      return [{ id: 'bundled', name: 'LIA 1.0.0', error: '当前内置比对器不可用。' }]
    }
  }
  const engines = []
  try {
    engines.push({ id: 'bundled', ...(await current.inspect()) })
  } catch (error) {
    let name = 'LIA1.0.0'
    try {
      name =
        JSON.parse(await fs.readFile(path.join(bundled, 'lia-engine.json'), 'utf8')).name || name
    } catch {}
    engines.push({ id: 'bundled', name, error: error.message })
  }
  for (const entry of await fs.readdir(root, { withFileTypes: true })) {
    if (!entry.isDirectory() || !/^[a-f0-9]{24}$/.test(entry.name)) continue
    try {
      engines.push({ id: entry.name, ...(await inspect(path.join(root, entry.name))) })
    } catch {}
  }
  return engines
}

async function add(source, root) {
  if (linux) throw new Error('当前 Linux 版仅支持内置 LIA 1.0.0。')
  const initial = await inspect(source)
  const temp = await fs.mkdtemp(path.join(root, 'staging-'))
  try {
    const manifest = { name: initial.name, abi: 1, platform: 'windows-x64', kernels: {} }
    const digest = createHash('sha256').update(initial.name)
    for (const name of names) {
      if (!initial.payload[name]) continue
      const file = name + '.exe'
      const destination = path.join(temp, file)
      await fs.copyFile(initial.payload[name], destination)
      const hash = createHash('sha256')
      for await (const chunk of createReadStream(destination)) hash.update(chunk)
      digest.update(name).update(hash.digest())
      manifest.kernels[name] = file
    }
    await fs.writeFile(path.join(temp, 'lia-engine.json'), JSON.stringify(manifest), 'utf8')
    await inspect(temp)
    const id = digest.digest('hex').slice(0, 24)
    try {
      await fs.rename(temp, path.join(root, id))
    } catch (error) {
      if (!['EEXIST', 'EPERM', 'ENOTEMPTY'].includes(error.code)) throw error
      await inspect(path.join(root, id))
    }
    return id
  } finally {
    await fs.rm(temp, { recursive: true, force: true })
  }
}

function installDir(parent) {
  return path.join(parent, 'engines')
}
async function select(root, id) {
  if (linux) {
    if (id !== 'bundled') throw new Error('当前 Linux 版仅支持内置 LIA 1.0.0。')
    return linux.inspect()
  }
  if (id === 'bundled') return current.inspect()
  if (!/^[a-f0-9]{24}$/.test(id)) throw new Error('未知的比对器')
  return inspect(path.join(root, id))
}
module.exports = { available, installDir, add, select }

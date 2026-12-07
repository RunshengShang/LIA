'use strict'
const path = require('node:path')
const { createHash } = require('node:crypto')
const { createReadStream, constants } = require('node:fs')
const fs = require('node:fs/promises')
const { TOOLS } = require('./ucsc-best-chain.cjs')
const appNames = Object.freeze(['lia-general-to-psl', ...TOOLS])
const allMethods = ['one-to-one', 'query-to-many', 'target-to-many']
// Exact official UCSC archive Linux v479 binaries, paired with the tested LIA
// converter build. Payload stays optional; the regular package does not ship it.
const shippedRelease = {
  platform: 'linux-x64',
  version: 'v479',
  methods: ['one-to-one', 'query-to-many', 'target-to-many'],
  hashes: {
    axtChain: '49b69c4c98dddba200606a7f04b34674f6c810d470a64b275995fb3efd41743c',
    chainSort: '945a7b65c8d33f46636a760c42efab205bc717bc329f3d9d2b05cd5608d9873c',
    chainPreNet: '2fc81b709a758afabd8f1da27b9621b316be6b41cad588fd6ed3c12ac1523c62',
    chainNet: 'a3f480c1e494cffc08097ed29e657e641f9ee78ab4eaf574f44d217844f054e7',
    netSyntenic: 'd61b7467c140e71b16fb4ebf58b32932063c98c844586d309a70d9e1bd95b95a',
    netChainSubset: '0f54e4fe8859bface3abc9f035bc9c53996e545344920ac927c23409235cfcd3',
    chainStitchId: '0facc531f18b9595feec4f59bf415908ae9e63f34a2b512081f315be8f1771fa',
    chainSwap: '1e873135d7039010dfb63ec5722db5b3e2b2cae4b3fd2e4708fa68c265960442',
    'lia-general-to-psl': '05f3318fb92bacae223326e8b52f931ab31559624e7bab84b04ccaffeddb8eef',
  },
}
async function checkRelease(dir, release) {
  if (
    !release ||
    release.platform !== 'linux-x64' ||
    typeof release.version !== 'string' ||
    !/^[a-z0-9][a-z0-9._+-]{0,39}$/i.test(release.version) ||
    !Array.isArray(release.methods) ||
    !release.methods.includes('one-to-one') ||
    new Set(release.methods).size !== release.methods.length ||
    release.methods.some((x) => !allMethods.includes(x)) ||
    !release.hashes ||
    Object.keys(release.hashes).length !== appNames.length ||
    appNames.some((name) => !/^[a-f0-9]{64}$/.test(release.hashes[name] ?? ''))
  )
    throw new Error('No tested UCSC best-chain release is configured.')
  if (!path.isAbsolute(dir)) throw new Error('UCSC best-chain runtime directory must be absolute.')
  const checked = {}
  const base = await fs.realpath(dir)
  for (const name of appNames) {
    const bin = path.join(base, name)
    const st = await fs.lstat(bin)
    if (!st.isFile() || st.size < 64 || st.size > 128 * 1024 * 1024)
      throw new Error('Invalid UCSC runtime file: ' + name)
    await fs.access(bin, constants.X_OK)
    const header = Buffer.alloc(64)
    const f = await fs.open(bin, 'r')
    try {
      if ((await f.read(header, 0, header.length, 0)).bytesRead !== header.length)
        throw new Error('Invalid UCSC runtime file: ' + name)
    } finally {
      await f.close()
    }
    if (
      header.toString('hex', 0, 4) !== '7f454c46' ||
      header[4] !== 2 ||
      header[5] !== 1 ||
      header.readUInt16LE(18) !== 62 ||
      ![2, 3].includes(header.readUInt16LE(16))
    )
      throw new Error('UCSC runtime file is not Linux x86-64: ' + name)
    const hash = createHash('sha256')
    for await (const data of createReadStream(bin)) hash.update(data)
    if (hash.digest('hex') !== release.hashes[name])
      throw new Error('UCSC runtime digest mismatch: ' + name)
    checked[name] = bin
  }
  const converter = checked['lia-general-to-psl']
  delete checked['lia-general-to-psl']
  return { version: release.version, methods: [...release.methods], converter, tools: checked }
}
async function releaseForApp() {
  if (process.platform !== 'linux' || process.arch !== 'x64')
    throw new Error('UCSC best-chain requires the tested Linux x86-64 runtime.')
  const dir = path.join(__dirname, 'runtime', 'kent')
  return checkRelease(dir, shippedRelease).catch((error) => {
    if (error.code === 'ENOENT' || error.code === 'EACCES')
      throw new Error('No tested UCSC best-chain runtime is installed.')
    throw error
  })
}
module.exports = { checkRelease, releaseForApp }

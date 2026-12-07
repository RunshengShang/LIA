const fs = require('node:fs/promises')
const path = require('node:path')
const { spawn } = require('node:child_process')
const { randomUUID, createHash } = require('node:crypto')
const { StringDecoder } = require('node:string_decoder')

const unix = path.posix
const shellQuote = (value) => "'" + String(value).replaceAll("'", "'\"'\"'") + "'"
const shellArgs = (...values) => values.map(shellQuote).join(' ')
const trustedOptions = [
  '-o',
  'BatchMode=yes',
  '-o',
  'StrictHostKeyChecking=yes',
  '-o',
  'ConnectTimeout=15',
  '-o',
  'ServerAliveInterval=15',
  '-o',
  'ServerAliveCountMax=3',
]

function remotePath(value) {
  if (typeof value !== 'string' || !value.startsWith('/') || /[\x00-\x1f\x7f]/.test(value))
    throw new Error('请输入以 / 开头的服务器路径。')
  return unix.normalize(value)
}

function profileKey(profile) {
  return JSON.stringify([profile.host, profile.port, profile.user])
}

function sftpArgument(value, glob = false) {
  const forward =
    process.platform === 'win32' && /^[a-z]:[\\/]/i.test(value)
      ? value.replaceAll('\\', '/')
      : value
  if (/[\x00-\x1f\x7f]/.test(forward)) throw new Error('文件路径含有不支持的字符。')
  const escaped = glob ? forward.replace(/[\[\]*?\\]/g, '\\$&') : forward
  return '"' + escaped.replace(/[\\"]/g, '\\$&') + '"'
}

function subprocess(
  executable,
  args,
  input,
  { signal, timeout, keepInput, onOutput, limit = 32 * 1024 * 1024 } = {}
) {
  return new Promise((resolve, reject) => {
    if (signal?.aborted) return reject(new Error('操作已取消。'))
    const child = spawn(executable, args, { windowsHide: true, stdio: ['pipe', 'pipe', 'pipe'] })
    const buffers = { stdout: [], stderr: [] }
    const byteCounts = { stdout: 0, stderr: 0 }
    let fault, killTimer, timer
    function stop(reason, grace) {
      if (fault) return
      fault = reason
      child.stdin.end()
      killTimer = setTimeout(() => child.kill(), grace)
    }
    const cancel = () => stop(new Error('操作已取消。'), keepInput ? 4500 : 0)
    signal?.addEventListener('abort', cancel, { once: true })
    if (timeout) timer = setTimeout(() => stop(new Error('服务器响应超时。'), 0), timeout)
    child.stdin.on('error', () => {})
    if (keepInput) {
      if (input) child.stdin.write(input)
    } else child.stdin.end(input || '')
    for (const channel of ['stdout', 'stderr']) {
      const decoder = new StringDecoder('utf8')
      child[channel].on('data', (chunk) => {
        if (onOutput) onOutput(channel, decoder.write(chunk))
        byteCounts[channel] += chunk.length
        if (byteCounts[channel] <= limit) buffers[channel].push(chunk)
        else if (!onOutput) stop(new Error('服务器返回的数据过大。'), 0)
      })
      child[channel].on('end', () => {
        if (onOutput) onOutput(channel, decoder.end())
      })
    }
    child.once('error', (error) => {
      fault ??= error
    })
    child.once('close', (code) => {
      signal?.removeEventListener('abort', cancel)
      clearTimeout(timer)
      clearTimeout(killTimer)
      if (fault) return reject(fault)
      resolve({
        code,
        stdout: Buffer.concat(buffers.stdout).toString('utf8'),
        stderr: Buffer.concat(buffers.stderr).toString('utf8'),
      })
    })
  })
}

async function savedProfile() {
  return null
}

function publicProfile(profile) {
  const { host, port, user, root, engine, enginePython } = profile
  return { host, port, user, root, engine, enginePython }
}

class RemoteConnection {
  static async open(request, saved, installed = {}) {
    if (request?.kind === 'saved' && !saved)
      throw new Error('当前 Windows 用户没有可用的已保存连接。')
    if (!['saved', 'openssh'].includes(request?.kind)) throw new Error('请选择连接方式。')
    const identity = request.kind === 'saved' ? saved : request
    if (
      !/^[a-z0-9_.:%-]+$/i.test(identity.host) ||
      /^-/.test(identity.host) ||
      !/^[a-z0-9_.@-]+$/i.test(identity.user) ||
      !Number.isInteger(+identity.port) ||
      +identity.port < 1 ||
      +identity.port > 65535
    )
      throw new Error('主机、用户名或端口格式无效。')
    const { host, user, port } = identity
    const profile = {
      host,
      user,
      port: +port,
      root: remotePath(request.root || identity.root),
      engine: request.engine ? remotePath(request.engine) : '',
      enginePython: request.enginePython ? remotePath(request.enginePython) : '',
    }
    const existing = installed[profileKey(profile)]
    if (
      existing?.root === profile.root &&
      (!profile.engine ||
        (saved && request.kind === 'saved' && profile.engine === saved.engine) ||
        profile.engine === existing.engine)
    ) {
      const { root, ...kernel } = existing
      Object.assign(profile, kernel)
    }
    const connection = new RemoteConnection(profile, request.kind === 'saved' ? saved : null)
    await connection.refresh()
    try {
      await connection.transfer('check', profile.root, null, { timeout: 35000 })
      connection.sftp = true
    } catch (error) {
      connection.sftp = false
      connection.sftpError = error.message
    }
    return connection
  }

  constructor(profile, saved) {
    this.profile = profile
    this.saved = saved
    this.key = profileKey(profile)
    this.uploads = new Map()
  }

  descriptor() {
    return {
      ...this.profile,
      key: this.key,
      ...this.topology,
      sftp: this.sftp,
      sftpError: this.sftpError,
    }
  }

  async refresh() {
    const { root, engine, enginePython } = this.profile
    this.topology = await this.invoke('probe', [root, engine, enginePython], { timeout: 35000 })
    return this.descriptor()
  }

  async execute(command, options = {}) {
    const { port, user, host, root } = this.profile
    const script = 'cd ' + shellQuote(root) + ' && ' + command
    if (this.saved) return this.bridge({ action: 'ssh', command: script }, options)
    return subprocess(
      'ssh',
      ['-T', ...trustedOptions, '-p', String(port), '-l', user, '--', host, script],
      null,
      options
    )
  }

  bridge(request, options) {
    return subprocess(
      this.saved.python,
      ['-X', 'utf8', path.join(__dirname, 'saved-ssh.py'), this.saved.directory],
      JSON.stringify(request) + '\n',
      options
    )
  }

  async script(action, args) {
    const runner = await fs.readFile(path.join(__dirname, 'remote-runner.py'), 'utf8')
    return 'python3 -c ' + shellArgs(runner, action, ...args)
  }

  async terminal(command, options) {
    return this.execute(await this.script('terminal', [command]), { ...options, keepInput: true })
  }

  async invoke(action, args, options) {
    const response = await this.execute(await this.script(action, args), options)
    if (response.code !== 0)
      throw Object.assign(
        new Error(
          response.stderr.trim().slice(-2500) ||
            response.stdout.trim().slice(-2500) ||
            '服务器命令退出（' + response.code + '）'
        ),
        { exitCode: response.code }
      )
    return action === 'run' ? undefined : JSON.parse(response.stdout)
  }

  async transfer(action, remote, local, options = {}) {
    const { port, user, host } = this.profile
    let response
    if (this.saved) response = await this.bridge({ action, remote, local }, options)
    else {
      const commands = {
        check: () => 'cd ' + sftpArgument(remote),
        put: () => 'put ' + sftpArgument(local, true) + ' ' + sftpArgument(remote),
        get: () => 'get ' + sftpArgument(remote, true) + ' ' + sftpArgument(local),
        getDirectory: () => 'get -R ' + sftpArgument(remote, true) + ' ' + sftpArgument(local),
      }
      response = await subprocess(
        'sftp',
        ['-q', ...trustedOptions, '-o', 'User=' + user, '-P', String(port), '-b', '-', '--', host],
        commands[action]() + '\n',
        options
      )
    }
    if (response.code !== 0)
      throw new Error(
        (response.stderr.trim() || response.stdout.trim()).slice(-1500) || 'SFTP 传输失败。'
      )
  }

  requireTransfer() {
    if (!this.sftp) throw new Error(this.sftpError || '当前连接无法使用 SFTP。')
  }

  async upload(local, remote, { signal } = {}) {
    this.requireTransfer()
    const temp = unix.join(unix.dirname(remote), '.lia-transfer-' + randomUUID())
    try {
      await this.transfer('put', temp, local, { signal })
      await this.invoke('publish', [temp, remote], { timeout: 35000, signal })
    } catch (error) {
      await this.invoke('remove', [temp], { timeout: 35000 }).catch(() => {})
      throw error
    }
  }

  async installKernel(local, signal) {
    this.requireTransfer()
    const sha256 = createHash('sha256')
      .update(await fs.readFile(local))
      .digest('hex')
    const root = unix.join(this.profile.root, '.lia-desktop', 'engines', sha256)
    const target = unix.join(root, 'LIA1.0.0')
    const temp = unix.join(root, '.lia-install-' + randomUUID())
    await this.invoke('mkdir', [root], { timeout: 35000, signal })
    try {
      await this.transfer('put', temp, local, { signal })
      const installed = await this.invoke(
        'install-kernel',
        [temp, target, sha256, this.profile.enginePython],
        { timeout: 60000, signal }
      )
      Object.assign(this.profile, installed)
      this.topology.engineReady = true
      return installed
    } finally {
      await this.invoke('remove', [temp], { timeout: 10000 }).catch(() => {})
    }
  }

  async prepareInput(file, base, signal) {
    if (file.location === 'server') {
      if (file.serverKey !== this.key) throw new Error('请重新连接包含此 FASTA 的服务器。')
      return { path: remotePath(file.path), size: file.size, modified: file.modified }
    }
    this.requireTransfer()
    const key = JSON.stringify([base, file.path, file.size, file.modified])
    // Keep shared uploads scoped to one batch, with one transfer per input.
    if (!this.uploads.has(key)) {
      const transfer = (async () => {
        const stat = await fs.stat(file.path)
        if (stat.size !== file.size || stat.mtimeMs !== file.modified)
          throw new Error('本机 FASTA 已变化，请重新扫描。')
        const remote = unix.join(base, randomUUID() + (/\.gz$/i.test(file.name) ? '.fa.gz' : '.fa'))
        await this.transfer('put', remote, file.path, { signal })
        return { path: remote }
      })()
      this.uploads.set(key, transfer)
      transfer.catch(() => this.uploads.delete(key))
    }
    return this.uploads.get(key)
  }

  forgetInputs(base) {
    for (const key of this.uploads.keys()) if (JSON.parse(key)[0] === base) this.uploads.delete(key)
  }

  async cleanupInputs(id) {
    const base = unix.join(this.profile.root, '.lia-desktop', 'inputs', id)
    this.forgetInputs(base)
    await this.invoke('remove-inputs', [base], { timeout: 35000 })
  }

  async align(job, inputs, controller, write, batchSignal, update = () => {}) {
    const { root, engine, enginePython } = this.profile
    const base = unix.join(
      root,
      '.lia-desktop',
      'inputs',
      job.batchId || job.inputGroupId || job.id
    )
    const dir = unix.join(root, '.lia-desktop', 'runs', job.id)
    const signal = controller.signal
    await this.invoke('mkdir', [unix.dirname(dir)], { timeout: 35000, signal })
    if (inputs.some((file) => file.location !== 'server'))
      await this.invoke('mkdir', [base], { timeout: 35000, signal })
    try {
      const staged = await Promise.allSettled(
        inputs.map((file) => this.prepareInput(file, base, batchSignal || signal))
      )
      const error = staged.find((result) => result.status === 'rejected')
      if (error) throw error.reason
      const paths = staged.map((result) => result.value)
      update({ phase: 'running' })
      await this.invoke(
        'run',
        [
          JSON.stringify({
            root: dir,
            inputs: paths,
            cpus: job.cpus,
            tier: job.tier,
            load: job.load,
            engine,
            python: enginePython,
          }),
        ],
        { signal, keepInput: true, onOutput: (_channel, data) => write(data) }
      )
      update({ phase: 'finalizing' })
      return { root: dir, inputs: paths.map((file) => file.path) }
    } finally {
      if (!job.batchId && !job.inputGroupId && inputs.some((file) => file.location !== 'server'))
        await this.cleanupInputs(job.id).catch((error) =>
          write('暂存目录清理失败：' + error.message)
        )
    }
  }

  async sync(job, signal) {
    this.requireTransfer()
    const scratch = await fs.mkdtemp(path.join(job.root, 'download-'))
    try {
      const output = path.join(scratch, 'result')
      const inputs = [job.query, job.target]
      const remoteInputs = job.remote.inputs.filter(
        (_, index) => inputs[index].location === 'server'
      )
      const lengths = remoteInputs.length ? this.invoke('sizes', remoteInputs, { signal }) : []
      const results = await Promise.allSettled([
        lengths,
        this.transfer('getDirectory', unix.join(job.remote.root, 'result'), output, { signal }),
      ])
      const error = results.find((result) => result.status === 'rejected')
      if (error) throw error.reason
      const rows = results[0].value
      await fs.access(path.join(output, 'pairs.tsv'))
      const assemblies = await Promise.all(
        inputs.map(async (input, index) => {
          if (input.location !== 'server') return input.path
          const file = path.join(job.root, index ? 'target.sizes' : 'query.sizes')
          const data = rows[index === 1 && inputs[0].location === 'server' ? 1 : 0]
          await fs.writeFile(file, data.map((row) => row.join('\t')).join('\n') + '\n')
          return file
        })
      )
      await fs.rename(output, job.output)
      return assemblies
    } finally {
      await fs.rm(scratch, { recursive: true, force: true }).catch(() => {})
    }
  }
}

module.exports = { RemoteConnection, savedProfile, publicProfile, remotePath }

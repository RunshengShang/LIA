'use strict'
const { test } = require('node:test')
const assert = require('node:assert/strict')
const fs = require('node:fs/promises')
const os = require('node:os')
const path = require('node:path')
const p = require('./projection-registry.cjs')
const candidate = process.env.LIA_TEST_PROJECTION_BINARY
const defaultSpec = { projection: 'one-to-one' }
const linux = p.platform === 'linux-x64' ? require('./linux-engine.cjs') : null

test('default, explicit invalid and missing pins are not silently interchanged', async () => {
  assert.equal(p.projectionId({}), 'lia-builtin')
  assert.throws(() => p.projectionId({ projectionEngineId: '../../bad' }), /未知/)
  assert.equal(p.projectionId({ projectionEngineId: 'ucsc-rbest' }), 'ucsc-rbest')
  assert.equal(p.projectionId({ projectionEngineId: 'lia-r261-s93' }), 'lia-r261-s93')
  await assert.rejects(
    p.select(
      '/tmp/not-an-installed-projection-dir',
      { ...defaultSpec, projectionEngineId: 'lia-proj-' + 'a'.repeat(32) },
      linux
    ),
    /不可用/
  )
})
test(
  'platform, symlink, filename and digest checks, versioned updates stay separate',
  { skip: !candidate },
  async (t) => {
    const root = await fs.mkdtemp(path.join(os.tmpdir(), 'lia-projection-registry-'))
    t.after(() => fs.rm(root, { recursive: true, force: true }))
    const source = path.join(root, 'source')
    const install = path.join(root, 'registry')
    await fs.mkdir(source)
    const manifest = path.join(source, p.manifestName),
      bin = path.join(source, p.basename)
    const write = (version, overrides = {}) =>
      fs.writeFile(
        manifest,
        JSON.stringify({
          abi: 1,
          name: 'Standalone test',
          platform: p.platform,
          executable: p.basename,
          version,
          ...overrides,
        })
      )
    await fs.symlink(candidate, bin)
    await write('p1')
    await assert.rejects(p.add(source, install), /无效文件/)
    await fs.unlink(bin)
    await fs.copyFile(candidate, bin)
    await write('p1', { executable: '../' + p.basename })
    await assert.rejects(p.add(source, install), /版本号/)
    await write('p1')
    const bundled = (await p.available(install, linux)).map((x) => x.id)
    assert.deepEqual(
      bundled.filter((id) => id !== 'ucsc-rbest').sort(),
      ['lia-builtin', 'lia-r261-s93']
    )
    const id = await p.add(source, install)
    assert.match(id, /^lia-proj-[a-f\d]{32}$/)
    assert.equal(await p.add(source, install), id)
    await write('p2')
    const v2 = await p.add(source, install)
    assert.notEqual(id, v2)
    const picked = await p.select(
      install,
      { ...defaultSpec, projectionEngineId: id, projectionEngineVersion: 'p1' },
      linux
    )
    assert.equal(picked.version, 'p1')
    assert.equal(picked.payload.projectionExecutable, path.join(install, id, p.basename))
    await assert.rejects(
      p.select(
        install,
        { ...defaultSpec, projectionEngineId: id, projectionEngineVersion: 'p2' },
        linux
      ),
      /原任务/
    )
    assert.deepEqual(
      (await p.available(install, linux)).map((x) => x.id).sort(),
      [...bundled, id, v2].sort()
    )
    await fs.appendFile(picked.payload.projectionExecutable, Buffer.from([9]))
    await assert.rejects(
      p.select(install, { ...defaultSpec, projectionEngineId: id }, linux),
      /内容已变化/
    )
  }
)
test(
  'independently installed native module really projects unchanged raw GENERAL output',
  { skip: !candidate || !process.env.LIA_TEST_PROJECTION_RAW || !linux },
  async (t) => {
    const root = await fs.mkdtemp(path.join(os.tmpdir(), 'lia-projection-run-'))
    t.after(() => fs.rm(root, { recursive: true, force: true }))
    const raw = process.env.LIA_TEST_PROJECTION_RAW
    const params = {
      query: { path: process.env.LIA_TEST_PROJECTION_QUERY },
      target: { path: process.env.LIA_TEST_PROJECTION_TARGET },
    }
    assert.ok(params.query.path && params.target.path)
    const source = path.join(root, 'source'),
      install = path.join(root, 'install')
    await fs.mkdir(source)
    await fs.copyFile(candidate, path.join(source, p.basename))
    await fs.writeFile(
      path.join(source, p.manifestName),
      JSON.stringify({
        abi: 1,
        name: 'Standalone test',
        version: 'proj-test',
        platform: p.platform,
        executable: p.basename,
      })
    )
    const id = await p.add(source, install)
    const cpus = (await linux.topology()).recommended.slice(0, 1)
    for (const projection of p.modes) {
      const output = path.join(root, projection)
      const spec = { projection, projectionEngineId: id, projectionEngineVersion: 'proj-test' }
      const selected = await p.select(install, spec, linux)
      await require('./local-job.cjs').runLocal(
        {
          ...spec,
          ...params,
          cpuCount: 1,
          operation: 'normalize',
          cpus,
          tier: 'High',
          load: 'preload',
          engineId: 'invalid-independent-aligner',
          raw,
          root,
          output,
          log: output + '.log',
        },
        selected,
        new AbortController(),
        () => {}
      )
      for (const name of ['primary.maf', 'primary-edges.tsv', 'projection.json']) {
        const fresh = await fs.readFile(path.join(output, name), 'utf8')
        assert.ok(fresh.length)
        if (
          projection === 'one-to-one' &&
          name !== 'projection.json' &&
          process.env.LIA_TEST_PROJECTION_REFERENCE
        )
          assert.equal(
            fresh,
            await fs.readFile(path.join(process.env.LIA_TEST_PROJECTION_REFERENCE, name), 'utf8'),
            name
          )
      }
    }
  }
)

import hashlib
import json
import os
from pathlib import Path
import plistlib
import re
import shutil
import struct
import subprocess
import sys
import tarfile


DESKTOP = Path(__file__).resolve().parents[1]
KERNEL = DESKTOP.parent / 'kernel'
PYTHON_RELEASE = '20261201'
PYTHON_VERSION = '3.13.18'
TARGETS = {
    'arm64': ('arm64', 'aarch64', '268742d897c489ab565f7d6d00079ddf27cf5960abae4901dfb9abe51a774474'),
    'x64': ('x86_64', 'x86_64', 'da5273ffab2c8ea9dcade58c3f9fbf9df8cc43c7838b7d1e65b0a00b8c2e4e06'),
}
WORKERS = set('lia-sketch lia-lite lia-medium lia-high lia-max lia-project lia-downstream '
              'raw-profiled adaptive-selector directional-selector coherence-filter raw-rescue raw-retain'.split())


def run(*args, **kwargs):
    return subprocess.run([str(arg) for arg in args], check=True, **kwargs)


def read_command(*args):
    return run(*args, stdout=subprocess.PIPE, text=True).stdout.strip()


def fetch(url, dest, digest=None):
    run('curl', '--fail', '--silent', '--show-error', '--location', '--retry', '3', url, '-o', dest)
    if digest and checksum(dest) != digest:
        raise ValueError(f'Checksum mismatch for {dest.name}')
    return dest


def checksum(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def native_workers(work, arch):
    prefixes = {name: Path(read_command('brew', '--prefix', name)) for name in
                ('boost', 'openssl@3', 'xz', 'zstd')}
    static = {f'-l{name}': str(prefixes[formula] / f'lib/lib{name}.a') for name, formula in
              [('crypto', 'openssl@3'), ('lzma', 'xz'), ('zstd', 'zstd')]}
    for path in static.values():
        if not Path(path).is_file():
            raise ValueError(f'Missing static library {path}')
    initial_args = []
    if arch == 'x64':
        probe = work / 'cpu-probe.cpp'
        probe.write_text('int main() { return __builtin_cpu_supports("avx2"); }\n')
        found = subprocess.run(['/usr/bin/clang++', probe, '-o', work / 'cpu-probe'],
                               stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        if found.returncode:
            shim = work / 'cpu-features.hpp'
            shim.write_text('''#include <cstring>
#include <sys/sysctl.h>
inline bool lia_macos_cpu_supports(const char* feature) {
    const char* flag = std::strcmp(feature, "avx2") == 0 ? "hw.optional.avx2_0" :
                       std::strcmp(feature, "bmi2") == 0 ? "hw.optional.bmi2" :
                       std::strcmp(feature, "ssse3") == 0 ? "hw.optional.supplementalsse3" : nullptr;
    int value = 0;
    size_t size = sizeof(value);
    return flag && sysctlbyname(flag, &value, &size, nullptr, 0) == 0 && value;
}
#define __builtin_cpu_supports(feature) lia_macos_cpu_supports(feature)
''')
            initial_args = ['-include', str(shim)]
    cxx = work / 'lia-clang++'
    cxx.write_text(f'#!{sys.executable}\nimport os, sys\n'
                   f'libraries = {static!r}\n'
                   f'initial_args = {initial_args!r}\n'
                   "os.execv('/usr/bin/clang++', ['clang++', *initial_args, *[libraries.get(a, a) for a in sys.argv[1:]]])\n")
    cxx.chmod(0o755)
    env = dict(os.environ, CC='/usr/bin/clang', CXX=str(cxx), LIA_BUILD_JOBS='2',
               CPATH=str(prefixes['boost'] / 'include'))
    run(sys.executable, KERNEL / 'core/build.py', cwd=KERNEL, env=env)
    source = KERNEL / 'runtime' / f'darwin-{arch}'
    receipt = json.loads((source / 'sha256.json').read_bytes())
    if set(receipt) != WORKERS or any(checksum(source / f) != sha for f, sha in receipt.items()):
        raise ValueError('The native build did not produce all verified LIA workers')
    return source, prefixes['openssl@3']


def stage_app(work, arch, python_arch, python_hash, workers, openssl):
    package = json.loads((DESKTOP / 'package.json').read_bytes())
    version = package['devDependencies']['electron']
    zip_name = f'electron-v{version}-darwin-{arch}.zip'
    electron_url = f'https://github.com/electron/electron/releases/download/v{version}/'
    checksums = fetch(electron_url + 'SHASUMS256.txt', work / 'electron-checksums.txt')
    hashes = {name.lstrip('*'): digest for digest, name in
              (line.split() for line in checksums.read_text().splitlines())}
    electron = work / 'electron'
    run('ditto', '-x', '-k', fetch(electron_url + zip_name, work / zip_name, hashes[zip_name]), electron)
    staging = work / 'stage'
    staging.mkdir()
    app = staging / 'LIA.app'
    (electron / 'Electron.app').rename(app)
    contents = app / 'Contents'
    resources = contents / 'Resources'
    (resources / 'default_app.asar').unlink(missing_ok=True)
    for name in ('LICENSE', 'LICENSES.chromium.html'):
        shutil.copy2(electron / name, resources / name)

    payload = resources / 'app'
    payload.mkdir()
    linux_recipe = (DESKTOP / 'package-linux.py').read_text()
    modules = re.search(r'modules = "([^"]+)"\.split\(\)', linux_recipe)[1].split()
    for name in modules:
        if name == 'ui':
            shutil.copytree(DESKTOP / name, payload / name, ignore=shutil.ignore_patterns('*.ico'))
        else:
            shutil.copy2(DESKTOP / name, payload / name)

    png = (payload / 'ui/assets/lia.png').read_bytes()
    if struct.unpack_from('>II', png, 16) != (256, 256):
        raise ValueError('Expected the LIA icon to be 256 by 256')
    (resources / 'electron.icns').write_bytes(b'icns' + struct.pack('>I', len(png) + 16) +
                                             b'ic08' + struct.pack('>I', len(png) + 8) + png)
    info = contents / 'Info.plist'
    plist = plistlib.loads(info.read_bytes())
    plist.update(CFBundleName='LIA', CFBundleDisplayName='LIA', CFBundleIdentifier='com.runshengshang.lia',
                 CFBundleVersion=package['version'], CFBundleShortVersionString=package['version'])
    info.write_bytes(plistlib.dumps(plist))
    for helper in (contents / 'Frameworks').glob('Electron Helper*.app'):
        helper_info = helper / 'Contents/Info.plist'
        helper_plist = plistlib.loads(helper_info.read_bytes())
        executable, = (helper / 'Contents/MacOS').iterdir()
        suffix = executable.name.removeprefix('Electron Helper').strip(' ()').lower()
        identifier = 'com.runshengshang.lia.helper' + ('.' + suffix if suffix else '')
        helper_plist.update(CFBundleExecutable=executable.name, CFBundleIdentifier=identifier)
        helper_info.write_bytes(plistlib.dumps(helper_plist))

    runtime = resources / 'LIA1.0.0'
    (runtime / 'lib').mkdir(parents=True)
    shutil.copy2(KERNEL / 'lia', runtime / 'lia')
    for source in (KERNEL / 'lib').glob('*.py'):
        shutil.copy2(source, runtime / 'lib' / source.name)
    shutil.copytree(KERNEL / 'runtime/auto-model', runtime / 'runtime/auto-model')
    natives = runtime / 'runtime' / workers.name
    shutil.copytree(workers, natives)
    shutil.copy2(DESKTOP.parent / 'LICENSE', runtime / 'LICENSE')
    shutil.copytree(KERNEL / 'core/licenses', runtime / 'licenses',
                    ignore=shutil.ignore_patterns('libgcc', 'libstdcxx'))
    openssl_license = next(openssl.glob('LICENSE*'))
    shutil.copy2(openssl_license, runtime / 'licenses/openssl-LICENSE.txt')

    name = f'cpython-{PYTHON_VERSION}+{PYTHON_RELEASE}-{python_arch}-apple-darwin-install_only_stripped.tar.gz'
    python_url = f'https://github.com/astral-sh/python-build-standalone/releases/download/{PYTHON_RELEASE}/'
    python_tar = fetch(python_url + name.replace('+', '%2B'), work / name, python_hash)
    omit = {'__pycache__', 'test', 'tests', 'site-packages', 'ensurepip', 'idlelib', 'tkinter', 'turtledemo'}
    with tarfile.open(python_tar) as archive:
        members = []
        for entry in archive:
            path = Path(entry.name)
            if str(path) in ('python', 'python/bin', 'python/bin/python3.13', 'python/lib',
                             'python/lib/libpython3.13.dylib'):
                members.append(entry)
            elif path.is_relative_to('python/lib/python3.13') and not omit.intersection(path.parts):
                if not (path.name.lower().startswith('readme') or path.name.startswith('_tkinter') or
                        path.name in {'EXTERNALLY-MANAGED', 'turtle.py'} or
                        any(part.startswith('config-') for part in path.parts)):
                    members.append(entry)
        archive.extractall(runtime, members=members, filter='data')

    for path in sorted(natives.iterdir()):
        if path.name in WORKERS:
            run('codesign', '--force', '--sign', '-', path)
    receipt = {name: checksum(natives / name) for name in sorted(WORKERS)}
    (natives / 'sha256.json').write_text(json.dumps(receipt, indent=2) + '\n')
    run('codesign', '--force', '--deep', '--sign', '-', app)
    if any(checksum(natives / name) != value for name, value in receipt.items()):
        raise ValueError('Signing unexpectedly changed an already signed worker')
    return app, package['version']


def check_app(app, cpu, arch):
    run('codesign', '--verify', '--deep', '--strict', app)
    contents = app / 'Contents'
    resources = contents / 'Resources'
    runtime = resources / 'LIA1.0.0'
    electron = contents / 'MacOS/Electron'
    interpreter = runtime / 'python/bin/python3.13'
    worker_dir = runtime / 'runtime' / f'darwin-{arch}'
    for path in [electron, interpreter, *(worker_dir / name for name in WORKERS)]:
        run('lipo', path, '-verify_arch', cpu)
    for name in WORKERS:
        dependency = read_command('otool', '-L', worker_dir / name).splitlines()[1:]
        if any(not line.strip().startswith(('/usr/lib/', '/System/Library/')) for line in dependency):
            raise ValueError(f'A worker depends on an unbundled library: {name}')
    expected = {'Contents/Resources/app/package.json', 'Contents/Resources/LIA1.0.0/runtime/auto-model/model.json',
                f'Contents/Resources/LIA1.0.0/runtime/darwin-{arch}/sha256.json',
                *(str(p.relative_to(DESKTOP)) for p in (DESKTOP / 'ui').rglob('*.json'))}
    expected = {f'Contents/Resources/app/{p}' if p.startswith('ui/') else p for p in expected}
    expected.update(str(p.relative_to(app)) for p in (contents / 'Frameworks').rglob('vk_swiftshader_icd.json'))
    actual = {str(p.relative_to(app)) for p in app.rglob('*.json')}
    if actual != expected or any(p.name.lower().startswith('readme') for p in app.rglob('*')):
        raise ValueError(f'Unexpected package payload: {sorted(actual ^ expected)}')
    if read_command(interpreter, '-I', runtime / 'lia', '--version') != 'LIA1.0.0':
        raise ValueError('The packaged kernel version did not match')
    node_env = dict(os.environ, ELECTRON_RUN_AS_NODE='1')
    run(electron, DESKTOP / 'native/release-100-smoke.cjs', resources / 'app', KERNEL / 'example', env=node_env)


def build_image(app, version, work, arch, cpu):
    image = work / f'LIA-{version}-macOS-{arch}.dmg'
    run('hdiutil', 'create', '-volname', 'LIA', '-fs', 'HFS+', '-srcfolder', app.parent, '-format', 'UDZO', '-ov', image)
    run('hdiutil', 'verify', image)
    mount = work / 'mounted'
    mount.mkdir()
    run('hdiutil', 'attach', '-readonly', '-nobrowse', '-mountpoint', mount, image)
    try:
        if {p.name for p in mount.iterdir()} != {'LIA.app'}:
            raise ValueError('The DMG must contain only LIA.app at its root')
        check_app(mount / 'LIA.app', cpu, arch)
    finally:
        run('hdiutil', 'detach', mount)
    print(f'{checksum(image)}  {image.name}')


if __name__ == '__main__':
    arch, output = sys.argv[1:]
    cpu, python_arch, python_hash = TARGETS[arch]
    if sys.platform != 'darwin' or read_command('uname', '-m') != cpu:
        raise SystemExit(f'This build requires a macOS {cpu} host')
    work = Path(output).resolve()
    work.mkdir(parents=True)
    workers, openssl = native_workers(work, arch)
    app, version = stage_app(work, arch, python_arch, python_hash, workers, openssl)
    build_image(app, version, work, arch, cpu)

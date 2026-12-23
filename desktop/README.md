# LIA desktop

The Electron application provides a graphical workspace for alignment jobs, coordinate projection, and comparative genomics tracks. The engine source is in the sibling [`kernel/`](../kernel/) directory.

Use Node.js 24 and the lockfile to install dependencies and run source checks:

```sh
npm ci
npm run check
```

From this directory, `npm start` opens the development interface. Running local alignment jobs also requires the matching native kernel runtime. On Debian x86-64, build the workers with `python3 ../kernel/core/build.py` after installing the [kernel dependencies](../kernel/README.md#build-and-run).

- **Debian x86-64** builds use `python3 package-linux.py --output /path/to/LIA.deb` once Electron and the kernel workers are installed.
- **macOS** builds use `python3 native/package-macos.py arm64 /path/to/output` on Apple Silicon or the same command with `x64` on Intel. The script requires Xcode command line tools and the Homebrew dependencies listed in the kernel guide. Packages from this script use an ad hoc signature and are for testing.
- **Windows x64** requires the compiled workers in `kernel/runtime/win32-x64`, the Electron distribution pinned in `package.json`, x64 CPython 3.13 and Inno Setup 6. Run the following from `desktop/` in PowerShell. Use an empty output directory and replace the Python path with the local installation.

```powershell
./native/build-windows-release.ps1 -Source .. -Electron ./node_modules/electron/dist -Output ../../lia-windows -Python C:/Python313
```

The Windows workers in this build used MSYS2 UCRT64 GCC 15.1 and Boost 1.66. To use the same headers, place the complete `boost/` directory under `kernel/third_party/boost-headers/` before building the kernel. A partial copy can mix Boost versions when system headers are installed.

## Test the desktop app

Run `node --test *.test.cjs native/*.test.cjs` with Node.js 24. The following tests use isolated profiles and a packaged application. Pass the path to the actual executable on your platform.

```sh
node native/chaining-desktop-smoke.cjs /path/to/LIA /tmp
node native/vector-export-smoke.cjs /tmp /path/to/LIA --large
```

The first test changes languages, runs Alignment followed by Chaining and reopens the saved project. The second checks dense plots, filters, annotation tracks and vector exports. The saved operation key `normalize` remains valid for existing projects.

## License

LIA-authored desktop files are licensed under the [GNU General Public License, version 3 only](../LICENSE) (`GPL-3.0-only`).

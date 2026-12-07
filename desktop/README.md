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

## License

LIA-authored desktop files are licensed under the [GNU General Public License, version 3 only](../LICENSE) (`GPL-3.0-only`).

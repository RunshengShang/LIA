# LIA kernel

Source distribution for the LIA 1.0.0 comparative genome alignment and projection engine.

## Structure

- `lia` — command-line entry point (Python 3.9+, compiles native workers on first run)
- `core/` — C++17 alignment, sketch, and downstream projection/chaining source, build script (`core/build.py`), and [third-party notices](core/licenses/)
- `lib/` — Python helpers for Auto tier selection (`auto.py`), format export (`formats.py`), MAF input (`maf_input.py`), and bounded Windows scheduling (`reference_lanes.py`)
- `runtime/auto-model/` — precomputed k-mer sketch data for `Auto` search-mode selection
- `example/` — synthetic FASTA inputs (`query.fa`, `target.fa`)
- `tests/` — regression tests (`unified.py`, `formats_test.py`, `maf_input.py`, `endpoint_output.py`, `downstream_routing.py`, `low_threads.py`)

## Build and Run

Requires Python 3.9+, a C++17 toolchain (`g++`/`clang++`), Boost headers (`CPATH` if outside default include paths), `zlib`, `liblzma`, `zstd`, and `OpenSSL` (on Windows: MSYS2 UCRT64; on macOS: Xcode Command Line Tools + Homebrew `openssl@3`, `xz`, `zstd`, `boost`).

```sh
python3 lia --query example/query.fa --target example/target.fa --output result --search-mode Auto --output-format paf --downstream-analysis
```

Options: `--search-mode {Auto,Lite,Medium,High,Max}` (default `High`), `--output-format {general,maf,paf}` (default `general`), `--downstream-analysis`, `--threads 1..64`, `--load-mode {preload,low}`. Run `python3 lia --help` for full usage.

## Chaining

`--downstream-analysis` runs Chaining after alignment. The default one-to-one mode writes `downstream/primary.chain` when chains are retained. For directional mappings, see `--downstream-mode` in `python3 lia --help`.

On Windows, the launcher uses the bundled interpreter’s architecture and loads the MAF importer on demand. For small, balanced High and Max preload jobs it can divide the requested threads between two groups of reference sequences. Run `python3 tests/reference_lanes.py` to check the scheduling limits and result ordering.

## License

LIA-authored kernel files are licensed under the [GNU General Public License, version 3 only](../LICENSE) (`GPL-3.0-only`). Separately licensed components retain their own terms.


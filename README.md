# LIA

LIA is a comparative genomics toolkit for genome alignment, coordinate projection, and visualization.

| Directory | Contents |
| --- | --- |
| [`kernel/`](kernel/) | Alignment and projection engine, Python CLI, C++ worker sources, and synthetic examples. |
| [`desktop/`](desktop/) | Electron desktop application, including the interface, job orchestration, and platform packaging scripts. |
| [`cli/`](cli/) | Portable LIA CLI and usage instructions. |

## Portable command-line interface

Use [`LIA.com`](cli/LIA.com) to run LIA genome alignments from a terminal without building the kernel or installing Python or Conda. The same file includes the runtime for Windows x64, Linux x64, and macOS on Apple Silicon and Intel. See the [CLI guide](cli/README.md) for startup commands and a FASTA-to-PAF example.

## Run the command-line engine from source

Install the [kernel build dependencies](kernel/README.md#build-and-run), then run the synthetic example from the repository root:

```sh
python3 kernel/lia --query kernel/example/query.fa --target kernel/example/target.fa --output lia-result --search-mode Auto --output-format paf
```

The first run builds native workers for the host. See the [desktop guide](desktop/README.md) for development and packaging.

## License

All LIA-authored files in this repository, including the kernel and desktop application, are licensed under the [GNU General Public License, version 3 only](LICENSE) (`GPL-3.0-only`).

Third-party components retain their own [licenses and notices](kernel/core/licenses/).

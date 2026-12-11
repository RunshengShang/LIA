# LIA

LIA is a comparative genomics toolkit for genome alignment, coordinate projection, and visualization.

## Download LIA 1.0.0

| Package | Platform | Download |
| --- | --- | --- |
| Desktop | Windows x64 | [LIA-1.0.0-Desktop-Windows-x64-Setup.exe](https://github.com/RunshengShang/LIA/raw/refs/heads/main/LIA-1.0.0-Desktop-Windows-x64-Setup.exe?download=) |
| Desktop | Linux amd64 | [LIA-1.0.0-Linux-amd64.deb](https://github.com/RunshengShang/LIA/raw/refs/heads/main/LIA-1.0.0-Linux-amd64.deb?download=) |
| Desktop | macOS Apple Silicon | [LIA-1.0.0-macOS-arm64.dmg](https://github.com/RunshengShang/LIA/raw/refs/heads/main/LIA-1.0.0-macOS-arm64.dmg?download=) |
| Desktop | macOS Intel | [LIA-1.0.0-macOS-x64.dmg](https://github.com/RunshengShang/LIA/raw/refs/heads/main/LIA-1.0.0-macOS-x64.dmg?download=) |
| Portable CLI | Windows x64, Linux x64, macOS Apple Silicon and Intel | [LIA.com](https://github.com/RunshengShang/LIA/raw/refs/heads/main/cli/LIA.com?download=) |
| CLI installer | Windows x64 | [LIA-1.0.0-cli-win-x64.zip](https://github.com/RunshengShang/LIA/raw/refs/heads/main/cli/LIA-1.0.0-cli-win-x64.zip?download=) |
| CLI installer | Linux x64 | [LIA-1.0.0-cli-linux-x64.tar.gz](https://github.com/RunshengShang/LIA/raw/refs/heads/main/cli/LIA-1.0.0-cli-linux-x64.tar.gz?download=) |

[Download the repository ZIP](https://github.com/RunshengShang/LIA/archive/refs/heads/main.zip) to get the source and all seven files.

## Repository layout

| Directory | Contents |
| --- | --- |
| [`kernel/`](kernel/) | Alignment and projection engine, Python CLI, C++ worker sources, and synthetic examples. |
| [`desktop/`](desktop/) | Electron desktop application, including the interface, job orchestration, and platform packaging scripts. |
| [`cli/`](cli/) | Portable LIA CLI and usage instructions. |

## Portable command-line interface

Use `LIA.com` to run LIA genome alignments from a terminal without building the kernel or installing Python or Conda. The same file includes the runtime for Windows x64, Linux x64, and macOS on Apple Silicon and Intel. See the [CLI guide](cli/README.md) for startup commands and a FASTA-to-PAF example.

## Run the command-line engine from source

Install the [kernel build dependencies](kernel/README.md#build-and-run), then run the synthetic example from the repository root:

```sh
python3 kernel/lia --query kernel/example/query.fa --target kernel/example/target.fa --output lia-result --search-mode Auto --output-format paf
```

The first run builds native workers for the host. See the [desktop guide](desktop/README.md) for development and packaging.

## License

All LIA-authored files in this repository, including the kernel and desktop application, are licensed under the [GNU General Public License, version 3 only](LICENSE) (`GPL-3.0-only`).

Third-party components retain their own [licenses and notices](kernel/core/licenses/).

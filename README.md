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

Use the links above to download the installers and [check their SHA-256 values](SHA256SUMS.txt). The Windows installer is unsigned. The two macOS builds use ad hoc signatures.

To get the application source, [download the repository ZIP](https://github.com/RunshengShang/LIA/archive/refs/heads/main.zip).

Windows 安装包未签名，两款 macOS 应用采用本地临时签名。请先核对 [SHA-256 校验值](SHA256SUMS.txt)。

## Chaining and plotting

In the desktop app, run **Alignment** with Query and Target FASTA files. Select **Chain alignments** on the result, choose a mapping mode under **Chaining** and submit. Chaining joins compatible local alignments into ordered chains. Existing projects and command-line options still work.

Open a chain, PAF, pairwise MAF or LIA result in the desktop app. Choose **Genome Plot**, **Chrom Plot** or **Tracks**. PDF and SVG share the same vector drawing. Choose PNG for a bitmap.

在桌面端运行**序列比对**，在结果中点击**构建比对链**，选择映射模式并提交。构链会将相互兼容的局部比对按顺序连接起来。旧项目和命令行参数仍可使用。

在桌面端打开已有结果。在**全基因组点图**、**染色体点图**或**比对轨道**中选择 PDF 或 SVG 即可导出矢量图。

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

Third-party components retain their own licenses. See the [kernel notices](kernel/core/licenses/) and [PDF and font licenses](desktop/ui/vendor/licenses.txt).

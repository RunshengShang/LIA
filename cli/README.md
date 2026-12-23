# LIA CLI 1.0.0

Download [`LIA.com`](https://github.com/RunshengShang/LIA/raw/refs/heads/main/cli/LIA.com?download=). The same file bundles LIA and its runtime for offline use on all three platforms. You do not need to install Python or Conda.

## Start LIA

| System | How to open LIA |
| --- | --- |
| Windows x64 | Double-click `LIA.com` to open Command Prompt. |
| Linux x64 with glibc | Open a terminal in the download folder and run `sh ./LIA.com`. |
| macOS 13 or later, Apple Silicon or Intel | Open a terminal in the download folder and run `sh ./LIA.com`. |

When the prompt opens, run `lia --version` to check that it reports `LIA1.0.0`, or run `lia --help` to see all options. The first launch extracts the tools into your user cache. Later launches reuse them.

## Install the Windows or Linux CLI

Download and extract the archive for your system. Run its installer from the extracted directory.

| System | Download | Install |
| --- | --- | --- |
| Windows x64 | [ZIP](https://github.com/RunshengShang/LIA/raw/refs/heads/main/cli/LIA-1.0.0-cli-win-x64.zip?download=) | `install.cmd` |
| Linux x64 with glibc | [tar.gz](https://github.com/RunshengShang/LIA/raw/refs/heads/main/cli/LIA-1.0.0-cli-linux-x64.tar.gz?download=) | `sh install.sh` |

Open a new terminal and run `lia --version`. Both installers set up `lia` for the current user and include its Python runtime. On Linux, the installer places `lia` in `~/.local/bin` and configures PATH for Bash, Zsh and POSIX shells when needed.

## Align two FASTA files

Place `query.fa` and `target.fa` in the working directory, or supply their full paths. Put quotes around paths that contain spaces.

```text
lia --query query.fa --target target.fa --output results --output-format paf
```

Open the `results` directory to find the PAF output. Enter `exit` to close the LIA session.

## Chaining · 构建比对链

To run Chaining after alignment, use a new output directory and add `--downstream-analysis`. The default one-to-one mapping writes `chained/downstream/primary.chain` if any chains are retained.

```sh
lia --query query.fa --target target.fa --output chained --search-mode Auto --output-format paf --downstream-analysis
```

在比对后构建比对链，请使用 `--downstream-analysis`。默认采用一对一模式。如果保留了比对链，可以用桌面端打开 `chained/downstream/primary.chain`。原有命令行选项保持不变。

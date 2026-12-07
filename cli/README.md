# LIA CLI 1.0.0

Open [`LIA.com`](LIA.com) on GitHub and use the download button to save the file. The same file bundles LIA and its runtime for offline use on all three platforms. You do not need to install Python or Conda.

## Start LIA

| System | How to open LIA |
| --- | --- |
| Windows x64 | Double-click `LIA.com` to open Command Prompt. |
| Linux x64 with glibc | Open a terminal in the download folder and run `sh ./LIA.com`. |
| macOS 13 or later, Apple Silicon or Intel | Open a terminal in the download folder and run `sh ./LIA.com`. |

When the prompt opens, run `lia --version` to check that it reports `LIA1.0.0`, or run `lia --help` to see all options. The first launch extracts the tools into your user cache. Later launches reuse them.

## Align two FASTA files

Place `query.fa` and `target.fa` in the working directory, or supply their full paths. Put quotes around paths that contain spaces.

```text
lia --query query.fa --target target.fa --output results --output-format paf
```

Open the `results` directory to find the PAF output. Enter `exit` to close the LIA session.

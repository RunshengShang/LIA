# LIA

LIA is a comparative genomics toolkit for genome alignment, coordinate projection, and visualization.

| Directory | Contents |
| --- | --- |
| [`kernel/`](kernel/) | Alignment and projection engine, Python CLI, C++ worker sources, and synthetic examples. |
| [`desktop/`](desktop/) | Electron desktop application, including the interface, job orchestration, and platform packaging scripts. |

## Run the command-line engine

Install the [kernel build dependencies](kernel/README.md#build-and-run), then run the synthetic example from the repository root:

```sh
python3 kernel/lia --query kernel/example/query.fa --target kernel/example/target.fa --output lia-result --search-mode Auto --output-format paf
```

The first run builds native workers for the host. See the [desktop guide](desktop/README.md) for development and packaging.

## License notices

The kernel includes the [Apache 2.0 license text](kernel/core/LICENSE) and [third-party notices](kernel/core/licenses/).

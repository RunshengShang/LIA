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

## License

LIA-authored code and documentation are available under the [LIA Noncommercial Research and Education License](LICENSE). It permits eligible nonprofit institutions to use, modify, and share LIA for noncommercial purposes. Redistribution must be free, and commercial use or integration requires separate written permission.

Third-party components retain their own [licenses and notices](kernel/core/licenses/). The [kernel's bundled license file](kernel/core/LICENSE) retains the Apache 2.0 text for materials under that license.

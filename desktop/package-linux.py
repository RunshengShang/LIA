#!/usr/bin/env python3
"""Build a Debian x86-64 LIA 1.0.0 desktop package."""

import argparse, hashlib, json, pathlib, re, shutil, subprocess, tempfile


def copy(source, dest):
    if source.is_symlink() or not source.exists():
        raise ValueError(f"Unexpected or missing payload: {source}")
    if source.is_dir():
        if any(p.is_symlink() for p in source.rglob("*")):
            raise ValueError(f"Unexpected symlink in {source}")
        shutil.copytree(source, dest)
    else:
        shutil.copy2(source, dest)


def stage(p, root):
    desktop = pathlib.Path(__file__).resolve().parent
    src = desktop / "node_modules/electron/dist"
    required = json.loads((desktop / "package.json").read_text())["devDependencies"]["electron"]
    if (src / "version").read_text().strip() != required:
        raise ValueError("Electron version does not match package.json")
    binary = (src / "electron").open("rb").read(20)
    if binary[:6] != b"\x7fELF\x02\x01" or int.from_bytes(binary[18:20], "little") != 62:
        raise ValueError("Electron must be a Linux x86-64 build")
    target = root / "opt/lia"
    target.parent.mkdir(parents=True)
    copy(src, target)
    (target / "electron").rename(target / "lia")
    # Don't use setuid or --no-sandbox. Preview needs Chromium user namespaces
    # permitted by the host's platform policy.
    (target / "chrome-sandbox").chmod(0o755)
    (target / "resources/default_app.asar").unlink(missing_ok=True)
    app = target / "resources/app"
    app.mkdir()
    modules = "main.cjs task-preferences.cjs lia-format-export.py job-timing.cjs preload.cjs engine.cjs registry.cjs projection-registry.cjs projection-results.cjs downstream-s93.cjs ucsc-best-chain.cjs ucsc-projection-job.cjs ucsc-release.cjs linux-engine.cjs local-job.cjs command-export.cjs linux-rerun.cjs track-worker.cjs track-reader.cjs comparison-worker.cjs comparison-io.cjs comparison-stats.cjs identity-profile.cjs fasta-tools.cjs fasta-stats-worker.cjs utilities.cjs batch.cjs batch-schedule.cjs remote.cjs remote-runner.py saved-ssh.py package.json ui".split()
    for name in modules:
        copy(desktop / name, app / name)
    latest = desktop.parent / "LIA1.0.0"
    license_file = latest / "core/LICENSE"
    if not (latest / "lia").is_file():
        latest = desktop.parent / "kernel"
        license_file = desktop.parent / "LICENSE"
    runtime = target / "resources/LIA1.0.0"
    (runtime / "runtime").mkdir(parents=True)
    copy(latest / "lia", runtime / "lia")
    (runtime / "lib").mkdir()
    for f in sorted((latest / "lib").glob("*.py")):
        copy(f, runtime / "lib" / f.name)
    for name in ["auto-model", "linux-x64"]:
        copy(latest / "runtime" / name, runtime / "runtime" / name)
    copy(license_file, runtime / "LICENSE")
    copy(latest / "core/licenses", runtime / "licenses")
    receipt = json.loads((runtime / "runtime/linux-x64/sha256.json").read_text())
    workers = {
        "lia-medium",
        "lia-high",
        "lia-max",
        "lia-lite",
        "lia-sketch",
        "lia-project",
        "lia-downstream",
        "raw-profiled",
        "adaptive-selector",
        "directional-selector",
        "coherence-filter",
        "raw-rescue",
        "raw-retain",
    }
    if set(receipt) != workers:
        raise ValueError("Incomplete LIA 1.0.0 binary manifest")
    for name, digest in receipt.items():
        binary = runtime / "runtime/linux-x64" / name
        with binary.open("rb") as f:
            if hashlib.file_digest(f, "sha256").hexdigest() != digest:
                raise ValueError(f"LIA 1.0.0 binary checksum mismatch: {name}")
        with binary.open("rb") as f:
            head = f.read(20)
            if head[:6] != b"\x7fELF\x02\x01" or head[18:20] != b"\x3e\x00":
                raise ValueError(f"Invalid LIA Linux amd64 worker: {name}")
    subprocess.run(
        ["/usr/bin/python3", "-I", runtime / "lia", "--version"],
        check=True,
        stdout=subprocess.PIPE,
        text=True,
    )
    commands = root / "usr/bin"
    icons = root / "usr/share/icons/hicolor/256x256/apps"
    entries = root / "usr/share/applications"
    for folder in [commands, icons, entries]:
        folder.mkdir(parents=True)
    (commands / "lia").symlink_to("/opt/lia/lia")
    copy(app / "ui/assets/lia.png", icons / "lia.png")
    (entries / "lia.desktop").write_text(
        "[Desktop Entry]\nType=Application\nName=LIA\nComment=Comparative genomics workstation\nExec=/opt/lia/lia\nIcon=lia\nTerminal=false\nCategories=Science;Biology;\n"
    )
    control = root / "DEBIAN"
    control.mkdir()
    size = (
        sum(f.stat().st_size for f in root.rglob("*") if f.is_file() and not f.is_symlink()) // 1024
    )
    deps = "libc6, libglib2.0-0t64, libnspr4, libnss3, libatk1.0-0t64, libatk-bridge2.0-0t64, libcups2t64, libdbus-1-3, libcairo2, libgtk-3-0t64, libpango-1.0-0, libx11-6, libxcomposite1, libxdamage1, libxext6, libxfixes3, libxrandr2, libgbm1, libexpat1, libxcb1, libxkbcommon0, libudev1, libasound2t64, libatspi2.0-0t64, libatomic1, python3 (>= 3.9), util-linux, libstdc++6, libgcc-s1, zlib1g, libzstd1, liblzma5, libssl3t64"
    (control / "control").write_text(f"""Package: lia
Version: {p.version}
Section: science
Priority: optional
Architecture: amd64
Maintainer: LIA Maintainers <lia@local>
Installed-Size: {size}
Depends: {deps}
Recommends: openssh-client, fonts-noto-cjk
Description: LIA comparative genomics workstation
 Desktop frontend for local comparative genome alignment and visualization.
 Built for Debian 13 amd64; requires a graphical session and Chromium
 user namespace sandbox support.
""")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=pathlib.Path, required=True)
    parser.add_argument("--version", default="1.0.0")
    args = parser.parse_args()
    if not re.fullmatch(r"[0-9][0-9A-Za-z.+~:-]*", args.version):
        raise ValueError("Invalid Debian version")
    out = args.output.absolute()
    if out.suffix != ".deb" or out.exists():
        raise ValueError("Choose a new .deb path")
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="lia-deb-", dir=out.parent) as tmp:
        root = pathlib.Path(tmp) / "root"
        stage(args, root)
        deb = pathlib.Path(tmp) / "lia.deb"
        subprocess.run(
            ["dpkg-deb", "--root-owner-group", "-Zzstd", "-z12", "--build", root, deb], check=True
        )
        out.hardlink_to(deb)  # fail rather than replacing an existing package
    with out.open("rb") as f:
        digest = hashlib.file_digest(f, "sha256").hexdigest()
    print(f"{digest}  {out.name}")


if __name__ == "__main__":
    main()

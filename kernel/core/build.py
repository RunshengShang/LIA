"""Internal host compiler. Publish only a complete set of workers."""

import argparse
import concurrent.futures as futures
import hashlib
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
import tempfile

parser = argparse.ArgumentParser(description="Build LIA native workers.")
parser.add_argument(
    "--prefix", type=Path,
    help="Install relocatable workers under PREFIX/libexec/lia using libraries in PREFIX/lib.",
)
prefix = parser.parse_args().prefix
if prefix is not None:
    if sys.platform not in ("linux", "darwin"):
        parser.error("--prefix requires Linux or macOS")
    prefix = prefix.absolute()

core = Path(__file__).resolve().parent
os.chdir(core)
root = core.parent
win = os.name == "nt"
mac = sys.platform == "darwin"
arch = {"amd64": "x64", "x86_64": "x64", "aarch64": "arm64"}.get(
    platform.machine().lower(), platform.machine().lower()
)
host = sys.platform + "-" + arch
runtime = (prefix / "libexec" / "lia" if prefix else root) / "runtime"
dest = runtime / host
native = core / "platform"
ext = ".exe" if win else ""
if win and Path("C:/msys64/ucrt64/bin/g++.exe").exists():
    os.environ["PATH"] = "C:/msys64/ucrt64/bin;" + os.environ["PATH"]
cc = os.getenv("CC", "clang" if mac else "gcc")
cxx = os.getenv("CXX", "clang++" if mac else "g++")
flags = ["-O3", "-std=c++17", "-pthread", "-fno-fast-math", "-ffp-contract=off"]
includes = ["-Isearch", "-I.", "-I../third_party/boost-headers"]
link = ["-static", "-s"] if win else []
if prefix:
    libdir = prefix / "lib"
    includes.append(f"-I{prefix / 'include'}")
    flags.append(f"-ffile-prefix-map={prefix}=.")
    link.append(f"-L{libdir}")
    origin = "@loader_path" if mac else "$ORIGIN"
    rpath = f"{origin}/{os.path.relpath(libdir, dest)}"
    if mac:
        link.extend(["-Wl,-headerpad_max_install_names", f"-Wl,-rpath,{rpath}"])
elif mac:
    for lib in ["openssl@3", "xz", "zstd"]:
        brew_prefix = subprocess.check_output(["brew", "--prefix", lib], text=True).strip()
        includes.append("-I" + brew_prefix + "/include")
        link.append("-L" + brew_prefix + "/lib")


def run(args):
    subprocess.run(list(map(str, args)), check=True)


def finalize_worker(worker):
    if not mac:
        # Replace any absolute search paths injected by the compiler wrapper.
        run(["patchelf", "--set-rpath", rpath, worker])
        return

    # Some dylibs record an absolute install name even when linked with -L.
    changes = []
    libraries = subprocess.check_output(["otool", "-L", worker], text=True)
    for line in libraries.splitlines()[1:]:
        library = Path(line.strip().split(" (compatibility version", 1)[0])
        if library.is_relative_to(libdir):
            changes.extend(["-change", library, f"@rpath/{library.relative_to(libdir)}"])
    if changes:
        run(["install_name_tool", *changes, worker])
    run(["codesign", "--force", "--sign", "-", worker])


def build(tmp):
    out = tmp / "bin"
    out.mkdir()
    manifest = []
    if win:
        (tmp / "manifest.rc").write_text('1 24 "utf8.manifest"\n')
        manifest = [tmp / "manifest.o"]
        run(["windres", "-I", native, tmp / "manifest.rc", "-O", "coff", "-o", *manifest])

    def binary(name, source, extra=(), libs=()):
        print("Building", name, flush=True)
        run(
            [
                cxx,
                *flags,
                *extra,
                *includes,
                source,
                *manifest,
                *link,
                *libs,
                "-o",
                out / (name + ext),
            ]
        )

    shared = "engine/anchored_kernel engine/phase_kernel engine/region_kernel engine/region16_kernel refinement/packed_trace_sw refinement/batch_tail/affine_tail refinement/batch_tail/sensitive_chain".split()
    math = ["-fno-builtin-" + n for n in ("log", "log1p", "log2", "exp")]
    objs = []
    jobs = []
    with futures.ThreadPoolExecutor(max_workers=int(os.getenv("LIA_BUILD_JOBS", "2"))) as pool:
        for name in shared:
            obj = tmp / (Path(name).name + ".o")
            objs.append(obj)
            jobs.append(
                pool.submit(
                    run,
                    [
                        cxx,
                        *flags,
                        *math,
                        *includes,
                        "-DLIA_ENABLE_AVX2",
                        "-c",
                        "search/" + name + ".cpp",
                        "-o",
                        obj,
                    ],
                )
            )
        for name in ["kalloc", "nasw-sse", "nasw-tab"]:
            obj = tmp / (name + ".o")
            objs.append(obj)
            rename = ["-Dns_make_tables=lia_init_tables"] if name == "nasw-tab" else []
            jobs.append(
                pool.submit(
                    run,
                    [
                        cc,
                        "-O2",
                        "-std=c99",
                        *rename,
                        "-c",
                        "vendor/miniprot/" + name + ".c",
                        "-o",
                        obj,
                    ],
                )
            )
        for j in jobs:
            j.result()
        for tier in ["medium", "high", "max"]:
            entry = (
                "tiers/medium/engine/main.cpp"
                if tier == "medium"
                else "tiers/shared/engine/main.cpp"
            )
            tier_inc = (
                ["-Itiers/" + tier] if tier == "medium" else ["-Itiers/" + tier, "-Itiers/shared"]
            )
            jobs.append(
                pool.submit(
                    binary,
                    "lia-" + tier,
                    entry,
                    [*tier_inc, *math],
                    [*objs, "-lzstd", "-lz", "-llzma"],
                )
            )
        sources = {
            "lia-lite": "lite/lite",
            "lia-sketch": "sketch",
            "lia-project": "projection/project",
            "raw-profiled": "downstream/projection/project",
            "adaptive-selector": "downstream/selector/project",
            "directional-selector": "downstream/post/directional",
            "coherence-filter": "downstream/post/coherence",
            "raw-rescue": "downstream/post/rescue",
            "raw-retain": "downstream/post/retain",
        }
        for name, src in sources.items():
            extra = ["-Idownstream/projection"] if name in ("raw-rescue", "raw-retain") else []
            jobs.append(pool.submit(binary, name, src + ".cpp", extra))
        jobs.append(
            pool.submit(
                binary,
                "lia-downstream",
                "downstream/lia_downstream.cpp",
                [],
                ["-lbcrypt" if win else "-lcrypto"],
            )
        )
        if win:
            jobs.append(pool.submit(binary, "scheduler", native / "scheduler.cpp", ["-municode"]))
        for j in jobs:
            j.result()
    # The launcher verifies these exact bytes after installation.
    hashes = {}
    for worker in sorted(out.iterdir()):
        if prefix:
            finalize_worker(worker)
        hashes[worker.name] = hashlib.sha256(worker.read_bytes()).hexdigest()
    (out / "sha256.json").write_text(json.dumps(hashes, indent=2))
    if dest.exists():
        dest.rename(tmp / "previous")
    try:
        out.rename(dest)
    except OSError:
        if (tmp / "previous").exists():
            (tmp / "previous").rename(dest)
        raise


runtime.mkdir(parents=True, exist_ok=True)
lock = runtime / (host + ".building")
lock.mkdir()
try:
    with tempfile.TemporaryDirectory(dir=runtime) as work:
        build(Path(work))
finally:
    lock.rmdir()

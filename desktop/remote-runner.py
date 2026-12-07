"""Small Linux-side adapter for the desktop app. Executed over SSH."""

import gzip
import hashlib
import json
import os
import platform
import re
import select
import shutil
import signal
import socket
import subprocess
import sys
import tempfile
import time


FASTA = re.compile(r"\.(fa|fasta|fna|fas|fsa)(\.gz)?$", re.I)


def fasta_open(file):
    return gzip.open(file, "rb") if file.lower().endswith(".gz") else open(file, "rb")


def metadata(file, root):
    stat = os.stat(file)
    return {
        "path": file,
        "name": os.path.basename(file),
        "label": os.path.relpath(file, root),
        "size": stat.st_size,
        "modified": str(stat.st_mtime_ns),
        "location": "server",
    }


def cpu_sample():
    rows = {}
    with open("/proc/stat") as source:
        for line in source:
            name, *fields = line.split()
            if not name.startswith("cpu") or not name[3:].isdigit():
                continue
            times = list(map(int, fields[:8]))
            rows[int(name[3:])] = (sum(times), times[3] + times[4])
    return rows


def usage(cpus):
    wanted = set(map(int, cpus.split(","))) if cpus else set()
    before = cpu_sample()
    time.sleep(0.45)
    after = cpu_sample()

    def busy(ids):
        relevant = set(before).intersection(after, ids)
        total = sum(after[i][0] - before[i][0] for i in relevant)
        idle = sum(after[i][1] - before[i][1] for i in relevant)
        return max(0, min(100, round(100 * (1 - idle / total)))) if total > 0 else None

    memory = {}
    with open("/proc/meminfo") as source:
        for line in source:
            key, value = line.split(":", 1)
            if key in ("MemTotal", "MemAvailable", "MemFree"):
                memory[key] = int(value.split()[0]) * 1024
    total = memory["MemTotal"]
    return {
        "cpu": busy(after),
        "poolCpu": busy(wanted),
        "memoryTotal": total,
        "memoryUsed": total - memory.get("MemAvailable", memory["MemFree"]),
    }


def install_kernel(staged, target, expected, preferred):
    if platform.machine() != "x86_64":
        raise ValueError("The bundled kernel requires Linux x86-64.")
    candidates = [preferred] if preferred else []
    candidates += ["python3." + str(i) for i in range(15, 8, -1)] + ["python3"]
    python = None
    for candidate in candidates:
        binary = shutil.which(candidate)
        if (
            binary
            and subprocess.run(
                [binary, "-c", "import sys; sys.exit(sys.version_info < (3, 9))"],
                stdout=subprocess.DEVNULL,
                stderr=subprocess.DEVNULL,
            ).returncode
            == 0
        ):
            python = binary
            break
    if python is None:
        raise ValueError(
            "Python 3.9 or later is required. Configure its absolute path and reconnect."
        )

    def checksum(file):
        digest = hashlib.sha256()
        with open(file, "rb") as stream:
            for chunk in iter(lambda: stream.read(1024 * 1024), b""):
                digest.update(chunk)
        return digest.hexdigest()

    if checksum(staged) != expected:
        raise ValueError("Uploaded LIA kernel checksum does not match.")
    os.chmod(staged, 0o755)
    version = (
        subprocess.check_output([python, staged, "--version"], stderr=subprocess.STDOUT, timeout=45)
        .decode("utf-8", "replace")
        .strip()
    )
    if version not in ("LIA1.0.0", "LIA 1.0.0"):
        raise ValueError("Unexpected LIA kernel version: " + version)
    try:
        os.link(staged, target)
    except FileExistsError:
        if not os.path.isfile(target) or checksum(target) != expected:
            raise ValueError("Existing installation differs: " + target)
    os.unlink(staged)
    return {"engine": target, "enginePython": python, "version": version, "sha256": expected}


def probe(root, engine, python):
    if not os.path.isdir(root):
        raise ValueError("Working directory does not exist: " + root)
    ids = sorted(os.sched_getaffinity(0))
    before = cpu_sample()
    time.sleep(0.2)
    after = cpu_sample()
    groups = {}
    for cpu in ids:
        sibling_path = "/sys/devices/system/cpu/cpu{}/topology/thread_siblings_list".format(cpu)
        try:
            with open(sibling_path) as source:
                key = source.read().strip() or str(cpu)
        except OSError:
            key = str(cpu)
        total = after[cpu][0] - before[cpu][0]
        idle = after[cpu][1] - before[cpu][1]
        busy = round(100 * (1 - idle / total)) if total > 0 else None
        groups.setdefault(key, []).append({"id": cpu, "busy": busy})
    cores = [{"id": str(threads[0]["id"]), "threads": threads} for threads in groups.values()]
    preferred = min(
        cores,
        key=lambda core: (
            sum(t["busy"] if t["busy"] is not None else 100 for t in core["threads"])
            / len(core["threads"])
        ),
    )
    ready = bool(
        engine
        and os.path.isfile(engine)
        and os.access(engine, os.R_OK)
        and (shutil.which(python) if python else os.access(engine, os.X_OK))
    )
    return {
        "hostname": socket.gethostname(),
        "directory": os.path.realpath(root),
        "logical": len(ids),
        "cores": cores,
        "recommended": [thread["id"] for thread in preferred["threads"]],
        "engineReady": ready,
        "writable": os.access(root, os.W_OK),
    }


def scan(root):
    files, unreadable = [], []
    if not os.path.isdir(root):
        raise ValueError("Directory does not exist: " + root)
    for directory, dirs, names in os.walk(
        root, onerror=lambda error: unreadable.append(error.filename)
    ):
        dirs[:] = sorted(name for name in dirs if name != ".lia-desktop")
        for name in sorted(names):
            file = os.path.join(directory, name)
            if not FASTA.search(name) or not os.path.isfile(file):
                continue
            try:
                with fasta_open(file) as source:
                    if not re.match(rb"\s*>\s*\S", source.read(8192).lstrip(b"\xef\xbb\xbf")):
                        raise ValueError("Invalid FASTA header")
                files.append(metadata(file, root))
            except (OSError, ValueError, EOFError):
                unreadable.append(os.path.relpath(file, root))
    return {"files": files, "unreadable": unreadable}


def list_directory(root):
    entries = []
    with os.scandir(root) as cursor:
        for item in cursor:
            try:
                if item.is_dir():
                    entries.append({"name": item.name, "path": item.path, "directory": True})
                elif item.is_file():
                    entries.append(metadata(item.path, root))
            except OSError:
                continue
    return sorted(
        entries, key=lambda item: (not item.get("directory", False), item["name"].casefold())
    )


def stop(process):
    try:
        os.killpg(process.pid, signal.SIGTERM)
        process.wait(timeout=2)
    except ProcessLookupError:
        pass
    except subprocess.TimeoutExpired:
        os.killpg(process.pid, signal.SIGKILL)
        process.wait()


def watch(command, **options):
    def disconnected(*args):
        raise InterruptedError("SSH session closed.")

    for sig in (signal.SIGHUP, signal.SIGTERM, signal.SIGINT):
        signal.signal(sig, disconnected)
    process = subprocess.Popen(command, stdin=subprocess.DEVNULL, start_new_session=True, **options)
    try:
        while process.poll() is None:
            if select.select([sys.stdin], [], [], 0.2)[0] and not os.read(0, 1):
                disconnected()
    except BaseException:
        stop(process)
        raise
    return process.returncode


def run(request):
    root = request["root"]
    os.mkdir(root)
    cpus = request["cpus"]
    if not cpus or not set(cpus).issubset(os.sched_getaffinity(0)):
        raise ValueError("Selected CPUs are no longer available.")
    os.sched_setaffinity(0, cpus)

    # Signals and a closed SSH stdin both stop the managed process group.
    def disconnected(*args):
        raise InterruptedError("SSH session closed.")

    for sig in (signal.SIGHUP, signal.SIGTERM, signal.SIGINT):
        signal.signal(sig, disconnected)
    with tempfile.TemporaryDirectory(dir=root) as scratch:
        inputs = []
        for index, expected in enumerate(request["inputs"]):
            file = expected["path"]
            if expected.get("modified"):
                actual = metadata(file, os.path.dirname(file))
                if actual["modified"] != expected["modified"] or actual["size"] != expected["size"]:
                    raise ValueError("Selected FASTA has changed: " + file)
            if file.lower().endswith(".gz"):
                target = os.path.join(scratch, str(index) + ".fa")
                with fasta_open(file) as source, open(target, "wb") as dest:
                    while True:
                        if select.select([sys.stdin], [], [], 0)[0] and not os.read(0, 1):
                            disconnected()
                        data = source.read(1024 * 1024)
                        if not data:
                            break
                        dest.write(data)
                file = target
            inputs.append(file)
        output = os.path.join(root, "result")
        command = ([request["python"]] if request["python"] else []) + [
            request["engine"],
            "--query",
            inputs[0],
            "--target",
            inputs[1],
            "--output",
            output,
            "--search-mode",
            request["tier"],
            "--load-mode",
            request["load"],
            "--threads",
            str(len(cpus)),
        ]
        with open(os.path.join(root, "kernel.log"), "wb", buffering=0) as log:
            code = watch(command, stdout=log, stderr=log)
        if code:
            with open(os.path.join(root, "kernel.log"), "rb") as log:
                log.seek(max(0, os.fstat(log.fileno()).st_size - 8192))
                sys.stderr.write(log.read().decode("utf-8", "replace"))
            return code
        if not os.path.isfile(os.path.join(output, "pairs.tsv")):
            raise ValueError("Alignment completed without pairs.tsv")
    return 0


def sizes(file):
    output = []
    name, count = None, 0
    with fasta_open(file) as source:
        for line in source:
            if name is None:
                line = line.lstrip(b"\xef\xbb\xbf")
            if line.startswith(b">"):
                if name is not None:
                    output.append([name, count])
                name, count = line[1:].split()[0].decode("utf-8"), 0
            else:
                count += len(re.sub(rb"\s+", b"", line))
    if name is not None:
        output.append([name, count])
    return output


def dispatch(action, args):
    if action == "probe":
        return probe(*args)
    if action == "usage":
        return usage(*args)
    if action == "install-kernel":
        return install_kernel(*args)
    if action == "scan":
        return scan(*args)
    if action == "list":
        return list_directory(*args)
    if action == "mkdir":
        os.makedirs(args[0], exist_ok=True)
    elif action == "sizes":
        return [sizes(file) for file in args]
    elif action == "publish":
        os.link(args[0], args[1])
        os.unlink(args[0])
    elif action == "remove":
        if os.path.exists(args[0]):
            os.unlink(args[0])
    elif action == "remove-inputs":
        directory = args[0]
        if not re.search(r"/\.lia-desktop/inputs/[0-9a-f-]{36}$", directory):
            raise ValueError("Invalid input staging path")
        if os.path.isdir(directory):
            shutil.rmtree(directory)
    else:
        raise ValueError("Unknown action")


if __name__ == "__main__":
    try:
        action, *args = sys.argv[1:]
        if action == "run":
            sys.exit(run(json.loads(args[0])))
        if action == "terminal":
            sys.exit(watch(["/bin/sh", "-c", args[0]]))
        print(json.dumps(dispatch(action, args)))
    except InterruptedError:
        sys.exit(130)
    except (OSError, ValueError, subprocess.SubprocessError) as error:
        sys.exit(str(error))

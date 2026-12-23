"""Run independent Windows reference batches without sharing mutable alignment caches."""

import re


def memory_available():
    try:
        import ctypes
    except ImportError:
        return False
    # MEMORYSTATUSEX has two DWORDs followed by seven 64-bit values.
    class MemoryStatus(ctypes.Structure):
        _fields_ = [
            ("length", ctypes.c_uint32), ("load", ctypes.c_uint32),
            ("physical", ctypes.c_uint64), ("free_physical", ctypes.c_uint64),
            ("commit", ctypes.c_uint64), ("free_commit", ctypes.c_uint64),
            ("virtual", ctypes.c_uint64), ("free_virtual", ctypes.c_uint64),
            ("extended", ctypes.c_uint64),
        ]

    status = MemoryStatus()
    status.length = ctypes.sizeof(status)
    return bool(ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(status))) and min(
        status.free_physical, status.free_commit
    ) >= 4 * 1024**3


def partition(data):
    # Split only between complete records. Preserve the original bytes (including
    # CRLF), headers, and order. The native loader still performs validation.
    if b"\n>" not in data or not data.removeprefix(b"\xef\xbb\xbf").startswith(b">"):
        return None
    if data.count(b"\n>") >= 128:
        return None
    ends = [m.start() + 1 for m in re.finditer(b"\n>", data)] + [len(data)]
    boundary = min(ends[:-1], key=lambda p: abs(2 * p - len(data)))
    if min(boundary, len(data) - boundary) < max(16384, len(data) // 5):
        return None
    # With one dominant record it is generally better to use all threads on it.
    if len(ends) > 2 and any(2 * (b - a) > len(data) for a, b in zip([0] + ends, ends)):
        return None
    return boundary, ends.index(boundary) + 1, len(ends)


def join_results(folders, side, count, cut, size, result):
    # Use the native manifests as the source of identifiers. Return to the
    # original query-major ordinal numbering, independent of completion order.
    qnames, tnames = {}, {}
    result.mkdir()
    for folder, first, width in zip(folders, (0, cut), (cut, size - cut)):
        nq, nt = (width, count) if side == "query" else (count, width)
        with (folder / "pairs.tsv").open("rb") as index:
            if index.readline().rstrip(b"\r\n") != b"query\ttarget\toutput":
                raise ValueError("Missing pair index")
            for q in range(1, nq + 1):
                for t in range(1, nt + 1):
                    qname, tname, file = index.readline().rstrip(b"\r\n").split(b"\t")
                    qi = q + (first if side == "query" else 0)
                    ti = t + (first if side == "target" else 0)
                    src = f"q{q}_t{t}.general"
                    if (
                        qnames.setdefault(qi, qname) != qname
                        or tnames.setdefault(ti, tname) != tname
                        or file != src.encode()
                    ):
                        raise ValueError("Inconsistent pair index")
                    (folder / src).rename(result / f"q{qi}_t{ti}.general")
            if index.read(1):
                raise ValueError("Unexpected pair index row")
    if any(len(set(names.values())) != len(names) for names in (qnames, tnames)):
        raise ValueError("Duplicate FASTA identifier")
    with (result / "pairs.tsv").open("xb") as out:
        out.write(b"query\ttarget\toutput\r\n")
        for q, qname in qnames.items():
            for t, tname in tnames.items():
                file = f"q{q}_t{t}.general".encode()
                out.write(b"\t".join((qname, tname, file)) + b"\r\n")


def run(worker, name, side, ref, other, threads, work, result, env):
    if threads < 4 or ref.stat().st_size + other.stat().st_size > 4 * 1024**2:
        return False
    data = ref.read_bytes()
    split = partition(data)
    if not split or not memory_available():
        return False
    boundary, cut, size = split
    # The partner assembly is kept whole in both processes so that its
    # masking, preload and seed-demand decisions remain unchanged.
    partners = other.read_bytes()
    count = 1 + partners.count(b"\n>")
    if count * size > 4096 or not partners.removeprefix(b"\xef\xbb\xbf").startswith(b">"):
        return False

    def align(i, body, budget):
        part = work / f"refs{i}.fa"
        part.write_bytes(body)
        worker(name, "1vsall", side, part, budget, work / f"lane{i}", other, env=env)

    from concurrent.futures import ThreadPoolExecutor

    with ThreadPoolExecutor(max_workers=1) as pool:
        second = pool.submit(align, 1, data[boundary:], threads // 2)
        align(0, data[:boundary], threads - threads // 2)
        second.result()
    join_results([work / "lane0/1", work / "lane1/1"], side, count, cut, size, result)
    return True

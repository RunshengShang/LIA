#!/usr/bin/env python3
"""Portable CLI checks; pass a compiled converter or let this build with CXX."""

from pathlib import Path
import os
import random
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent


def fixture(root, rows):
    # Independent plus/minus expected paired information is computed by
    # expanding raw traversal in *forward coordinates* before reorientation.
    rng = random.Random(20261129)
    alphabet = "ACGTagctURnN"
    ref = "".join(rng.choices(alphabet, k=155))
    cmp = "".join(rng.choices(alphabet, k=173))
    ref_fa, cmp_fa = (root / "ref.fa", root / "cmp.fa")
    ref_fa.write_bytes(
        (
            ">ref annotation\r\n"
            + "\r\n".join(ref[i : i + 9] for i in range(0, len(ref), 9))
            + "\r\n>unmatched\r\nAAA\r\n"
        ).encode()
    )
    cmp_fa.write_text(">cmp\n" + "\n".join(cmp[i : i + 11] for i in range(0, len(cmp), 11)) + "\n")
    src = root / "general"
    src.mkdir()
    raw = src / "data.txt"
    (src / "nohits.txt").touch()
    (src / "pairs.tsv").write_text(
        "query\ttarget\toutput\nref\tcmp\tdata.txt\nunmatched\tcmp\tnohits.txt\n"
    )
    with raw.open("w") as f:
        for t_start, q_start, strand, ops in rows:
            cigar = "".join(str(n) + op for n, op in ops)
            t_end = t_start + sum(n for n, op in ops if op != "d")
            q_end = q_start + sum(n for n, op in ops if op != "i")
            f.write(f"100\tref\t{t_start}\t{t_end}\t{strand}\tcmp\t{q_start}\t{q_end}\t{cigar}\n")
    return (src, ref_fa, cmp_fa), (ref, cmp)


def expected(row, ref, cmp):
    t_start, q_start, strand, ops = row
    t_end = t_start + sum(n for n, op in ops if op != "d")
    li = t_start if strand == "+" else t_end - 1
    ri = q_start
    pairs = []
    for n, op in ops:
        for _ in range(n):
            if op == "m":
                pairs.append((li, ri))
            if op != "d":
                li += 1 if strand == "+" else -1
            if op != "i":
                ri += 1
    pairs.sort()
    if not pairs:
        return None
    t_start = pairs[0][0]
    t_end = pairs[-1][0] + 1
    q_start = min(r for _, r in pairs)
    q_end = max(r for _, r in pairs) + 1
    blocks = []
    counts = [0, 0, 0, 0]
    q_n = len(cmp)
    for a, r in pairs:
        b = r if strand == "+" else q_n - 1 - r
        if blocks and a == blocks[-1][0] + blocks[-1][2] and b == blocks[-1][1] + blocks[-1][2]:
            blocks[-1][2] += 1
        else:
            blocks.append([a, b, 1])
        x, y = ref[a].upper(), cmp[r].upper()
        if strand == "-":
            y = {"A": "T", "C": "G", "G": "C", "T": "A", "U": "A"}.get(y, "N")
        if x not in "ACGTU" or y not in "ACGTU":
            counts[3] += 1
        elif x != y:
            counts[1] += 1
        elif ref[a].islower() or cmp[r].islower():
            counts[2] += 1
        else:
            counts[0] += 1
    t_gaps, q_gaps = [], []
    for (at, aq, n), (bt, bq, _) in zip(blocks, blocks[1:]):
        t_gaps.append(bt - at - n)
        q_gaps.append(bq - aq - n)
    col = lambda i: "".join(f"{b[i]}," for b in blocks)
    return tuple(
        map(
            str,
            [
                *counts,
                sum(g > 0 for g in q_gaps),
                sum(q_gaps),
                sum(g > 0 for g in t_gaps),
                sum(t_gaps),
                strand,
                "cmp",
                q_n,
                q_start,
                q_end,
                "ref",
                len(ref),
                t_start,
                t_end,
                len(blocks),
                col(2),
                col(1),
                col(0),
            ],
        )
    )


def run(bin, files, out):
    return subprocess.run([str(bin), *map(str, files), str(out)], capture_output=True, text=True)


with tempfile.TemporaryDirectory(prefix="lia-psl-") as tmp:
    root = Path(tmp)
    binary = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else root / "lia-general-to-psl"
    if len(sys.argv) == 1:
        subprocess.run(
            [
                os.environ.get("CXX", "g++"),
                "-std=c++17",
                "-O2",
                "-Wall",
                "-Wextra",
                "-Werror",
                str(HERE / "general_to_psl.cpp"),
                "-o",
                str(binary),
            ],
            check=True,
        )
    rng = random.Random(21)
    shapes = [
        [(2, "d"), (3, "i"), (2, "m"), (1, "m"), (4, "i"), (3, "d"), (3, "m"), (1, "d"), (2, "i")],
        [(3, "i"), (3, "d")],
        [(9, "m")],
        [(2, "m"), (1, "d"), (1, "i"), (1, "d"), (3, "m")],
    ]
    for _ in range(80):
        ops = [(rng.randrange(1, 7), rng.choice("mid")) for _ in range(rng.randrange(1, 12))]
        if sum(n for n, a in ops if a != "d") and sum(n for n, a in ops if a != "i"):
            shapes.append(ops)
    rows = [
        (4 + i % 5, 7 + i % 3, strand, shape) for i, shape in enumerate(shapes) for strand in "+-"
    ]
    files, seqs = fixture(root, rows)
    out = root / "out"
    result = run(binary, files, out)
    assert result.returncode == 0, result.stderr
    assert (out / "target.chrom.sizes").read_text() == "ref\t155\nunmatched\t3\n"
    assert (out / "query.chrom.sizes").read_text() == "cmp\t173\n"
    actual = [tuple(s.split("\t")) for s in (out / "alignments.psl").read_text().splitlines()]
    exp = [r for row in rows if (r := expected(row, *seqs)) is not None]
    assert actual == exp, next(
        (x for x in zip(actual, exp) if x[0] != x[1]), (len(actual), len(exp))
    )
    assert f"psl_rows\t{len(exp)}" in result.stdout
    assert f"rows_without_paired_columns\t{len(rows) - len(exp)}" in result.stdout
    old = (out / "alignments.psl").read_bytes()
    assert run(binary, files, out).returncode != 0
    assert (out / "alignments.psl").read_bytes() == old
    (files[0] / "data.txt").write_text("5\tref\t0\t3\t-\tcmp\t0\t5\t3m\n")
    bad = root / "invalid"
    result = run(binary, files, bad)
    assert result.returncode != 0 and not bad.exists() and "endpoints disagree" in result.stderr
    (files[0] / "data.txt").write_text("")
    empty = root / "empty"
    result = run(binary, files, empty)
    assert result.returncode == 0 and (empty / "alignments.psl").stat().st_size == 0
    assert "psl_rows\t0" in result.stdout and "successful empty PSL" in result.stderr
    files[2].write_text(">cmp\nACT-G\n")
    result = run(binary, files, root / "invalid-fa")
    assert result.returncode != 0 and "Nonalphabetic FASTA" in result.stderr
    print(
        f"Verified {len(exp)} plus/minus PSL rows vs independent expanded-coordinate oracle, malformed input and no-hit handling."
    )

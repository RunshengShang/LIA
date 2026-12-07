"""Regression tests against the actual final native chain writer."""

import json
import subprocess
import sys
import tempfile
from pathlib import Path

header = "reference\tstart\tend\ttarget\tstrand\toriented_start\toriented_end\tnode\tprevious\tedge"


def run(exe, rows, size):
    with tempfile.TemporaryDirectory() as temp:
        src = Path(temp)
        (src / "sizes").write_text(f"A {size}\n")
        with (
            (src / "primary-edges.tsv").open("w", newline="\n") as edges,
            (src / "primary.maf").open("w", newline="\n") as maf,
        ):
            print(header, file=edges)
            print("##maf version=1\n", file=maf)
            for i, (x, t, strand, y, n) in enumerate(rows):
                print("A", x, x + n, t, strand, y, y + n, i + 1, i, "start", sep="\t", file=edges)
                print(f"a\ns A {x} {n} + {size} " + "A" * n, file=maf)
                print(f"s {t} {y} {n} {strand} 9000000 " + "A" * n + "\n", file=maf)
        cmd = [exe, str(src), str(src / "sizes")]
        stats = json.loads(subprocess.check_output(cmd + [str(src / "out")]))
        assert stats == json.loads(subprocess.check_output(cmd + ["--survey"]))
        assert stats["retained_bp"] == sum(row[-1] for row in rows)
        assert (src / "out/primary.maf").read_bytes() == (src / "primary.maf").read_bytes()
        chains = []
        for record in (src / "out/primary.chain").read_text().strip().split("\n\n"):
            if not record:
                continue
            top, *lines = record.splitlines()
            h = top.split()
            x, y = int(h[5]), int(h[10])
            chain = []
            for line in lines:
                n, *d = map(int, line.split())
                chain.append((x, h[7], h[9], y, n))
                dx, dy = d or (0, 0)
                assert dx >= 0 and dy >= 0
                x += n + dx
                y += n + dy
            assert (x, y) == (int(h[6]), int(h[11]))
            assert sum(r[-1] for r in chain) == int(h[1])
            chains.append(chain)
        assert sorted(r for c in chains for r in c) == sorted(rows)
        return chains, stats


exe = sys.argv[1]
for sign in "+-":
    a = (0, "B", sign, 50, 100)
    inv = (110, "B", "-" if sign == "+" else "+", 500, 10)
    b = (150, "B", sign, 260, 100)
    rows = [a, inv, (130, "C", sign, 150, 10), b]
    chains, stats = run(exe, rows, 2000)
    assert [a, b] in chains and len(chains) == 3 and stats["n90"] == 200
    assert len(run(exe, rows, 900000)[0]) == 4
    assert len(run(exe, [a, inv, (150, "B", sign, 0, 30)], 2000)[0]) == 3
    assert len(run(exe, [a, (150, "B", sign, 6000000, 100)], 2000)[0]) == 2
assert run(exe, [], 2000)[1]["n90"] == 0
print("native chain writer tests passed")

"""Validate reverse-strand gaps and compare formats on the same FASTA pair."""

import hashlib
import io
import json
from pathlib import Path
import subprocess
import sys
import tempfile

root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(root / "lib"))
from formats import serialize

# Reverse-complement of the target segment is ACTT, query is ACGT.
row = "7\tq\t0\t4\t-\tt\t1\t5\t2m1i1d1m"


def example(fmt):
    return serialize(row, "q", "t", (0, 4), (4, 7), io.BytesIO(b"ACGTNAAGTNN"), fmt)


assert example("maf") == "a score=7\ns q 0 4 + 4 ACG-T\ns t 2 4 - 7 AC-TT\n\n"
assert example("paf") == "q\t4\t0\t4\t-\tt\t7\t1\t5\t3\t5\t255\tcg:Z:1M1D1I2M\tAS:i:7\n"


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


if len(sys.argv) > 1:
    query, target = sys.argv[1:3]
    entry = sys.argv[3:] or [sys.executable, root / "lia"]
    with tempfile.TemporaryDirectory() as tmp:
        report = {}
        for arg, fmt in [("gena", "general"), ("PAF", "paf"), ("maf", "maf")]:
            out = Path(tmp) / fmt
            subprocess.run(
                [
                    *entry,
                    "--query",
                    query,
                    "--target",
                    target,
                    "--output",
                    out,
                    "--search-mode",
                    "Auto",
                    "--output-format",
                    arg,
                    "--downstream-analysis",
                ],
                check=True,
            )
            pair = out / ("q1_t1." + fmt)
            assert pair.name in (out / "pairs.tsv").read_text(encoding="utf8")
            records = pair.read_text(encoding="utf8").splitlines()
            count = sum(s.startswith("a ") for s in records) if fmt == "maf" else len(records)
            assert count > 0
            assert fmt == "general" or not list(out.glob("*.general"))
            report[fmt] = dict(
                count=count, raw=digest(pair), chain=digest(out / "downstream/primary.chain")
            )
        assert len({v["count"] for v in report.values()}) == 1
        assert len({v["chain"] for v in report.values()}) == 1
        print(json.dumps(report))

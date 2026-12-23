"""Exercise Windows lane boundaries and publication without depending on host memory."""
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "lib"))
import reference_lanes as lanes


def fasta(names):
    return b"\xef\xbb\xbf" + b"\r\n".join(
        b">" + name + b" nested label\r\n" + b"ACgt" * 6000 for name in names
    )


class ReferenceLanes(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.work = Path(temp.name)
        self.ref = self.work / "ref.fa"
        self.ref.write_bytes(fasta([b"r1", b"r2", b"r3", b"r4", b"r5"]))
        self.other = self.work / "partners.fa"
        self.other.write_bytes(fasta(["一".encode(), b"p2"]))
        self.budgets = []

    def mock_worker(self, name, mode, side, part, threads, folder, other, env):
        self.assertEqual((mode, other, env), ("1vsall", self.other, {"marker": 1}))
        self.budgets.append(threads)
        dest = folder / "1"
        dest.mkdir(parents=True)
        def names(src):
            return [p.split()[0] for p in src.read_bytes().split(b">")[1:]]
        qs, ts = names(part), names(other)
        if side != "query":
            qs, ts = ts, qs
        with (dest / "pairs.tsv").open("xb") as out:
            out.write(b"query\ttarget\toutput\r\n")
            for q, qname in enumerate(qs, 1):
                for t, tname in enumerate(ts, 1):
                    filename = f"q{q}_t{t}.general"
                    (dest / filename).write_bytes(qname + b"\t" + tname)
                    out.write(b"\t".join([qname, tname, filename.encode()]) + b"\r\n")

    def schedule(self, side="target", n=7, memory=True):
        with patch.object(lanes, "memory_available", return_value=memory):
            return lanes.run(self.mock_worker, "lia-high", side, self.ref, self.other,
                             n, self.work, self.work / "result", {"marker": 1})

    def test_both_reference_sides(self):
        for side in ("query", "target"):
            with self.subTest(side=side), tempfile.TemporaryDirectory() as tmp:
                self.work = Path(tmp)
                self.budgets.clear()
                self.assertTrue(self.schedule(side))
                self.assertEqual(sorted(self.budgets), [3, 4])
                bodies = [(self.work / f"refs{i}.fa").read_bytes() for i in (0, 1)]
                self.assertEqual(b"".join(bodies), self.ref.read_bytes())
                out = self.work / "result"
                table = (out / "pairs.tsv").read_bytes().split(b"\r\n")
                self.assertEqual(len(table), 12)
                self.assertEqual(table[0], b"query\ttarget\toutput")
                self.assertEqual(table[-1], b"")
                qs, ts = [f"r{i}".encode() for i in range(1, 6)], ["一".encode(), b"p2"]
                if side == "target":
                    qs, ts = ts, qs
                for q, query in enumerate(qs, 1):
                    for t, target in enumerate(ts, 1):
                        filename = f"q{q}_t{t}.general"
                        self.assertEqual(table[(q-1)*len(ts)+t], b"\t".join([query,target,filename.encode()]))
                        self.assertEqual((out / filename).read_bytes(), query + b"\t" + target)

    def test_guardrails(self):
        self.assertFalse(self.schedule(n=3))
        self.assertFalse(self.schedule(memory=False))
        self.ref.write_bytes(fasta([b"a"]))
        self.assertFalse(self.schedule())
        self.ref.write_bytes(fasta([b"a", b"b", b"c"]) + b"A"*100000)
        self.assertFalse(self.schedule())
        self.ref.write_bytes(fasta([b"a", b"b"]) + b"A"*4194304)
        self.assertFalse(self.schedule())
        self.ref.write_bytes(fasta([b"a", b"b"]))
        self.other.write_bytes(b"".join(b">p%d\nAT\n" % i for i in range(2049)))
        self.assertFalse(self.schedule())
        self.assertFalse(self.budgets)
        self.assertFalse((self.work / "result").exists())

    def test_duplicate_across_boundary(self):
        self.ref.write_bytes(fasta([b"dup", b"dup"]))
        with self.assertRaisesRegex(ValueError, "Duplicate FASTA"):
            self.schedule()
        self.assertFalse((self.work / "result/pairs.tsv").exists())


if __name__ == "__main__":
    unittest.main()

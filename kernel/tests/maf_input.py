"""Run with `python tests/maf_input.py` from the LIA1.0.0 directory."""

import gzip
from pathlib import Path
import sys
import tempfile
import unittest


sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "lib"))
from maf_input import prepare_maf


def read_fasta(path):
    return {
        lines[0]: "".join(lines[1:])
        for record in path.read_text(encoding="utf-8").split(">")[1:]
        if (lines := record.splitlines())
    }


class MafInputTests(unittest.TestCase):
    def prepare(self, content, compressed=False):
        workspace = tempfile.TemporaryDirectory()
        self.addCleanup(workspace.cleanup)
        work = Path(workspace.name)
        path = work / "input"
        data = content.encode("utf-8")
        path.write_bytes(gzip.compress(data) if compressed else data)
        return prepare_maf(path, work)

    def test_strands_forward_coordinates_and_unequal_gapped_spans(self):
        for query_sign, target_sign in (("+", "+"), ("-", "+"), ("+", "-"), ("-", "-")):
            with self.subTest(query=query_sign, target=target_sign):
                raw, qfa, tfa = self.prepare(
                    f"##maf version=1\n\na score=1250.75 pass=2\n"
                    f"s q 2 6 {query_sign} 16 AA-CG--TC\ns t 3 7 {target_sign} 19 A-TCGGC-C"
                )
                qstart, qbases = (2, "AACGTC") if query_sign == "+" else (8, "GACGTT")
                tstart, tbases = (3, "ATCGGCC") if target_sign == "+" else (9, "GGCCGAT")
                cigar = "1m1i1d2m2d1i1m" if target_sign == "+" else "1m1i2d2m1d1i1m"
                strand = "+" if query_sign == target_sign else "-"
                expected = [
                    "-1359",
                    "q",
                    str(qstart),
                    str(qstart + 6),
                    strand,
                    "t",
                    str(tstart),
                    str(tstart + 7),
                    cigar,
                ]
                self.assertEqual((raw / "0-0.general").read_text().strip().split("\t"), expected)
                self.assertEqual(
                    read_fasta(qfa), {"q": "N" * qstart + qbases + "N" * (10 - qstart)}
                )
                self.assertEqual(
                    read_fasta(tfa), {"t": "N" * tstart + tbases + "N" * (12 - tstart)}
                )

    def test_missing_score_uses_native_substitution_and_affine_gap_costs(self):
        raw, _, _ = self.prepare(
            "a\ns q 2 6 + 16 AA-CG---TC\ns t 3 7 + 19 A-TCGG-C-C\n\n"
            "a\ns q 10 4 + 16 AGNX\ns t 12 4 + 19 GTNA\n"
        )
        first, second = (raw / "0-0.general").read_text().splitlines()
        self.assertEqual(first.split("\t")[::8], ["-1359", "1m1i1d2m2d1i1m"])
        self.assertEqual(second.split("\t")[::8], [str(-31 - 114 - 100 - 1000), "4m"])

    def test_maf_scores_do_not_change_score_in_native_units(self):
        blocks = "".join(
            f"a{attributes}\ns q 0 6 + 6 ACGTNX\ns t 0 6 + 6 ACGTNX\n\n"
            for attributes in ("", " score=0", " score=1250.75", " score=-1e9999999")
        )
        raw, _, _ = self.prepare("##maf version=1 scoring=probability\n\n" + blocks)
        rows = (raw / "0-0.general").read_text().splitlines()
        self.assertEqual(rows, ["-718\tq\t0\t6\t+\tt\t0\t6\t6m"] * 4)

    def test_gzip_aux_lines_overlaps_and_empty_pairs(self):
        raw, query, target = self.prepare(
            "\ufeff##maf version=1\r\n# generated test input\r\n\r\n"
            "a score=4.2e2\r\ns chr 1 4 + 18 agtc\r\ni chr N 0 C 0\r\n"
            "s chr 0 4 + 6 GACT\r\nq chr 9999\r\ne ignored 0 4 + 6 I\r\n\r\n"
            "a\r\ns chr 11 4 - 18 CCGA\r\ns t2 1 4 + 7 CCAA\r\n"
            "a\r\ns q2 1 4 + 6 GACT\r\ns chr 0 4 + 6 gact",
            compressed=True,
        )
        self.assertEqual(read_fasta(query), {"chr": "NAGTCGG" + "N" * 11, "q2": "NGACTN"})
        self.assertEqual(read_fasta(target), {"chr": "GACTNN", "t2": "NCCAANN"})
        self.assertEqual(
            (raw / "pairs.tsv").read_text().splitlines(),
            [
                "query\ttarget\toutput",
                "chr\tchr\t0-0.general",
                "chr\tt2\t0-1.general",
                "q2\tchr\t1-0.general",
                "q2\tt2\t1-1.general",
            ],
        )
        self.assertEqual((raw / "0-0.general").read_text().split("\t")[0], "-124")
        self.assertEqual((raw / "0-1.general").read_text().split("\t")[2:5], ["3", "7", "-"])
        self.assertEqual((raw / "1-1.general").read_bytes(), b"")

    def test_fasta_streams_unknown_regions_and_block_crossing_a_chunk(self):
        length = 3 * (1 << 20) + 7
        start = (1 << 20) - 1
        _, query, target = self.prepare(f"a\ns q {start} 4 + {length} ACGT\ns t 0 4 + 4 ACGT\n")
        reconstructed = read_fasta(query)["q"]
        self.assertEqual(len(reconstructed), length)
        self.assertEqual(reconstructed[start : start + 4], "ACGT")
        self.assertEqual(reconstructed.count("N"), length - 4)
        self.assertEqual(read_fasta(target), {"t": "ACGT"})

    def test_reject_inconsistent_source_coordinates_and_bases(self):
        base = "a\ns q 0 4 + 9 ACGT\ns t 0 4 + 9 ACGT\n\n"
        with self.assertRaisesRegex(ValueError, "conflicting aligned bases for q at offset 2"):
            self.prepare(base + "a\ns q 2 4 + 9 ATTT\ns t 4 4 + 9 ATTT\n")
        with self.assertRaisesRegex(ValueError, "conflicting aligned bases for t at offset 2"):
            self.prepare(base + "a\ns q 4 4 + 9 ACGT\ns t 3 4 - 9 AAAA\n")
        with self.assertRaisesRegex(ValueError, "inconsistent source length for q"):
            self.prepare(base + "a\ns q 4 4 + 10 ACGT\ns t 4 4 + 9 ACGT\n")

    def test_reject_malformed_or_unsupported_blocks(self):
        for content, message in (
            ("##maf version=1\n", "no pairwise alignment"),
            ("##maf version=2\na\n", "version 1"),
            ("a\ns q 0 1 + 6 A\ne t 0 1 + 6 C\n", "exactly two s rows"),
            ("a\ns q 0 1 + 6 A\ns t 0 1 + 6 A\ns u 0 1 + 6 A\n", "exactly two s rows"),
            ("a\ns q 5 2 + 6 AA\n", "invalid source span"),
            ("a\ns q 0 1 + 2147483648 A\n", "native coordinate limit"),
            ("a\ns q 0 2 + 6 A-\n", "declared ungapped size"),
            ("a\ns q 0 2 + 6 AA\ns t 0 1 + 6 A\n", "same gapped alignment width"),
            ("a\ns q 0 1 + 6 A-\ns t 0 1 + 6 -A\n", "no paired nucleotide columns"),
            ("a score=nan\ns q 0 1 + 6 A\ns t 0 1 + 6 A\n", "finite numeric alignment score"),
            ("a score=0 score=1\ns q 0 1 + 6 A\ns t 0 1 + 6 A\n", "finite numeric alignment score"),
        ):
            with self.subTest(content=content), self.assertRaisesRegex(ValueError, message):
                self.prepare(content)


if __name__ == "__main__":
    unittest.main()

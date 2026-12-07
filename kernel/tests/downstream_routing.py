"""Exercise integrated search, archived routing and the public primary output contract."""

import argparse
import csv
import hashlib
import json
from pathlib import Path
import random
import subprocess
import sys
import tempfile


def run(command, success=True):
    p = subprocess.run(command, capture_output=True, text=True)
    if (p.returncode == 0) != success:
        raise RuntimeError(f"{command}: exit {p.returncode}\n{p.stderr[-3000:]}")
    return p.stdout


def load(path):
    return json.loads(path.read_bytes())


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def quality(output, mode, tier):
    selection = load(output / "selection.json")
    summary = load(output / "projection.json")
    assert (
        selection["policy"]["upstream_search_mode"] == tier and selection["policy"]["mode"] == mode
    )
    assert summary["mode"] == mode and summary["search_mode"] == tier
    if mode == "one-to-one":
        rule = (output / "complete/weight-rule.tsv").read_text().strip()
        assert summary["weight_rule"] == rule and rule in (
            "original",
            "reciprocal-locus",
            "sparse-gap",
        )
        if tier == "Lite":
            assert rule == "original"
    rows = (output / "primary-edges.tsv").read_text().splitlines()[1:]
    paired = sum(int(r.split("\t")[2]) - int(r.split("\t")[1]) for r in rows)
    assert (
        len(rows) == summary["blocks"]
        and paired == selection["final_paired_bp"] == summary["selected_paired_bp"]
    )
    assert all(
        sha(output / n) == sha(output / "primary" / n)
        for n in ("primary.maf", "primary.chain", "primary-edges.tsv")
    )
    assert (output / "primary/weak-edges.tsv").exists() == (mode == "one-to-one")
    return {
        "search_mode": tier,
        "mode": mode,
        "paired_bp": paired,
        "blocks": len(rows),
        "primary_chain_sha256": sha(output / "primary.chain"),
        "primary_maf_sha256": sha(output / "primary.maf"),
    }


def compare_reference(output, reference):
    for folder in ("primary", "complete", "recovery-evidence"):
        a, b = output / folder, reference / folder
        assert a.exists() == b.exists()
        if not a.exists():
            continue
        assert sorted(f.name for f in a.iterdir()) == sorted(f.name for f in b.iterdir())
        for f in a.iterdir():
            other = b / f.name
            if f.name == "projection.json":
                av, bv = load(f), load(other)
                av.pop("seconds")
                bv.pop("seconds")
                assert av == bv
            elif f.name == "raw-evidence.tsv":

                def rows(file):
                    with file.open() as stream:
                        return [
                            {k: v for k, v in row.items() if k != "index_seconds"}
                            for row in csv.DictReader(stream, delimiter="\t")
                        ]

                assert rows(f) == rows(other)
            else:
                assert sha(f) == sha(other), f
    a, b = load(output / "selection.json"), load(reference / "selection.json")
    for key in (
        "policy",
        "metrics",
        "recovery",
        "coherence",
        "complete_paired_bp",
        "final_paired_bp",
    ):
        assert a[key] == b[key], key


def duplicate_check(entry, root):
    raw = root / "duplicate-general"
    raw.mkdir()
    fasta = []
    for prefix in ("q", "t"):
        path = root / (prefix + "-copies.fa")
        path.write_text("".join(f">{prefix}{i}\n" + "A" * 12000 + "\n" for i in range(2)))
        fasta.append(path)
    manifest = ["query\ttarget\toutput"]
    for i in range(2):
        for j in range(2):
            name = f"{i}-{j}.general"
            manifest.append(f"q{i}\tt{j}\t{name}")
            row = f"{300000 - 10000 * (i + j)}\tq{i}\t1000\t9000\t+\tt{j}\t1500\t9500\t8000m\n"
            (raw / name).write_text("" if i == j == 1 else row)
    (raw / "pairs.tsv").write_text("\n".join(manifest) + "\n")
    counts = {}
    for mode, expected in (
        ("one-to-one", (1, 1, 1)),
        ("query-to-many", (2, 1, 2)),
        ("target-to-many", (2, 2, 1)),
    ):
        out = root / ("copies-" + mode)
        run(
            [
                *entry,
                "--query",
                fasta[0],
                "--target",
                fasta[1],
                "--downstream-only",
                "--alignments",
                raw,
                "--downstream-mode",
                mode,
                "--output",
                out,
            ]
        )
        with (out / "primary-edges.tsv").open() as stream:
            rows = list(csv.DictReader(stream, delimiter="\t"))
        actual = len(rows), len({r["reference"] for r in rows}), len({r["target"] for r in rows})
        assert actual == expected and all(int(r["end"]) - int(r["start"]) == 8000 for r in rows)
        counts[mode] = sum(int(r["end"]) - int(r["start"]) for r in rows)
    return counts


def maf_routes(entry, root):
    # The same two named chromosomes supply dense, sparse and limited locus evidence.
    length = 128 * 8192
    bases = "ACGT" * 1536
    result = {}
    for count, rule in ((1, "original"), (12, "sparse-gap"), (80, "reciprocal-locus")):
        maf = root / f"evidence-{count}.maf"
        with maf.open("w") as out:
            out.write("##maf version=1\n\n")
            for i in range(count):
                start = i * 8192
                out.write(
                    f"a\ns q {start} {len(bases)} + {length} {bases}\n"
                    f"s t {start} {len(bases)} + {length} {bases}\n\n"
                )
        dest = root / f"maf-only-{count}"
        run([*entry, "--alignments", maf, "--output", dest, "--threads", "2"])
        stats = quality(dest, "one-to-one", "auto")
        assert stats["paired_bp"] == count * len(bases), stats
        assert load(dest / "projection.json")["weight_rule"] == rule
        result[rule] = stats["paired_bp"]
    return result


def check(launcher, reference=None):
    entry = [sys.executable, launcher]
    assert run([*entry, "--version"]).strip() == "LIA1.0.0"
    cases = []
    with tempfile.TemporaryDirectory(prefix="lia routing ") as tmp:
        root = Path(tmp)
        rng = random.Random(261)
        seq = "".join(rng.choices("ACGT", k=9000))
        q, t = root / "query.fa", root / "target.fa"
        q.write_text(">q\n" + seq + "\n")
        t.write_text(">t\n" + seq + "\n")
        common = ["--query", q, "--target", t, "--threads", "2"]
        for tier in ("Lite", "Medium", "High", "Max"):
            raw = root / tier
            run([*entry, *common, "--search-mode", tier, "--downstream-analysis", "--output", raw])
            assert load(raw / "search.json")["search_mode"] == tier
            for mode in ("one-to-one", "query-to-many", "target-to-many"):
                out = raw / "downstream" if mode == "one-to-one" else root / (tier + "-" + mode)
                if mode != "one-to-one":
                    run(
                        [
                            *entry,
                            *common,
                            "--downstream-only",
                            "--alignments",
                            raw,
                            "--downstream-mode",
                            mode,
                            "--output",
                            out,
                        ]
                    )
                result = quality(out, mode, tier)
                assert result["paired_bp"] > 0
                if reference:
                    ref = root / ("reference-" + tier + "-" + mode)
                    flags = [] if mode == "one-to-one" else ["--search-mode", tier]
                    run(
                        [
                            reference,
                            *common,
                            "--alignments",
                            raw,
                            "--downstream-mode",
                            mode,
                            *flags,
                            "--output",
                            ref,
                        ]
                    )
                    compare_reference(out, ref)
                cases.append(result)
            replay = root / (tier + "-replay")
            run([*entry, *common, "--alignments", raw, "--output", replay])
            assert quality(replay, "one-to-one", tier) == quality(
                raw / "downstream", "one-to-one", tier
            )
        legacy = root / "legacy"
        legacy.mkdir()
        for f in (root / "Lite").iterdir():
            if f.suffix == ".general" or f.name == "pairs.tsv":
                (legacy / f.name).write_bytes(f.read_bytes())
        out = root / "auto"
        run([*entry, *common, "--downstream-only", "--alignments", legacy, "--output", out])
        quality(out, "one-to-one", "auto")
        explicit_auto = root / "legacy-explicit-auto"
        run(
            [
                *entry,
                *common,
                "--alignments",
                legacy,
                "--search-mode",
                "auto",
                "--output",
                explicit_auto,
            ]
        )
        assert quality(explicit_auto, "one-to-one", "auto") == quality(out, "one-to-one", "auto")
        known = root / "legacy-known"
        run(
            [*entry, *common, "--alignments", legacy, "--search-mode", "Lite", "--output", known],
            False,
        )
        assert not known.exists()
        refused = root / "conflict"
        run(
            [
                *entry,
                *common,
                "--downstream-only",
                "--alignments",
                root / "Max",
                "--search-mode",
                "Lite",
                "--output",
                refused,
            ],
            False,
        )
        assert not refused.exists()
        run([*entry, *common, "--downstream-only", "--alignments", legacy, "--output", out], False)
        combined = root / "multiple"
        run([*entry, *common, "--downstream-mode", "one-to-many", "--output", combined])
        quality(combined / "downstream", "query-to-many", "High")
        raw = root / "low"
        run(
            [
                *entry,
                "--query",
                q,
                "--target",
                t,
                "--threads",
                "1",
                "--load-mode",
                "low",
                "--search-mode",
                "Medium",
                "--output",
                raw,
            ]
        )
        assert (
            not (raw / "downstream").exists()
            and load(raw / "search.json")["search_mode"] == "Medium"
        )
        copies = duplicate_check(entry, root)
        standalone = maf_routes(entry, root)
    return {
        "passed": True,
        "tier_mode_cases": cases,
        "reference_equivalence": bool(reference),
        "duplicated_loci_paired_bp": copies,
        "legacy_auto": True,
        "manual_one_to_one_tier_rejected": True,
        "conflicting_tier_rejected": True,
        "recorded_tier_replay": True,
        "standalone_maf_paired_bp_by_rule": standalone,
        "default_high_one_to_many": True,
        "raw_only_low_loading": True,
        "existing_output_preserved": True,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("launcher", type=Path)
    p.add_argument("--reference", type=Path)
    p.add_argument("--receipt", type=Path)
    a = p.parse_args()
    result = check(a.launcher.resolve(), a.reference.resolve() if a.reference else None)
    if a.receipt:
        a.receipt.write_text(json.dumps(result, indent=2) + "\n")
    print("Passed all four search tiers, three mapping modes and archive compatibility")

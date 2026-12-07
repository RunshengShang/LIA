"""Serialize the same raw hits without performing another search."""

import gzip
import json
from pathlib import Path
import re
import sys
from tempfile import TemporaryFile

COMPLEMENT = bytes.maketrans(b"ACGTRYMKBDHVSWN", b"TGCAYRKMVHDBSWN")
RUN = re.compile(r"([1-9]\d*)([mid])")


def index(path, backing):
    """Spool normalized sequence once. Keep only names and offsets in memory."""
    records = {}
    name = None
    opener = gzip.open if str(path).lower().endswith(".gz") else open
    with opener(path, "rb") as src:
        for line in src:
            if name is None:
                line = line.removeprefix(b"\xef\xbb\xbf")
            if line.startswith(b">"):
                name = line[1:].split()[0].decode()
                if name in records:
                    raise ValueError("Duplicate FASTA name: " + name)
                records[name] = [backing.tell(), 0]
            elif line.strip():
                bases = b"".join(line.split()).upper()
                if name is None or not bases.isalpha():
                    raise ValueError("Invalid FASTA sequence")
                backing.write(bases)
                records[name][1] += len(bases)
    return records


def segment(backing, record, start, end):
    offset, length = record
    if not 0 <= start < end <= length:
        raise ValueError("GENERAL coordinates outside FASTA")
    backing.seek(offset + start)
    return backing.read(end - start)


def serialize(line, query, target, qrec, trec, backing, fmt):
    score, q, a, b, sign, t, c, d, cigar = line.rstrip("\r\n").split("\t")
    if (q, t) != (query, target) or sign not in ("+", "-"):
        raise ValueError("GENERAL name or strand mismatch")
    a, b, c, d = map(int, (a, b, c, d))
    x = segment(backing, qrec, a, b)
    y = segment(backing, trec, c, d)
    if sign == "-":
        y = y.translate(COMPLEMENT)[::-1]
    i = j = pos = matches = columns = 0
    qa, ta, cg = [], [], []
    for run in RUN.finditer(cigar):
        if run.start() != pos:
            raise ValueError("Invalid CIGAR")
        pos = run.end()
        n, op = int(run[1]), run[2]
        u = x[i : i + n] if op != "d" else b""
        v = y[j : j + n] if op != "i" else b""
        if op != "d":
            i += n
        if op != "i":
            j += n
        if i > len(x) or j > len(y):
            raise ValueError("CIGAR exceeds coordinates")
        if fmt == "maf":
            qa.append(u or b"-" * n)
            ta.append(v or b"-" * n)
        else:
            if op == "m":
                matches += sum(p == r and p in b"ACGT" for p, r in zip(u, v))
            columns += n
            cg.append(run[0].upper())
    if pos != len(cigar) or i != len(x) or j != len(y):
        raise ValueError("CIGAR does not reach endpoint")
    if fmt == "maf":
        start = c if sign == "+" else trec[1] - d
        return (
            f"a score={score}\ns {q} {a} {b - a} + {qrec[1]} "
            + b"".join(qa).decode()
            + f"\ns {t} {start} {d - c} {sign} {trec[1]} "
            + b"".join(ta).decode()
            + "\n\n"
        )
    if sign == "-":
        cg.reverse()
    return (
        "\t".join(
            map(
                str,
                (
                    q,
                    qrec[1],
                    a,
                    b,
                    sign,
                    t,
                    trec[1],
                    c,
                    d,
                    matches,
                    columns,
                    255,
                    "cg:Z:" + "".join(cg),
                    "AS:i:" + score,
                ),
            )
        )
        + "\n"
    )


def export(query, target, raw, fmt):
    if fmt not in ("maf", "paf"):
        raise ValueError(fmt)
    raw = Path(raw)
    # raw is a private staging directory. Publish only after every pair succeeds.
    manifest = raw / "pairs.tsv"
    new = raw / "pairs.new"
    with (
        TemporaryFile(dir=raw.parent) as data,
        manifest.open(encoding="utf8") as src,
        new.open("x", encoding="utf8", newline="\n") as dst,
    ):
        qs = index(query, data)
        ts = index(target, data)
        if next(src).strip() != "query\ttarget\toutput":
            raise ValueError("Invalid manifest")
        dst.write("query\ttarget\toutput\n")
        for row in src:
            q, t, name = row.rstrip("\r\n").split("\t")
            if not re.fullmatch(r"q\d+_t\d+\.general", name):
                raise ValueError("Invalid pair filename")
            source = raw / name
            result = source.with_suffix("." + fmt)
            with (
                source.open(encoding="utf8") as hits,
                result.open("x", encoding="utf8", newline="\n") as out,
            ):
                if fmt == "maf":
                    out.write("##maf version=1\n\n")
                for line in hits:
                    out.write(serialize(line, q, t, qs[q], ts[t], data, fmt))
            source.unlink()
            dst.write(f"{q}\t{t}\t{result.name}\n")
    new.replace(manifest)
    receipt = raw / "search.json"
    meta = json.loads(receipt.read_text(encoding="utf8"))
    meta["output_format"] = fmt
    receipt.write_text(json.dumps(meta) + "\n", encoding="utf8")


if __name__ == "__main__":
    export(*sys.argv[1:])

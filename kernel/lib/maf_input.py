"""Materialize the native downstream inputs from a pairwise nucleotide MAF."""

from collections import OrderedDict
from contextlib import contextmanager
import gzip
from pathlib import Path
import re
import tempfile
from typing import NamedTuple
import zlib


_NATIVE_LIMIT = (1 << 31) - 1
_BASES = b"ACGTRYMKBDHVSWNX"
_COMPLEMENT = bytes.maketrans(_BASES, b"TGCAYRKMVHDBSWNX")
_INVALID_BASE = re.compile(rb"[^ACGTRYMKBDHVSWNX-]")
_SCORE = re.compile(rb"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?")
_GAP = ord("-")
_FASTA_WIDTH = 8192
_CHUNK = 1 << 20
_MISSING = b"N" * _CHUNK
_MISSING_LINES = (b"N" * _FASTA_WIDTH + b"\n") * (_CHUNK // _FASTA_WIDTH)

# Match the GENERAL writer's substitution matrix and affine gap costs.
_HOXD = (
    (91, -114, -31, -123),
    (-114, 100, -125, -31),
    (-31, -125, 100, -114),
    (-123, -31, -114, 91),
)
_SUBSTITUTION = {(a, b): -1000 if ord("X") in (a, b) else -100 for a in _BASES for b in _BASES}
_SUBSTITUTION.update(
    {(a, b): _HOXD[i][j] for i, a in enumerate(b"ACGT") for j, b in enumerate(b"ACGT")}
)


class _Row(NamedTuple):
    name: bytes
    start: int
    end: int
    reverse: bool
    length: int
    text: bytes
    line: int


class _Source(NamedTuple):
    index: int
    offset: int
    length: int


def _invalid(line, message):
    return ValueError(f"MAF line {line}: {message}")


def _parse_row(fields, line):
    if len(fields) != 7:
        raise _invalid(line, "expected seven fields in an s row")
    _, name, start, size, strand, length, text = fields
    try:
        if not name.decode("utf-8").isprintable():
            raise ValueError
    except ValueError:
        raise _invalid(line, "source identifier must be printable UTF-8") from None
    try:
        if not all(field.isdigit() for field in (start, size, length)):
            raise ValueError
        start, size, length = int(start), int(size), int(length)
    except ValueError:
        raise _invalid(line, "expected nonnegative integer source coordinates") from None
    if not (0 < size <= length <= _NATIVE_LIMIT and start <= length - size):
        raise _invalid(
            line, "invalid source span or source length exceeds the native coordinate limit"
        )
    if strand not in (b"+", b"-"):
        raise _invalid(line, "strand must be + or -")
    text = text.upper()
    if _INVALID_BASE.search(text) or len(text) - text.count(b"-") != size:
        raise _invalid(
            line, "expected nucleotide alignment text matching the declared ungapped size"
        )
    reverse = strand == b"-"
    if reverse:
        start = length - start - size
    return _Row(name, start, start + size, reverse, length, text, line)


def _check_score(fields, line):
    attributes = (part.partition(b"=") for part in fields)
    scores = [value for name, _, value in attributes if name == b"score"]
    if scores and (len(scores) != 1 or _SCORE.fullmatch(scores[0]) is None):
        raise _invalid(line, "expected one finite numeric alignment score")


def _blocks(stream):
    block = None
    seen_header = False
    started = False
    for number, raw in enumerate(stream, 1):
        if number == 1 and raw.startswith(b"\xef\xbb\xbf"):
            raw = raw[3:]
        line = raw.strip()
        if line.startswith(b"#"):
            fields = line.split() if line.startswith(b"##maf") else ()
            if fields and fields[0] == b"##maf":
                versions = [f for f in fields[1:] if f.startswith(b"version=")]
                if seen_header or started or versions != [b"version=1"]:
                    raise _invalid(
                        number, "expected a single MAF version 1 header before the blocks"
                    )
                seen_header = True
            continue
        fields = line.split()
        kind = fields[0] if fields else None
        if block is not None and kind in (None, b"a"):
            yield block
            block = None
        if kind == b"a":
            _check_score(fields[1:], number)
            block = (number, [])
            started = True
        elif kind == b"s" and block is not None:
            if len(block[1]) == 2:
                raise _invalid(number, "pairwise MAF requires exactly two s rows in each block")
            block[1].append(_parse_row(fields, number))
        elif kind is not None and (block is None or kind not in (b"i", b"e", b"q")):
            raise _invalid(
                number,
                "expected an a block followed by pairwise s rows and optional i, e, or q rows",
            )
    if block is not None:
        yield block


@contextmanager
def _open_maf(path):
    with path.open("rb") as stream:
        if stream.peek(2).startswith(b"\x1f\x8b"):
            try:
                with gzip.GzipFile(fileobj=stream) as decoded:
                    yield decoded
            except EOFError:
                raise ValueError(f"Truncated gzip MAF: {path}") from None
            except zlib.error as error:
                raise ValueError(f"Invalid gzip MAF: {path}") from error
        else:
            yield stream


def _gapped_alignment(query, target, line):
    # GENERAL always traverses forward target coordinates, even if the
    # query traversal must run backward relative to its forward coordinates.
    columns = (
        zip(reversed(query.text), reversed(target.text))
        if target.reverse
        else zip(query.text, target.text)
    )
    cigar = bytearray()
    previous = None
    run = 0
    paired = False
    score = 0
    for a, b in columns:
        if a == b == _GAP:
            continue
        op = b"d" if a == _GAP else b"i" if b == _GAP else b"m"
        if previous != op and run:
            cigar.extend(b"%d%s" % (run, previous))
            if previous != b"m":
                score -= 400 + 30 * run
            run = 0
        if op == b"m":
            paired = True
            score += _SUBSTITUTION[a, b]
        previous = op
        run += 1
    if not paired:
        raise _invalid(line, "block has no paired nucleotide columns")
    cigar.extend(b"%d%s" % (run, previous))
    if previous != b"m":
        score -= 400 + 30 * run
    return cigar, score


def _general(query, target, line):
    q, t = query.text, target.text
    if len(q) != len(t):
        raise _invalid(line, "s rows must have the same gapped alignment width")
    # Scoring schemes in MAF headers can use different units. The downstream
    # applies absolute score thresholds, so derive every score in native units.
    if b"-" in q or b"-" in t:
        cigar, score = _gapped_alignment(query, target, line)
    else:
        cigar = b"%dm" % len(q)
        if q == t:
            at = q.count(b"A") + q.count(b"T")
            cg = q.count(b"C") + q.count(b"G")
            masked = q.count(b"X")
            ambiguous = len(q) - at - cg - masked
            score = 91 * at + 100 * cg - 1000 * masked - 100 * ambiguous
        else:
            score = sum(_SUBSTITUTION[a, b] for a, b in zip(q, t))
    return b"%d\t%s\t%d\t%d\t%s\t%s\t%d\t%d\t%s\n" % (
        score,
        query.name,
        query.start,
        query.end,
        b"-" if query.reverse != target.reverse else b"+",
        target.name,
        target.start,
        target.end,
        cigar,
    )


def _stage_bases(storage, source, row):
    bases = row.text.replace(b"-", b"")
    if row.reverse:
        bases = bases.translate(_COMPLEMENT)[::-1]
    offset = source.offset + row.start
    for start in range(0, len(bases), _CHUNK):
        chunk = bases[start : start + _CHUNK]
        storage.seek(offset + start)
        old = storage.read(len(chunk))
        if old and old != chunk[: len(old)] and old.count(0) != len(old):
            for index, (before, after) in enumerate(zip(old, chunk)):
                if before and before != after:
                    position = row.start + start + index
                    name = row.name.decode("utf-8")
                    raise _invalid(
                        row.line, f"conflicting aligned bases for {name} at offset {position}"
                    )
        storage.seek(offset + start)
        storage.write(chunk)


def _write_fasta(storage, path, sources):
    with path.open("xb") as out:
        for name, source in sources.items():
            out.write(b">" + name + b"\n")
            storage.seek(source.offset)
            for start in range(0, source.length, _CHUNK):
                size = min(_CHUNK, source.length - start)
                bases = storage.read(size)
                if size == _CHUNK and bases.count(0) == len(bases):
                    out.write(_MISSING_LINES)
                    continue
                bases = bases.replace(b"\0", b"N") + _MISSING[: size - len(bases)]
                out.write(
                    b"\n".join(bases[i : i + _FASTA_WIDTH] for i in range(0, size, _FASTA_WIDTH))
                    + b"\n"
                )


def prepare_maf(path, work):
    """Return (raw directory, query FASTA, target FASTA) in a private work directory."""
    path, work = Path(path), Path(work)
    raw, qfa, tfa = work / "maf-raw", work / "maf-query.fa", work / "maf-target.fa"
    raw.mkdir()
    axes = ({}, {})
    pairs = OrderedDict()
    cursor = 0
    # Source data live in a sparse scratch file until the final FASTAs are
    # streamed in fixed-size chunks. A zero byte marks an unobserved position.
    with tempfile.TemporaryFile(dir=work) as storage, _open_maf(path) as stream:
        try:
            for line, rows in _blocks(stream):
                if len(rows) != 2:
                    raise _invalid(line, "pairwise MAF requires exactly two s rows in each block")
                body = _general(*rows, line)
                indices = []
                for row, sources in zip(rows, axes):
                    source = sources.get(row.name)
                    if source is None:
                        source = sources[row.name] = _Source(len(sources), cursor, row.length)
                        cursor += row.length
                    elif source.length != row.length:
                        raise _invalid(
                            row.line, f"inconsistent source length for {row.name.decode('utf-8')}"
                        )
                    _stage_bases(storage, source, row)
                    indices.append(source.index)
                name = f"{indices[0]}-{indices[1]}.general"
                output = pairs.pop(name, None)
                if output is None:
                    if len(pairs) == 32:
                        pairs.popitem(last=False)[1].close()
                    output = (raw / name).open("ab")
                pairs[name] = output
                output.write(body)
        finally:
            for output in pairs.values():
                output.close()
        if not axes[0]:
            raise ValueError("MAF contains no pairwise alignment blocks")
        _write_fasta(storage, qfa, axes[0])
        _write_fasta(storage, tfa, axes[1])
    with (raw / "pairs.tsv").open("xb") as manifest:
        manifest.write(b"query\ttarget\toutput\n")
        # The native reader requires even pairs missing from the input MAF.
        for qname, query in axes[0].items():
            for tname, target in axes[1].items():
                name = f"{query.index}-{target.index}.general"
                body = raw / name
                if not body.exists():
                    body.touch(exist_ok=False)
                manifest.write(b"%s\t%s\t%s\n" % (qname, tname, name.encode("ascii")))
    return raw, qfa, tfa


if __name__ == "__main__":
    import sys

    prepare_maf(*sys.argv[1:])

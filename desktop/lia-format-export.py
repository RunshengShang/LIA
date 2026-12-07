"""Generate desktop format exports using native LIA serializer without losing GENERAL."""

import errno
import os
from pathlib import Path
import re
import shutil
import sys

sys.dont_write_bytecode = True
kernel, query, target, raw, fmt = sys.argv[1:]
sys.path.insert(0, str(Path(kernel) / "lib"))
from formats import export

if fmt not in ("maf", "paf"):
    raise ValueError("Expected MAF or PAF")
raw = Path(raw)
destination = raw / ("export-" + fmt)
destination.mkdir()
try:
    manifest = raw / "pairs.tsv"
    with manifest.open(encoding="utf8") as entries:
        if next(entries).strip() != "query\ttarget\toutput":
            raise ValueError("Invalid manifest")
        for line in entries:
            name = line.rstrip("\r\n").split("\t")[2]
            if not re.fullmatch(r"q\d+_t\d+\.general", name):
                raise ValueError("Invalid pair filename")
            # The serializer removes this link after emitting the requested
            # format. The original GENERAL file and its index remain intact.
            try:
                os.link(raw / name, destination / name)
            except OSError as exc:
                if exc.errno not in (
                    errno.EPERM,
                    errno.EACCES,
                    errno.EOPNOTSUPP,
                    errno.EXDEV,
                    errno.ENOSYS,
                    errno.EMLINK,
                ):
                    raise
                with (
                    (raw / name).open("rb") as source,
                    (destination / name).open("xb") as target_file,
                ):
                    shutil.copyfileobj(source, target_file)
    for name in ("pairs.tsv", "search.json"):
        shutil.copyfile(raw / name, destination / name)
    export(Path(query), Path(target), destination, fmt)
except BaseException:
    shutil.rmtree(destination)
    raise

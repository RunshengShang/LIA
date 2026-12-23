"""Package a relocatable, precompiled stdlib using the interpreter we ship."""

from pathlib import Path
import py_compile
import sys
import tempfile
import zipfile


def bundle(root, target):
    exclude = {
        "site-packages", "__pycache__", "test", "tests", "tkinter", "idlelib",
        "ensurepip", "turtledemo", "venv",
    }
    with tempfile.TemporaryDirectory(dir=target.parent) as tmp:
        with zipfile.ZipFile(target, "w", zipfile.ZIP_DEFLATED) as archive:
            for source in sorted(root.rglob("*.py")):
                rel = source.relative_to(root)
                if exclude.intersection(rel.parts):
                    continue
                # zipimport does not populate __pycache__. Keep sources available
                # to inspect/traceback and validate the cached code against them.
                name = rel.as_posix()
                archive.write(source, name)
                compiled = py_compile.compile(
                    str(source), cfile=str(Path(tmp) / "module.pyc"), dfile=name,
                    doraise=True, invalidation_mode=py_compile.PycInvalidationMode.CHECKED_HASH,
                )
                archive.write(compiled, name + "c")


if __name__ == "__main__":
    bundle(*map(Path, sys.argv[1:]))

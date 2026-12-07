"""Auto regression and full chain checks, usable without any Python packages."""

import json, sys, tempfile, subprocess, hashlib
from pathlib import Path

base = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(base / "lib"))
from auto import decide


def read(path):
    return json.loads(path.read_bytes())


fixture = read(base / "tests/auto.json")
model = read(base / "runtime/auto-model/model.json")
for row, expected in zip(fixture["rows"], fixture["decisions"]):
    result = decide(row, model)
    assert {k: result[k] for k in ("tier", "reason")} == expected
assert len(fixture["rows"]) == len(fixture["decisions"]) == 27
with tempfile.TemporaryDirectory(prefix="lia-测试-") as tmp:
    cases = [("Auto", "preload", "Lite"), ("High", "preload", "High"), ("Max", "low", "Max")]
    for mode, load, expected in cases:
        out = Path(tmp) / mode
        subprocess.run(
            [
                sys.executable,
                base / "lia",
                "--query",
                base / "example/query.fa",
                "--target",
                base / "example/target.fa",
                "--output",
                out,
                "--search-mode",
                mode,
                "--load-mode",
                load,
                "--downstream-analysis",
            ],
            check=True,
        )
        assert read(out / "search.json")["search_mode"] == expected
        assert (
            read(out / "downstream/selection.json")["coherence"]["chain_method"] == "endpoint-dp-v1"
        )
print("27 decisions and 3 end-to-end runs passed")

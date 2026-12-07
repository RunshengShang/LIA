"""Check Low on one and several threads against Preload."""

import hashlib, json, os, random, subprocess, sys, tempfile, time
from pathlib import Path

launcher = Path(sys.argv[1]).resolve()
rng = random.Random(741)
with tempfile.TemporaryDirectory() as scratch:
    root = Path(scratch)
    dna = "".join(rng.choices("ACGT", k=210000))
    other = "".join(rng.choices("ACGT", k=8000))
    (root / "q").write_text(">a\n" + dna + "\n>b\n" + other + "\n")
    (root / "t").write_text(">c\n" + dna[:98000] + other + dna[98000:] + "\n>d\n" + other + "\n")
    for tier in ["High", "Medium", "Max", "Lite"]:
        baseline = None
        for mode, n in [("low", 4), ("low", 1), ("preload", 4)]:
            out = root / (tier + mode + str(n))
            proc = subprocess.Popen(
                [
                    sys.executable,
                    str(launcher),
                    "--query",
                    str(root / "q"),
                    "--target",
                    str(root / "t"),
                    "--output",
                    str(out),
                    "--search-mode",
                    tier,
                    "--load-mode",
                    mode,
                    "--threads",
                    str(n),
                ]
            )
            peak = 0
            cpus = set()
            while proc.poll() is None:
                try:
                    for child in (
                        Path(f"/proc/{proc.pid}/task/{proc.pid}/children").read_text().split()
                    ):
                        tasks = list(Path("/proc", child, "task").iterdir())
                        peak = max(peak, len(tasks))
                        for t in tasks:
                            stat = (t / "stat").read_text().rsplit(")", 1)[1].split()
                            if int(stat[11]) + int(stat[12]) > 0:
                                cpus.add(int(stat[36]))
                except FileNotFoundError:
                    pass
                time.sleep(0.005)
            assert proc.returncode == 0
            hashes = {
                p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in out.glob("*.general")
            }
            assert len(hashes) == 4 and sum(p.stat().st_size for p in out.glob("*.general")) > 0
            if baseline is None:
                baseline = hashes
            assert hashes == baseline, (tier, mode, n)
            print(
                json.dumps(
                    dict(
                        tier=tier,
                        mode=mode,
                        threads=n,
                        peak_tasks=peak,
                        observed_cpus=sorted(cpus),
                        hashes=hashes,
                    )
                ),
                flush=True,
            )

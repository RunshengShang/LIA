"""Extract exact .deb privately, then run the generated shell on a pinned fixture."""

import argparse, hashlib, json, os, pathlib, subprocess, tempfile

p = argparse.ArgumentParser(description=__doc__)
p.add_argument("deb", type=pathlib.Path)
p.add_argument("fixture", type=pathlib.Path)
args = p.parse_args()
deb = args.deb.resolve()
fx = args.fixture.resolve()
assert (
    subprocess.check_output(["dpkg-deb", "-f", deb, "Architecture"], text=True).strip() == "amd64"
)
manifest = json.loads((fx / "fixture.json").read_text())


def digest(f):
    with f.open("rb") as inp:
        return hashlib.file_digest(inp, "sha256").hexdigest()


for x in manifest:
    assert digest(fx / (x["chromosome"] + ".fa")) == x["fasta_sha256"]
with tempfile.TemporaryDirectory(prefix="LIA extracted ", dir=deb.parent) as temp:
    base = pathlib.Path(temp)
    subprocess.run(["dpkg-deb", "-x", deb, base], check=True)
    binary = base / "opt/lia/lia"
    app = base / "opt/lia/resources/app"
    env = {**os.environ, "ELECTRON_RUN_AS_NODE": "1"}

    def eval(js, *v):
        return subprocess.check_output([binary, "-e", js, *v], env=env, text=True).strip()

    assert eval("console.log(process.versions.node)")[:1].isdigit()
    script = base / "real replay.sh"
    out = base / "projected"
    run = r"""const path=require('node:path'),fs=require('node:fs');
const [app,binary,fixture,output,script]=process.argv.slice(1);
const {linuxScript}=require(path.join(app,'command-export.cjs'));
require(path.join(app,'engine.cjs')).topology().then(info=>{
const job={operation:'normalize',query:{path:path.join(fixture,'Z.fa')},target:{path:path.join(fixture,'W.fa')},
 tier:'Medium',load:'preload',projection:'one-to-one',cpus:info.recommended.slice(0,1),raw:path.join(fixture,'Medium-raw')};
fs.writeFileSync(script,linuxScript(job,output,binary,app));});"""
    eval(run, app, binary, fx, out, script)
    assert subprocess.check_output(["/bin/sh", script], text=True).strip() == str(out)
    for name in ["primary.maf", "primary-edges.tsv"]:
        assert digest(out / name) == digest(fx / "Medium-1to1" / name), name
    print(
        json.dumps(
            {
                "package_sha256": digest(deb),
                "replayed_maf_sha256": digest(out / "primary.maf"),
                "scope": "extracted; not installed",
            },
            indent=2,
        )
    )

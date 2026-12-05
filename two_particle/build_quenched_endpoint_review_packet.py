"""Build the compact, unsealed Paper II executable review handoff (no launch arrays)."""

import argparse
import gzip
from hashlib import sha256
import io
import json
from pathlib import Path
import tarfile

from two_particle.molecular_pair_quenched_dependencies import closure
from two_particle import run_molecular_pair_quenched_endpoint as runner


ROOT = runner.ROOT
R = runner.REPORTS
START = "docs/reviewer/PAPER2_EXECUTABLE_REVIEW_20261202.md"
DRAFT = "MOLECULAR_PAIR_QUENCHED_ENDPOINT_REGISTRATION_DRAFT.md"
CANDIDATE = "EXECUTABLE_REVIEW_CANDIDATE.sha256"


def build(out):
    payload = {}

    def add(name):
        source = runner.within(ROOT,name)
        if source.suffix not in (".py",".md",".json",".sha256",".lean",".txt") or source.is_symlink():
            raise ValueError(f"Unallowlisted review file: {name}")
        payload[name] = source.read_bytes()

    def hashes(names):
        return "".join(f"{sha256(payload[name]).hexdigest()}  {name}\n" for name in sorted(names)).encode()

    code = closure([runner.RUNNER,runner.QUALIFIER,runner.TEST,runner.RECHECK,
                    "two_particle/test_molecular_pair_quenched_endpoint.py",
                    "two_particle/build_quenched_endpoint_review_packet.py"])
    for name in code:
        add(name)
    for name in (DRAFT, runner.REVIEW, runner.REQUIREMENTS, runner.ENVIRONMENT, runner.QUALIFICATION,
                 runner.QUAL_CODE, runner.PREFLIGHT, *runner.REQUIRED_INPUTS,
                 R+"/four_band_production/packet.json",
                 R+"/quenched_endpoint_benchmark_20261202.json",
                 R+"/CALLISTO_EXECUTION_NOTES.md",
                 "bloch_math/lean/PairMotionCertificateComposition.lean"):
        add(name)
    for seal in (runner.ENDPOINT_PROTOCOL,runner.ENDPOINT_IMPLEMENTATION):
        for line in payload[seal].decode().splitlines():
            digest,name = line.split("  ",1)
            add(name)
            if sha256(payload[name]).hexdigest()!=digest:
                raise ValueError(f"Historical seal mismatch: {name}")
    for name,digest in runner.REQUIRED_INPUTS.items():
        if sha256(payload[name]).hexdigest()!=digest:
            raise ValueError(f"Reviewed input mismatch: {name}")
    qual = runner.manifest(payload[runner.QUAL_CODE],ROOT)
    if set(qual)!=set(closure([runner.QUALIFIER])):
        raise ValueError("Synthetic execution code closure differs from the current candidate.")
    q = json.loads(payload[runner.QUALIFICATION])
    if (q["builder_sha256"]!=qual[runner.QUALIFIER] or
            [w["last_digest"] for w in q["production"]["workers"]] !=
            [w["last_digest"] for w in q["replay"]["workers"]]):
        raise ValueError("Qualification did not replay the same slabs.")
    p = json.loads(payload[runner.PREFLIGHT])
    payload["PRIVATE_LAUNCH_ARCHIVE_HASHES.txt"] = "".join(
        f"{v['sha256']}  {v['file']}\n" for _,v in sorted(p["source_archives"].items())).encode()
    payload[CANDIDATE] = hashes(payload)
    payload["START_HERE.md"] = (ROOT/START).read_bytes()
    payload["SHA256SUMS"] = hashes(payload)
    stem = "paper2_endpoint_executable_review_20261202"
    with out.open("xb") as f, gzip.GzipFile(filename="",fileobj=f,mode="wb",mtime=0) as g:
        with tarfile.open(fileobj=g,mode="w",format=tarfile.PAX_FORMAT) as tar:
            for name,data in sorted(payload.items()):
                item = tarfile.TarInfo(f"{stem}/{name}")
                item.size = len(data)
                item.mode = 0o644
                tar.addfile(item,io.BytesIO(data))
    with out.with_name(out.name+".sha256").open("x") as checksum:
        checksum.write(f"{sha256(out.read_bytes()).hexdigest()}  {out.name}\n")
    return len(payload)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,required=True)
    a = p.parse_args()
    print(f"{build(a.out)} regular members; no activation files or launch arrays.")

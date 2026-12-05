"""Rebuild Paper II formal sources in scratch against an existing pinned dependency cache."""

import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory


ROOT = Path(__file__).resolve().parents[2]
LEAN = ROOT / "bloch_math/lean"
STANDARD = {"propext", "Classical.choice", "Quot.sound"}
AXIOM_RECORD = re.compile(r"^'([^']+)' (?:depends on axioms: \[([^\]]*)\]|does not depend on any axioms)\s*$",
                          re.MULTILINE)


def command(args, **kw):
    p = subprocess.run(args, cwd=LEAN, text=True, capture_output=True, **kw)
    if p.returncode:
        raise SystemExit(p.stdout + p.stderr)
    return p.stdout


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("packages", type=Path, help="existing .lake/packages directory")
    parser.add_argument("--out", type=Path, required=True, help="new audit JSON path")
    args = parser.parse_args()
    packages = args.packages.resolve()
    locks = json.loads((LEAN / "lake-manifest.json").read_text())["packages"]
    libs, revisions = [], {}
    for package in locks:
        name, expected = package["name"], package["rev"]
        path = packages / name
        rev = command(["git", "-C", str(path), "rev-parse", "HEAD"]).strip()
        if rev != expected or command(["git", "-C", str(path), "status", "--porcelain",
                                       "--untracked-files=no"]).strip():
            raise SystemExit(f"Dependency checkout differs from the clean pinned revision: {name}")
        revisions[name] = rev
        lib = path / ".lake/build/lib/lean"
        if lib.is_dir():
            libs.append(lib)
    version = command(["lean", "--version"]).strip()
    toolchain = (LEAN / "lean-toolchain").read_text().strip()
    if not version.startswith(f"Lean (version {toolchain.rsplit(':v', 1)[-1]},"):
        raise SystemExit(f"Lean executable does not match {toolchain}")
    sources = {p.stem: p for p in sorted(LEAN.glob("PairMotion*.lean"))}
    report = {}
    with TemporaryDirectory(prefix="paper2-lean-audit-") as directory:
        scratch = Path(directory)
        env = {**os.environ, "LEAN_PATH": os.pathsep.join(map(str, [scratch, *libs]))}
        while pending := sorted(set(sources) - set(report)):
            for name in pending:
                path = sources[name]
                source = path.read_text()
                imports = set(re.findall(r"^import\s+(\S+)", source, re.MULTILINE)) & sources.keys()
                if imports - report.keys():
                    continue
                text = command(["lean", "-DautoImplicit=false", "-o", str(scratch / (name + ".olean")),
                                path.name], env=env)
                expected = re.findall(r"^#print axioms\s+(\S+)", source, re.MULTILINE)
                actual = AXIOM_RECORD.findall(text)
                if [d.rsplit(".", 1)[-1] for d, _ in actual] != expected or not expected:
                    raise SystemExit(f"Axiom output did not match declarations in {path.name}:\n{text}")
                declarations = {decl: sorted(item.strip() for item in raw.split(",") if item.strip())
                                for decl, raw in actual}
                if any(set(axioms) - STANDARD for axioms in declarations.values()):
                    raise SystemExit(f"Unexpected axiom in {path.name}:\n{text}")
                report[name] = {"sha256": sha256(path.read_bytes()).hexdigest(), "axioms": declarations}
                print(f"{name}: {len(actual)} declarations checked", flush=True)
                break
            else:
                raise SystemExit(f"Unresolved Paper II module imports: {pending}")
    document = {
        "scope": "Author-side source rebuild and declaration audit against a cached pinned Mathlib environment; not independent replay.",
        "lean": version, "toolchain": toolchain, "dependencies": revisions, "modules": report,
        "declarations": sum(len(m["axioms"]) for m in report.values()),
    }
    with args.out.open("x") as stream:
        json.dump(document, stream, indent=2, sort_keys=True)
        stream.write("\n")


if __name__ == "__main__":
    main()

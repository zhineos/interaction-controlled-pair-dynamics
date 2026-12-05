#!/usr/bin/env python3
"""Build the files uploaded to the Zenodo record of this repository.

Parts (all by default):
  snapshot     git archive of a committed tag or commit (the tree must be clean)
  papers       the paper and supplement PDFs from that same commit
  data         data/ (numerical archives of every stage)
  checkpoints  the DYN-04 production checkpoints

Before packing, every heavy file must be listed by a sealed manifest of this repository and match every
SHA-256 that lists it; after packing, each archive is read back and every member is hashed again. Archives
are deterministic: sorted members, fixed mtime, no owner names. Output goes to a new directory, with
SHA256SUMS for the uploaded files.

Usage, from the repository root:
  python3 -B tools/build_zenodo_package.py --version v1.0.0 --ref v1.0.0 --out dist/zenodo-v1.0.0
  python3 -B tools/build_zenodo_package.py --version v1.0.0 --parts data,checkpoints --out dist/zenodo-v1.0.0
"""

import argparse
import gzip
import hashlib
import io
import re
import subprocess
import tarfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SLUG = "interaction-controlled-pair-dynamics"
CHECKPOINTS = "reports/molecular_pair_spectral_robustness/quenched_endpoint_production"
CHECKPOINT_MANIFEST = "reports/molecular_pair_spectral_robustness/quenched_endpoint_production_20261205.sha256"
PAPERS = ("manuscript/next_revision/paper2_common_preparation.pdf",
          "manuscript/next_revision/paper2_common_preparation_supplement.pdf")
PAPER_NAMES = ("paper.pdf", "supplement.pdf")
MTIME = 1796428800                      # 2026-12-05 00:00 UTC
SKIP = {".DS_Store"}
LINE = re.compile(r"^([0-9a-f]{64})\s+\*?(.+)$")
CHUNK = 1 << 22


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as stream:
        while block := stream.read(CHUNK):
            h.update(block)
    return h.hexdigest()


def git(*args, binary=False):
    out = subprocess.run(["git", "-C", str(ROOT), *args], check=True, capture_output=True,
                         text=not binary).stdout
    return out if binary else out.strip()


def sealed_listings():
    """Map absolute path -> set of SHA-256 values from every manifest in the repository."""
    manifests = [m for pattern in ("*.sha256", "SHA256SUMS") for m in ROOT.rglob(pattern)
                 if ".lake" not in m.parts and "dist" not in m.relative_to(ROOT).parts[:1]]
    listed = {}
    for manifest in manifests:
        for raw in manifest.read_text(errors="replace").splitlines():
            match = LINE.match(raw.strip())
            if not match:
                continue
            digest, name = match.groups()
            for base in (ROOT, manifest.parent):
                listed.setdefault((base / name).resolve(), set()).add(digest)
    return listed


def heavy_files(top):
    """Files under top that git ignores; tracked inputs (e.g. data/hiramatsu_2015_cod/) stay in the snapshot."""
    candidates = sorted(p for p in (ROOT / top).rglob("*") if p.is_file() and p.name not in SKIP)
    names = "\n".join(p.relative_to(ROOT).as_posix() for p in candidates)
    ignored = subprocess.run(["git", "-C", str(ROOT), "check-ignore", "--stdin"], input=names,
                             capture_output=True, text=True).stdout.split("\n")
    keep = set(filter(None, ignored))
    return [p for p in candidates if p.relative_to(ROOT).as_posix() in keep]


def authenticate(files, listed):
    hashes = {}
    for path in files:
        digest = sha256_file(path)
        claims = listed.get(path.resolve())
        if not claims:
            raise SystemExit(f"Not listed by any sealed manifest: {path.relative_to(ROOT)}")
        if claims != {digest}:
            raise SystemExit(f"SHA-256 differs from a sealed manifest: {path.relative_to(ROOT)}")
        hashes[path.relative_to(ROOT).as_posix()] = digest
    return hashes


def normalized(info, directory=False):
    info.mtime, info.uid, info.gid, info.uname, info.gname = MTIME, 0, 0, "", ""
    info.mode = 0o755 if directory else 0o644
    return info


def write_tar_gz(out, files, level):
    """Deterministic tar.gz of repository-relative paths; directories are added explicitly."""
    names = [p.relative_to(ROOT).as_posix() for p in files]
    directories = sorted({str(Path(n).parents[i]) for n in names for i in range(len(Path(n).parents) - 1)})
    with open(out, "xb") as raw, gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0,
                                               compresslevel=level) as zipped, \
            tarfile.open(fileobj=zipped, mode="w", format=tarfile.PAX_FORMAT) as tar:
        for d in directories:
            tar.addfile(_directory_info(d))
        for path, name in zip(files, names):
            info = normalized(tar.gettarinfo(str(path), arcname=name))
            with open(path, "rb") as stream:
                tar.addfile(info, stream)


def _directory_info(name):
    info = tarfile.TarInfo(name)
    info.type = tarfile.DIRTYPE
    return normalized(info, directory=True)


def read_back(archive, expected):
    seen = {}
    with tarfile.open(archive, "r:gz") as tar:
        for member in tar:
            if member.isfile():
                h = hashlib.sha256()
                stream = tar.extractfile(member)
                while block := stream.read(CHUNK):
                    h.update(block)
                seen[member.name] = h.hexdigest()
    if seen != expected:
        raise SystemExit(f"Read-back of {archive.name} does not match the authenticated files")


def build_heavy(out, version, part, listed):
    top = "data" if part == "data" else CHECKPOINTS
    files = heavy_files(top)
    if part == "checkpoints":
        # The checkpoint manifest lists paths relative to the checkpoint directory; it must cover it exactly.
        manifest = ROOT / CHECKPOINT_MANIFEST
        entries = [LINE.match(l.strip()).groups() for l in manifest.read_text().splitlines() if LINE.match(l.strip())]
        names = {name for _, name in entries}
        present = {p.relative_to(ROOT / top).as_posix() for p in files}
        if names != present:
            raise SystemExit(f"Checkpoint directory differs from {CHECKPOINT_MANIFEST}: "
                             f"{sorted(names ^ present)[:5]}")
        listed = {(ROOT / top / name).resolve(): {digest} for digest, name in entries}
    hashes = authenticate(files, listed)
    archive = out / f"{SLUG}-{'data' if part == 'data' else 'dyn04-checkpoints'}-{version}.tar.gz"
    write_tar_gz(archive, files, level=6)
    read_back(archive, hashes)
    print(f"{archive.name}: {len(files)} files authenticated, packed and read back")
    return archive


def build_snapshot(out, version, ref):
    if git("status", "--porcelain", "--untracked-files=normal"):
        raise SystemExit("Working tree is not clean: commit first, so the snapshot is exactly a commit")
    commit = git("rev-parse", f"{ref}^{{commit}}")
    tar = git("archive", "--format=tar", f"--prefix={SLUG}-{version}/", commit, binary=True)
    archive = out / f"{SLUG}-{version}.tar.gz"
    with open(archive, "xb") as raw, gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as zipped:
        zipped.write(tar)
    with tarfile.open(fileobj=io.BytesIO(tar)) as t:
        count = sum(1 for m in t if m.isfile())
    print(f"{archive.name}: commit {commit[:12]}, {count} files")
    outputs = [archive]
    for source, name in zip(PAPERS, PAPER_NAMES):
        target = out / f"{SLUG}-{version}-{name}"
        target.write_bytes(git("show", f"{commit}:{source}", binary=True))
        outputs.append(target)
        print(f"{target.name}: from {source} at {commit[:12]}")
    return outputs, commit


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--version", required=True, help="release version, e.g. v1.0.0")
    parser.add_argument("--ref", help="tag or commit for the snapshot and papers (default: the version)")
    parser.add_argument("--parts", default="snapshot,data,checkpoints")
    parser.add_argument("--out", type=Path, required=True, help="output directory (created; may already "
                        "hold parts built earlier, which are kept)")
    args = parser.parse_args()
    parts = set(args.parts.split(","))
    unknown = parts - {"snapshot", "data", "checkpoints"}
    if unknown:
        raise SystemExit(f"Unknown parts: {sorted(unknown)}")
    out = args.out if args.out.is_absolute() else ROOT / args.out
    out.mkdir(parents=True, exist_ok=True)
    listed = sealed_listings() if parts & {"data", "checkpoints"} else {}
    if "snapshot" in parts:
        build_snapshot(out, args.version, args.ref or args.version)
    for part in ("data", "checkpoints"):
        if part in parts:
            build_heavy(out, args.version, part, listed)
    uploads = sorted(p for p in out.iterdir() if p.is_file() and p.name != "SHA256SUMS")
    (out / "SHA256SUMS").write_text("".join(f"{sha256_file(p)}  {p.name}\n" for p in uploads))
    for p in uploads:
        print(f"{p.stat().st_size / 1e6:10.1f} MB  {p.name}")


if __name__ == "__main__":
    main()

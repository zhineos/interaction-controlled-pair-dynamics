"""Check this module using an existing pinned Lake packages cache, read-only."""

import os
from pathlib import Path
from subprocess import run
import sys


def main():
    if len(sys.argv) != 2:
        raise SystemExit("usage: python3 -B check_cached.py PATH/TO/.lake/packages")
    root = Path(sys.argv[1]).resolve()
    here = Path(__file__).resolve().parent
    directories = sorted(root.glob("*/.lake/build/lib/lean"))
    if not directories:
        raise SystemExit(f"no compiled dependency libraries in {root}")
    names = ("trace_closed_words", "trace_moment_two", "bloch_hermitian", "charpoly_gauge",
             "trace_gauge", "eigenpair_scaling", "occupation_scaling", "contour_scaling")
    source = (here/"BlochMath.lean").read_text()
    source += "".join(f"\n#print axioms BlochMath.{name}" for name in names) + "\n"
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, directories)))
    result = run(["lean", "--stdin"], input=source, text=True, capture_output=True, cwd=here, env=env)
    print(result.stdout, end="")
    print(result.stderr, end="", file=sys.stderr)
    if result.returncode or "sorryAx" in result.stdout:
        raise SystemExit("Lean check failed")


if __name__ == "__main__":
    main()

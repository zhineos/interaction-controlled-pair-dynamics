"""List/check first-party Python import closure for endpoint execution."""

import argparse
import ast
from hashlib import sha256
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


def closure(roots, root=ROOT):
    seen, pending = set(), list(roots)
    while pending:
        p = pending.pop()
        if p in seen:
            continue
        seen.add(p)
        for n in ast.walk(ast.parse((root/p).read_text())):
            if isinstance(n, ast.Import):
                names = [a.name for a in n.names]
            elif isinstance(n, ast.ImportFrom):
                if n.level:
                    base = ".".join(Path(p).parent.parts[:len(Path(p).parent.parts)-n.level+1])
                    module = ".".join(x for x in (base,n.module) if x)
                else:
                    module = n.module
                names = [module] + [f"{module}.{a.name}" for a in n.names]
            else:
                continue
            for name in filter(None,names):
                parts = name.split(".")
                for j in range(1,len(parts)+1):
                    init = Path(*parts[:j],"__init__.py").as_posix()
                    if (root/init).is_file():
                        pending.append(init)
                file = Path(*parts).with_suffix(".py").as_posix()
                if (root/file).is_file():
                    pending.append(file)
    return sorted(seen)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("entry",nargs="+")
    p.add_argument("--hash", action="store_true", help="print SHA-256 manifest format")
    a = p.parse_args()
    for path in closure(a.entry):
        print(f"{sha256((ROOT/path).read_bytes()).hexdigest()}  {path}" if a.hash else path)

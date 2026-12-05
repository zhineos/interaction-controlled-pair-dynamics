"""Build the working manuscript and supplement without touching the frozen source."""

import os
from pathlib import Path
import re
import shutil
import subprocess
from tempfile import TemporaryDirectory


HERE = Path(__file__).resolve().parent
STEMS = ("paper2_common_preparation", "paper2_common_preparation_supplement")
TROUBLE = re.compile(
    r"(?im)^.*(?:Overfull \\[hv]box|undefined citations?|undefined references?|"
    r"Citation .*undefined|Reference .*undefined|Float too large).*$"
)


def main():
    engine = shutil.which("pdflatex")
    if not engine:
        raise SystemExit("Install TeX Live or MacTeX with a working pdfLaTeX format.")
    env = {**os.environ, "SOURCE_DATE_EPOCH": "1796256000", "FORCE_SOURCE_DATE": "1", "TZ": "UTC"}
    with TemporaryDirectory(prefix="paper2-revision-") as directory:
        build = Path(directory)
        for stem in STEMS:
            for _ in range(3):
                result = subprocess.run(
                    [engine, "-halt-on-error", "-file-line-error", "-interaction=nonstopmode",
                     "-no-shell-escape", f"-output-directory={build}", f"{stem}.tex"],
                    cwd=HERE, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                )
                if result.returncode:
                    raise SystemExit(result.stdout)
            issues = TROUBLE.findall((build / f"{stem}.log").read_text(errors="replace"))
            if issues:
                raise SystemExit(f"{stem}:\n" + "\n".join(issues))
        for stem in STEMS:
            name = f"{stem}.pdf"
            shutil.copyfile(build / name, HERE / name)
            print(f"Compiled: {HERE / name}")


if __name__ == "__main__":
    main()

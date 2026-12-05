"""Compile both local PDFs with pdfLaTeX, keeping intermediate files temporary."""

from datetime import datetime, timezone
import os
from pathlib import Path
import re
import shutil
import subprocess
from tempfile import TemporaryDirectory


HERE = Path(__file__).resolve().parent
STEMS = ("interaction_controlled_pair_motion", "interaction_controlled_pair_motion_supplement")


def main():
    engine = shutil.which("pdflatex")
    if not engine:
        raise SystemExit("Install pdfLaTeX (TeX Live or MacTeX) and add it to PATH.")
    env = os.environ.copy()
    env.setdefault("SOURCE_DATE_EPOCH",str(int(datetime(2026,11,26,tzinfo=timezone.utc).timestamp())))
    env.setdefault("FORCE_SOURCE_DATE","1")
    with TemporaryDirectory(prefix="pair-motion-latex-") as tmp:
        temp = Path(tmp)
        for stem in STEMS:
            for _ in range(3):
                proc = subprocess.run(
                    [engine,"-halt-on-error","-file-line-error","-interaction=nonstopmode",
                     "-no-shell-escape",f"-output-directory={temp}",f"{stem}.tex"],
                    cwd=HERE,env=env,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,
                )
                if proc.returncode:
                    raise SystemExit(proc.stdout)
            log = (temp/f"{stem}.log").read_text(errors="replace")
            trouble = re.findall(r"(?im)^.*(?:Overfull \\[hv]box|undefined citations?|undefined references?|"
                                 r"Citation .*undefined|Reference .*undefined|Float too large).*$",log)
            if trouble:
                raise SystemExit(f"{stem}:\n"+"\n".join(trouble))
        for stem in STEMS:
            filename = stem+".pdf"
            shutil.copyfile(temp/filename,HERE/filename)
            print("Compiled:",HERE/filename)


if __name__ == "__main__":
    main()

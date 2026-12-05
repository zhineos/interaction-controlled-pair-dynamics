"""Package an explicit local release inventory; no production archives."""

from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo


HERE = Path(__file__).resolve().parent
LEAN = HERE.parents[1]/"bloch_math/lean"
STEM = "interaction_controlled_pair_motion"
TEX = (
    "README.md", "authors.tex", "preamble.tex", "references.tex", "build.py",
    "curvature_rows.tex", "excursion_rows.tex", "directional_curvature.json",
    "frozen_model.json", "sampled_observables.json", f"{STEM}.tex", f"{STEM}_supplement.tex",
)
FIGURES = (
    "fig1_signed_loops.pdf", "fig2_pair_spectra.pdf", "fig3_forecast_and_dynamics.pdf",
    "fig4_interaction_control.pdf", "figS1_quenched_traces.pdf", "figS2_crossed_seams.pdf",
)
PROOFS = (
    "BlochMath.lean", "PairMotion.lean", "PairMotionBounds.lean", "PairMotionWork.lean",
    "PAIR_MOTION_VERIFICATION.md", "lakefile.toml", "lake-manifest.json", "lean-toolchain",
)


def main():
    output = HERE/f"{STEM}_sources.zip"
    files = {n:HERE/n for n in TEX}
    files |= {f"figures/{n}":HERE/"figures"/n for n in FIGURES}
    files |= {f"lean/{n}":LEAN/n for n in PROOFS}
    tmp = output.with_suffix(".zip.new")
    if tmp.exists():
        raise FileExistsError(tmp)
    try:
        with ZipFile(tmp,"x") as archive:
            for name,path in sorted(files.items()):
                info = ZipInfo(name,date_time=(2026,11,26,0,0,0))
                info.compress_type = ZIP_DEFLATED
                archive.writestr(info,path.read_bytes())
        with ZipFile(tmp) as archive:
            if archive.testzip() is not None:
                raise ValueError("Corrupt source bundle")
        tmp.replace(output)
    finally:
        tmp.unlink(missing_ok=True)
    print(output)


if __name__=="__main__":
    main()

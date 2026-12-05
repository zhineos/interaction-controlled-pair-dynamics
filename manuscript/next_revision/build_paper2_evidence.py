"""Package the local Paper II minor-revision candidate without numerical launch inputs."""

import argparse
import gzip
from hashlib import sha256
import io
import json
from pathlib import Path
import tarfile


ROOT = Path(__file__).resolve().parents[2]
REV = "manuscript/next_revision/"
LATEX = "manuscript/latex/"
REPORT = "reports/molecular_pair_spectral_robustness/"
REVIEW = "docs/reviewer/"
LEAN = "bloch_math/lean/"
RESULT = REPORT + "retained_sign_reduction_20261201.json"

FILES = (
    REVIEW + "PAPER2_MINOR_REVISION_EVIDENCE_20261203.md",
    REVIEW + "paper2_four_band_replay_20261201.tar.gz.sha256",
    *(REVIEW + "packet_20261201/callisto/" + name for name in (
        "callisto-48h-completion.json", "callisto-completion.json",
        "callisto-parallel-completion.json", "final_replay_20261201.log", "packet.json",
    )),
    "manuscript/REPRODUCIBILITY.md", "manuscript/figure_data.npz", "manuscript/figure_data.json",
    *(REV + name for name in (
        "PAPER_II_REVISION.md", "build_paper2.py", "build_paper2_evidence.py",
        "check_paper2_allowance.py", "audit_paper2_lean.py", "render_paper2_figures.py",
        "paper2_lean_axioms_author_20261203.json",
        "seam_figure_data_128.json", "seam_figure_data_128.json.sha256",
        "paper2_certificate_methods.tex", "paper2_style.tex", "paper2_common_preparation.tex",
        "paper2_common_preparation.pdf", "paper2_common_preparation_supplement.tex",
        "paper2_common_preparation_supplement.pdf",
    )),
    *(REV + "figures/" + name + ".pdf" for name in (
        "fig1_signed_loops", "fig2_pair_spectra", "fig3_forecast_and_dynamics",
        "fig4_interaction_control", "fig5_common_preparation_endpoints",
        "figS1_quenched_traces", "figS2_crossed_seams",
    )),
    *(LATEX + name for name in (
        "authors.tex", "preamble.tex", "references.tex", "curvature_rows.tex",
        "excursion_rows.tex", "frozen_model.json",
    )),
    *("MOLECULAR_PAIR_" + name + ".md" for name in (
        "RAW_REVERSAL_PROTOCOL", "MATCHED_REVERSAL_AUDIT",
        "INTERACTION_QUENCH_PRODUCTION_PROTOCOL", "INTERACTION_QUENCH_PRODUCTION_AUDIT",
        "COMMON_PREPARATION_AUDIT", "COMMON_PREPARATION_BOX_AUDIT", "COMMON_PREPARATION_BOX_PROTOCOL",
        "SPECTRAL_ROBUSTNESS_PROTOCOL", "FOUR_BAND_CERTIFICATION_DESIGN", "FOUR_BAND_PRODUCTION",
        "FOUR_BAND_CALLISTO_CONTINUATION", "FOUR_BAND_CALLISTO_PARALLEL", "CALLISTO_48H_EXTENSION",
        "QUENCHED_ENDPOINT_PROTOCOL",
    )),
    *("two_particle/molecular_pair_" + name + ".sha256" for name in (
        "raw_reversal", "matched_reversal", "quench_production_registration",
        "quench_production", "quench_production_recovery", "common_preparation",
        "common_preparation_recovery", "common_preparation_box_registration",
        "common_preparation_box", "spectral_robustness", "static_certification_extension",
        "four_band_production_registration", "four_band_callisto_registration",
        "four_band_callisto_parallel_registration", "callisto_48h_extension", "quenched_endpoint_protocol",
    )),
    "two_particle/verify_molecular_pair_retained_sign.py",
    RESULT,
    *(REPORT + name for name in (
        "STATIC_EXTENSION.md", "CALLISTO_EXECUTION_NOTES.md",
        "QUENCHED_ENDPOINT_CALLISTO_QUALIFICATION_FAILURE_20261203.md",
        "quenched_endpoint_callisto_synthetic_production_only_20261202.json",
        "quenched_endpoint_callisto_synthetic_20261202.sha256",
        "callisto_anonymous_memory_diagnostic_20261203.json",
        "callisto_synthetic_read_path_diagnostic_20261203.json",
        "callisto_mixed_read_path_diagnostic_20261203.json",
        "callisto_volatile_direct_byte_diagnostic_20261203.json",
        "callisto_volatile_file_diagnostic_20261203.json",
    )),
    *(LEAN + name for name in ("lean-toolchain", "lakefile.toml", "lake-manifest.json",
                              "PAIR_MOTION_VERIFICATION.md", "BlochMath.lean")),
    *(LEAN + "PairMotion" + suffix + ".lean" for suffix in (
        "", "AdiabaticGroup", "Bounds", "CertificateComposition", "Certification",
        "EndpointDynamics", "FourBandDefect", "ReducedGenerator", "SpectralRobustness", "Work",
    )),
)


def build():
    payload = {}
    for name in sorted(FILES):
        source = ROOT / name
        if source.is_symlink() or source.resolve() != source or not source.is_file():
            raise ValueError(f"Expected a regular checkout file: {name}")
        payload[name] = source.read_bytes()
    for name, digest in (
        (RESULT, "740bf443004de943ed177164031dd9e78c3a04578a74651b3fb5d99d716eebd5"),
        (LATEX + "frozen_model.json", "48c51a63045b6992b5335617a3a7782cb0a35c675f3ed8f6afbf0fefba2f0b45"),
    ):
        if sha256(payload[name]).hexdigest() != digest:
            raise ValueError(f"Reviewed input changed: {name}")
    audit = json.loads(payload[REV + "paper2_lean_axioms_author_20261203.json"])
    if set(audit["modules"]) != {Path(name).stem for name in FILES if name.startswith(LEAN + "PairMotion")
                                and name.endswith(".lean")}:
        raise ValueError("Incomplete Lean audit")
    for module, record in audit["modules"].items():
        if sha256(payload[LEAN + module + ".lean"]).hexdigest() != record["sha256"]:
            raise ValueError(f"Lean source differs from the author audit: {module}")
    manifest = "".join(f"{sha256(data).hexdigest()}  {name}\n" for name, data in payload.items()).encode()
    buf = io.BytesIO()
    with gzip.GzipFile(filename="", mode="wb", fileobj=buf, mtime=0) as zipped:
        with tarfile.open(fileobj=zipped, mode="w", format=tarfile.USTAR_FORMAT) as tar:
            for name, data in [("SHA256SUMS", manifest), *payload.items()]:
                member = tarfile.TarInfo(name)
                member.mode, member.size = 0o644, len(data)
                tar.addfile(member, io.BytesIO(data))
    return buf.getvalue(), len(payload)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True, help="new .tar.gz path")
    args = parser.parse_args()
    sidecar = args.out.with_name(args.out.name + ".sha256")
    if args.out.exists() or sidecar.exists():
        raise SystemExit("Choose a fresh archive path")
    data, count = build()
    with args.out.open("xb") as file:
        file.write(data)
    with sidecar.open("x") as file:
        file.write(f"{sha256(data).hexdigest()}  {args.out.name}\n")
    print(f"{args.out}: {count} payload files, {len(data):,} bytes")


if __name__ == "__main__":
    main()

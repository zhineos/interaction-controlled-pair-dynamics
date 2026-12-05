"""Replot stored Paper II results in the Zhineos companion papers' house style."""

import argparse
from decimal import Decimal
from fractions import Fraction
from hashlib import file_digest, sha256
import json
from math import ceil, floor
import os
from pathlib import Path

import matplotlib as mpl
import numpy as np


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
CERT = ROOT / "reports/molecular_pair_spectral_robustness/retained_sign_reduction_20261201.json"
CERT_SHA = "740bf443004de943ed177164031dd9e78c3a04578a74651b3fb5d99d716eebd5"
# Primary receipt of the registered U=0 common-preparation endpoint (DYN-04, 5 Dec 2026).
ENDPOINT = ROOT / "reports/molecular_pair_spectral_robustness/quenched_endpoint_replay_primary.json"
ENDPOINT_SHA = "64cbfdc2adccc2d89cf811a4f584273c419c3ef8e6c952cf35a53290e7e8bb9b"
BOX = ROOT / "data/molecular_pair_dynamics/short_arc/common_preparation_c_box128"
BOX_KEYS = ("raw_from_nominal", "nominal_from_raw")
SEAM_EXTRACT = HERE / "seam_figure_data_128.json"
NAVY, INK, SOFT, RULE = "#1B3A5C", "#1A1A1A", "#585F66", "#A3AEBA"
BLUE, VERMILLION, GREEN = "#0072B2", "#D55E00", "#009E73"
ARMS = ("Nominal", "Raw reversal", "Bandwidth-matched")
SHORT_ARMS = ("Nominal", "Raw", "Matched")
DIRECTIONS = (r"$a$", r"$c$", "Equal-drop diagonal")
COLORS = (BLUE, VERMILLION, GREEN)
ARM_LINES = ("-", (0, (4, 2)), (0, (5, 1.5, 1, 1.5)))
ARM_MARKERS = ("o", "s", "^")
CONTRAST_UNIT = r"meV\,\AA"
TEXT_WIDTH, COLUMN_WIDTH, SUPP_WIDTH = 6.98, 3.365, 6.84


def use_house_style():
    # Match the companion papers' figstyle.py without importing a sibling checkout.
    os.environ.update(SOURCE_DATE_EPOCH="1796256000", FORCE_SOURCE_DATE="1", TZ="UTC")
    mpl.use("pgf")
    mpl.rcParams.update({
        "pgf.texsystem": "pdflatex", "pgf.rcfonts": False,
        "pgf.preamble": "\n".join((
            r"\usepackage[T1]{fontenc}", r"\usepackage{amsmath}",
            r"\usepackage{libertinus}", r"\usepackage{libertinust1math}",
            r"\usepackage{xcolor}", r"\pdftrailerid{}",
        )),
        "font.family": "serif", "font.size": 9, "axes.labelsize": 9,
        "axes.titlesize": 9.5, "axes.titlecolor": NAVY, "axes.labelcolor": INK,
        "axes.edgecolor": INK, "axes.linewidth": .6, "text.color": INK,
        "axes.unicode_minus": False, "xtick.labelsize": 8, "ytick.labelsize": 8,
        "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True, "ytick.right": True,
        "xtick.major.size": 3.4, "ytick.major.size": 3.4,
        "xtick.minor.size": 1.8, "ytick.minor.size": 1.8,
        "xtick.major.width": .6, "ytick.major.width": .6,
        "xtick.minor.width": .45, "ytick.minor.width": .45,
        "legend.frameon": False, "legend.fontsize": 8.5, "legend.handlelength": 2.2,
        "lines.linewidth": 1.25, "axes.labelpad": 3,
    })


def panel(ax, letter, title):
    ax.set_title(rf"\textbf{{({letter})}}\enspace {title}", loc="left", pad=5)


def arc_axis(ax, *, label=True):
    ax.set(xlim=(0, 1/8), xticks=[0, 1/16, 1/8], xticklabels=["0", r"$1/16$", r"$1/8$"])
    ax.set_xticks([1/32, 3/32], minor=True)
    if label:
        ax.set_xlabel(r"Arc coordinate $s$")


def zero(ax):
    ax.axhline(0, color=RULE, lw=.65, zorder=0)


def arm_keys():
    from matplotlib.lines import Line2D
    return [Line2D([], [], color=col, ls=ls, label=name)
            for col, ls, name in zip(COLORS, ARM_LINES, ARMS, strict=True)]


def mechanism(meta):
    import matplotlib.pyplot as plt
    from matplotlib.patches import Polygon

    fig, (left, right) = plt.subplots(1, 2, figsize=(TEXT_WIDTH, 2.28), layout="constrained",
                                     gridspec_kw={"width_ratios": [1, 1.18]})
    for ax in (left, right):
        ax.set(xlim=(0, 1), ylim=(0, 1))
        ax.set_axis_off()
    panel(left, "a", "Direct hop and virtual detour")
    panel(right, "b", "What changes under a sign flip")

    graph = left.inset_axes([.035, .12, .93, .86], zorder=1)
    graph.set(xlim=(-.25, 1.25), ylim=(-.21, .94), aspect="equal")
    graph.set_axis_off()
    sites = np.array(((0, 0), (.50, .75), (1, 0)))  # j, k, i
    graph.add_patch(Polygon(sites, facecolor="#FBF3EE", edgecolor="none", zorder=0))
    for start, finish, color, style in (
        (0, 2, BLUE, "-"), (0, 1, VERMILLION, (0, (3, 1.8))), (1, 2, VERMILLION, (0, (3, 1.8)))
    ):
        tail, head = sites[[start, finish]]
        graph.plot(*np.stack((tail, head)).T, color=color, ls=style, lw=1.65, zorder=1)
        edge = head - tail
        # Keep direction markers on the paths, clear of the orbital labels.
        graph.annotate("", tail + .64*edge, tail + .53*edge, zorder=2, arrowprops={
            "arrowstyle": "-|>", "mutation_scale": 13, "color": color,
            "lw": 1.55, "shrinkA": 0, "shrinkB": 0,
        })
    graph.scatter(*sites.T, s=155, edgecolor=NAVY, facecolor="white", lw=1.05, zorder=3)
    for point, site in zip(sites, ("j", "k", "i"), strict=True):
        graph.text(*point, f"${site}$", ha="center", va="center", fontsize=10.5, zorder=4)
    graph.text(.17, .41, r"$h_{kj}$", color=VERMILLION, ha="right", fontsize=10)
    graph.text(.83, .41, r"$h_{ik}$", color=VERMILLION, ha="left", fontsize=10)
    graph.text(.50, -.14, r"Direct $h_{ij}$", color=BLUE, ha="center", fontsize=9.5)
    left.text(.50, .045, r"Loop product $h_{ik}h_{kj}h_{ji}$", color=SOFT, ha="center")

    right.text(.02, .87, r"\textbf{Quadratic}\quad $2h_{ij}^{\,2}/U$", color=BLUE)
    right.text(.02, .74, "Unchanged at fixed hopping magnitudes")
    right.text(.02, .59, r"\textbf{Cubic}\quad $6h_{ij}(h^2)_{ij}/U^2$", color=VERMILLION)
    right.text(.02, .46, "The sign of the triangular interference term can change")
    for y, lw in ((.365, .65), (.251, .45), (.019, .65)):
        right.hlines(y, .02, .97, color=RULE, lw=lw)
    for x, label, align in ((.02, r"Loop ($10^{-3}$ eV$^3$)", "left"),
                            (.70, "Nominal", "right"), (.95, "Raw", "right")):
        right.text(x, .294, label, ha=align, color=NAVY)
    for y, family in ((.168, "b1"), (.060, "b2")):
        values = np.array([item["product_eV3"] for item in meta["loop_products"] if family in item["family"]])
        np.testing.assert_allclose(values, np.broadcast_to(values[0], values.shape), rtol=2e-12, atol=3e-18)
        right.text(.02, y, rf"$b_{family[1]}$--$\ell_{{\rm L}}$--$\ell_{{\rm S}}$")
        for x, value in zip((.70, .95), 1e3 * values[0], strict=True):
            right.text(x, y, f"${value:+.3f}$", ha="right")
    return fig


def spectra(data):
    import matplotlib.pyplot as plt
    from matplotlib.ticker import AutoMinorLocator
    fig, axes = plt.subplots(2, 3, figsize=(TEXT_WIDTH, 3.64), layout="constrained", sharey="row")
    for a, ax in enumerate(axes[0]):
        panel(ax, "abc"[a], ARMS[a])
        ax.set(xlim=(0, 64), ylim=(-8, 400), xticks=range(0, 65, 16),
               xticklabels=[r"$\Gamma$", "$X$", "$S$", "$Z$", r"$\Gamma$"],
               yticks=[0, 100, 200, 300, 400])
        ax.yaxis.set_minor_locator(AutoMinorLocator(2))
        ax.vlines([16, 32, 48], -8, 400, color=RULE, alpha=.42, lw=.55, zorder=0)
        for rank, y in reversed(list(enumerate((1e3 * (data["spectra_eV"][a] - data["u_eV"])).T))):
            ax.plot(y, color=COLORS[a], lw=1.5 if rank == 0 else .78, alpha=1 if rank == 0 else .60)
        gap = data["indirect_gaps_eV"][a]
        width = 1e3 * data["widths_eV"][a, 0]
        ax.text(.05, .94, rf"Guarded gap: {gap:.3f} eV" "\n" rf"$W_1={width:.2f}$ meV",
                transform=ax.transAxes, va="top", fontsize=8.2, color=SOFT)
    axes[0, 0].set_ylabel(r"$E_j-U$ (meV)")
    for dim, ax in enumerate(axes[1]):
        panel(ax, "def"[dim], DIRECTIONS[dim])
        for a, (col, ls) in enumerate(zip(COLORS, ARM_LINES, strict=True)):
            ax.plot(data["spectral_arc_s"], 1e3 * data["arc_energies_eV"][a, dim], color=col, ls=ls)
        arc_axis(ax)
        ax.set(ylim=(-.24, 8), yticks=[0, 2, 4, 6, 8])
        ax.yaxis.set_minor_locator(AutoMinorLocator(2))
    axes[1, 0].set_ylabel(r"$E_1[K(s)]-E_1(\Gamma)$ (meV)")
    fig.legend(handles=arm_keys(), loc="outside lower center", ncols=3)
    return fig


def dynamics(data):
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.ticker import AutoMinorLocator
    fig, axes = plt.subplots(2, 3, figsize=(TEXT_WIDTH, 3.65), sharey="row", layout="constrained",
                             gridspec_kw={"height_ratios": [1.3, 1]})
    s = data["s"]
    marks = np.arange(20, len(s), 32)
    for dim, (top, lower) in enumerate(axes.T):
        panel(top, "abc"[dim], DIRECTIONS[dim])
        panel(lower, "def"[dim], "Residual range")
        for a, col in enumerate(COLORS):
            forecast = data["forecast_eV_A"][a, dim]
            for f, (ls, offset) in enumerate((((0, (3, 2)), -.13), ("-", .13))):
                trace = data["interacting_eV_A"][a, f, dim]
                top.plot(s, 1e3 * trace, color=col, ls=ls, lw=1.18)
                residual = 1e6 * (trace - forecast)
                x = a + offset
                lo, hi = residual.min(), residual.max()
                lower.vlines(x, lo, hi, color=col, ls=ls, lw=1.2)
                lower.hlines([lo, hi], x - .065, x + .065, color=col, lw=.9)
            top.plot(s[marks], 1e3 * forecast[marks], color=col, ls="none",
                     marker=ARM_MARKERS[a], mfc="white", mew=.8, ms=3.35)
        zero(top)
        zero(lower)
        arc_axis(top)
        top.set(ylim=(-28, 1.25), yticks=[-25, -20, -15, -10, -5, 0])
        top.yaxis.set_minor_locator(AutoMinorLocator(2))
        lower.set(xlim=(-.48, 2.48), xticks=range(3), xticklabels=SHORT_ARMS,
                  ylim=(-.287, .023), yticks=[-.25, -.15, -.05, 0])
    axes[0, 0].set_ylabel(r"$F\,\Delta X_\parallel$ (" + CONTRAST_UNIT + ")")
    axes[1, 0].set_ylabel(r"Residual ($\mu$eV\,\AA)")
    keys = [Line2D([], [], color=col, marker=marker, mfc="white", ms=3.5, label=name)
            for col, marker, name in zip(COLORS, ARM_MARKERS, ARMS, strict=True)]
    keys += [
        Line2D([], [], color=INK, ls="--", label="0.10 meV"),
        Line2D([], [], color=INK, label="0.20 meV"),
    ]
    fig.legend(handles=keys, loc="outside lower center", ncols=3)
    return fig


def quench(data):
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.ticker import AutoMinorLocator
    fig, axes = plt.subplots(1, 2, figsize=(TEXT_WIDTH, 2.46), layout="constrained")
    for a, ax in enumerate(axes):
        col = COLORS[a + 1]
        panel(ax, "ab"[a], ("Raw minus nominal", "Bandwidth-matched minus nominal")[a])
        zero(ax)
        ax.set(xlim=(-.5, 2.5), xticks=range(3), xticklabels=DIRECTIONS)
        ax.set_ylim((-2.5, .82) if a == 0 else (-1.0, 10.1))
        ax.yaxis.set_minor_locator(AutoMinorLocator(2))
        for u, (marker, offset) in enumerate((("o", -.17), ("D", .17))):
            for f in range(2):
                x = np.arange(3) + offset + (-.050, .050)[f]
                y = 1e3 * data["contrast_eV_A"][a, f, :, u]
                width = 1e3 * data["contrast_allowance_eV_A"][a, f, :, u]
                ax.errorbar(x, y, yerr=width, fmt=marker, color=col, ms=4.7,
                            mfc="white" if f == 0 else col, mew=.86, lw=.9, capsize=1.9)
    axes[0].set_ylabel("Excursion contrast (" + CONTRAST_UNIT + ")")
    keys = [
        Line2D([], [], color=INK, ls="none", marker="o", mfc="white", ms=4.5, label=r"Retained $U_0$"),
        Line2D([], [], color=INK, ls="none", marker="D", mfc="white", ms=4.5, label="Quenched"),
        Line2D([], [], color=INK, ls="none", marker="o", mfc="white", ms=4.5, label="Open: 0.10 meV"),
        Line2D([], [], color=INK, ls="none", marker="o", ms=4.5, label="Filled: 0.20 meV"),
    ]
    fig.legend(handles=keys, loc="outside lower center", ncols=4)
    return fig


def certificate(data):
    """Retained-U upper bound (one-sided) and certified U=0 interval for each common source.

    Only the two certified endpoints are drawn; nothing is interpolated in U.
    """
    import matplotlib.pyplot as plt
    report, endpoint = data
    pole = Fraction(report["pole_contrast_upper_meV_A"])
    allowance = Fraction("1.822")
    bounds = report["contrast_upper_meV_A"]
    if set(bounds) != {"nominal", "raw"} or any(
        Fraction(x) != pole + allowance or Fraction(x) >= 0 for x in bounds.values()
    ):
        raise ValueError("Unexpected retained certificate arithmetic")
    if endpoint["status"] != "certified-positive-quenched-contrasts" or endpoint.get("receipt_role") != "primary":
        raise ValueError("Unexpected endpoint receipt")
    quench = {s: [Fraction(v) for v in endpoint["contrast_meV_A"][s]] for s in ("nominal", "raw")}
    if any(lo <= 0 or hi < lo for lo, hi in quench.values()):
        raise ValueError("Endpoint intervals must be strictly positive")
    upper = float(pole + allowance)
    upper_print = Decimal(ceil((pole + allowance) * 10**7)).scaleb(-7)
    fig, ax = plt.subplots(figsize=(COLUMN_WIDTH, 1.72), layout="constrained")
    ax.set(xlim=(-1.25, .92), ylim=(-.15, 1.95), yticks=[1.45, .45],
           xticks=[-1, -.5, 0, .5], xlabel="Raw minus nominal (" + CONTRAST_UNIT + ")")
    ax.set_yticklabels(["Nominal source", "Raw source"])
    for side in ("right", "top"):
        ax.spines[side].set_visible(False)
    ax.tick_params(axis="y", length=0)
    ax.tick_params(axis="x", top=False)
    ax.axvline(0, color=SOFT, lw=.72, ls="--")
    for y, source in ((1.45, "nominal"), (.45, "raw")):
        ax.annotate("", (-1.2, y), (upper, y),
                    arrowprops=dict(arrowstyle="-|>", color=BLUE, lw=1.3, shrinkA=0, shrinkB=0))
        ax.plot(upper, y, marker="o", ms=4, color=BLUE)
        lo, hi = quench[source]
        ax.plot(float(lo + hi) / 2, y, marker="D", ms=4.6, color=VERMILLION)
        lo_print = Decimal(floor(lo * 10**4)).scaleb(-4)     # outward: a lower bound rounds down
        ax.text(float(hi) + .07, y, rf"$\ge {lo_print:.4f}$", ha="left", va="center", color=VERMILLION)
    ax.text(upper + .03, 1.82, rf"$U_0$: $\le {upper_print:.7f}$", ha="right", color=NAVY)
    ax.text(.55, 1.82, r"$U=0$", ha="center", color=VERMILLION)
    return fig


def quenched_traces(data):
    import matplotlib.pyplot as plt
    from matplotlib.ticker import AutoMinorLocator
    fig, axes = plt.subplots(2, 3, figsize=(SUPP_WIDTH, 3.05), sharey=True,
                             layout="constrained")
    for f, row in enumerate(axes):
        for dim, ax in enumerate(row):
            panel(ax, "abcdef"[3*f + dim], DIRECTIONS[dim] + (", 0.10 meV", ", 0.20 meV")[f])
            zero(ax)
            for a, (col, ls) in enumerate(zip(COLORS, ARM_LINES, strict=True)):
                ax.plot(data["s"], 1e3 * data["quenched_eV_A"][a, f, dim], color=col, ls=ls)
            arc_axis(ax, label=f == 1)
            ax.set(ylim=(-.06, 1.45), yticks=[0, .4, .8, 1.2])
            ax.yaxis.set_minor_locator(AutoMinorLocator(2))
        row[0].set_ylabel(r"$F\,\Delta X_\parallel$ (" + CONTRAST_UNIT + ")")
    fig.legend(handles=arm_keys(), loc="outside lower center", ncols=3)
    return fig


def seams(box_data):
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.ticker import AutoMinorLocator
    fig, (left, right) = plt.subplots(1, 2, figsize=(SUPP_WIDTH, 2.32), layout="constrained")
    panel(left, "a", "Seam probability")
    panel(right, "b", r"Radial distributions at $s=1/8$")
    prep_keys = []
    for a, archive in enumerate(box_data):
        col, ls = COLORS[a], ARM_LINES[a]
        s, rad_s, seam, outside, radial, masses, r = (archive[name] for name in
            ("s", "radial_s", "total_seam", "outside_seam", "endpoint_radial", "endpoint_masses", "radial_bins_A"))
        left.semilogy(s, np.maximum(seam, 1e-12), color=col, ls=ls)
        keep = outside > 1e-12
        left.scatter(rad_s[keep], outside[keep], marker=("o", "s")[a], edgecolor=col,
                     facecolor="white", s=17, lw=.76, zorder=3)
        for component, pattern in enumerate((":", ls)):
            cdf = np.cumsum(radial[component]) / masses[component]
            right.step(r[1:], cdf, where="post", color=col, ls=pattern)
        prep_keys.append(Line2D([], [], color=col, ls=ls, label=SHORT_ARMS[a] + " source"))
    left.axhline(1e-7, color=SOFT, ls=(0, (2, 2)), lw=.8)
    left.text(.118, 1.45e-7, r"Seam gate", ha="right", fontsize=8, color=SOFT)
    left.set(ylim=(1e-10, 1.5e-5), ylabel="Relative seam probability")
    arc_axis(left)
    right.set(xlim=(0, 1000), ylim=(0, 1.05), xlabel=r"Relative separation (\AA)",
              ylabel="Conditional cumulative weight")
    right.xaxis.set_minor_locator(AutoMinorLocator(2))
    right.yaxis.set_minor_locator(AutoMinorLocator(2))
    right.legend(handles=[Line2D([], [], color=SOFT, ls=":", label="Upper group"),
                          Line2D([], [], color=SOFT, label="Outside group")],
                 loc="lower right", fontsize=8)
    fig.legend(handles=prep_keys, loc="outside lower center", ncols=2)
    return fig


def digest(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def extract_seams():
    """Reduce only the plotted arrays; there are no wavefunctions in the output."""
    with (BOX / "SHA256SUMS").open() as manifest:
        certified = dict(reversed(line.rstrip("\n").split("  ", 1)) for line in manifest)
    series = {}
    for key in BOX_KEYS:
        path = BOX / f"{key}.npz"
        if digest(path) != certified[path.name]:
            raise ValueError(f"Seam archive failed authentication: {path.name}")
        with np.load(path, allow_pickle=False) as archive:
            parts = archive["component_metrics"]
            series[key] = {k: v.tolist() for k, v in {
                "s": archive["s"], "radial_s": archive["radial_s"],
                "total_seam": archive["trace"][:, 2], "outside_seam": parts[:, 2, 2],
                "endpoint_radial": archive["radial"][-1, [1, 2]],
                "endpoint_masses": parts[-1, [1, 2], 0], "radial_bins_A": archive["radial_bins_A"],
            }.items()}
    return {
        "schema": 1, "source_dir": str(BOX.relative_to(ROOT)),
        "source_sha256": {f"{key}.npz": certified[f"{key}.npz"] for key in BOX_KEYS},
        "radial_component_order": ["upper group", "outside group"], "series": series,
    }


def read_box():
    expected, name = SEAM_EXTRACT.with_suffix(".json.sha256").read_text().strip().split("  ", 1)
    raw = SEAM_EXTRACT.read_bytes()
    if name != str(SEAM_EXTRACT.relative_to(ROOT)) or sha256(raw).hexdigest() != expected:
        raise ValueError("Compact seam extract failed authentication")
    doc = json.loads(raw)
    if doc["schema"] != 1 or doc["radial_component_order"] != ["upper group", "outside group"]:
        raise ValueError("Unknown seam extract schema or component order")
    return [{k: np.array(v) for k, v in doc["series"][key].items()} for key in BOX_KEYS]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--only", metavar="NAME", help="render only this figure, e.g. fig5_common_preparation_endpoints")
    parser.add_argument("--export-seams", type=Path, metavar="NEW.json",
                        help="copy plotted scalars from authenticated local archives, then exit")
    args = parser.parse_args()
    if args.export_seams:
        raw = (json.dumps(extract_seams(), sort_keys=True, separators=(",", ":"), allow_nan=False) + "\n").encode()
        with args.export_seams.open("xb") as stream:
            stream.write(raw)
        print(f"{sha256(raw).hexdigest()}  {args.export_seams}")
        return
    use_house_style()
    import matplotlib.pyplot as plt
    source = HERE.parent / "figure_data.npz"
    meta = json.loads((HERE.parent / "figure_data.json").read_text())
    if meta["schema"] != 1 or digest(source) != meta["data_sha256"]:
        raise ValueError("Manuscript figure extract failed authentication")
    raw = CERT.read_bytes()
    if sha256(raw).hexdigest() != CERT_SHA:
        raise ValueError("Retained certificate failed authentication")
    endpoint_raw = ENDPOINT.read_bytes()
    if sha256(endpoint_raw).hexdigest() != ENDPOINT_SHA:
        raise ValueError("Endpoint receipt failed authentication")
    import sys
    sys.set_int_max_str_digits(0)       # the receipt stores exact rationals with long numerators
    endpoint = json.loads(endpoint_raw)
    with np.load(source, allow_pickle=False) as data:
        arrays = {key: data[key] for key in data.files}
    box = read_box()
    destination = HERE / "figures"
    destination.mkdir(exist_ok=True)
    for name, draw, data in (
        ("fig1_signed_loops", mechanism, meta),
        ("fig2_pair_spectra", spectra, arrays),
        ("fig3_forecast_and_dynamics", dynamics, arrays),
        ("fig4_interaction_control", quench, arrays),
        ("fig5_common_preparation_endpoints", certificate, (json.loads(raw), endpoint)),
        ("figS1_quenched_traces", quenched_traces, arrays),
        ("figS2_crossed_seams", seams, box),
    ):
        if args.only and name != args.only:
            continue
        figure = draw(data)
        path = destination / (name + ".pdf")
        figure.savefig(path, metadata={"Creator": "Paper II / Zhineos", "CreationDate": None, "ModDate": None})
        plt.close(figure)
        print(path.relative_to(ROOT))


if __name__ == "__main__":
    main()

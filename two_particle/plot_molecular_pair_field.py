"""Plot preregistered center-line forecasts and gaps without a field evolution."""

import json

import matplotlib.pyplot as plt
import numpy as np

from ambient_cooling.run_band_projection_audit import check
from two_particle.check_molecular_pair_field import DIRECTIONS, OUT, ROOT, digest


STYLE = {"nominal": ("Nominal", "#193863"), "raw": ("Raw $b_2$ reversal", "#bd5b29"),
         "matched": ("Bandwidth-matched", "#288063")}
LABEL = {"a": r"$a$ axis", "c": r"$c$ axis", "diagonal": "Equal-drop diagonal"}


def main():
    for line in (OUT/"SHA256SUMS").read_text().splitlines():
        sha, file = line.split("  ")
        check(digest(OUT/file) == sha, f"Altered field preflight record: {file}")
    result = json.loads((OUT/"results.json").read_text())
    fig, ax = plt.subplots(2, 3, figsize=(11, 6.1), layout="constrained")
    for col, direction in enumerate(DIRECTIONS):
        for arm, (label, color) in STYLE.items():
            row = result["model"][arm][direction]
            with np.load(OUT/f"{arm}_{direction}.npz", allow_pickle=False) as d:
                s, e = d["s"], d["q64_E"]
                if row["arcs"]["short"]["single_band_centerline_passed"]:
                    x = d["q64_short_longitudinal_times_F"]
                    ax[0, col].plot(s[:len(x)], 1e3*x, label=label, color=color, linewidth=1.75)
                ax[1, col].plot(s, 1e3*np.maximum(0., e[:, 1]-e[:, 0]), label=label, color=color, linewidth=1.6)
        ax[0, col].set_title(LABEL[direction])
        ax[0, col].set_xticks([0, 1/16, 1/8], labels=["0", "1/16", "1/8"])
        ax[0, col].set_xlabel("Short-arc cycle fraction $s$")
        ax[1, col].axhline(result["W_eV"], ls=":", c=".55", lw=.8)
        ax[1, col].set_xticks(np.linspace(0, 1, 5))
        ax[1, col].set_xlabel("Full nominal cycle fraction $s$")
        for a in ax[:, col]:
            a.grid(alpha=.18, axis="y")
            a.set_axisbelow(True)
    ax[0, 0].set_ylabel(r"Predicted $F\,\Delta X_\parallel$ (meV Å)")
    ax[1, 0].set_ylabel("Lowest internal gap (meV)")
    ax[0, 0].legend(frameon=False, fontsize=8)
    fig.suptitle("Molecular pair field preflight: exact dispersion, no time evolution", fontweight="bold")
    fig.savefig(ROOT/"two_particle"/"figures"/"molecular_pair_field_preflight.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    main()

"""Plot the registered zero-field molecular archive without new eigensolves."""

import json

import matplotlib.pyplot as plt
import numpy as np

from ambient_cooling.run_band_projection_audit import check
from two_particle.run_molecular_pair_spectrum import OUT, PATH, ROOT, digest


ARM_NAMES = {"nominal": "Nominal", "raw": "Raw $b_2$ reversal", "matched": "Bandwidth-matched reversal"}
ARM_COLORS = {"nominal": "#193863", "raw": "#bd5b29", "matched": "#288063"}
RANK_COLORS = ["#193863", "#bd5b29", "#288063", "#88639b"]
TICKS = [r"$\Gamma$", "$X$", "$S$", "$Z$", r"$\Gamma$"]


def verify():
    for line in (OUT/"SHA256SUMS").read_text().splitlines():
        sha, name = line.split("  ")
        check(digest(OUT/name) == sha, f"Archive check failed for {name}.")
    return json.loads((OUT/"results.json").read_text())


def path_data(arm, tag, report):
    r = report["runs"][arm][tag]
    with np.load(OUT/f"{arm}_{tag}_K{r['final_K_size']}_validation.npz", allow_pickle=False) as d:
        index = [int(np.flatnonzero(np.all(d["K"] == k, axis=1))[0]) for k in PATH]
        roots = d["q64_E"].copy()
        good = d["q64_resolved"].copy()
        edge = d["q64_edge"].copy()
        cap = d["q64_edge_remainder"].copy()
        retry = d["rescue_indices"]
        if len(retry):
            roots[retry], good[retry] = d["q128_E"], d["q128_resolved"]
            edge[retry], cap[retry] = d["q128_edge"], d["q128_edge_remainder"]
        good[r["relative_gate"]["remaining_failures"]] = False
        return np.where(good, roots, np.nan)[index], edge[index], cap[index]


def compact(r):
    cases = []
    for arm, spectrum in r["runs"].items():
        for tag, row in spectrum.items():
            k = row["final_K_size"]
            data = row["momentum_meshes"][f"K{k}"]
            case = {"arm": arm, "U_over_nominal_W": int(tag[1:]), "U_eV": row["U_eV"], "final_K_size": k,
                    **{key: data[key] for key in ("ranked_width_eV", "resolved_count_histogram",
                                                 "min_sampled_direct_gap_uniform_ranks_eV", "four_band_span_eV")},
                    "certified": row["isolation"], "momentum_gate": row["momentum_gate"],
                    "q_rescues": len(row["relative_gate"]["initial_failures"]),
                    "q_remaining_failures": len(row["relative_gate"]["remaining_failures"]),
                    "Gamma_ranked_principal_masses_in_me": [t.get("principal_mass_in_me") for t in row["curvature"][0]["ranks"]],
                    "observable_order": row["relative_gate"]["observable_order"],
                    "path_observable_min": row["relative_gate"]["path_min"],
                    "path_observable_max": row["relative_gate"]["path_max"]}
            cases.append(case)
    return {"input_and_protocol": {k: r[k] for k in ("source_sha256", "protocol_sha256", "preflight_sha256")},
            "W_eV": r["W_eV"], "W_raw_eV": r["W_raw_eV"], "b2_bandwidth_scale": r["b2_bandwidth_scale"],
            "cases": cases, "geometry": r["geometry"], "strong_coupling": r["strong"], "controls": r["controls"]}


def main():
    r = verify()
    (ROOT/"two_particle"/"molecular_pair_spectrum.json").write_text(json.dumps(compact(r), indent=2)+"\n")
    t = np.arange(len(PATH))
    fig, axs = plt.subplots(2, 2, figsize=(11.2, 7.6), layout="constrained")
    a, b, c, d = axs.flat
    e, edge, cap = path_data("nominal", "U1", r)
    a.fill_between(t, np.min(edge)-.025, edge+cap, color="#e5e9ed", label="Free upper edge\nand mesh bound")
    a.plot(t, edge, color=".50", linewidth=.9)
    for i, color in enumerate(RANK_COLORS):
        a.plot(t, e[:, i], color=color, linewidth=1.65)
    a.set_ylim(np.min(edge)-.02, np.nanmax(e)+.025)
    a.set_title("A. Nominal at $U/W=1$: partial isolation", loc="left")
    a.set_ylabel("Pair energy (eV)")
    a.legend(loc="lower right", frameon=True, fontsize=8)

    for arm, name in ARM_NAMES.items():
        e, _, _ = path_data(arm, "U2", r)
        z = 1e3*(e[:, 0]-e[0, 0])
        b.plot(t, z, color=ARM_COLORS[arm], label=name, linewidth=1.8)
    b.set_ylabel(r"$E_1(\mathbf{K})-E_1(\Gamma)$ (meV)")
    b.set_title("B. Lowest bound branch at fixed $U=2W$", loc="left")
    b.legend(loc="upper left", frameon=False, fontsize=8)

    x = np.arange(4)
    for j, arm in enumerate(ARM_NAMES):
        z = r["runs"][arm]["U2"]
        widths = z["momentum_meshes"][f"K{z['final_K_size']}"]["ranked_width_eV"]
        c.bar(x+(j-1)*.24, 1e3*np.asarray(widths, float), width=.23, color=ARM_COLORS[arm], label=ARM_NAMES[arm])
    c.set_xticks(x, labels=["1 (lowest)", "2", "3", "4 (highest)"])
    c.set_ylabel("Sampled bandwidth (meV)")
    c.set_xlabel("Pair energy rank")
    c.set_title("C. Ranked bandwidths at fixed $U$", loc="left")

    with np.load(OUT/"strong.npz", allow_pickle=False) as src:
        for i, color in enumerate(RANK_COLORS):
            for source, style in (("q64_E", "-"), ("cubic", "--")):
                val = src[f"raw_16_{source}"]-src[f"nominal_16_{source}"]
                d.plot(t, 1e3*(val[:len(t), i]-val[0, i]), style, color=color, linewidth=1.6,
                       alpha=.90, label=f"Rank {i+1}" if style == "-" else None)
    d.axhline(0, color=".6", lw=.7)
    d.set_ylabel(r"$\Delta E_j(\mathbf{K})-\Delta E_j(\Gamma)$ (meV)")
    d.set_title("D. Raw sign contrast at $U/W=16$", loc="left")
    d.legend(ncols=2, fontsize=8, loc="best", frameon=True)
    d.text(.02, .98, "Solid: exact  ·  dashed: cubic", transform=d.transAxes, va="top", fontsize=8,
           bbox={"facecolor": "white", "edgecolor": "none", "alpha": .8})

    for ax in (a, b, d):
        ax.set_xlim(0, 64)
        ax.set_xticks(np.arange(0, 65, 16), labels=TICKS)
        ax.set_xlabel("Folded total momentum")
    for ax in axs.flat:
        ax.grid(alpha=.18, axis="y")
        ax.set_axisbelow(True)
    fig.suptitle("Four-molecule network: zero-field bound-pair dispersion", fontweight="bold")
    fig.savefig(ROOT/"two_particle"/"figures"/"molecular_pair_dispersion.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    main()

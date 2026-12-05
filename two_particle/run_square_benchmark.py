"""Run the clean square-lattice two-particle spectral and field benchmarks."""

from hashlib import sha256
import json
from pathlib import Path
from time import perf_counter

import matplotlib.pyplot as plt
import numpy as np
from threadpoolctl import threadpool_limits

from two_particle.square_dynamics import FIELDS, LABELS, U, compare, open_gauge_preflight, propagate
from two_particle.square_spectrum import finite_preflight, require, spectrum_audit


HERE = Path(__file__).resolve().parent
OUT = HERE.parent/"data"/"two_particle_bloch"
COLORS = {"bound": "#187483", "separated": "#ba5432", "free": "#263649"}
LEGEND = {"bound": "Prepared bound band", "separated": "Separated, same U", "free": "Separated, U=0"}


def band_figure(bands):
    s = np.arange(len(bands["K"]))
    edge = bands["continuum_edge"]
    fig, axs = plt.subplots(1, 2, figsize=(10.5, 4.2), layout="constrained")
    ax = axs[0]
    ax.fill_between(s, -edge, edge, color="#d4dfe7", label="Continuum at each K")
    ax.axhline(8, color="#6b7c8d", lw=.8, ls="--", label="Global continuum top")
    for u, c in zip((6, 10, 15), ("#813f76", "#187483", "#ba5432"), strict=True):
        a = bands[f"U{u}"]
        ax.plot(s, a[:,0], label=f"U/t = {u}", color=c)
        axs[1].plot(s, a[:,1], label=f"U/t = {u}", color=c)
    axs[1].plot(s, bands["U40"][:,1], label="U/t = 40", color="#263649", ls="--")
    ax.set_ylabel("Energy / t")
    axs[1].set_ylabel("Same-site weight of bound pole")
    for axis in axs:
        axis.set_xticks((0, 25, 50, 74), ("Γ", "X", "M", "Γ"))
        axis.set_xlabel("Total pair momentum")
        axis.grid(axis="y", alpha=.25)
        axis.legend(frameon=False, fontsize=8)
    fig.suptitle("A repulsive bound band above the same-momentum continuum", weight="bold")
    fig.savefig(HERE/"figures"/"square_bound_band.png", dpi=180)
    plt.close(fig)


def dynamic_figures(data):
    field = FIELDS[0]
    time, fields = data[field]
    t = time*field/(2*np.pi)
    fig, axs = plt.subplots(2, 2, figsize=(10.7, 6.1), layout="constrained", sharex=True)
    for k in LABELS:
        c = COLORS[k]
        line = "--" if k == "free" else "-"
        d = fields[k]
        ax = axs[0,0] if k == "bound" else axs[0,1]
        ax.plot(t, d["displacement"][:,0], color=c, lw=1.3, ls=line, label=LEGEND[k])
        axs[1,1].plot(t, d["separation"], color=c, lw=1.3, ls=line, label=LEGEND[k])
        if k != "free":
            axs[1,0].plot(t, d["survival"], color=c, lw=1.1, label=LEGEND[k])
    axs[0,0].set_title("Prepared pair")
    axs[0,1].set_title("Separated controls")
    for ax in axs[0]:
        ax.set_ylabel(r"Unwrapped COM shift $\Delta X/a$")
    axs[1,0].set_ylabel("Weight in repulsive bound band")
    axs[1,1].set_ylabel(r"Mean separation $\langle|\mathbf{r}|\rangle/a$")
    axs[1,0].set_ylim(-.06,1.08)
    axs[0,1].legend(frameon=False, fontsize=8, loc="upper right")
    for ax in axs.flat:
        ax.set_xlim(0, 3)
        ax.grid(axis="y", alpha=.23)
    fig.suptitle("A surviving bound packet oscillates twice per electron period", weight="bold")
    fig.supxlabel(r"Time / electron Bloch period · $U/t=16$, per-axis $F/t=0.60$, relative box $72^2$"
                  " · upper panels use different ranges",
                  fontsize=9)
    fig.savefig(HERE/"figures"/"square_pair_motion.png", dpi=180)
    plt.close(fig)

    fig, axs = plt.subplots(1, 2, figsize=(10.1, 4.1), layout="constrained", sharey=True)
    for ax, field in zip(axs, FIELDS, strict=True):
        _, fs = data[field]
        for k in LABELS:
            d = fs[k]
            selected = (d["freq"] > 0) & (d["freq"] <= 4)
            ax.plot(d["freq"][selected], d["spectrum"][selected]/max(d["spectrum"][selected]),
                    color=COLORS[k], ls="--" if k == "free" else "-", label=LEGEND[k])
        for target in (1, 2):
            ax.axvline(target, color="#a3a9b2", lw=.75, ls=":")
        ax.set_title(f"Per-axis F/t = {field:.2f} · L = {72 if field == .6 else 48}")
        ax.set_xlabel(r"Angular frequency $\omega/\omega_B$")
        ax.set_xticks((1, 2, 3, 4))
        ax.set_xlim(.35,3.25)
        ax.set_ylim(-.03,1.1)
        ax.grid(axis="y", alpha=.2)
    axs[0].set_ylabel("Axial current spectrum (each curve normalized)")
    axs[1].legend(frameon=False, fontsize=8, loc="upper right")
    fig.suptitle("Current frequency: bound weight distinguishes a pair from a harmonic", weight="bold")
    fig.savefig(HERE/"figures"/"square_current_spectra.png", dpi=180)
    plt.close(fig)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    require(not any(OUT.iterdir()), "Use a fresh local square-benchmark archive.")
    (HERE/"figures").mkdir(exist_ok=True)
    start = perf_counter()
    with threadpool_limits(limits=1):
        finite = finite_preflight()
        gauge = open_gauge_preflight()
        spectrum, arrays = spectrum_audit()
        np.savez_compressed(OUT/"spectrum.npz", **arrays)
        print("Independent spectral and gauge preflights passed.", flush=True)
        traces, dynamic = {}, {}
        for field in FIELDS:
            notes, times, fields = propagate(field, 48, 8)
            traces[field] = (times, fields)
            dynamic[f"{field:.2f}"] = notes
            print(f"Completed field F/t={field:.2f}.", flush=True)
        fine, t2, f2 = propagate(.6, 72, 16)
        require(np.array_equal(t2, traces[.6][0]), "Sample times changed.")
        convergence = compare(traces[.6][1], f2)
        np.savez_compressed(OUT/"field_traces.npz", **{
            f"{prefix}_{packet}_{k}": v for prefix, (_, field) in
            (("F060", traces[.6]), ("F090", traces[.9]), ("F060_fine", (t2, f2)))
            for packet, obs in field.items() for k, v in obs.items()},
            time_F060=traces[.6][0], time_F090=traces[.9][0])
    failures = {label: {packet: [k for k, ok in obs["gates"].items() if not ok]
                        for packet, obs in entry["packets"].items()}
                for label, entry in {**dynamic, "0.60_refined": fine}.items()}
    passed = convergence["passed"] and not any(v for row in failures.values() for v in row.values())
    result = {"protocol_passed": passed, "field_gate_failures": failures,
              "t": 1., "dynamics_U_over_t": U, "finite_preflight": finite,
              "open_gauge_preflight": gauge, "bound_band": spectrum, "dynamics": dynamic,
              "F060_refined": fine, "F060_joint_step_box_comparison": convergence}
    (HERE/"square_benchmark.json").write_text(json.dumps(result, indent=1)+"\n")
    band_figure(arrays)
    dynamic_figures({**traces, .6: (t2, f2)})
    (OUT/"SHA256SUMS").write_text("".join(f"{sha256(p.read_bytes()).hexdigest()}  {p.name}\n"
                                        for p in sorted(OUT.iterdir())))
    print(f"Square benchmark completed in {perf_counter()-start:.1f} s; all registered gates passed: {passed}",
          flush=True)


if __name__ == "__main__":
    main()

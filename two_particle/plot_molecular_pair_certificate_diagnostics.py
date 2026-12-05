"""Plot saved certificate diagnostics and static pole brackets without propagation."""

import argparse
from fractions import Fraction as Q
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


ROOT = Path(__file__).resolve().parents[1]
REPORTS = ROOT/"reports/molecular_pair_spectral_robustness"
TERMS = ("scored","launch","evolution","jumps","projector")
METRICS = (("slab_generator_error_upper_eV","Uniform generator error (eV)",5e-9),
           ("slab_connection_error_upper","Connection error",2e-6),
           ("max_mechanical_error_upper_eV","Mechanical matrix error (eV)",5.2e-9),
           ("max_projector_error_upper","Lowest-rank projector error",3e-7))


def figure(name,fig,wp):
    fig.savefig(wp/f"{name}.pdf",bbox_inches="tight")
    fig.savefig(wp/f"{name}.png",dpi=150,bbox_inches="tight")
    plt.close(fig)


def monitor(src,wp):
    fibers = src["fibers"]
    keys = list(fibers)
    colors = dict(zip(keys,plt.get_cmap("tab10").colors))
    missing = ", ".join(k for k in keys if not fibers[k]["slabs"])
    caption = f'{src["snapshot_utc"][:19]} UTC • sealed prefixes only • no packet verdict'

    def plot_scores(ax,get):
        for key in keys:
            rows = fibers[key]["scores"]
            if not rows:
                continue
            y = np.array([float(Q(get(r))) for r in rows])
            ax.semilogy([r["j"]/2048 for r in rows],np.where(y>0,y,np.nan),
                        color=colors[key],label=key,lw=1.45)
        ax.set_xlim(0,1/8)
        ax.grid(alpha=.22)

    fig,ax = plt.subplots(figsize=(7,4.4),layout="constrained")
    plot_scores(ax,lambda r:r["probability_upper_exact"])
    ax.set(title="A  |  Available fiber occupation upper bounds",xlabel="Arc parameter s",ylabel="Higher-rank probability upper bound")
    ax.legend(loc="best")
    fig.suptitle(caption+(f"\nNo scores yet: {missing}" if missing else ""),fontsize=9)
    figure("A_occupation",fig,wp)

    fig,axs = plt.subplots(2,3,figsize=(11,6),layout="constrained")
    for ax,key in zip(axs.flat,TERMS):
        plot_scores(ax,lambda r:r["terms_upper"][key])
        ax.set(title=key.capitalize(),xlabel="s",ylabel="Amplitude")
    axs.flat[-1].axis("off")
    axs.flat[0].legend(fontsize=8)
    fig.suptitle("B  |  Components of the fiber amplitude bound\n"+caption)
    figure("B_amplitude_terms",fig,wp)

    fig,axs = plt.subplots(2,2,sharex=True,figsize=(9,5.6),layout="constrained",
                           gridspec_kw={"height_ratios":[3,1]})
    for col,(arm,rows) in enumerate(src["partial"].items()):
        j = np.array([r["j"] for r in rows])
        n = np.array([r["available_fibers"] for r in rows])
        f = np.array([float(Q(r["gate_fraction_exact"])) for r in rows])
        axs[0,col].plot(j/2048,np.where(n>0,f,np.nan))
        if not np.any(n):
            axs[0,col].text(.5,.5,"No sealed fiber scores",transform=axs[0,col].transAxes,ha="center")
        axs[0,col].axhline(1,color="firebrick",ls="--",lw=1)
        axs[0,col].set(title=arm,ylabel="Partial sum / packet gate",ylim=(0,max(1.1,1.05*max(f))))
        axs[1,col].step(j/2048,n,where="mid")
        axs[1,col].set(xlabel="s",ylabel="Fibers",yticks=[0,1,2,3,4],ylim=(-.2,4.2))
    fig.suptitle("C  |  Available-fiber occupation budget (below one does not certify a pass)\n"+caption,fontsize=10)
    figure("C_partial_packet_budget",fig,wp)

    fig,axs = plt.subplots(2,3,figsize=(11,6),layout="constrained")
    for ax,(key,label,cap) in zip(axs.flat[:4],METRICS,strict=True):
        for k in keys:
            s = fibers[k]["slabs"]
            if s:
                ax.semilogy([r["i"]+1 for r in s],[r[key] for r in s],color=colors[k],label=k)
        ax.axhline(cap,color="firebrick",ls="--",lw=1)
        ax.set(title=label,xlabel="Slab number")
        ax.grid(alpha=.22)
    axs.flat[0].legend(fontsize=8)
    ax = axs.flat[4]
    for k in keys:
        s=[r for r in fibers[k]["slabs"] if r["phase"].startswith("callisto")
           and r["seconds_since_previous_seal"] is not None]
        if s:
            ax.plot([r["i"]+1 for r in s],[r["seconds_since_previous_seal"]/60 for r in s],
                    color=colors[k],marker=".",lw=1)
    ax.set(title="Elapsed between Callisto seals",xlabel="Slab number",ylabel="Minutes")
    ax.grid(alpha=.22)
    axs.flat[-1].axis("off")
    fig.suptitle("D  |  Enclosure error and wall-clock intervals\n"+caption)
    figure("D_accuracy_and_timing",fig,wp)


def static_poles(wp):
    x = json.loads((REPORTS/"full_pole_enclosures.json").read_text())
    fig,ax = plt.subplots(figsize=(7,4.5),layout="constrained")
    for arm in ("nominal","raw"):
        points = [tuple(sum(Q(x["frames"][f"{arm}/{j}/{k}"]["test_energies_eV"][i])
                            for k in range(4))/4 for i in range(2)) for j in range(257)]
        l,u = points[0]
        a,b = np.asarray([[float(1000*(lo-u)),float(1000*(hi-l))] for lo,hi in points]).T
        a[0]=b[0]=0
        s = np.arange(257)/2048
        ax.plot(s,(a+b)/2,label=arm)
        ax.fill_between(s,a,b,alpha=.2)
    ax.legend()
    ax.grid(alpha=.22)
    ax.set(title="Static lowest-pole trajectory: enclosed energies, no propagation",
           xlabel="Arc parameter s",ylabel=r"$E_1(s)-E_1(0)$ (meV), packet average")
    figure("E_static_pole_brackets",fig,wp)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--snapshot",type=Path,required=True)
    parser.add_argument("--out",type=Path,required=True)
    args = parser.parse_args()
    src = json.loads(args.snapshot.read_text())
    assert src["schema"]=="callisto-partial-diagnostics/1"
    args.out.mkdir(parents=True,exist_ok=False)
    monitor(src,args.out)
    static_poles(args.out)


if __name__=="__main__":
    main()

"""Render qualified and failed short-arc results, without propagating."""

import json

import matplotlib.pyplot as plt
import numpy as np

from two_particle.check_molecular_pair_short_arc import OUT as PACKET, verify_manifest
from two_particle.check_molecular_pair_spectrum import ROOT
from two_particle.run_molecular_pair_short_arc import OUT


COLORS={"nominal":"#193863","raw":"#bd5b29","matched":"#288063"}
LABELS={"nominal":"Nominal","raw":r"Raw $b_2$ reversal","matched":"Bandwidth-matched"}
DIRS={"a":"$a$ axis","c":"$c$ axis","diagonal":"Equal-drop diagonal"}
FIELDS={"0.10":"-", "0.20":"--"}


def main():
    for folder in (PACKET,OUT):
        verify_manifest(folder,folder/"SHA256SUMS")
    r=json.loads((OUT/"results.json").read_text())
    with np.load(PACKET/"packet_forecasts_and_tubes.npz",allow_pickle=False) as p:
        forecasts={k:p[k] for k in p.files if k.endswith("order2")}
    fig,ax=plt.subplots(2,3,figsize=(11.4,6.3),layout="constrained")
    score_raw="raw" in r["runs"]
    for j,(label,title) in enumerate(DIRS.items()):
        traces={}
        for arm in r["runs"]:
            ff=forecasts[f"{arm}_{label}_order2"]
            for F,style in FIELDS.items():
                with np.load(OUT/f"{arm}_{label}_{F}_reference.npz",allow_pickle=False) as x:
                    s=x["s"]*8
                    y=1e3*x["long_eV_A"]
                traces[arm,F]=y
                ax[0,j].plot(s,y,style,color=COLORS[arm],lw=1.6,
                             label=LABELS[arm] if F=="0.10" else None)
                ax[0,j].plot(s,1e3*ff,":",color=COLORS[arm],lw=.75,alpha=.6)
        if score_raw:
            for F,style in FIELDS.items():
                z=traces["nominal",F]-traces["raw",F]
                ax[1,j].plot(s,z,style,color=COLORS["raw"],lw=1.7,label=f"{F} meV")
            pred=1e3*(forecasts[f"nominal_{label}_order2"]-forecasts[f"raw_{label}_order2"])
            ax[1,j].plot(s,pred,":",color="black",lw=1.2,label="Frozen forecast")
        else:
            for F,style in FIELDS.items():
                z=traces["nominal",F]-1e3*forecasts[f"nominal_{label}_order2"]
                ax[1,j].plot(s,z,style,color=COLORS["nominal"],lw=1.5,label=f"{F} meV")
        for a in ax[:,j]:
            a.grid(axis="y",alpha=.23)
            a.set_xlim(0,1)
        ax[0,j].set_title(title)
        ax[1,j].set_xlabel("Fraction of the short arc")
    ax[0,0].set_ylabel(r"$F\,\Delta X_\parallel$ (meV Å)")
    ax[1,0].set_ylabel("Raw − nominal excursion (meV Å)" if score_raw else "Nominal trace − forecast (meV Å)")
    ax[0,0].legend(frameon=False,fontsize=8)
    ax[1,0].legend(frameon=False,fontsize=8)
    fig.suptitle("Molecular bound pair: full two-electron short-arc evolution",fontweight="bold")
    fig.savefig(ROOT/"two_particle"/"figures"/"molecular_pair_short_arc.png",dpi=180)
    plt.close(fig)


if __name__=="__main__":
    main()

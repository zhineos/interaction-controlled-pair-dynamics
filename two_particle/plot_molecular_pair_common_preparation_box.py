"""Regenerate the large-box diagnostic figure from the sealed checkpoints."""

import numpy as np

from two_particle import plot_molecular_pair_manuscript as plot
from two_particle import run_molecular_pair_common_preparation_box as box


def main():
    box.run.verify_manifest(box.OUT,box.OUT/"SHA256SUMS")
    plot.style()
    plt = plot.plt
    plt.rcParams.update({"pdf.fonttype":42})
    fig,(left,right) = plt.subplots(1,2,figsize=(7.1,2.65),layout="constrained")
    labels = ("Nominal preparation","Raw preparation")
    lines = []
    for j,key in enumerate(("raw_from_nominal","nominal_from_raw")):
        with np.load(box.OUT/f"{key}.npz",allow_pickle=False) as a:
            s,rad_s,trace,parts,radial,r = (a[name] for name in
               ("s","radial_s","trace","component_metrics","radial","radial_bins_A"))
        col = plot.COLORS[j]
        line, = left.semilogy(s,np.maximum(trace[:,2],1e-12),color=col,label=labels[j],lw=1.4)
        lines.append(line)
        keep = parts[:,2,2]>1e-12
        left.scatter(rad_s[keep],parts[keep,2,2],edgecolor=col,facecolor="white",s=20,linewidth=.85,zorder=3)
        for component,linestyle in ((1,":"),(2,"-")):
            cdf = np.cumsum(radial[-1,component])/parts[-1,component,0]
            right.step(r[1:],cdf,where="post",lw=1.4,linestyle=linestyle,color=col)
    left.axhline(1e-7,color=".35",ls="--",lw=.85)
    left.set_ylim(1e-10,1.4e-5)
    left.set_xlim(0,.125)
    left.set_xticks([0,1/16,1/8],["0","1/16","1/8"])
    left.set_xlabel(r"Arc coordinate $s$")
    left.set_ylabel("Relative seam probability")
    left.set_title("(a) Total seam and outside-group samples",loc="left")
    left.legend(handles=lines,loc="lower right",fontsize=7,frameon=False)
    right.set_xlim(0,1000)
    right.set_ylim(0,1.045)
    right.set_xlabel("Relative separation (Å)")
    right.set_ylabel("Conditional cumulative weight")
    right.set_title(r"(b) Radial distributions at $s=1/8$",loc="left")
    from matplotlib.lines import Line2D
    right.legend(handles=[Line2D([0],[0],color=".25",ls=":",label="Upper group"),
                          Line2D([0],[0],color=".25",label="Outside group")],
                 loc="lower right",fontsize=7,frameon=False)
    for axis in (left,right):
        axis.grid(axis="y",color="#dce2e9",lw=.55)
        axis.set_axisbelow(True)
    dest = box.run.ROOT/"manuscript/latex/figures/figS2_crossed_seams.pdf"
    fig.savefig(dest,metadata={"CreationDate":None,"ModDate":None})
    plt.close(fig)
    print(dest)


if __name__=="__main__":
    main()

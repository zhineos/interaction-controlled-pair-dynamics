"""Extract and plot the four manuscript figures; never propagate or solve a spectrum."""

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
from scipy.integrate import cumulative_simpson

from two_particle.check_molecular_pair_short_arc import verify_manifest
from two_particle.check_molecular_pair_spectrum import ROOT
from two_particle.plot_molecular_pair_spectrum import path_data
from two_particle.run_molecular_pair_spectrum import digest


BASE = ROOT/"data/molecular_pair_dynamics"
SHORT = BASE/"short_arc"
DEFAULT = ROOT/"manuscript"
ARMS = ("nominal", "raw", "matched")
DIRECTIONS = ("a", "c", "diagonal")
FIELDS = ("0.10", "0.20")
ARM_NAMES = ("Nominal", r"Raw $b_2$ reversal", "Bandwidth-matched")
DIR_NAMES = (r"$a$", r"$c$", "Equal-drop diagonal")
COLORS = ("#215783", "#ac471e", "#16776c")
F_STYLES = ((0,(4,2,1,2)), "-")
MARKERS = ("o","s")
TOP = ("square_benchmark.sha256", "triangular_benchmark.sha256", "molecular_pair_preflight.sha256",
       "molecular_pair_spectrum.sha256", "molecular_pair_field_preflight.sha256",
       "molecular_pair_short_arc.sha256", "molecular_pair_propagation_qualification.sha256",
       "molecular_pair_nominal_qualification.sha256", "molecular_pair_raw_reversal.sha256",
       "molecular_pair_matched_reversal.sha256", "molecular_pair_quench_preparation.sha256",
       "molecular_pair_quench_validation.sha256", "molecular_pair_quench_production_registration.sha256",
       "molecular_pair_quench_production_recovery.sha256", "molecular_pair_quench_production.sha256")
SUB = ("preflight", "zero_field", "field_preflight", "field_preflight_initial_units",
       "short_arc/packet_registration", "short_arc/evolution",
       "short_arc/propagation_qualification", "short_arc/nominal_qualification", "short_arc/raw_reversal",
       "short_arc/matched_reversal", "short_arc/quench_validation/preparation",
       "short_arc/quench_validation/finite_time", "short_arc/quench_production", "short_arc/quench_production_startup_interruption")
RUNS = {a:SHORT/p for a,p in zip(ARMS,("nominal_qualification","raw_reversal","matched_reversal"),strict=True)}
QUENCH = SHORT/"quench_production"
PILOT = SHORT/"quench_validation/finite_time"


def record(p):
    return json.loads(p.read_text())


def verify_inputs():
    origins = {}
    for name in TOP:
        p = ROOT/"two_particle"/name
        verify_manifest(ROOT,p)
        origins[str(p.relative_to(ROOT))] = digest(p)
    for name in SUB:
        p = BASE/name
        manifest = p/"SHA256SUMS"
        verify_manifest(p,manifest)
        origins[str(manifest.relative_to(ROOT))] = digest(manifest)
    for name in ("square_benchmark.sha256","triangular_benchmark.sha256"):
        top = ROOT/"two_particle"/name
        for row in top.read_text().splitlines():
            _, rel = row.split("  ",1)
            if rel.startswith("data/") and rel.endswith("/SHA256SUMS"):
                path = ROOT/rel
                verify_manifest(path.parent,path)
                origins[rel] = digest(path)
    verified = record(QUENCH/"verification.json")
    assert verified["verified_results_sha256"] == digest(QUENCH/"results.json")
    assert len(verified["passed_cases"]) == 18 and all(verified["passed_cases"].values())
    return origins


def check_equal(a,b):
    np.testing.assert_allclose(a,b,rtol=2e-12,atol=3e-18)


def integrate(s,j):
    return cumulative_simpson(j,x=s,initial=0.)[::(len(s)-1)//256]


def extract():
    origins = verify_inputs()
    spec = record(BASE/"zero_field/results.json")
    loops = record(BASE/"zero_field/signed_loops.json")
    passed = record(QUENCH/"results.json")
    spectra, continua, gaps, widths = [], [], [], []
    for name in ARMS:
        e,edge,cap = path_data(name,"U2",spec)
        assert np.isfinite(e).all()
        spectra.append(e)
        continua.append(edge+cap)
        entry = spec["runs"][name]["U2"]
        assert entry["isolation"]["certified_rank_count"]==4
        gaps.append(min(entry["isolation"]["ranked_indirect_gap_lower_eV"]))
        widths.append(entry["momentum_meshes"]["K48"]["ranked_width_eV"])
    zero_ref = spec["runs"]["nominal"]["U2"]["U_eV"]
    spec_s, arcs = None, []
    for arm in ARMS:
        aa = []
        for direction in DIRECTIONS:
            with np.load(BASE/f"field_preflight/{arm}_{direction}.npz",allow_pickle=False) as z:
                take = z["s"]<=1/8
                e = z["q64_E"][take,0]
                aa.append(e-e[0])
                if spec_s is not None:
                    check_equal(spec_s,z["s"][take])
                spec_s = z["s"][take]
        arcs.append(aa)
    forecast = []
    with np.load(SHORT/"packet_registration/packet_forecasts_and_tubes.npz",allow_pickle=False) as z:
        s = z["s"]
        forecast = np.array([[z[f"{a}_{label}_order2"] for label in DIRECTIONS] for a in ARMS])
    # Axes: arm, field, direction, scored time.
    u = np.empty((3,2,3,len(s))); q = np.empty_like(u)
    bounds = np.empty((2,3,2,3))
    for a,arm in enumerate(ARMS):
        archive = RUNS[arm]
        scores = record(archive/"results.json")["cases"]
        for j,f in enumerate(FIELDS):
            for i,label in enumerate(DIRECTIONS):
                t = f"{label}/{f}"
                c = scores[t]
                assert c["passed"]
                case = passed["cases"][f"{arm}/{t}"]
                assert case["passed"]
                with np.load(archive/f"{arm}_{label}_{f}_n64.npz",allow_pickle=False) as z:
                    prefix=f"{c['steps']}_peierls_"
                    check_equal(s,z["score_s"])
                    u[a,j,i]=integrate(z[prefix+"micro_s"],z[prefix+"micro_current"])
                    check_equal(u[a,j,i],z[prefix+"dense"])
                p = PILOT/"reference.npz" if case["pilot_reused"] else QUENCH/f"{arm}_{label}_{f}_reference.npz"
                with np.load(p,allow_pickle=False) as z:
                    check_equal(s,z["score_s"])
                    q[a,j,i]=integrate(z["s"],z["reduced_micro_current"])
                    check_equal(q[a,j,i],z["reduced_D_eV_A"])
                bounds[:,a,j,i]=c["allowance_eV_A"],case["allowance_eV_A"]
    # Contrast axes: comparison arm (raw, matched), field, direction, quantity (U, 0, difference).
    amps=np.stack((np.ptp(u,axis=-1),np.ptp(q,axis=-1)))
    da=amps[:,1:]-amps[:,:1]
    db=2*(bounds[:,1:]+bounds[:,:1])
    c=np.stack((*da,da[0]-da[1]),axis=-1)
    err=np.stack((*db,db[0]+db[1]),axis=-1)
    for a,arm in enumerate(ARMS[1:]):
        for j,f in enumerate(FIELDS):
            for i,label in enumerate(DIRECTIONS):
                p=passed["contrasts"][f"{arm}/{label}/{f}"]
                assert p["qualified"]
                check_equal(c[a,j,i],[p[k]["contrast_eV_A"] for k in ("interacting","quenched")]+[p["interaction_diagnostic_eV_A"]])
                check_equal(err[a,j,i],[p[k]["allowance_eV_A"] for k in ("interacting","quenched")]+[p["interaction_allowance_eV_A"]])
    data = dict(s=s, spectral_arc_s=spec_s, spectra_eV=spectra, continuum_caps_eV=continua, indirect_gaps_eV=gaps,
                widths_eV=widths, u_eV=zero_ref, arc_energies_eV=arcs, forecast_eV_A=forecast,
                interacting_eV_A=u, quenched_eV_A=q, amplitude_eV_A=amps, trace_allowance_eV_A=bounds,
                contrast_eV_A=c, contrast_allowance_eV_A=err)
    meta = {"schema":1, "sources_sha256":origins, "arms":ARMS, "fields_meV":FIELDS, "directions":DIRECTIONS,
            "loop_products":loops,"bandwidth_scale":spec["b2_bandwidth_scale"],"single_electron_W_eV":spec["W_eV"],
            "raw_single_electron_W_eV":spec["W_raw_eV"],
            "axes":{"traces":["arm","field","direction","time"],"forecast":["arm","direction","time"],
                    "spectra":["arm","path node","rank"],"arc_energies":["arm","direction","arc node"],
                    "amplitude_and_trace_allowance":["interaction (U,0)","arm","field","direction"],
                    "contrast_and_allowance":["comparison (raw,matched)","field","direction","quantity (U,0,I)"]}}
    return {k:np.asarray(v) for k,v in data.items()},meta


def style():
    plt.rcParams.update({"font.family":"DejaVu Sans", "font.size":8.5, "axes.labelsize":8.5,
                         "axes.titlesize":9.0, "axes.titleweight":"semibold", "axes.spines.top":False,
                         "axes.spines.right":False, "axes.linewidth":.65, "legend.fontsize":8,
                         "xtick.labelsize":8, "ytick.labelsize":8, "svg.hashsalt":"signed-molecular-review",
                         "savefig.facecolor":"white","mathtext.fontset":"dejavusans"})


def panel(ax,k,title):
    ax.set_title(f"({k})  {title}",loc="left",pad=5)


def grid(ax):
    ax.grid(axis="y",color="#dce2e9",lw=.55)
    ax.set_axisbelow(True)


def arc_axis(ax,show=False):
    ax.set_xlim(0,1/8)
    ax.set_xticks([0,1/16,1/8],["0","1/16","1/8"])
    if show:
        ax.set_xlabel(r"Short-arc coordinate $s$")


def mechanism(meta):
    fig,axs=plt.subplots(1,2,figsize=(7.1,3.1),layout="constrained",gridspec_kw={"width_ratios":[1.12,1]})
    ax,b=axs
    panel(ax,"a","Competing two-electron paths")
    p=np.array([[.12,.22],[.88,.22],[.50,.83]])
    for i,j in ((0,1),(0,2),(2,1)):
        ax.plot(*p[[i,j]].T,color="#a9b3bd",lw=1.4)
    for start,end,color,rad in ((0,1,COLORS[0],.15),(0,2,COLORS[1],-.04),(2,1,COLORS[1],-.04)):
        ax.annotate("",xy=p[end],xytext=p[start],arrowprops={"arrowstyle":"-|>","color":color,
                    "lw":1.7,"connectionstyle":f"arc3,rad={rad}","shrinkA":12,"shrinkB":12})
    ax.scatter(*p.T,s=175,facecolor="white",edgecolor="#333943",linewidth=1.1,zorder=4)
    for pos,key in zip(p,("i","j","k"),strict=True):
        ax.text(*pos,f"${key}$",ha="center",va="center",zorder=5)
    ax.text(.50,.30,r"$h_{ij}$",ha="center",color=COLORS[0])
    ax.text(.24,.60,r"$h_{ik}$",ha="right",color=COLORS[1])
    ax.text(.76,.60,r"$h_{kj}$",ha="left",color=COLORS[1])
    ax.text(.50,.035,r"Loop product: $h_{ik}h_{kj}h_{ji}$",ha="center")
    ax.set(xlim=(0,1),ylim=(-.05,1))
    ax.axis("off")
    panel(b,"b","What a real sign flip changes")
    b.axis("off")
    b.text(.01,.88,r"Quadratic: $2h_{ij}^{\,2}/U$",transform=b.transAxes,color=COLORS[0],fontsize=10)
    b.text(.01,.77,"Unchanged at fixed hopping magnitudes",transform=b.transAxes)
    b.text(.01,.61,r"Cubic: $6h_{ij}(h^2)_{ij}/U^2$",transform=b.transAxes,color=COLORS[1],fontsize=10)
    b.text(.01,.50,"Direct–detour interference + onsite loop shifts",transform=b.transAxes)
    rows=[]
    for key in ("b1","b2"):
        values=np.array([x["product_eV3"] for x in meta["loop_products"] if key in x["family"]])
        check_equal(values,np.broadcast_to(values[0],values.shape))
        rows.append([key.replace("b","$b_")+"$"+r"–$\ell_{\rm L}$–$\ell_{\rm S}$",
                     *[f"{v:+.3f}".replace("-","−") for v in 1e3*values[0]]])
    t=b.table(cellText=rows,colLabels=["Loop family","Nominal","Raw"],cellLoc="center",
              bbox=(0,.085,.99,.33),colWidths=[.48,.25,.26])
    t.auto_set_font_size(False); t.set_fontsize(8)
    for (i,j),cell in t.get_celld().items():
        cell.set_edgecolor("#dce2e9")
        if i==0:
            cell.set_facecolor("#eaf0f6")
    b.text(.01,.016,r"Products in $10^{-3}$ eV$^3$; triangle shown schematically.",transform=b.transAxes,fontsize=7.3)
    return fig


def spectra(d):
    fig,axs=plt.subplots(2,3,figsize=(7.1,4.95),layout="constrained",sharey="row")
    ticks=np.arange(0,65,16)
    for i,ax in enumerate(axs[0]):
        panel(ax,"abc"[i],ARM_NAMES[i])
        for j in range(4):
            ax.plot(np.arange(65),1e3*(d["spectra_eV"][i,:,j]-d["u_eV"]),
                    color=COLORS[i],alpha=1 if j==0 else .70,lw=1.6 if j==0 else .88)
        ax.set(xlim=(0,64),ylim=(-3,410))
        ax.set_xticks(ticks,[r"$\Gamma$","$X$","$S$","$Z$",r"$\Gamma$"])
        ax.text(.03,.97,rf"$g_{{\rm free}}\geq {d['indirect_gaps_eV'][i]:.3f}$ eV",
                transform=ax.transAxes,va="top",fontsize=7.2)
        ax.text(.03,.87,rf"$W_1={d['widths_eV'][i,0]*1e3:.2f}$ meV",
                transform=ax.transAxes,va="top",fontsize=7.2)
        grid(ax)
    axs[0,0].set_ylabel(r"$E_j-U$ (meV)")
    for i,ax in enumerate(axs[1]):
        panel(ax,"def"[i],DIR_NAMES[i])
        for j,col in enumerate(COLORS):
            ax.plot(d["spectral_arc_s"],1e3*d["arc_energies_eV"][j,i],color=col,lw=1.4)
        arc_axis(ax,True)
        grid(ax)
    axs[1,0].set_ylabel(r"$E_1[K(s)]-E_1(\Gamma)$ (meV)")
    fig.legend([Line2D([],[],color=c,lw=1.5) for c in COLORS],ARM_NAMES,loc="outside lower center",ncols=3,frameon=False)
    return fig


def prediction(d):
    fig,axs=plt.subplots(2,3,figsize=(7.1,4.8),layout="constrained",sharey="row")
    for i,label in enumerate(DIR_NAMES):
        a,b=axs[:,i]
        panel(a,"abc"[i],label)
        panel(b,"def"[i],"Signed residual")
        for j,col in enumerate(COLORS):
            fc=d["forecast_eV_A"][j,i]
            for k,ls in enumerate(F_STYLES):
                x=d["interacting_eV_A"][j,k,i]
                a.plot(d["s"],1e3*x,color=col,ls=ls,lw=1.28)
                b.plot(d["s"],1e6*(x-fc),color=col,ls=ls,lw=1.05)
            # Sparse open forecast markers keep both overlapping driven curves visible.
            k=np.arange(12,257,32)
            a.plot(d["s"][k],1e3*fc[k],color=col,marker="o",mfc="white",mew=.8,ms=3.4,ls="none",zorder=4)
        for ax in (a,b):
            ax.axhline(0,color="#a0a9b3",lw=.65)
            grid(ax)
            arc_axis(ax,ax is b)
    axs[0,0].set_ylabel(r"$F\,\Delta X_\parallel$ (meV Å)")
    axs[1,0].set_ylabel(r"Trace residual ($\mu$eV Å)")
    styles = [Line2D([],[],color="#222222",lw=1.2,ls=ls) for ls in F_STYLES]
    symbol=Line2D([],[],color="#222222",marker="o",mfc="white",ls="none",ms=4)
    fig.legend([*(Line2D([],[],color=c,lw=1.5) for c in COLORS),symbol,*styles],
               [*ARM_NAMES,"Frozen forecast","0.10 meV","0.20 meV"],loc="outside lower center",
               frameon=False,ncols=3)
    return fig


def quench(d):
    fig,axs=plt.subplots(2,2,figsize=(7.1,5.8),layout="constrained")
    xx=np.arange(3)
    for a in range(2):
        for i in range(2):
            ax=axs[a,i]
            ax.axhline(0,color="#333943",lw=.7)
            ax.set_xlim(-.46,2.46)
            ax.set_xticks(xx,[r"$a$",r"$c$","Diagonal"])
            grid(ax)
        panel(axs[a,0],"ac"[a],("Raw","Bandwidth-matched")[a]+" minus nominal")
        panel(axs[a,1],"bd"[a],"Effect of retaining interactions")
        for f in range(2):
            for z,col in enumerate((COLORS[0],COLORS[1],COLORS[2])):
                ax=axs[a,0 if z<2 else 1]
                x=xx+(z-.5)*.33+(f-.5)*.105 if z<2 else xx+(f-.5)*.15
                y=1e3*d["contrast_eV_A"][a,f,:,z]
                e=1e3*d["contrast_allowance_eV_A"][a,f,:,z]
                ax.errorbar(x,y,yerr=e,fmt=MARKERS[f],mfc="white" if f==0 else col,
                            mec=col,mew=1.05,ms=4.7,color=col,lw=1.0,capsize=2.0,zorder=3)
        axs[a,0].set_ylabel(r"$\Delta$ (meV Å)")
        axs[a,1].set_ylabel(r"$\mathcal{I}=\Delta^U-\Delta^0$ (meV Å)")
        for ax in axs[a]:
            ax.margins(y=.19)
    keys=[Line2D([],[],color=c,marker="o",ls="none",ms=4.6) for c in COLORS]
    keys += [Line2D([],[],color="#242932",marker=m,ls="none",ms=4.6,mfc="white" if f==0 else "#242932")
             for f,m in enumerate(MARKERS)]
    fig.legend(keys,[r"Interacting $\Delta^U$",r"Quenched $\Delta^0$",r"Interaction diagnostic $\mathcal{I}$",
                     "0.10 meV","0.20 meV"],loc="outside lower center",ncols=3,frameon=False)
    return fig


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--outdir",type=Path,default=DEFAULT)
    cli.add_argument("--from-extract",type=Path,metavar="DIRECTORY")
    args=cli.parse_args()
    args.outdir.mkdir(parents=True,exist_ok=True)
    if args.from_extract:
        x=args.from_extract/"figure_data.npz"
        m=record(args.from_extract/"figure_data.json")
        assert m["schema"]==1 and m["data_sha256"]==digest(x)
        with np.load(x,allow_pickle=False) as src:
            d=dict(src)
    else:
        d,m=extract()
        x=args.outdir/"figure_data.npz"
        np.savez_compressed(x,**d)
        m["data_sha256"]=digest(x)
        (args.outdir/"figure_data.json").write_text(json.dumps(m,indent=2,allow_nan=False)+"\n")
    plot_dir=args.outdir/"figures"
    plot_dir.mkdir(exist_ok=True)
    style()
    for name,fn,arg in (("fig1_signed_loops",mechanism,m),("fig2_pair_spectra",spectra,d),
                        ("fig3_forecast_and_dynamics",prediction,d),("fig4_interaction_control",quench,d)):
        figure=fn(arg)
        figure.savefig(plot_dir/(name+".svg"),metadata={"Date":None})
        figure.savefig(plot_dir/(name+".png"),dpi=600)
        plt.close(figure)
    print(f"Four manuscript figures written to {plot_dir} without evolution.")


if __name__=="__main__":
    main()

"""Assemble a small reviewer summary and quantitative triangular figures."""

import json

import matplotlib.pyplot as plt
import numpy as np

from two_particle.run_triangular_benchmark import HERE, OUT, digest, verified
from two_particle.square_dynamics import FIELDS, K, SAMPLES, U, W
from two_particle.triangular_spectrum import ETAS, FIELD_ETAS, amplitudes, cosine_grid, hopping, moment_path, roots


COLOURS=("#127787","#bb5938")


def adiabatic_test(dyn,follow):
    """Read-only comparison to the adiabatic bound-band acceleration theorem."""
    cos=cosine_grid((96,96))
    phase=2*np.pi*np.arange(SAMPLES)/SAMPLES
    path=(np.repeat(K,2).reshape(-1,2)[:,None,:]-2*phase[None,:,None]*[1,0]).reshape(-1,2)
    result={}
    for eta in FIELD_ETAS:
        t,_=hopping(eta)
        coeff=amplitudes(path,t)
        eb=np.concatenate([roots(coeff[j:j+12],cos,U)[0] for j in range(0,len(coeff),12)])
        second,third=moment_path(path,t,U)
        result[f"{eta:g}"]={}
        for field in FIELDS:
            key, label = f"{eta:g}", f"axial_{field:.2f}"
            source=OUT/f"eta_{key}"/f"{label}.npz"
            if field==.6 and key in follow and follow[key]["refinement_from_72x360"]["passes"]:
                source=OUT/f"eta_{key}_extension"/f"{label}.npz"
            with np.load(verified(source),allow_pickle=False) as arr:
                observed=arr["bound_displacement"][:,0]
            item={}
            for approx,e in (("bound_band",eb),("second_order",second),("through_third_order",second+third)):
                w=W@e.reshape(3,-1)
                dx=(w[0]-w[np.arange(len(observed))%SAMPLES])/(2*field)
                item[approx]={"axial_COM_excursion_a":float(np.ptp(dx)),
                              "max_trace_difference_a":float(np.max(abs(dx-observed)))}
            result[key][label]=item
    return result


def graphics(summary):
    by_eta=summary["spectrum"]["by_eta"]
    dyn=summary["dynamics"]
    x=np.array(FIELD_ETAS)
    key=[f"{v:g}" for v in ETAS]
    bands=[by_eta[k] for k in key]
    fig, ax=plt.subplots(2,3,figsize=(11.5,6.6),layout="constrained")
    ax[0,0].plot(ETAS,[r["field_path_min_gaps"]["axial"] for r in bands],"o-",color="#177987",
                 label="Sampled axial path")
    ax[0,0].plot(ETAS,[r["uniform_gap_lower_bound"] for r in bands],"x--",color="#668099",
                 label="Uniform lower bound")
    ax[0,0].set_ylabel("Gap to continuum")
    ax[0,0].legend(frameon=False,fontsize=8)
    ax[0,1].plot(ETAS,[r["sampled_pair_width"] for r in bands],"o-",color="#177987",label="Fixed W = 8")
    for a,r in zip(ETAS,bands):
        if r["raw_comparison"]:
            ax[0,1].scatter(a,r["raw_comparison"]["pair_width"],marker="x",color="#bb5938",
                            label="Unscaled, W = 9" if a==-1 else None)
    ax[0,1].legend(frameon=False,fontsize=8)
    ax[0,1].set_ylabel("Bound-band width")
    for f,col in zip(FIELDS,COLOURS,strict=True):
        rows=[]
        for e in x:
            key=f"{e:g}"
            case=dyn[key][f"axial_{f:.2f}"]
            continuation=summary["bounded_follow_up"].get(key)
            if f==.6 and continuation and continuation["refinement_from_72x360"]["passes"]:
                case=continuation["run"]
            rows.append(case["packets"])
        title=f"F = {f:.2f}"
        ax[0,2].plot(x,[r["bound"]["axial_COM_excursion_a"] for r in rows],"o-",color=col,label=title)
        ax[1,0].plot(x,[max(1e-12,1-r["bound"]["bound_weight_min_max"][0]) for r in rows],
                     "o-",color=col,label=title)
        ax[1,1].plot(x,[r["bound"]["mean_separation_min_max_a"][1] for r in rows],"o-",color=col,label=title)
        ax[1,2].plot(x,[r["bound"]["peak_omega_over_omegaB"] for r in rows],"o-",color=col)
        ax[1,2].plot(x,[r["separated"]["peak_omega_over_omegaB"] if all(r["separated"]["gates"].values())
                        else np.nan for r in rows],"x--",color=col)
    ax[0,2].set_ylabel("Bound axial COM excursion / a")
    ax[0,2].legend(frameon=False,fontsize=8)
    ax[1,0].set_ylabel("Max. weight outside bound band")
    ax[1,0].set_yscale("log")
    ax[1,1].set_ylabel("Max. mean bound separation / a")
    ax[1,2].set_ylabel(r"Peak axial $\omega/\omega_B$")
    ax[1,2].set_yticks((1,2),("1 · separated","2 · bound"))
    for a in ax.ravel():
        a.set_xticks(ETAS)
        a.grid(axis="y",alpha=.24)
    fig.suptitle("Pair mobility and isolation respond to the sign of triangular hopping",weight="bold")
    fig.supxlabel("Signed diagonal ratio η · W = 8, U = 16 · seam-failing separated runs omitted",fontsize=9)
    fig.savefig(HERE/"figures"/"triangular_pair_mobility.png",dpi=180)
    plt.close(fig)

    with np.load(verified(OUT/"preflight"/"band_traces.npz"),allow_pickle=False) as p:
        band={k:p[k] for k in p.files}
    fig,axs=plt.subplots(1,3,figsize=(11.5,4.2),layout="constrained")
    for eta,c in ((-1.,"#b45535"),(0.,"#26384b"),(1.,"#167987")):
        trace=band[f"eta{eta:g}"]
        axs[0].plot(trace[:,0]-16,color=c,label=f"η = {eta:g}")
        axs[1].plot(trace[:,0]-trace[:,1],color=c,label=f"η = {eta:g}")
    axs[0].set_ylabel("Bound energy minus U")
    axs[1].set_ylabel("Gap to same-momentum continuum")
    for a in axs[:2]:
        a.set_xticks((0,25,50,74),("Γ","X","M","Γ"))
        a.set_xlabel("Total pair momentum")
        a.grid(axis="y",alpha=.24)
    axs[0].legend(frameon=False)
    for name,style,marker,title in (("second_order_max_error","--","x","Second order"),
                                    ("through_third_order_max_error","-","o","With loop term")):
        axs[2].plot(ETAS,[r["strong_coupling"]["40"][name] for r in bands],style,marker=marker,
                    label=title,color="#187889" if marker=="o" else "#b35534")
    axs[2].set_yscale("log")
    axs[2].set_xticks(ETAS)
    axs[2].set_xlabel("Signed diagonal ratio η")
    axs[2].set_ylabel("Max. dispersion error at U = 40")
    axs[2].grid(axis="y",alpha=.24)
    axs[2].legend(frameon=False,fontsize=8)
    fig.suptitle("Opposite loop signs give different dispersions at the same bandwidth",weight="bold")
    fig.savefig(HERE/"figures"/"triangular_signed_pair_bands.png",dpi=180)
    plt.close(fig)

    one=summary["single_electron"]
    fig,axs=plt.subplots(1,2,figsize=(10.4,4.2),layout="constrained")
    for field,c in zip(FIELDS,COLOURS,strict=True):
        aps=[one[f"{o:g}"][f"{field:.2f}"] for o in x]
        axs[0].plot(x,[r["diagonal"]["A2_over_A1"] for r in aps],"o-",color=c,label=f"Diagonal, F={field:.2f}")
        axs[0].plot(x,[r["axial"]["A2_over_A1"] for r in aps],"x--",color=c)
    axs[0].set_xticks(ETAS)
    axs[0].set_xlabel("Signed diagonal ratio η")
    axs[0].set_ylabel(r"One-electron current $A_2/A_1$")
    axs[0].legend(frameon=False,fontsize=8)
    axs[0].text(.04,.09,"Dashed: axial-field controls",transform=axs[0].transAxes,fontsize=8)
    diagonal=dyn["1"]["diagonal_0.60"]["packets"]
    reg=[diagonal["bound"],diagonal["separated"],diagonal["free"]]
    for i,(r,l,c) in enumerate(zip(reg,("Bound","Separated, same U","Separated, U=0"),
                                    ("#147779","#bd5937","#516478"),strict=True)):
        values=np.array([r[k] for k in ("A1","A2","A4")])
        axs[1].bar(np.arange(3)+(i-1)*.25,values/max(values),width=.22,label=l,color=c)
    axs[1].set_xticks(range(3),("1","2","4"))
    axs[1].set_xlabel(r"Harmonic $\omega/\omega_B$")
    axs[1].set_ylabel("Axial amplitude (per-packet normalization)")
    axs[1].set_title("Diagonal field: η = 1, F = 0.60")
    axs[1].legend(frameon=False,fontsize=8)
    for a in axs:
        a.grid(axis="y",alpha=.22)
    fig.suptitle(r"A diagonal field gives $2\omega_B$ even without binding",weight="bold")
    fig.savefig(HERE/"figures"/"triangular_harmonic_ambiguity.png",dpi=180)
    plt.close(fig)


def report():
    pre=json.loads(verified(OUT/"preflight"/"summary.json").read_text())
    dyn={f"{e:g}":json.loads(verified(OUT/f"eta_{e:g}"/"summary.json").read_text()) for e in FIELD_ETAS}
    follow={}
    for e in (-1.,1.):
        key=f"{e:g}"
        p=OUT/f"eta_{key}_extension"/"summary.json"
        if p.is_file():
            follow[key]=json.loads(verified(p).read_text())
    failures=[]
    for eta,cases in dyn.items():
        for label,row in cases.items():
            if label=="refinement":
                if not row["passes"]:
                    failures.append([eta,label,"joint refinement"])
                continue
            for model,vals in row["packets"].items():
                failures.extend([eta,label,model,k] for k,ok in vals["gates"].items() if not ok)
    qualification={"axial_0.90_all_cases":all(all(v["gates"].values()) for cases in dyn.values()
                                                 for v in cases["axial_0.90"]["packets"].values()),
                   "axial_0.60_signed_endpoints":{k:v["refinement_from_72x360"]["passes"] and
                         all(all(a["gates"].values()) for a in v["run"]["packets"].values()) for k,v in follow.items()}}
    archives=("preflight",*(f"eta_{v:g}" for v in FIELD_ETAS),*(f"eta_{v}_extension" for v in follow))
    head={"normalization":{"W":8.,"U":16.,"U_over_W":2.,"field_over_W":[.075,.1125]},
          "gates_pass":not failures,"gate_failures":failures,"spectrum":pre["bands"],
          "finite_spectrum_preflight":pre["finite"],"open_gauge_preflight":pre["gauge"],
          "single_electron":pre["single_electron"],"qualified_comparisons":qualification,
          "bounded_follow_up":follow,"adiabatic_band_comparison":adiabatic_test(dyn,follow),
          "archive_manifest_sha256":{d:digest(OUT/d/"SHA256SUMS") for d in archives}}
    header=json.dumps(head,indent=1)[:-2]
    body=[json.dumps(key)+":"+json.dumps(row,separators=(",",":")) for key,row in dyn.items()]
    (HERE/"triangular_benchmark.json").write_text(header+',\n "dynamics": {\n'+",\n".join(body)+"\n }\n}\n")
    graphics({**head,"dynamics":dyn})
    print("Triangular report complete. Recorded gate failures:", failures)

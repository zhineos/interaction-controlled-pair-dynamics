"""Read-only extraction of the model, static curvature and archived traces."""

import json

import numpy as np
from scipy.integrate import cumulative_simpson

from two_particle import plot_molecular_pair_manuscript as plotting
from two_particle.check_molecular_pair_short_arc import context, quad_rule
from two_particle.check_molecular_pair_spectrum import inputs, path_moments, triangles
from two_particle.run_molecular_pair_spectrum import OUT, ROOT


DEST = ROOT/"manuscript/latex"


def dump(name, data):
    (DEST/name).write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")


def table(name, macro, rows):
    body = "".join(" & ".join(row)+r" \\"+"\n" for row in rows)
    (DEST/name).write_text(f"\\newcommand{{\\{macro}}}{{%\n{body}}}\n")


def curvature(arms, u, axes, directions):
    audit = json.loads((OUT/"results.json").read_text())
    result = {}
    rows = []
    for arm,h in arms.items():
        record = audit["runs"][arm]["U2"]["curvature"][0]
        assert record["K"] == [0.,0.]
        steps = []
        for stencil in record["stencils"]:
            step = np.pi/stencil["pi_over"]
            offsets = np.concatenate((np.zeros((1,2)),step*directions,-step*directions))
            m2,m3 = path_moments(h,offsets)
            approximate = []
            internal = []
            for mat in (m2/u,m2/u+m3/u**2):
                spectrum = np.linalg.eigvalsh(mat)
                x = spectrum[:,0]
                internal.append(float(np.min(spectrum[:,1]-x)))
                # Compare Hessians in folded reciprocal cycles, matching K(s).
                approximate.append((2*np.pi/step)**2*(x[1:4]+x[4:]-2*x[0]))
            transform = directions/axes
            exact = (2*np.pi)**2*np.einsum("ni,ij,nj->n",transform,stencil["H_eV_A2"][0],transform)
            steps.append({"pi_over":stencil["pi_over"],"exact":exact.tolist(),
                          "quadratic":approximate[0].tolist(),"cubic":approximate[1].tolist(),
                          "truncated_min_internal_gaps_eV":internal})
        assert record["ranks"][0]["qualified"] and min(steps[-1]["truncated_min_internal_gaps_eV"])>1e-4
        result[arm] = {"exact_accepted_pi_over":record["ranks"][0]["pi_over"],"stencils":steps}
        value = next(x for x in steps if x["pi_over"]==record["ranks"][0]["pi_over"])
        for field,name in (("exact","Pole"),("quadratic","Quadratic"),("cubic","Cubic")):
            rows.append([arm.capitalize(),name,*[f"{x:.3f}" for x in value[field]]])
    dump("directional_curvature.json",{"units":"eV / folded reciprocal cycles squared",
         "directions":directions.tolist(),"arms":result})
    table("curvature_rows.tex","CurvatureRows",rows)


def packet_models(arms, u, axes, directions, s, poles):
    nodes, weights = quad_rule(2)
    result = {}
    for name,h in arms.items():
        result[name] = {}
        for j,d in enumerate(directions):
            k = 2*np.pi*(nodes[None,:,:]-s[:,None,None]*d)
            m2,m3 = path_moments(h,k.reshape(-1,2))
            row = {}
            for key,a in (("quadratic",m2/u),("cubic",m2/u+m3/u**2)):
                e = np.linalg.eigvalsh(a).reshape(len(s),len(weights),4)
                x = (e[0,:,0]-e[:,:,0])@weights/(2*np.linalg.norm(d/axes))
                row[key+"_excursion_meV_A"] = 1e3*float(np.ptp(x))
                row[key+"_smallest_sampled_gap_eV"] = float(np.min(e[:,:,1]-e[:,:,0]))
            row["pole_excursion_meV_A"] = 1e3*float(np.ptp(poles[list(arms).index(name),j]))
            result[name][plotting.DIRECTIONS[j]] = row
    return result


def sampling(meta, traces):
    result = {}
    cases = plotting.record(plotting.QUENCH/"results.json")["cases"]
    for a,arm in enumerate(meta["arms"]):
        native = plotting.record(plotting.RUNS[arm]/"results.json")["cases"]
        for f,field in enumerate(meta["fields_meV"]):
            for d,direction in enumerate(meta["directions"]):
                key = f"{arm}/{direction}/{field}"
                path_u = plotting.RUNS[arm]/f"{key.replace('/','_')}_n64.npz"
                prefix = f"{native[f'{direction}/{field}']['steps']}_peierls_"
                path_0 = (plotting.PILOT/"reference.npz" if cases[key]["pilot_reused"] else
                          plotting.QUENCH/f"{key.replace('/','_')}_reference.npz")
                record = {}
                for idx,(name,path,s_key,j_key) in enumerate(
                    (("U",path_u,prefix+"micro_s",prefix+"micro_current"),
                     ("0",path_0,"s","reduced_micro_current"))):
                    with np.load(path,allow_pickle=False) as src:
                        x = 1e3*cumulative_simpson(src[j_key],x=src[s_key],initial=0.)
                    stride = (len(x)-1)//256
                    np.testing.assert_allclose(x[::stride],traces[idx,a,f,d],rtol=0,atol=2e-12)
                    record[name] = {"points":len(x),"scored_excursion_meV_A":float(np.ptp(x[::stride])),
                                    "microstep_excursion_meV_A":float(np.ptp(x))}
                result[key] = record
    return result


def main():
    meta = json.loads((DEST.parent/"figure_data.json").read_text())
    source = DEST.parent/"figure_data.npz"
    if plotting.digest(source)!=meta["data_sha256"]:
        raise ValueError("Changed sealed figure extract.")
    plotting.verify_inputs()
    arms,w,u,axes,tau,model = context()
    directions = np.array([[1,0],[0,1],[1,1]])
    nominal,raw,graph = inputs()
    dump("frozen_model.json",{
        "schema":1,"model":model,"axes_A":{"a":axes[0],"c":axes[1]},"angle_a_c_deg":90,
        "tau_fractional_ac":tau.tolist(),"orbital_indices":"0 through 3",
        "convention":"H[(0,i),(R,j)] = h_R[i,j]; omitted entries are zero",
        "W_nominal_eV":w,"U_eV":u,
        "hoppings":[{"R":[a,c],"i":i,"j":j,"orbit":orbit,
                     "h_eV":{name:h[a,c][i,j] for name,h in arms.items()}}
                    for (i,j,a,c),orbit in sorted(graph.items())],
        "triangles":triangles(nominal,raw,graph)})
    curvature(arms,u,axes,directions)
    with np.load(source,allow_pickle=False) as data:
        traces = 1e3*np.stack([data["interacting_eV_A"],data["quenched_eV_A"]])
        amp = np.ptp(traces,axis=-1)
        np.testing.assert_allclose(amp,1e3*data["amplitude_eV_A"],rtol=0,atol=2e-13)
        s = data["s"]
        pole = data["forecast_eV_A"]
    dump("sampled_observables.json",{
        "axes":["interaction (retained, quenched)","arm","field","direction","scored time"],
        **{k:meta[k] for k in ("arms","fields_meV","directions")},
        "s":s.tolist(),"displacements_meV_A":traces.tolist(),
        "microstep_sampling_check":sampling(meta,traces),
        "packet_static_models":packet_models(arms,u,axes,directions,s,pole)})
    pretty = (r"\(a\)",r"\(c\)",r"\(d_{\rm eq}\)")
    rows = [[pretty[d], F, *[f"{x:.6f}" for x in amp[:,:,f,d].ravel()]]
            for d in range(3) for f,F in enumerate(meta["fields_meV"])]
    table("excursion_rows.tex","ExcursionRows",rows)
    plotting.style()
    plt = plotting.plt
    plt.rcParams.update({"pdf.fonttype":42})
    fig,grid = plt.subplots(2,3,figsize=(7.15,3.5),layout="constrained")
    for f,F in enumerate(meta["fields_meV"]):
        for d,axis in enumerate(grid[f]):
            for a,arm in enumerate(meta["arms"]):
                axis.plot(s,traces[1,a,f,d],color=plotting.COLORS[a],label=arm.capitalize(),lw=1.45)
            axis.axhline(0,color=".75",lw=.65,zorder=0)
            axis.set_title(f"{meta['directions'][d].capitalize()}, {F} meV",fontsize=9)
            axis.set_xticks([0,1/16,1/8],["0","1/16","1/8"])
            axis.set_xlabel(r"$s$" if f==1 else "")
            if d==0:
                axis.set_ylabel(r"$F\Delta X_\parallel$ (meV Å)")
    grid[0,0].legend(frameon=False,fontsize=7,loc="best")
    fig.savefig(DEST/"figures/figS1_quenched_traces.pdf",metadata={"CreationDate":None,"ModDate":None})
    plt.close(fig)


if __name__=="__main__":
    main()

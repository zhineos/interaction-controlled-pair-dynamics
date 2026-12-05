"""One crossed-preparation pilot, without modifying its sealed predecessors."""

import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from threadpoolctl import threadpool_limits

from two_particle import run_molecular_pair_nominal_qualification as run
from two_particle import run_molecular_pair_quench_production as free
from two_particle.run_molecular_pair_short_arc import density


OUT = run.BASE/"common_preparation_c"
LOCK = Path(__file__).with_name("molecular_pair_common_preparation_registration.sha256")
F = .0002
LABEL = "c"
D = run.DIRECTIONS[LABEL]
COARSE, REF = 2048, 4096
LEVELS = ((32,2,COARSE,"peierls"), (32,2,COARSE,"scalar"),
          (32,2,REF,"peierls"), (32,2,REF,"scalar"),
          (64,2,REF,"peierls"), (32,3,REF,"peierls"))


def load(prep, n, order):
    a = free.load_initial(prep,LABEL,F,n,order,REF)
    z,k,w,_,_,ok = a
    _,swap = run.relative(n)
    run.check(ok and run.maxabs(np.linalg.norm(z.reshape(len(w),-1),axis=1)-1)<1e-11
              and run.maxabs(z-z[:,swap].swapaxes(-1,-2))<1e-11,"Bad source preparation.")
    return a


def interacting(engine, h, w, u, tau, axes, prep, receive):
    norm = np.linalg.norm(D/axes)
    scores, traces, mapped_errors = {}, {}, {}
    for n,order in dict.fromkeys(x[:2] for x in LEVELS):
        z,k,p,*_ = load(prep,n,order)
        inst = run.Instantaneous(h,w,u,k,n,D,tau)
        geom = run.distances(n,tuple(tau.ravel()),tuple(axes))
        solvers = {}
        for _,_,steps,gauge in (x for x in LEVELS if x[:2]==(n,order)):
            kin = run.Hamiltonian(h,u,tau,D,F,k,n,gauge=="scalar")
            output = engine.run(h,u,tau,D,axes,F,k,p,n,steps,gauge,z)
            solvers[steps,gauge] = kin,output,[],[]
            print(receive,prep,n,order,steps,gauge,output["seconds"],flush=True)
        errs = {s:[] for s in (COARSE,REF)} if (n,order)==(32,2) else {}
        for i,s in enumerate(run.CLOCK):
            basis = inst.vectors(k-s*D)
            mapped = {}
            for (steps,gauge),(kin,a,tr,err) in solvers.items():
                state = run.expand(a,i,n)
                values = run.diagnostics(kin,s,state,basis,p,n,axes,geom)
                tr.append(values)
                err.append(abs(np.pi*values[-2:]@(D/axes/norm)-a["current"][i*(steps//256)]))
                if errs:
                    mapped[steps,gauge] = state*kin.temporal_phase(s) if kin.scalar else state
            for steps,errors in errs.items():
                errors.append(float(np.linalg.norm(mapped[steps,"scalar"]-mapped[steps,"peierls"])))
        for steps,errors in errs.items():
            mapped_errors[steps] = max(errors)
        for (steps,gauge),(_,a,tr,err) in solvers.items():
            t = np.asarray(tr)
            x = a["dense"]
            energy = -(t[:,5]-t[0,5])/(2*norm)
            traces[n,order,steps,gauge] = (x,t)
            scores[n,order,steps,gauge] = {
                "work":run.maxabs(x-energy),"integration":a["half_error"],
                "norm":run.maxabs(t[:,0]-1),"seam":float(t[:,4].max()),
                "current":max(err),"lowest_initial":float(t[0,1]),"lowest_min":float(t[:,1].min()),
                "group_initial":float(t[0,2]),"group_min":float(t[:,2].min()),"rms_max_A":float(t[:,3].max())}
            np.savez_compressed(OUT/f"{receive}_from_{prep}_U_{n}_{order}_{steps}_{gauge}.npz",
                                s=run.CLOCK,x=x,diagnostics=t,micro_s=a["s"],micro_current=a["current"])
    def diff(x,y,idx=0):
        return run.maxabs(traces[x][idx]-traces[y][idx])
    ref_key, q_key, box_key = (64,2,REF,"peierls"), (32,3,REF,"peierls"), (32,2,REF,"peierls")
    peak = float(np.ptp(traces[ref_key][0]))
    terms = {"box":diff(ref_key,box_key),"packet":diff(q_key,box_key),
             "time":max(diff((32,2,REF,g),(32,2,COARSE,g)) for g in run.GAUGES),
             "gauge":max(diff((32,2,j,"scalar"),(32,2,j,"peierls")) for j in (COARSE,REF)),
             **{k:max(t[k] for t in scores.values()) for k in ("work","integration")}}
    pop = max(run.maxabs(traces[32,2,j,"scalar"][1][:,1:3]-traces[32,2,j,"peierls"][1][:,1:3])
              for j in (COARSE,REF))
    passed = (all(np.isfinite(t).all() and np.isfinite(x).all() for x,t in traces.values())
              and max(mapped_errors.values())<1e-5 and pop<1e-6
              and all(t["norm"]<1e-9 and t["seam"]<1e-7 and t["current"]<1e-10 for t in scores.values()))
    return {"excursion":peak,"terms":terms,"reference":scores[ref_key],"passed":passed,
            "gauge_state":mapped_errors,"gauge_population":pop,"levels":{str(k):v for k,v in scores.items()}}


def quenched(lib, h, tau, axes, prep, receive):
    eng = free.OneLeg(lib,h,D,F,axes,tau)
    traces, scores = {}, {}
    for name,(n,order) in free.LEVELS.items():
        a = load(prep,n,order)
        z,k,p,*_ = a
        kin = run.Hamiltonian(h,0.,tau,D,F,k,n,False)
        origin = density(z,kin.action(kin.one(0.))(z),p)
        steps = COARSE if name=="coarse" else REF
        arr,_ = free.reduced(eng,a,n,steps)
        scores[name] = free.score_level(arr,n,order,steps,eng.norm,{"post_quench_energy_eV":origin})
        traces[name] = np.asarray(arr["reduced_D_eV_A"])
        np.savez_compressed(OUT/f"{receive}_from_{prep}_0_{name}.npz",**arr)
        print(receive,prep,"quenched",name,flush=True)
    x = traces["reference"]
    terms = {"box":run.maxabs(x-traces["box32"]),"packet":run.maxabs(traces["box32"]-traces["quad3"]),
             "time":run.maxabs(x-traces["coarse"]),"work":max(t["energy"] for t in scores.values()),
             "integration":max(t["half"] for t in scores.values()),"reserve":free.RESERVE}
    return {"excursion":float(np.ptp(x)),"terms":terms,"levels":scores,
            "passed":all(t["passed"] for t in scores.values())}


def main():
    run.verify_manifest(run.ROOT,LOCK)
    for p in (*[free.ARMS[a] for a in ("nominal","raw")],free.OUT):
        run.verify_manifest(p,p/"SHA256SUMS")
    model,w,u,axes,tau,_ = run.context()
    native = json.loads((free.OUT/"results.json").read_text())
    run.check(not OUT.exists(),"Pilot archive already exists.")
    OUT.mkdir()
    result = {"contrasts":{},"cases":{}}
    for prep,receive in (("nominal","raw"),("raw","nominal")):
        key = f"{receive}/{prep}"
        result["cases"][key] = {}
        for mode in ("0","U"):
            with TemporaryDirectory(dir=run.PREFERRED_TEMP) as name, threadpool_limits(limits=1):
                path = Path(name)
                x = (quenched(free.bind_kernel(path),model[receive],tau,axes,prep,receive) if mode=="0" else
                     interacting(run.Kernel(path),model[receive],w,u,tau,axes,prep,receive))
            result["cases"][key][mode] = x
            x["allowance"] = sum(x["terms"].values())
            (OUT/"partial.json").write_text(json.dumps(run.js(result),indent=2,allow_nan=False)+"\n")
    for prep,receive in (("nominal","raw"),("raw","nominal")):
        pair = result["cases"][f"{receive}/{prep}"]
        base = free.ARMS[prep]
        member = f"{prep}_c_0.20"
        native_u = next(v for k,v in json.loads((base/"results.json").read_text())["cases"].items()
                        if k.endswith("c/0.20") or k=="c_0.20")
        native_0 = native["cases"][f"{prep}/c/0.20"]
        with np.load(base/f"{member}_n64.npz",allow_pickle=False) as d:
            u_native = float(np.ptp(d[f"{REF}_peierls_dense"]))
        with np.load(free.OUT/f"{member}_reference.npz",allow_pickle=False) as d:
            z_native = float(np.ptp(d["reduced_D_eV_A"]))
        result["contrasts"][prep] = {}
        for mode,amplitude,scores in (("U",u_native,native_u),("0",z_native,native_0)):
            row = pair[mode]
            allowance = 2*(row["allowance"]+scores["allowance_eV_A"])
            contrast = (row["excursion"]-amplitude)*(1 if prep=="nominal" else -1)
            limit = native_0["budget_limit_eV_A"]
            result["contrasts"][prep][mode] = {"contrast_eV_A":contrast,"allowance_eV_A":allowance,
                "native_excursion_eV_A":amplitude,"crossed_excursion_eV_A":row["excursion"],
                "passed":bool(scores["passed"] and row["passed"] and row["allowance"]<limit
                              and abs(contrast)>allowance)}
    vals = result["contrasts"].values()
    result["both_reversals_resolved"] = all(t["U"]["passed"] and t["0"]["passed"]
        and t["U"]["contrast_eV_A"]<0<t["0"]["contrast_eV_A"] for t in vals)
    (OUT/"results.json").write_text(json.dumps(run.js(result),indent=2,allow_nan=False)+"\n")
    (OUT/"SHA256SUMS").write_text("".join(f"{run.digest(p)}  {p.name}\n" for p in sorted(OUT.iterdir())))
    print(json.dumps(result["contrasts"],indent=2),flush=True)


if __name__ == "__main__":
    main()

"""Registered same-state quench comparison; no other preparations or fields."""

import argparse
import ctypes as ct
import json
import os
from math import pi
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from time import perf_counter

import numpy as np
from scipy.integrate import solve_ivp
from threadpoolctl import threadpool_limits

from two_particle.check_molecular_pair_quench_preparation import blocks, contraction
from two_particle.run_molecular_pair_short_arc import density
from two_particle import run_molecular_pair_matched_reversal as matched
from two_particle import run_molecular_pair_quench_validation as validation
from two_particle import run_molecular_pair_raw_reversal as raw
from two_particle import run_molecular_pair_nominal_qualification as run


OUT = run.BASE/"quench_production"
PROTOCOL = run.ROOT/"MOLECULAR_PAIR_INTERACTION_QUENCH_PRODUCTION_PROTOCOL.md"
LOCK = run.ROOT/"two_particle"/"molecular_pair_quench_production_registration.sha256"
VALIDATION = run.ROOT/"two_particle"/"molecular_pair_quench_validation.sha256"
ARMS = {"nominal":run.OUT,"raw":raw.OUT,"matched":matched.OUT}
SPOTS = ((0,0),(16,8),(48,56))
LEVELS = {"coarse":(64,2),"reference":(64,2),"box32":(32,2),"quad3":(32,3)}
PILOT_KEY = "nominal/diagonal/0.20"
RESERVE = 1e-9
TOL = 1e-11


def load_json(path):
    return json.loads(path.read_text())


def read_arrays(path):
    with np.load(path,allow_pickle=False) as z:
        return {k:z[k] for k in z.files}


def initial_path(arm,direction,field,n,order):
    return ARMS[arm]/f"{arm}_{direction}_{field*1e3:.2f}_n{n}{'_quad3' if order==3 else ''}.npz"


def load_initial(arm,direction,field,n,order,interacting_steps):
    source = initial_path(arm,direction,field,n,order)
    with np.load(source,allow_pickle=False) as z:
        k, w, state = (z[key] for key in ("k","weights","initial"))
        grid = z["score_s"]
        prequench = float(z[f"{interacting_steps}_peierls_trace"][0,5])
    kk,ww = run.quad_rule(order)
    valid = (np.array_equal(kk,k) and np.array_equal(ww,w) and np.array_equal(grid,run.CLOCK)
             and state.shape==(len(w),n*n,4,4) and np.isfinite(state).all())
    return state,k,w,prequench,source,bool(valid)


def bind_kernel(directory):
    shared = directory/"one_leg.dylib"
    subprocess.run(["clang++",*run.FLAGS,str(validation.SOURCE),"-o",str(shared)],check=True)
    lib = ct.CDLL(str(shared))
    lib.quench_one_leg.argtypes = [ct.c_int]*5+[ct.c_void_p]*11
    lib.quench_one_leg.restype = ct.c_int
    return lib


class OneLeg:
    def __init__(self, lib, h, direction, field, axes, tau):
        self.lib = lib
        self.h, self.d, self.f, self.tau = h,direction,field,tau
        self.r, self.t = np.array(list(h)), np.array(list(h.values()))
        self.rates = np.unique(self.r@self.d)
        self.bond = (self.r[:,None,None,:]+tau[None,None,:,:]-tau[None,:,None,:])@self.d
        self.offset = self.f*(tau@self.d)
        self.radius = (abs(run.A)+abs(run.B))*(sum(np.linalg.norm(x,2) for x in self.t)+run.maxabs(self.offset))
        self.norm = np.linalg.norm(self.d/axes)

    def operators(self,p):
        phase = np.exp(1j*(p@self.r.T))
        hs,js = [],[]
        for d in self.rates:
            keep = self.r@self.d==d
            for accum, v in ((hs,self.t),(js,1j*self.bond*self.t)):
                accum.append(np.einsum("...r,rij->...ij",phase[...,keep],v[keep],optimize=True))
        return np.asarray(hs),np.asarray(js)

    def evolve(self,p,state,w,steps):
        h,j = self.operators(p)
        s = np.linspace(0,1/8,steps+1)
        ds = s[1]-s[0]
        a,b = (np.exp(-1j*pi*(s+v*ds)[:,None]*self.rates) for v in (.5-np.sqrt(3)/6,.5+np.sqrt(3)/6))
        args = (h,j,np.exp(-1j*pi*s[:,None]*self.rates),(run.B*a+run.A*b)/self.radius,
                (run.A*a+run.B*b)/self.radius,self.offset/(2*self.radius),
                run.polynomial(pi*ds*self.radius/self.f),state,w)
        vals = [np.ascontiguousarray(x) for x in args]
        x = np.empty((257,*state.shape),complex)
        v = np.empty(len(s))
        ptr = lambda a:ct.c_void_p(a.ctypes.data)
        start = perf_counter()
        rc = self.lib.quench_one_leg(state.size//16,len(self.rates),steps,len(vals[6]),min(8,os.cpu_count() or 1),
                                     *(ptr(a) for a in vals),ptr(x),ptr(v))
        run.check(rc==0,f"Compiled one-leg solver stopped: {rc}.")
        return x,pi/self.norm*v,s,h,j,perf_counter()-start

    def dop853(self,k,steps):
        q,_ = run.relative(64)
        idx = np.ravel_multi_index(np.array(SPOTS).T,(64,64))
        p = pi*k[:,None,:]+q[idx]
        init = np.broadcast_to(np.eye(4,dtype=complex),(*p.shape[:-1],4,4))
        x,_,_,_,_,_ = self.evolve(p,init,np.ones(p.size//2),steps)
        trace = []
        for mom in p.reshape(-1,2):
            bare = np.exp(1j*(mom@self.r.T))[:,None,None]*self.t

            def rhs(s,y):
                h = np.sum(bare*np.exp(-1j*pi*s*self.bond),axis=0)
                return (-1j*pi/self.f*h@y.reshape(4,4)).ravel()

            q = solve_ivp(rhs,(0,1/8),np.eye(4,dtype=complex).ravel(),t_eval=run.CLOCK,
                          method="DOP853",rtol=2e-12,atol=2e-13)
            if not q.success:
                return {"momentum_rad":p,"relative_grid_indices":np.asarray(SPOTS)}, {
                    "passed":False,"solver_failure":q.message}
            trace.append(q.y.T.reshape(257,4,4))
        dop = np.asarray(trace).transpose(1,0,2,3).reshape(x.shape)
        phase = np.exp(1j*pi*run.CLOCK[:,None]*(self.tau@self.d))
        mapped = phase[:,None,None,:,None]*x
        err = np.linalg.norm(mapped-dop,axis=(-2,-1))
        return {"momentum_rad":p,"relative_grid_indices":np.asarray(SPOTS),"score_s":run.CLOCK,
                "one_leg_temporal":mapped,"dop853_temporal":dop,"error":err}, {
                    "state_norm_error":run.maxabs(err),"passed":bool(np.isfinite(err).all() and run.maxabs(err)<1e-7)}


def preparation(engine, axes, u, data, n):
    state,k,w,before,source,valid = data
    ident = {"source_filename":source.name,"source_sha256":run.digest(source),"grid_passed":valid}
    if not valid:
        return ident|{"passed":False}
    q,swap = run.relative(n)
    rp,rm = blocks(state)
    kp,jp = (a.sum(axis=0) for a in engine.operators(pi*k[:,None,:]+q[None,:,:]))
    energies = [contraction(rp,kp,w),contraction(rm,kp[:,swap],w)]
    currents = [contraction(rp,jp,w),contraction(rm,jp[:,swap],w)]
    t = run.Hamiltonian(engine.h,0.,engine.tau,engine.d,engine.f,k,n,False)
    en = density(state,t.action(t.one(0.))(state),w)
    curr = pi/engine.norm*sum(engine.d[j]*density(
        state,t.action(t.one(0.,j),velocity=True)(state),w) for j in range(2))
    contact = w@np.sum(abs(np.diagonal(state,axis1=-2,axis2=-1).sum(axis=1)/n)**2,axis=1)
    errs = {
        "state_norm":run.maxabs(np.linalg.norm(state.reshape(len(w),-1),axis=1)-1),
        "state_exchange":run.maxabs(state-state[:,swap].swapaxes(-1,-2)),
        "density_exchange":run.maxabs(rp-rm[:,swap]),
        "density_trace":max(run.maxabs(np.trace(a,axis1=-2,axis2=-1).sum(axis=1)-1) for a in (rp,rm)),
        "hermiticity":max(run.maxabs(a-a.swapaxes(-1,-2).conj()) for a in (rp,rm)),
        "negative_eigenvalue":max(0.,-min(float(np.linalg.eigvalsh(a).min()) for a in (rp,rm))),
        "kinetic_energy_eV":abs(sum(energies)-en),
        "scaled_current_eV_A":abs(pi/(2*engine.norm)*sum(currents)-curr),
        "energy_jump_eV":abs(before-en-u*contact),
    }
    return ident|{"errors":errs,"post_quench_energy_eV":en,"interacting_energy_eV":before,
                  "removed_contact_energy_eV":u*contact,"scaled_initial_current_eV_A":curr,
                  "passed":all(x<TOL for x in errs.values())}


def reduced(engine,data,n,steps):
    state,k,w,_,_,_ = data
    q,swap = run.relative(n)
    x,micro,s,h,j,seconds = engine.evolve(pi*k[:,None,:]+q[None,:,:],state,np.repeat(w,n*n),steps)
    cn,energy,trace = [],[],[]
    for i,s0 in enumerate(run.CLOCK):
        rp,rm = blocks_one_leg(x[i],swap)
        phase = np.exp(-1j*pi*s0*engine.rates)
        kl,jl = [np.einsum("r,rbqij->bqij",phase,a,optimize=True) for a in (h,j)]
        energy.append(contraction(rp,kl,w)+contraction(rm,kl[:,swap],w))
        cn.append(pi/(2*engine.norm)*(contraction(rp,jl,w)+contraction(rm,jl[:,swap],w)))
        trace.append(np.trace(rp,axis1=-2,axis2=-1).real.sum(axis=1))
    score,half = validation.integrated(s,micro,steps)
    energy = np.asarray(energy)
    e = validation.energy_trace(energy,engine.norm)
    rp,rm = blocks_one_leg(x[-1],swap)
    arrays = {"s":s,"score_s":run.CLOCK,"k":k,"weights":w,"reduced_D_eV_A":score,"reduced_micro_current":micro,
              "reduced_scored_current":cn,"reduced_kinetic_energy":energy,"reduced_energy_D_eV_A":e,"reduced_trace_per_fiber":trace,
              "reduced_final_density_plus_scalar":rp,"reduced_final_density_minus_scalar":rm}
    return arrays,{"steps":steps,"seconds":seconds,"half":half,"energy":run.maxabs(score-e)}


def blocks_one_leg(x,swap):
    rp = x@x.swapaxes(-1,-2).conj()
    return rp,rp[:,swap]


def stage(path,calculate):
    if path.is_file():
        matched.verify_checked(path)
        d = read_arrays(path)
        return d,json.loads(d.pop("scores_json").item())
    d,v = calculate()
    matched.save_checked(path,d|{"scores_json":json.dumps(run.js(v),allow_nan=False)})
    return d,v


def pilot_levels():
    result = load_json(validation.OUT/"results.json")
    run.check(result["passed"] and result["case"]==PILOT_KEY and
              result["quench_U_eV"]==0. and result["reference"]["steps"]==4096 and
              result["initial_archive_sha256"]==run.digest(validation.INITIAL) and
              all(result["method_gates"].values()),"Sealed pilot is not eligible.")
    return {name:read_arrays(validation.OUT/f"{name}.npz") for name in LEVELS},result


def score_level(a,n,order,steps,norm,static):
    s,j = a["s"],a["reduced_micro_current"]
    k,w = run.quad_rule(order)
    run.check(len(s)==len(j)==steps+1 and np.array_equal(s,np.linspace(0,1/8,steps+1))
              and np.array_equal(a["score_s"],run.CLOCK) and np.array_equal(a["k"],k)
              and np.array_equal(a["weights"],w) and
              a["reduced_final_density_plus_scalar"].shape==(len(w),n*n,4,4),"Wrong stage grid.")
    x,h = validation.integrated(s,j,steps)
    energy = a["reduced_kinetic_energy"]
    closure = run.maxabs(x-validation.energy_trace(energy,norm))
    residual = run.maxabs(a["reduced_scored_current"]-j[::steps//256])
    drift = run.maxabs(a["reduced_trace_per_fiber"]-1)
    origin = abs(energy[0]-static["post_quench_energy_eV"])
    return {"half":h,"energy":closure,"literal_current":residual,"trace_drift":drift,"origin_energy":origin,
            "peak_to_peak_eV_A":float(np.ptp(x)),
            "passed":bool(residual<1e-10 and drift<1e-9 and origin<1e-11)}


def production_case(lib,h,u,tau,axes,arm,label,field,interacting_steps,limit):
    engine = OneLeg(lib,h,run.DIRECTIONS[label],field,axes,tau)
    case = f"{arm}/{label}/{field*1e3:.2f}"
    tag = case.replace("/","_")
    coarse,ref,_ = run.SETTINGS[field]
    grid = {}
    static = {}
    q = {"passed":False,"preparations":static,"budget_limit_eV_A":limit}
    for n,order in dict.fromkeys(LEVELS.values()):
        data = load_initial(arm,label,field,n,order,interacting_steps)
        grid[n,order] = data
        static[f"{n}_{order}"] = preparation(engine,axes,u,data,n)
    if not all(x["passed"] for x in static.values()):
        return q|{"failure":"Archived preparation gate."}
    _,spot = stage(OUT/f"{tag}_dop853.npz",lambda:engine.dop853(grid[64,2][1],ref))
    q["dop853"] = spot
    if not spot["passed"]:
        return q|{"failure":"One-electron DOP853 gate."}
    if case==PILOT_KEY:
        data,pilot = pilot_levels()
        q["pilot_reused"] = True
    else:
        data,pilot = {},None
        q["pilot_reused"] = False
    scores = {}
    q["level_scores"] = scores
    for name,(n,order) in LEVELS.items():
        steps = coarse if name=="coarse" else ref
        if not pilot:
            data[name],_ = stage(OUT/f"{tag}_{name}.npz",lambda:reduced(engine,grid[n,order],n,steps))
        scores[name] = score_level(data[name],n,order,steps,engine.norm,static[f"{n}_{order}"])
    z,b,c,y = (data[name]["reduced_D_eV_A"] for name in ("reference","coarse","box32","quad3"))
    half = max(scores[name]["half"] for name in ("reference","box32","quad3"))
    energy = max(scores[name]["energy"] for name in ("reference","box32","quad3"))
    if pilot:
        half = max(half,pilot["reference"]["direct_half_current_error_eV_A"])
        energy = max(energy,pilot["reference"]["direct_energy_error_eV_A"])
        implementation = {"direct_reduced_measured":pilot["reference"]["displacement_agreement_eV_A"]}
    else:
        implementation = {"implementation_reserve":RESERVE}
    terms = {"time":run.maxabs(z-b),"grid":run.maxabs(z-c),"packet":run.maxabs(c-y),
             "current_integration":half,"energy_identity":energy}|implementation
    budget = sum(terms.values())
    if pilot:
        run.check(abs(budget-pilot["budget_eV_A"])<2e-16,"Reused pilot scoring differs.")
    passed = bool(all(x["passed"] for x in scores.values()) and budget<limit)
    return q|{"budget_terms_eV_A":terms,"allowance_eV_A":budget,"passed":passed,
              "failure":None if passed else "Reduced trace or combined numerical allowance."}


def resolved(x,allowance):
    return "positive" if x>allowance else "negative" if x < -allowance else "unresolved"


def comparison(arm,label,field,cases,baseline):
    fld = f"{field*1e3:.2f}"
    tag = f"{label}/{fld}"
    names = (f"nominal/{tag}",f"{arm}/{tag}")
    if not all(cases[x]["passed"] for x in names):
        return {"qualified":False,"blocked_cases":[x for x in names if not cases[x]["passed"]]}
    arrays = {"score_s":run.CLOCK}
    bu,b0 = [],[]
    for name in ("nominal",arm):
        v = cases[f"{name}/{tag}"]
        z = baseline[name]["cases"][tag]
        with np.load(initial_path(name,label,field,64,2),allow_pickle=False) as iz:
            arrays[name+"_interacting_eV_A"] = iz[f"{z['steps']}_peierls_dense"]
        path = validation.OUT/"reference.npz" if v["pilot_reused"] else OUT/f"{name}_{label}_{fld}_reference.npz"
        if not v["pilot_reused"]:
            matched.verify_checked(path)
        with np.load(path,allow_pickle=False) as qz:
            arrays[name+"_quenched_eV_A"] = qz["reduced_D_eV_A"]
        bu.append(z["allowance_eV_A"])
        b0.append(v["allowance_eV_A"])
    results = {}
    for kind,b in (("interacting",bu),("quenched",b0)):
        x,y = (arrays[n+f"_{kind}_eV_A"] for n in (arm,"nominal"))
        arrays[f"{kind}_contrast_trace_eV_A"] = x-y
        diff = float(np.ptp(x)-np.ptp(y))
        eps = 2*sum(b)
        results[kind] = {"contrast_eV_A":diff,"allowance_eV_A":eps,"sign":resolved(diff,eps)}
    qu, q0 = results["interacting"],results["quenched"]
    effect = qu["contrast_eV_A"]-q0["contrast_eV_A"]
    allowance = qu["allowance_eV_A"]+q0["allowance_eV_A"]
    frames = OUT/f"comparison_{arm}_{label}_{fld}.npz"
    d,_ = stage(frames,lambda:(arrays,{}))
    run.check(all(np.array_equal(d[k],v) for k,v in arrays.items()),"Changed comparison archive.")
    return results|{"qualified":True,"interaction_diagnostic_eV_A":effect,
                    "interaction_allowance_eV_A":allowance,"interaction_sign":resolved(effect,allowance)}


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--field-meV",type=float,choices=(.20,.10),required=True)
    args=cli.parse_args()
    field=next(v for v in run.SETTINGS if v*1e3==args.field_meV)
    run.verify_manifest(run.ROOT,LOCK)
    for x in (VALIDATION,matched.RAW,raw.NOMINAL):
        run.verify_manifest(run.ROOT,x)
    for p in (*ARMS.values(),run.PACKET,validation.OUT,validation.PREP):
        run.verify_manifest(p,p/"SHA256SUMS")
    baseline={k:load_json(p/"results.json") for k,p in ARMS.items()}
    run.check(baseline["nominal"]["all_nominal_passed"] and baseline["raw"]["all_raw_passed"] and
              baseline["matched"]["all_matched_passed"],"Upstream interacting results did not qualify.")
    h,_,u,axes,tau,_ = run.context()
    packet = load_json(run.PACKET/"results.json")
    inputs = {"registry_sha256":run.digest(LOCK),"protocol_sha256":run.digest(PROTOCOL),
              "kernels_sha256":run.digest(validation.SOURCE),
              "compiler":subprocess.check_output(["clang++","--version"],text=True),"flags":run.FLAGS}
    OUT.mkdir(exist_ok=True)
    path=OUT/"results.json"
    run.check(not (OUT/"SHA256SUMS").exists(),"Production archive is already sealed.")
    result=load_json(path) if path.exists() else inputs|{"cases":{},"contrasts":{}}
    run.check(all(result[k]==v for k,v in inputs.items()),"Production inputs changed between jobs.")
    if path.exists():
        for p in OUT.glob("*.npz"):
            matched.verify_checked(p)
    cases,comparisons = result["cases"],result["contrasts"]
    if field==.0001:
        run.check(sum(k.endswith("/0.20") for k in cases)==9 and sum(k.endswith("/0.20") for k in comparisons)==6,
                  "Complete the registered first-field cases and comparisons before the second field.")
    raw.write_json(path,result)
    with TemporaryDirectory(dir=run.PREFERRED_TEMP if run.PREFERRED_TEMP.is_dir() else None) as temp, \
            threadpool_limits(limits=1):
        lib=bind_kernel(Path(temp))
        for label in run.DIRECTIONS:
            tag=f"{label}/{field*1e3:.2f}"
            limit=.05*abs(packet["raw_contrasts"][label]["signed_eV_A"])
            for arm in ARMS:
                key=f"{arm}/{tag}"
                if key not in cases:
                    q=production_case(lib,h[arm],u,tau,axes,arm,label,field,baseline[arm]["cases"][tag]["steps"],limit)
                    cases[key]=q
                    raw.write_json(path,result)
                    print(key,"pass",q["passed"],"budget",q.get("allowance_eV_A"),"reason",q.get("failure"),flush=True)
            for arm in ("raw","matched"):
                key=f"{arm}/{tag}"
                if key not in comparisons:
                    comparisons[key]=comparison(arm,label,field,cases,baseline)
                    raw.write_json(path,result)
                    print(key,"comparison",run.js(comparisons[key]),flush=True)
    if len(cases)==18 and len(comparisons)==12:
        result["complete"]=True
        raw.write_json(path,result)
    print(f"Saved {len(cases)}/18 cases; seal only after independent verification.",flush=True)


if __name__=="__main__":
    main()

"""Registered six-case nominal short-arc batch; no reversal entry point."""

import ctypes as ct
import json
from math import pi
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from time import perf_counter

import numpy as np
from scipy.integrate import cumulative_simpson
from threadpoolctl import threadpool_limits

from ambient_cooling.run_band_projection_audit import check
from two_particle.check_molecular_pair_field import DIRECTIONS
from two_particle.check_molecular_pair_short_arc import BASE, OUT as PACKET, context, quad_rule, verify_manifest
from two_particle.check_molecular_pair_spectrum import ROOT, maxabs
from two_particle.molecular_pair_spectrum import distances, relative
from two_particle.run_molecular_pair_propagation_qualification import CLOCK, GAUGES, OUT as SINGLE
from two_particle.run_molecular_pair_short_arc import A, B, Hamiltonian, Instantaneous, diagnostics, polynomial, propagate, stats
from two_particle.run_molecular_pair_spectrum import digest, js


OUT = BASE/"nominal_qualification"
SOURCE = Path(__file__).with_name("molecular_nominal_cf4.cpp")
PROTOCOL = ROOT/"MOLECULAR_PAIR_NOMINAL_QUALIFICATION_PROTOCOL.md"
PREDECESSOR = ROOT/"two_particle"/"molecular_pair_propagation_qualification.sha256"
SETTINGS = {.0002: (2048, 4096, 8192), .0001: (4096, 8192, 16384)}
PREFERRED_TEMP = Path("/private/var/folders/56/rtr4wnns6hn6_4nwhc6rx1c80000gn/T/opencode")
FLAGS = ["-std=c++17", "-O3", "-ffp-contract=fast", "-fPIC", "-shared", "-pthread"]


class Kernel:
    def __init__(self, directory):
        path = directory/"cf4.dylib"
        subprocess.run(["clang++", *FLAGS, str(SOURCE), "-o", str(path)], check=True)
        self.lib = ct.CDLL(str(path))
        self.call = self.lib.molecular_cf4
        self.call.argtypes = [ct.c_int]*6+[ct.c_void_p]*9+[ct.c_double]*3+[ct.c_void_p]*2
        self.call.restype = ct.c_int

    def run(self, h, u, tau, d, axes, field, k, weights, n, steps, gauge, initial):
        p, swap = relative(n)
        reps = np.flatnonzero(np.arange(n*n) <= swap)
        multiplicity = np.where(reps == swap[reps], 1, 2).astype(np.int32)
        check(multiplicity.sum() == n*n and len(reps) % 2 == 0, "Bad independent exchange coordinates.")
        check(maxabs(initial-initial[:, swap].swapaxes(-2, -1)) < 1e-11, "Input is not an exchange singlet.")
        rows = [(r, i, j, m[i,j]) for r, m in h.items() for i,j in zip(*m.nonzero(), strict=True)]
        r = np.asarray([x[0] for x in rows])
        ij = np.asarray([x[1:3] for x in rows])
        vals = np.asarray([x[-1] for x in rows])  # registered real signed hoppings
        sites = np.ascontiguousarray(4*ij[:,0]+ij[:,1], dtype=np.int32)
        phase_rates = r@d
        physical = np.ascontiguousarray((r+tau[ij[:,1]]-tau[ij[:,0]])@d, dtype=np.float64)
        phase_rates = np.ascontiguousarray(phase_rates if gauge == "scalar" else physical, dtype=np.float64)
        phase = pi*k@r.T
        rel = p[reps]@r.T
        bplus, bminus = [np.ascontiguousarray(np.exp(1j*(phase[:, None, :]+sgn*rel))*vals).transpose(0,2,1).copy()
                         for sgn in (1, -1)]
        potential = field*(tau[:, None, :]+tau[None, :, :])@d if gauge == "scalar" else np.zeros((4,4))
        scalar_off = np.ascontiguousarray(.5*potential-u/4)
        radius = (abs(A)+abs(B))*(2*sum(np.linalg.norm(t,2) for t in h.values())+u/2+maxabs(potential))
        dt = pi/(8*field*steps)
        coeff = np.ascontiguousarray(polynomial(dt*radius))
        z = np.ascontiguousarray(initial[:,reps])
        samples = np.empty((len(k), len(CLOCK), len(reps),4,4), complex)
        current = np.empty((len(k), steps+1))
        factor = pi/(2*np.linalg.norm(d/axes))
        def ptr(x):
            check(x.flags.c_contiguous, "Native CF4 buffer must be contiguous.")
            return ct.c_void_p(x.ctypes.data)
        args = [ptr(x) for x in (sites, multiplicity, bplus, bminus, phase_rates, physical, scalar_off, coeff, z)]
        begin = perf_counter()
        status = self.call(len(k), n, len(reps), len(rows), steps, len(coeff), *args, float(u), float(radius),
                           float(factor), ptr(samples), ptr(current))
        check(status == 0, f"Compiled CF4 stopped with status {status}.")
        v = weights@current
        s = np.linspace(0, 1/8, steps+1)
        fine = cumulative_simpson(v,x=s,initial=0.)
        half = cumulative_simpson(v[::2],x=s[::2],initial=0.)
        stride = steps//256
        coarse = cumulative_simpson(v[::stride],x=CLOCK,initial=0.)
        (off,) = np.nonzero(reps != swap[reps])
        return {"samples":samples,"current":v,"dense":fine[::stride],"coarse":coarse,
                "half_error":maxabs(half-fine[::2]),"s":s,"reps":reps,"partner":swap[reps[off]],"off":off,
                "terms":len(coeff),"seconds":perf_counter()-begin}


def expand(res, i, n):
    a = res["samples"][:, i]
    x = np.empty((len(a),n*n,4,4), complex)
    x[:,res["reps"]] = a
    x[:,res["partner"]] = a[:,res["off"]].swapaxes(-2,-1)
    return x


def compare_to_python(engine, h,w,u,tau,axes):
    n, step, f, d = 8, 256, .0002, DIRECTIONS["a"]
    k, p = quad_rule(2)
    inst = Instantaneous(h,w,u,k,n,d,tau)
    z = inst.initial(inst.at(0.))
    errors = {}
    for name in GAUGES:
        old, wave, _ = propagate(h,w,u,k,p,n,step,f,d,tau,axes,inst,scalar=name=="scalar",watch=True)
        new = engine.run(h,u,tau,d,axes,f,k,p,n,step,name,z)
        kin = Hamiltonian(h,u,tau,d,f,k,n,name=="scalar")
        st = max(np.linalg.norm((expand(new,i,n)*(kin.temporal_phase(s) if kin.scalar else 1)-old_state).ravel())
                 for i,(s,old_state) in enumerate(zip(CLOCK,wave,strict=True)))
        delta = maxabs(new["dense"]-old["long_eV_A"])
        errors[name]={"state":st,"displacement_eV_A":delta}
        check(st < 1e-9 and delta < 1e-10, f"Native replay against Python failed: {errors}.")
    return errors


def status(trace, result, forecast, energy):
    x = stats({"trace":trace,"long_eV_A":result["dense"],"energy_eV_A":energy}, forecast)
    x["except_seam_passed"] = bool(x["initial_lowest"]>=.9999 and x["lowest_min"]>=.99 and x["bound_min"]>=.999
                                  and x["norm_err"]<1e-9 and x["rms_max_A"]<=2 and
                                  x["rms_max_A"]-x["rms_initial_A"]<=.5 and x["relative_trace_error"]<.01)
    x.update(current_half_eV_A=result["half_error"], fixed_vs_micro_eV_A=maxabs(result["coarse"]-result["dense"]),
             chebyshev_terms=result["terms"], seconds_native=result["seconds"])
    return x


def batch(engine,h,w,u,axes,tau,f,d,n,order,tasks,forecast):
    """Compute only requested traces, sharing instantaneous spectra across gauges/steps."""
    k,p=quad_rule(order)
    inst=Instantaneous(h,w,u,k,n,d,tau)
    initial=inst.initial(inst.at(0.))
    solver={}
    for steps,names in tasks:
        for name in names:
            out=engine.run(h,u,tau,d,axes,f,k,p,n,steps,name,initial)
            solver[(steps,name)]=out
            print(f"native {n} {order} {steps} {name}: {out['seconds']:.1f}s",flush=True)
    pe={}
    arrays={"initial":initial,"k":k,"weights":p,"score_s":CLOCK}
    kin={n_:Hamiltonian(h,u,tau,d,f,k,n,n_=="scalar") for _,n_ in solver}
    geom=distances(n,tuple(tau.ravel()),tuple(axes))
    trace={key:[] for key in solver}
    gauge_errors={str(steps):[] for steps,names in tasks if len(names)==2}
    current_errors={key:0. for key in solver}
    norm=np.linalg.norm(d/axes)
    for i,s in enumerate(CLOCK):
        basis=inst.vectors(k-s*d)
        for steps,names in tasks:
            states={}
            for name in names:
                key=(steps,name)
                x=expand(solver[key],i,n)
                state=diagnostics(kin[name],s,x,basis,p,n,axes,geom)
                trace[key].append(state)
                y=pi*state[-2:]@(d/axes/norm)
                at=solver[key]["current"][i*(steps//256)]
                current_errors[key]=max(current_errors[key],abs(y-at))
                if len(names)==2:
                    states[name]=x*kin[name].temporal_phase(s) if kin[name].scalar else x
            if len(names)==2:
                a,b=(states[g] for g in GAUGES)
                gauge_errors[str(steps)].append(np.linalg.norm((a-b).ravel()))
    for key,src in solver.items():
        steps,name=key
        check(current_errors[key]<1e-10,f"Compiled vs full current discrepancy: {current_errors[key]}.")
        q=np.asarray(trace[key])
        energy=-(q[:,5]-q[0,5])/(2*norm)
        ktag=f"{steps}_{name}"
        arrays.update({ktag+"_"+k:v for k,v in {"trace":q,"micro_s":src["s"],"micro_current":src["current"],
                       "dense":src["dense"],"coarse":src["coarse"],"energy":energy,"final":expand(src,-1,n)}.items()})
        pe[ktag]=status(q,src,forecast,energy)|{"literal_current_error_eV_A":current_errors[key]}
    gauge={}
    for step, v in gauge_errors.items():
        a,b=(arrays[f"{step}_{gauge}_trace"] for gauge in GAUGES)
        qa,qb=(arrays[f"{step}_{gauge}_dense"] for gauge in GAUGES)
        gauge[step]={"state_norm":max(v),"population":maxabs(a[:,1:3]-b[:,1:3]),"displacement_eV_A":maxabs(qa-qb)}
        arrays[f"{step}_gauge_state_errors"]=v
    return arrays,{"scores":pe,"gauge":gauge}


def delta(a,key_a,b,key_b):
    x,y=a[key_a+"_trace"],b[key_b+"_trace"]
    return {"displacement_eV_A":maxabs(a[key_a+"_dense"]-b[key_b+"_dense"]),
            "lowest_population":maxabs(x[:,1]-y[:,1]),"bound_population":maxabs(x[:,2]-y[:,2]),
            "rms_A":maxabs(x[:,3]-y[:,3]),"seam":maxabs(x[:,4]-y[:,4])}


def budget(scores, gs, time, static, space=0., packet=0.):
    return {"time_eV_A":time,"box_eV_A":space,"packet_eV_A":packet,"gauge_eV_A":gs["displacement_eV_A"],
            "energy_eV_A":max(x["scalar_energy_identity_eV_A"] for x in scores),
            "current_eV_A":max(x["current_half_eV_A"] for x in scores),"static_eV_A":static}


def time_verdict(a,c,old_steps,steps,static,limit):
    g=c["gauge"][str(steps)]
    scores=[c["scores"][f"{steps}_{name}"] for name in GAUGES]
    q=max(delta(a,f"{steps}_{name}",a,f"{old_steps}_{name}")["displacement_eV_A"] for name in GAUGES)
    b=budget(scores,g,q,static)
    return {"passed":bool(all(v["except_seam_passed"] for v in scores)
                          and g["state_norm"] < 1e-5 and g["population"] < 1e-6 and sum(b.values()) < limit),
            "terms":b,"temporal_allowance_eV_A":sum(b.values()),"coarse_steps":old_steps,"steps":steps}


def compute_case(engine,h,w,u,axes,tau,d,f,label,static,limit,forecast,qforecast):
    start,steps,rescue=SETTINGS[f]
    stem=f"nominal_{label}_{f*1e3:.2f}"
    a,b=batch(engine,h,w,u,axes,tau,f,d,32,2,[(start,GAUGES),(steps,GAUGES)],forecast)
    np.savez_compressed(OUT/f"{stem}_n32.npz",**a)
    time=time_verdict(a,b,start,steps,static,limit)
    result={"original_time_gate":time,"n32":b,"allowance_limit_eV_A":limit}
    if not time["passed"]:
        c,q=batch(engine,h,w,u,axes,tau,f,d,32,2,[(rescue,GAUGES)],forecast)
        np.savez_compressed(OUT/f"{stem}_n32_rescue.npz",**c)
        a.update(c)
        b["scores"].update(q["scores"])
        b["gauge"].update(q["gauge"])
        time=time_verdict(a,b,steps,rescue,static,limit)
        steps=rescue
        result["time_rescue"]=time
    if not time["passed"]:
        result["passed"]=False
        return result
    x,p1=batch(engine,h,w,u,axes,tau,f,d,64,2,[(steps,("peierls",))],forecast)
    np.savez_compressed(OUT/f"{stem}_n64.npz",**x)
    y,p2=batch(engine,h,w,u,axes,tau,f,d,32,3,[(steps,("peierls",))],qforecast)
    np.savez_compressed(OUT/f"{stem}_n32_quad3.npz",**y)
    key=f"{steps}_peierls"
    ds,dq=delta(a,key,x,key),delta(a,key,y,key)
    scores=[p1["scores"][key],p2["scores"][key],b["scores"][key],b["scores"][f"{steps}_scalar"]]
    g=b["gauge"][str(steps)]
    bd=budget(scores,g,time["terms"]["time_eV_A"],static,ds["displacement_eV_A"],dq["displacement_eV_A"])
    result.update(steps=steps, n64=p1, n32_quad3=p2, box_change=ds, packet_change=dq, budget_terms=bd,
                  allowance_eV_A=sum(bd.values()),passed=bool(all(z["physics_passed"] for z in scores) and sum(bd.values())<limit))
    if label=="a" and f==.0002 and steps==4096:
        errs={}
        for n,run in ((32,a),(64,x)):
            with np.load(SINGLE/f"box_{n}.npz",allow_pickle=False) as z:
                errs[str(n)]=maxabs(run[key+"_dense"]-z["peierls_dense"])
        check(max(errs.values())<1e-10,"Native large-box result changed the archived reference.")
        result["archived_single_case_difference_eV_A"]=errs
    return result


def main():
    check(not OUT.exists(),"Use a fresh nominal qualification archive.")
    verify_manifest(ROOT,PREDECESSOR)
    verify_manifest(SINGLE,SINGLE/"SHA256SUMS")
    verify_manifest(PACKET,PACKET/"SHA256SUMS")
    one=json.loads((SINGLE/"results.json").read_text())
    check(all(one[k]["passed"] for k in ("A","B","C")), "Single-case qualification did not pass.")
    reg=json.loads((PACKET/"results.json").read_text())
    h,w,u,axes,tau,_=context()
    h=h["nominal"]
    OUT.mkdir()
    result={"protocol_sha256":digest(PROTOCOL),"upstream_sha256":digest(PREDECESSOR),"packet_sha256":digest(PACKET/"SHA256SUMS"),
            "native_source_sha256":digest(SOURCE),"compiler":subprocess.check_output(["clang++","--version"],text=True),
            "flags":FLAGS,"cases":{}}
    with TemporaryDirectory(dir=PREFERRED_TEMP if PREFERRED_TEMP.is_dir() else None) as temp, threadpool_limits(limits=1):
        engine=Kernel(Path(temp))
        result["native_replay"]=compare_to_python(engine,h,w,u,tau,axes)
        print("Native replay passed:",js(result["native_replay"]),flush=True)
        with np.load(PACKET/"packet_forecasts_and_tubes.npz",allow_pickle=False) as z:
            for name,d in DIRECTIONS.items():
                for f in SETTINGS:
                    s=f"{name}/{f*1e3:.2f}"
                    st=reg["arms"]["nominal"][name]["prediction_static_error_eV_A"]
                    limit=.05*abs(reg["raw_contrasts"][name]["signed_eV_A"])
                    q=compute_case(engine,h,w,u,axes,tau,d,f,name,st,limit,z[f"nominal_{name}_order2"],z[f"nominal_{name}_order3"])
                    result["cases"][s]=q
                    print(s,js(q),flush=True)
                    # Seal each completed case so a bounded partial run remains auditable.
                    (OUT/"results.json").write_text(json.dumps(js(result),indent=2,allow_nan=False)+"\n")
    result["all_nominal_passed"]=len(result["cases"])==6 and all(q["passed"] for q in result["cases"].values())
    (OUT/"results.json").write_text(json.dumps(js(result),indent=2,allow_nan=False)+"\n")
    (OUT/"SHA256SUMS").write_text("".join(f"{digest(p)}  {p.name}\n" for p in sorted(OUT.iterdir())))
    print("All nominal passed:",result["all_nominal_passed"],flush=True)


if __name__=="__main__":
    main()

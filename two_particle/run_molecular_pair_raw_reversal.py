"""Registered fixed-magnitude raw reversal, using the qualified nominal solver."""

import argparse
import json
from math import pi
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from threadpoolctl import threadpool_limits

from two_particle import run_molecular_pair_nominal_qualification as run
from two_particle.check_molecular_pair_spectrum import inputs
from two_particle.molecular_pair_spectrum import E_DIAG, relative


OUT = run.BASE/"raw_reversal"
PROTOCOL = run.ROOT/"MOLECULAR_PAIR_RAW_REVERSAL_PROTOCOL.md"
NOMINAL = run.ROOT/"two_particle"/"molecular_pair_nominal_qualification.sha256"


def bound_state_correspondence(h, w, u, tau):
    n = 32
    p, swap = relative(n)
    perm = np.array([1,0,3,2])
    shift = np.array([[0,0],[0,0],[-1,1],[-1,1]])
    run.check(run.maxabs(tau+tau[perm]+shift-1) < 1e-12, "Donor positions fail the common inversion.")
    for hop in h.values():
        for r,t in hop.items():
            for i,j in zip(*t.nonzero(),strict=True):
                rr = tuple(shift[j]-shift[i]-r)
                run.check(rr in hop and hop[rr][perm[i],perm[j]] == t[i,j], "Inversion changes a hopping.")
    arrays, summary = {}, {}
    for label, k in (("gamma",np.zeros((1,2))),("order2",run.quad_rule(2)[0]),("order3",run.quad_rule(3)[0])):
        reverse = np.arange(len(k))[::-1]
        run.check(np.array_equal(k,-k[reverse]), "Packet nodes are not paired by inversion.")
        inst = [run.Instantaneous(h[a],w,u,k,n,np.array([1,0]),tau) for a in ("nominal","raw")]
        bases = [a.at(0.) for a in inst]
        initial = [a.initial(z) for a,z in zip(inst,bases,strict=True)]
        c = [z[:,:,E_DIAG,E_DIAG,:].mean(axis=1)*n for z in bases]
        contact = np.array([np.sum(abs(x)**2,axis=1) for x in c])
        cn = [x/np.sqrt(prob[:,None,:]) for x,prob in zip(c,contact,strict=True)]
        cross = abs(np.einsum("bqijm,bqijn->bmn",bases[0].conj(),bases[1]))**2
        contact_cross = abs(np.einsum("bim,bin->bmn",cn[0].conj(),cn[1]))**2
        k_plus = pi*k[:,None,:]+p[None,:,:]
        k_minus = pi*k[:,None,:]-p[None,:,:]
        phase = np.exp(-1j*((k_plus@shift.T)[:,:,:,None]+(k_minus@shift.T)[:,:,None,:]))
        exc, inv_error, inv_diag = [], [], []
        for z in initial:
            axes = (1,2,3)
            exc.append(np.linalg.norm((z-z[:,swap].swapaxes(-1,-2)).reshape(len(k),-1),axis=1))
            mapped = z[reverse][:,swap][:,:,perm][:,:,:,perm]*phase
            a = np.sum(z.conj()*mapped,axis=axes)
            aligned = np.where(a.real >= 0,1.,-1.) if label == "gamma" else a/abs(a)
            inv_diag.append(a)
            inv_error.append(np.linalg.norm((mapped-aligned[:,None,None,None]*z).reshape(len(k),-1),axis=1))
        diag = np.asarray(inv_diag)
        parity = np.sign(diag[:,0].real).astype(int) if label=="gamma" else None
        match = bool(np.all(cross[:,0,0]>np.max(cross[:,1:,0],axis=1)) and
                     np.all(cross[:,0,0]>np.max(cross[:,0,1:],axis=1)))
        arrays.update({f"{label}_{key}":value for key,value in {
            "k":k,"cross_overlap_squared":cross,"contact_probability":contact,
            "contact_cross_overlap_squared":contact_cross,"exchange_error":exc,
            "inversion_matrix_element":diag,"inversion_error":inv_error,
            "nominal_initial":initial[0],"raw_initial":initial[1],
        }.items()})
        summary[label] = {
            "nodes":len(k),"lowest_cross_overlap_squared_min":float(cross[:,0,0].min()),
            "lowest_cross_overlap_squared_max":float(cross[:,0,0].max()),
            "largest_competing_cross_overlap_squared":float(max(cross[:,1:,0].max(),cross[:,0,1:].max())),
            "lowest_contact_probability_by_arm_min":contact[:,:,0].min(axis=1).tolist(),
            "lowest_contact_probability_by_arm_max":contact[:,:,0].max(axis=1).tolist(),
            "lowest_contact_cross_overlap_squared_min":float(contact_cross[:,0,0].min()),
            "maximum_exchange_error":run.maxabs(np.asarray(exc)),
            "maximum_inversion_error":run.maxabs(np.asarray(inv_error)),
            "parity_nominal_raw":parity.tolist() if parity is not None else None,
            "passed":bool(match and (parity is None or parity[0]==parity[1]) and
                          run.maxabs(np.asarray(exc))<1e-9 and run.maxabs(np.asarray(inv_error))<1e-9),
        }
    return arrays, summary


def save_arrays(path, arrays):
    temp = path.with_suffix(".part")
    with temp.open("wb") as fp:
        np.savez_compressed(fp, **arrays)
    temp.replace(path)


def write_json(path, result):
    temp = path.with_suffix(".part")
    temp.write_text(json.dumps(run.js(result),indent=2,allow_nan=False)+"\n")
    temp.replace(path)


def stage(stem, name, calculate):
    path = OUT/f"{stem}_{name}.npz"
    if path.is_file():
        with np.load(path,allow_pickle=False) as z:
            arrays = dict(z)
        summary = json.loads(arrays.pop("scores_json").item())
        print("Using completed checkpoint",path.name,flush=True)
        return arrays, summary
    arrays, summary = calculate()
    save_arrays(path, arrays|{"scores_json":json.dumps(run.js(summary),allow_nan=False)})
    return arrays, summary


def compute_case(engine,h,w,u,axes,tau,d,f,label,static,limit,forecast,qforecast):
    start,steps,rescue = run.SETTINGS[f]
    stem = f"raw_{label}_{f*1e3:.2f}"

    def batch(name,n,order,tasks,fc):
        return stage(stem,name,lambda:run.batch(engine,h,w,u,axes,tau,f,d,n,order,tasks,fc))

    a,b = batch("n32",32,2,[(start,run.GAUGES),(steps,run.GAUGES)],forecast)
    time = run.time_verdict(a,b,start,steps,static,limit)
    result = {"original_time_gate":time,"n32":b,"allowance_limit_eV_A":limit}
    if not time["passed"]:
        c,q = batch("n32_rescue",32,2,[(rescue,run.GAUGES)],forecast)
        a.update(c)
        b["scores"].update(q["scores"])
        b["gauge"].update(q["gauge"])
        time = run.time_verdict(a,b,steps,rescue,static,limit)
        steps = rescue
        result["time_rescue"] = time
    if not time["passed"]:
        return result|{"passed":False}
    x,p1 = batch("n64",64,2,[(steps,("peierls",))],forecast)
    y,p2 = batch("n32_quad3",32,3,[(steps,("peierls",))],qforecast)
    key = f"{steps}_peierls"
    ds,dq = run.delta(a,key,x,key),run.delta(a,key,y,key)
    scores = [p1["scores"][key],p2["scores"][key],b["scores"][key],b["scores"][f"{steps}_scalar"]]
    g = b["gauge"][str(steps)]
    bd = run.budget(scores,g,time["terms"]["time_eV_A"],static,ds["displacement_eV_A"],dq["displacement_eV_A"])
    total = sum(bd.values())
    return result|dict(steps=steps,n64=p1,n32_quad3=p2,box_change=ds,packet_change=dq,budget_terms=bd,
                       allowance_eV_A=total,passed=bool(all(z["physics_passed"] for z in scores) and total<limit))


def comparison(raw, nom, target, raw_budget, nom_budget):
    run.check(np.isfinite(raw).all() and np.isfinite(nom).all() and len(raw)==len(nom)==257 and target!=0,
              "Invalid common-grid comparison.")
    raw_A,nom_A = float(np.ptp(raw)),float(np.ptp(nom))
    measured = raw_A-nom_A
    err = abs(measured-target)/abs(target)
    bound = raw_budget+nom_budget
    proper_sign = bool(np.sign(measured)==np.sign(target))
    return {"predicted_contrast_eV_A":target,"measured_contrast_eV_A":measured,"relative_contrast_error":err,
            "nominal_excursion_eV_A":nom_A,"raw_excursion_eV_A":raw_A,"fractional_excursion_change":measured/nom_A,
            "nominal_allowance_eV_A":nom_budget,"raw_allowance_eV_A":raw_budget,"combined_allowance_eV_A":bound,
            "combined_limit_eV_A":.10*abs(target),"sign_passed":proper_sign,"contrast_tolerance_passed":err<.20,
            "combined_budget_passed":bound<.10*abs(target),"passed":proper_sign and err<.20 and bound<.10*abs(target)}


def record_comparison(label, f, q, nom, target, raw_f, nom_f):
    tag = f"{label}_{f*1e3:.2f}"
    with np.load(OUT/f"raw_{tag}_n64.npz",allow_pickle=False) as raw, \
            np.load(run.OUT/f"nominal_{tag}_n64.npz",allow_pickle=False) as nominal:
        run.check(np.array_equal(raw["score_s"],run.CLOCK) and np.array_equal(nominal["score_s"],run.CLOCK),
                  "Changed raw or nominal scoring grid.")
        x = raw[f"{q['steps']}_peierls_dense"]
        y = nominal[f"{nom['steps']}_peierls_dense"]
    run.check(abs(float(np.ptp(raw_f)-np.ptp(nom_f))-target)<1e-15, "Target disagrees with frozen forecasts.")
    stats = comparison(x,y,target,q["allowance_eV_A"],nom["allowance_eV_A"])
    stats["max_contrast_trace_error_eV_A"] = run.maxabs((x-y)-(raw_f-nom_f))
    save_arrays(OUT/f"comparison_{tag}.npz",dict(s=run.CLOCK,nominal_eV_A=y,raw_eV_A=x,contrast_eV_A=x-y,
                nominal_forecast_eV_A=nom_f,raw_forecast_eV_A=raw_f,contrast_forecast_eV_A=raw_f-nom_f))
    return stats


def seal():
    (OUT/"SHA256SUMS").write_text("".join(f"{run.digest(p)}  {p.name}\n" for p in sorted(OUT.iterdir())
                                         if p.suffix!=".part" and p.name!="SHA256SUMS"))


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--preflight-only",action="store_true",help="Archive initial-state correspondence; no propagation.")
    args = cli.parse_args()
    run.verify_manifest(run.ROOT,NOMINAL)
    run.verify_manifest(run.OUT,run.OUT/"SHA256SUMS")
    run.verify_manifest(run.PACKET,run.PACKET/"SHA256SUMS")
    nom = json.loads((run.OUT/"results.json").read_text())
    expected = {f"{d}/{x*1e3:.2f}" for d in run.DIRECTIONS for x in run.SETTINGS}
    run.check(nom["all_nominal_passed"] and set(nom["cases"])==expected and
              all(v["passed"] for v in nom["cases"].values()), "Nominal gate not cleared.")
    reg = json.loads((run.PACKET/"results.json").read_text())
    run.check(reg["all_passed"],"Frozen packet preflight not cleared.")
    h,w,u,axes,tau,_ = run.context()
    hn,hr,graph = inputs()
    run.check(hn.keys()==hr.keys() and all(np.array_equal(abs(hn[r]),abs(hr[r])) and
              np.array_equal(hn[r],h["nominal"][r]) and np.array_equal(hr[r],h["raw"][r]) for r in hn),
              "Raw support or magnitudes changed.")
    mask = [list(k) for k in sorted(graph) if graph[k]=="b2"]
    changed = [[int(i),int(j),*r] for r in sorted(hn) for i,j in zip(*(hn[r]!=hr[r]).nonzero(),strict=True)]
    run.check(len(mask)==4 and sorted(changed)==mask and
              all(hr[a,c][i,j]==-hn[a,c][i,j] for i,j,a,c in mask), "Changed sign mask is not the registered b2 orbit.")
    stamps = {"protocol_sha256":run.digest(PROTOCOL),"nominal_sha256":run.digest(NOMINAL),
              "packet_sha256":run.digest(run.PACKET/"SHA256SUMS"),"runner_sha256":run.digest(Path(__file__)),
              "native_source_sha256":run.digest(run.SOURCE),"compiler":subprocess.check_output(["clang++","--version"],text=True),
              "flags":run.FLAGS,"sign_mask_0_based":mask,"U_eV":u}
    result_path = OUT/"results.json"
    if (OUT/"SHA256SUMS").is_file():
        run.verify_manifest(OUT,OUT/"SHA256SUMS")
        raise SystemExit("Raw archive is already sealed; no more propagation.")
    if result_path.is_file():
        result = json.loads(result_path.read_text())
        run.check(all(result[k]==v for k,v in stamps.items()),"Inputs or implementation changed between stages.")
        checked_cases = result["cases"]
        run.check(set(checked_cases)<=expected,"Unexpected saved cases.")
    else:
        OUT.mkdir(exist_ok=True)
        with threadpool_limits(limits=1):
            a,q = bound_state_correspondence({arm:h[arm] for arm in ("nominal","raw")},w,u,tau)
        path = OUT/"initial_state_correspondence.npz"
        save_arrays(path,a)
        result = stamps|{"correspondence":q,"correspondence_sha256":run.digest(path),"cases":{}}
        write_json(result_path,result)
    run.check(run.digest(OUT/"initial_state_correspondence.npz")==result["correspondence_sha256"],
              "Changed correspondence archive.")
    print("Initial-state correspondence:",json.dumps(result["correspondence"],allow_nan=False),flush=True)
    if not all(x["passed"] for x in result["correspondence"].values()):
        result["all_raw_passed"] = False
        result["stopped_before_propagation"] = True
        write_json(result_path,result)
        seal()
        raise SystemExit("Initial-state correspondence not qualified; no propagation.")
    if args.preflight_only:
        return
    with TemporaryDirectory(dir=run.PREFERRED_TEMP if run.PREFERRED_TEMP.is_dir() else None) as temp, \
            threadpool_limits(limits=1), np.load(run.PACKET/"packet_forecasts_and_tubes.npz",allow_pickle=False) as z:
        engine = run.Kernel(Path(temp))
        for label,d in run.DIRECTIONS.items():
            for f in run.SETTINGS:
                tag = f"{label}/{f*1e3:.2f}"
                if tag in result["cases"]:
                    continue
                static = reg["arms"]["raw"][label]["prediction_static_error_eV_A"]
                target = reg["raw_contrasts"][label]["signed_eV_A"]
                fc = z[f"raw_{label}_order2"]
                q = compute_case(engine,h["raw"],w,u,axes,tau,d,f,label,static,.05*abs(target),fc,z[f"raw_{label}_order3"])
                q["comparison"] = (record_comparison(label,f,q,nom["cases"][tag],target,fc,z[f"nominal_{label}_order2"])
                                   if q["passed"] else {"passed":False,"not_scored":"Raw trajectory did not qualify."})
                result["cases"][tag] = q
                write_json(result_path,result)
                print(tag,"Raw numerical pass:",q["passed"],"Comparison:",run.js(q["comparison"]),flush=True)
    result["all_raw_trajectories_passed"] = all(q["passed"] for q in result["cases"].values())
    result["all_raw_passed"] = all(q["comparison"]["passed"] for q in result["cases"].values())
    write_json(result_path,result)
    seal()
    print("All raw comparisons passed:",result["all_raw_passed"],flush=True)


if __name__ == "__main__":
    main()

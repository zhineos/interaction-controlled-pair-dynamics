"""Run only the registered bandwidth-matched short-arc arm."""

import argparse
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from threadpoolctl import threadpool_limits

from two_particle import run_molecular_pair_nominal_qualification as run
from two_particle import run_molecular_pair_raw_reversal as raw
from two_particle.run_molecular_pair_spectrum import OUT as ZERO


OUT = run.BASE/"matched_reversal"
PROTOCOL = run.ROOT/"MOLECULAR_PAIR_MATCHED_REVERSAL_PROTOCOL.md"
RAW = run.ROOT/"two_particle"/"molecular_pair_raw_reversal.sha256"
ZERO_MANIFEST = run.ROOT/"two_particle"/"molecular_pair_spectrum.sha256"


def load_json(path):
    return json.loads(path.read_text())


def save_checked(path, arrays):
    sidecar = path.with_suffix(".npz.sha256")
    run.check(not path.exists() and not sidecar.exists(), f"Refusing to replace {path.name}.")
    raw.save_arrays(path,arrays)
    temp = sidecar.with_suffix(".part")
    temp.write_text(f"{run.digest(path)}  {path.name}\n")
    temp.replace(sidecar)


def verify_checked(path):
    sidecar = path.with_suffix(".npz.sha256")
    run.check(sidecar.is_file() and
              sidecar.read_text()==f"{run.digest(path)}  {path.name}\n",
              f"Checkpoint checksum missing or mismatched: {path.name}.")


def stage(stem, name, calculate):
    path = OUT/f"{stem}_{name}.npz"
    if path.is_file():
        verify_checked(path)
        with np.load(path,allow_pickle=False) as z:
            arrays = dict(z)
        summary = json.loads(arrays.pop("scores_json").item())
        print("Verified and loaded",path.name,flush=True)
        return arrays,summary
    arrays,summary = calculate()
    save_checked(path,arrays|{"scores_json":json.dumps(run.js(summary),allow_nan=False)})
    return arrays,summary


def compute_case(engine,h,w,u,axes,tau,d,f,label,static,limit,forecast,qforecast):
    start,steps,rescue = run.SETTINGS[f]
    stem = f"matched_{label}_{f*1e3:.2f}"

    def batch(name,n,order,tasks,fc):
        return stage(stem,name,lambda:run.batch(engine,h,w,u,axes,tau,f,d,n,order,tasks,fc))

    a,b = batch("n32",32,2,[(start,run.GAUGES),(steps,run.GAUGES)],forecast)
    time = run.time_verdict(a,b,start,steps,static,limit)
    q = {"original_time_gate":time,"n32":b,"allowance_limit_eV_A":limit}
    if not time["passed"]:
        c,t = batch("n32_rescue",32,2,[(rescue,run.GAUGES)],forecast)
        a.update(c)
        b["scores"].update(t["scores"])
        b["gauge"].update(t["gauge"])
        time = run.time_verdict(a,b,steps,rescue,static,limit)
        steps = rescue
        q["time_rescue"] = time
    if not time["passed"]:
        return q|{"passed":False}
    x,p1 = batch("n64",64,2,[(steps,("peierls",))],forecast)
    y,p2 = batch("n32_quad3",32,3,[(steps,("peierls",))],qforecast)
    key = f"{steps}_peierls"
    ds,dq = run.delta(a,key,x,key),run.delta(a,key,y,key)
    scores = [p1["scores"][key],p2["scores"][key],b["scores"][key],b["scores"][f"{steps}_scalar"]]
    g = b["gauge"][str(steps)]
    bd = run.budget(scores,g,time["terms"]["time_eV_A"],static,ds["displacement_eV_A"],dq["displacement_eV_A"])
    total = sum(bd.values())
    return q|dict(steps=steps,n64=p1,n32_quad3=p2,box_change=ds,packet_change=dq,budget_terms=bd,
                  allowance_eV_A=total,passed=bool(all(v["physics_passed"] for v in scores) and total<limit))


def contrast(a,b,fa,fb):
    da,db = float(np.ptp(a)),float(np.ptp(b))
    ref = float(np.ptp(fa)-np.ptp(fb))
    measured = da-db
    return {"measured_eV_A":measured,"forecast_eV_A":ref,"matched_excursion_eV_A":da,
            "reference_excursion_eV_A":db,"fractional_excursion_change":measured/db,
            "same_sign_as_forecast":bool(np.sign(measured)==np.sign(ref)),
            "relative_contrast_error":abs(measured-ref)/abs(ref),
            "max_contrast_trace_error_eV_A":run.maxabs((a-b)-(fa-fb))}


def compare(label,f,case,nom,unscaled,forecast):
    tag = f"{label}_{f*1e3:.2f}"
    arms = (("matched",OUT,case),("nominal",run.OUT,nom),("raw",raw.OUT,unscaled))
    traces = {}
    for arm,root,q in arms:
        with np.load(root/f"{arm}_{tag}_n64.npz",allow_pickle=False) as z:
            run.check(np.array_equal(z["score_s"],run.CLOCK),"Different scoring grids.")
            traces[arm] = z[f"{q['steps']}_peierls_dense"]
    xa,fa = traces["matched"],forecast["matched"]
    out = {}
    arrays = {"s":run.CLOCK}
    for arm in traces:
        arrays[f"{arm}_eV_A"] = traces[arm]
        arrays[f"{arm}_forecast_eV_A"] = forecast[arm]
    for arm,q in (("nominal",nom),("raw",unscaled)):
        xb,fb = traces[arm],forecast[arm]
        out[f"matched_minus_{arm}"] = contrast(xa,xb,fa,fb)|{
            "sum_numerical_allowances_eV_A":case["allowance_eV_A"]+q["allowance_eV_A"]}
        arrays[f"matched_minus_{arm}_eV_A"] = xa-xb
        arrays[f"matched_minus_{arm}_forecast_eV_A"] = fa-fb
    path = OUT/f"comparison_{tag}.npz"
    if path.exists():
        verify_checked(path)
        with np.load(path,allow_pickle=False) as z:
            run.check(set(z.files)==set(arrays) and all(np.array_equal(z[k],a) for k,a in arrays.items()),
                      "Saved comparison differs from verified traces.")
    else:
        save_checked(path,arrays)
    return out


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--field-meV",type=float,required=True,choices=(.20,.10))
    args = cli.parse_args()
    f = next(v for v in run.SETTINGS if v*1e3==args.field_meV)
    for m in (RAW,raw.NOMINAL,ZERO_MANIFEST):
        run.verify_manifest(run.ROOT,m)
    for p in (raw.OUT,run.OUT,run.PACKET):
        run.verify_manifest(p,p/"SHA256SUMS")
    zero_hash = {name:sha for sha,name in (line.split("  ") for line in (ZERO/"SHA256SUMS").read_text().splitlines())}
    run.check(run.digest(ZERO/"results.json")==zero_hash["results.json"],"Changed zero-field scale archive.")
    hp,w,u,axes,tau,_ = run.context()
    zero = load_json(ZERO/"results.json")
    scale = zero["b2_bandwidth_scale"]
    wr = zero["W_raw_eV"]
    run.check(w==zero["W_eV"] and abs(scale*wr-w)<2e-15 and
              all(np.array_equal(hp["matched"][r],scale*t) for r,t in hp["raw"].items()),
              "Bandwidth match is not the frozen rescaling.")
    nom,unscaled,reg = (load_json(p/"results.json") for p in (run.OUT,raw.OUT,run.PACKET))
    expected = {f"{d}/{v*1e3:.2f}" for d in run.DIRECTIONS for v in run.SETTINGS}
    run.check(set(nom["cases"])==set(unscaled["cases"])==expected and
              nom["all_nominal_passed"] and unscaled["all_raw_passed"] and
              all(x["passed"] and x["comparison"]["passed"] for x in unscaled["cases"].values()) and
              reg["all_passed"], "Required nominal, raw or packet gate not cleared.")
    inputs = {"protocol_sha256":run.digest(PROTOCOL),"raw_manifest_sha256":run.digest(RAW),
              "nominal_manifest_sha256":run.digest(raw.NOMINAL),"packet_manifest_sha256":run.digest(run.PACKET/"SHA256SUMS"),
              "runner_sha256":run.digest(Path(__file__)),"native_source_sha256":run.digest(run.SOURCE),
              "compiler":subprocess.check_output(["clang++","--version"],text=True),"flags":run.FLAGS,
              "W_nominal_eV":w,"W_raw_eV":wr,"W_matched_eV":scale*wr,"scale":scale,"U_eV":u}
    result_path = OUT/"results.json"
    if (OUT/"SHA256SUMS").exists():
        run.verify_manifest(OUT,OUT/"SHA256SUMS")
        raise SystemExit("Matched archive is sealed; no further propagation.")
    OUT.mkdir(exist_ok=True)
    if result_path.exists():
        result = load_json(result_path)
        run.check(all(result[k]==v for k,v in inputs.items()) and set(result["cases"])<=expected,
                  "Matched run inputs, case labels or implementation changed.")
        for p in OUT.glob("*.npz"):
            verify_checked(p)
    else:
        run.check(not any(OUT.iterdir()),"Orphaned checkpoint files in new matched archive.")
        result = inputs|{"cases":{}}
        raw.write_json(result_path,result)
    with TemporaryDirectory(dir=run.PREFERRED_TEMP if run.PREFERRED_TEMP.is_dir() else None) as temp, \
            threadpool_limits(limits=1), np.load(run.PACKET/"packet_forecasts_and_tubes.npz",allow_pickle=False) as z:
        engine = run.Kernel(Path(temp))
        for label,d in run.DIRECTIONS.items():
            tag = f"{label}/{f*1e3:.2f}"
            if tag in result["cases"]:
                continue
            target = reg["raw_contrasts"][label]["signed_eV_A"]
            stat = reg["arms"]["matched"][label]["prediction_static_error_eV_A"]
            fc = {arm:z[f"{arm}_{label}_order2"] for arm in hp}
            q = compute_case(engine,hp["matched"],w,u,axes,tau,d,f,label,stat,.05*abs(target),
                             fc["matched"],z[f"matched_{label}_order3"])
            q["contrasts"] = (compare(label,f,q,nom["cases"][tag],unscaled["cases"][tag],fc) if q["passed"]
                              else {"not_scored":"Matched arm did not qualify."})
            result["cases"][tag] = q
            raw.write_json(result_path,result)
            print(tag,"Matched trajectory passed:",q["passed"],"Contrasts:",run.js(q["contrasts"]),flush=True)
    if set(result["cases"])==expected:
        result["all_matched_passed"] = all(q["passed"] for q in result["cases"].values())
        raw.write_json(result_path,result)
        (OUT/"SHA256SUMS").write_text("".join(f"{run.digest(p)}  {p.name}\n" for p in sorted(OUT.iterdir())
                                             if p.suffix!=".part" and p.name!="SHA256SUMS"))
        print("All matched trajectories passed:",result["all_matched_passed"],flush=True)
    else:
        print(f"Saved {len(result['cases'])}/6 matched cases; archive remains open.",flush=True)


if __name__ == "__main__":
    main()

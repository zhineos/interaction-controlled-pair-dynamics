"""Finish the interrupted diagonal 0.10 meV case from its scored checkpoint."""

import json
from math import pi
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory
from unittest.mock import patch

import numpy as np
from scipy.integrate import cumulative_simpson
from threadpoolctl import threadpool_limits

from two_particle import run_molecular_pair_nominal_qualification as run


def checkpoint(path, h, u, tau, axes, d, field, forecast):
    with np.load(path, allow_pickle=False) as z:
        arrays = dict(z)
    k, w = run.quad_rule(2)
    for key, x in (("score_s", run.CLOCK), ("k", k), ("weights", w)):
        run.check(np.array_equal(arrays[key], x), f"Unexpected checkpoint grid: {key}")
    run.check(all(np.isfinite(x).all() for x in arrays.values()), "Nonfinite checkpoint data.")
    scores, gauges = {}, {}
    direction = d/axes
    norm = np.linalg.norm(direction)
    phase = np.exp(1j*pi/8*((tau[:, None]+tau[None, :])@d))
    for steps in run.SETTINGS[field][:2]:
        a, b = (f"{steps}_{g}" for g in run.GAUGES)
        mapped = arrays[b+"_final"]*phase
        errors = arrays[f"{steps}_gauge_state_errors"]
        run.check(errors.shape == run.CLOCK.shape and
                  abs(np.linalg.norm(arrays[a+"_final"]-mapped)-errors[-1]) < 1e-15,
                  "Saved final states do not reproduce the gauge error.")
        gauges[str(steps)] = {
            "state_norm": max(errors),
            "population": run.maxabs(arrays[a+"_trace"][:, 1:3]-arrays[b+"_trace"][:, 1:3]),
            "displacement_eV_A": run.maxabs(arrays[a+"_dense"]-arrays[b+"_dense"]),
        }
        for key, name in zip((a,b), run.GAUGES, strict=True):
            s, j, trace = (arrays[f"{key}_{suffix}"] for suffix in ("micro_s","micro_current","trace"))
            stride = steps//256
            run.check(np.array_equal(s, np.linspace(0, 1/8, steps+1)) and
                      j.shape == s.shape and trace.shape == (257,8), "Wrong checkpoint time grid.")
            full = cumulative_simpson(j, x=s, initial=0.)
            half = cumulative_simpson(j[::2], x=s[::2], initial=0.)
            energy = -(trace[:,5]-trace[0,5])/(2*norm)
            literal = max(abs(pi*v[-2:]@(direction/norm)-saved) for v,saved in zip(trace,j[::stride],strict=True))
            run.check(literal < 1e-10 and run.maxabs(full[::stride]-arrays[key+"_dense"]) < 1e-16
                      and np.array_equal(energy, arrays[key+"_energy"]), "Inconsistent checkpoint currents.")
            off = field*((tau[:,None]+tau[None,:])@d) if name=="scalar" else 0.
            rad = (abs(run.A)+abs(run.B))*(2*sum(np.linalg.norm(t,2) for t in h.values())+u/2+run.maxabs(off))
            src = {"dense":arrays[key+"_dense"],"coarse":arrays[key+"_coarse"],
                   "half_error":run.maxabs(full[::2]-half),"terms":len(run.polynomial(pi*rad/(8*field*steps))),
                   "seconds":None}
            scores[key] = run.status(trace,src,forecast,energy)|{"literal_current_error_eV_A":literal}
    return arrays, {"scores":scores,"gauge":gauges}


def main():
    out = run.OUT
    label, f, tag = "diagonal", .0001, "diagonal/0.10"
    scores_file = out/"results.json"
    manifest = out/"SHA256SUMS"
    partial = out/"interrupted_results.json"
    stem = "nominal_diagonal_0.10"
    n32 = out/f"{stem}_n32.npz"
    run.check(n32.is_file() and not manifest.exists() and not partial.exists(), "Unexpected archive state.")
    old = scores_file.read_bytes()
    r = json.loads(old)
    expected = {f"{d}/{x*1e3:.2f}" for d in run.DIRECTIONS for x in run.SETTINGS}-{tag}
    run.check(set(r["cases"]) == expected, "Expected the five completed companion cases.")
    for path, key in ((run.PROTOCOL,"protocol_sha256"), (run.SOURCE,"native_source_sha256"),
                      (run.PREDECESSOR,"upstream_sha256"), (run.PACKET/"SHA256SUMS","packet_sha256")):
        run.check(run.digest(path)==r[key], f"Changed input: {path}")
    run.verify_manifest(run.ROOT,run.PREDECESSOR)
    run.verify_manifest(run.PACKET,run.PACKET/"SHA256SUMS")
    run.check(r["flags"] == run.FLAGS and
              r["compiler"] == subprocess.check_output(["clang++","--version"],text=True), "Changed native build.")
    h,w,u,axes,tau,_ = run.context()
    d = run.DIRECTIONS[label]
    reg = json.loads((run.PACKET/"results.json").read_text())
    st = reg["arms"]["nominal"][label]["prediction_static_error_eV_A"]
    limit = .05*abs(reg["raw_contrasts"][label]["signed_eV_A"])
    before = run.digest(n32)
    original_batch = run.batch

    with np.load(run.PACKET/"packet_forecasts_and_tubes.npz",allow_pickle=False) as z, \
            TemporaryDirectory(dir=run.PREFERRED_TEMP if run.PREFERRED_TEMP.is_dir() else None) as temp, \
            threadpool_limits(limits=1):
        path = Path(temp)
        forecast, qforecast = (z[f"nominal_{label}_order{i}"] for i in (2,3))
        saved = checkpoint(n32,h["nominal"],u,tau,axes,d,f,forecast)
        start,ref,_ = run.SETTINGS[f]

        def batch(engine,h,w,u,axes,tau,f,d,n,order,tasks,forecast):
            if (n,order,tasks)==(32,2,[(start,run.GAUGES),(ref,run.GAUGES)]):
                return saved
            return original_batch(engine,h,w,u,axes,tau,f,d,n,order,tasks,forecast)

        engine = run.Kernel(path)
        with patch.object(run,"batch",batch), patch.object(run,"OUT",path):
            r["cases"][tag] = run.compute_case(engine,h["nominal"],w,u,axes,tau,d,f,label,st,limit,forecast,qforecast)
        run.check(run.digest(n32)==before and scores_file.read_bytes()==old, "Archive changed during resume.")
        for file in sorted(path.glob(f"{stem}_*.npz")):
            if file.name != n32.name:
                with file.open("rb") as src, (out/file.name).open("xb") as dst:
                    shutil.copyfileobj(src,dst)
    with partial.open("xb") as fp:
        fp.write(old)
    r["resume"] = {"case":tag,"checkpoint_sha256":before,"partial_results_sha256":run.digest(partial)}
    r["all_nominal_passed"] = all(q["passed"] for q in r["cases"].values())
    scores_file.write_text(json.dumps(run.js(r),indent=2,allow_nan=False)+"\n")
    with manifest.open("x") as fp:
        fp.write("".join(f"{run.digest(p)}  {p.name}\n" for p in sorted(out.iterdir()) if p != manifest))
    print(tag, run.js(r["cases"][tag]), flush=True)
    print("All nominal passed:",r["all_nominal_passed"],flush=True)


if __name__ == "__main__":
    main()

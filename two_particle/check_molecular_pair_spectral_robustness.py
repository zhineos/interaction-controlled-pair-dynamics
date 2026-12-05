"""Same-grid, sampled spectral robustness feasibility; no time propagation."""

import argparse
import json
from pathlib import Path

import numpy as np
from threadpoolctl import threadpool_limits

from two_particle import run_molecular_pair_common_preparation as pilot
from two_particle.check_molecular_pair_short_arc import PacketBands
from two_particle.molecular_pair_spectrum import Kernel
from two_particle.run_molecular_pair_spectrum import guesses


run = pilot.run
ARMS = ("nominal", "raw")
PREFIX = f"{pilot.REF}_peierls_"
N = 64


def verify_upstream():
    names = ("molecular_pair_nominal_qualification", "molecular_pair_raw_reversal",
             "molecular_pair_quench_production", "molecular_pair_common_preparation",
             "molecular_pair_common_preparation_recovery", "molecular_pair_common_preparation_box")
    for name in names:
        run.verify_manifest(run.ROOT,run.ROOT/"two_particle"/f"{name}.sha256")
    for folder in (pilot.free.ARMS["nominal"],pilot.free.ARMS["raw"],pilot.free.OUT,
                   pilot.OUT,run.BASE/"common_preparation_c_box128"):
        run.verify_manifest(folder,folder/"SHA256SUMS")


def spectral_frame(h, bands, w, u, k, kin, s):
    """Four guarded poles and independently evaluated physical-gauge residuals."""
    points = k-s*pilot.D
    solver = [Kernel(bands,x,w) for x in points]
    values = [a.solve(u,g,real=True) for a,g in zip(solver,guesses(h,points,u),strict=True)]
    run.check(all(v["resolved"].all() for v in values),"Unresolved rank on the sampled arc.")
    e = np.stack([v["E_residue"] for v in values])
    v = np.stack([np.fft.fft2(a["state"],axes=(0,1),norm="ortho").reshape(-1,4,4,4)
                  for a in values])*kin.temporal_phase(s)[None,None,:,:,None]
    f = v.reshape(len(k),-1,4)
    gram_error = np.max(abs(f.conj().transpose(0,2,1)@f-np.eye(4)),axis=(1,2))
    action = kin.action(kin.one(s))
    residual = np.stack([np.linalg.norm((action(v[...,j])-e[:,j,None,None,None]*v[...,j])
                                       .reshape(len(k),-1),axis=1) for j in range(4)],axis=1)
    lo,hi = (np.array([getattr(a.levels,method)() for a in solver]) for method in ("min","max"))
    run.check(np.all(hi<u) and np.all(e[:,0]>=u) and np.all(e[:,0]>hi) and
              np.all(e[:,1]>e[:,0]) and max(gram_error)<1e-10 and residual.max()<1e-9,
              "Static spectral/physical-gauge check failed.")
    return e,v,gram_error,residual,lo,hi


def occupation(v, state):
    return abs(np.einsum("bqijr,bqij->br",v.conj(),state))**2


def load():
    records, sources = {}, {}
    for arm in ARMS:
        root = pilot.free.ARMS[arm]
        score = json.loads((root/"results.json").read_text())["cases"]["c/0.20"]
        run.check(score["passed"] and score["steps"]==pilot.REF,"Native trajectory not qualified.")
        path = root/f"{arm}_c_0.20_n64.npz"
        with np.load(path,allow_pickle=False) as a:
            records[arm] = {k:a[k] for k in ("k","weights","score_s","initial")}
            records[arm].update({k:a[PREFIX+k] for k in ("trace","final","dense","energy")})
        sources[arm] = {"file":str(path.relative_to(run.ROOT)),"sha256":run.digest(path)}
    for key in ("k","weights","score_s"):
        np.testing.assert_array_equal(records["nominal"][key],records["raw"][key])
    return records,sources


def analyze(records,model,w,u,axes,tau):
    k,p,s = (records["nominal"][key] for key in ("k","weights","score_s"))
    k0,p0 = run.quad_rule(2)
    np.testing.assert_array_equal(k,k0)
    np.testing.assert_array_equal(p,p0)
    np.testing.assert_array_equal(s,run.CLOCK)
    d0,d1 = [records[a]["initial"].reshape(len(k),-1) for a in ARMS]
    raw_norms = np.stack([np.linalg.norm(z,axis=1) for z in (d0,d1)])
    np.testing.assert_allclose(raw_norms,1.,atol=2e-12,rtol=0.)
    np.testing.assert_allclose(p.sum(),1.,rtol=0,atol=2e-15)
    overlap = np.sum(d0.conj()*d1,axis=1)/np.prod(raw_norms,axis=0)
    # For unit vectors, the norm of the orthogonal residual is the
    # infidelity. Calculate it both ways to check cancellation.
    delta = np.sum(abs(d1/raw_norms[1,:,None]-overlap[:,None]*d0/raw_norms[0,:,None])**2,axis=1)
    np.testing.assert_allclose(delta,1-abs(overlap)**2,atol=2e-15,rtol=0.)
    delta_bar = float(p@delta)
    out = {"s":s,"packet_nodes_cycles":k,"packet_weights":p,"initial_state_norms":raw_norms,
           "overlap_complex":overlap,"infidelity_per_node":delta}
    summary = {"grid":[N,N],"field_meV":pilot.F*1e3,"direction":"c","interaction_eV":u,
               "weighted_infidelity":delta_bar,"max_infidelity":float(delta.max()),"arms":{},"comparisons":{}}
    factor = 1e3/(2*np.linalg.norm(pilot.D/axes))
    for arm in ARMS:
        h = model[arm]
        B = float(abs(np.stack(list(h.values()))).sum(axis=(0,2)).max())
        bands = PacketBands(h,N)
        kin = run.Hamiltonian(h,u,tau,pilot.D,pilot.F,k,N,False)
        poles, gram, res, edges_lo, edges_hi = [],[],[],[],[]
        for j,x in enumerate(s):
            e,v,ge,rr,lo,hi = spectral_frame(h,bands,w,u,k,kin,float(x))
            poles.append(e); gram.append(ge); res.append(rr); edges_lo.append(lo); edges_hi.append(hi)
            if j in (0,len(s)-1):
                out[f"{arm}_native_rank_prob_{'initial' if j==0 else 'final'}"] = occupation(
                    v,records[arm]["initial" if j==0 else "final"])
                if j==0:
                    out[f"{arm}_crossed_initial_rank_prob"] = occupation(v,records[ARMS[1-ARMS.index(arm)]]["initial"])
        e,g,r,lo,hi = map(np.asarray,(poles,gram,res,edges_lo,edges_hi))
        tr = records[arm]["trace"]
        run.check(tr.shape==(257,8) and np.isfinite(tr).all(),"Unexpected native score schema.")
        norm = tr[:,0]
        native = np.maximum(np.stack((norm-tr[:,1],norm-tr[:,2],tr[:,2]-tr[:,1])),0.)
        for index,key in ((0,"initial"),(-1,"final")):
            prob = p@out[f"{arm}_native_rank_prob_{key}"]
            np.testing.assert_allclose([prob[0],prob.sum()],tr[index,1:3],rtol=0,atol=5e-11)
        np.testing.assert_allclose(out[f"{arm}_crossed_initial_rank_prob"][:,0],1-delta,rtol=0,atol=5e-11)
        # RMS inequality across node weights; the overlap bound applies to
        # each projector independently. Do not sum leakage probabilities.
        crossed = (np.sqrt(native)+np.sqrt(delta_bar))**2
        ref = e[:,:,0]@p
        x = -(ref-ref[0])*factor
        down_coef = (e[:,:,0]-lo).max(axis=1)
        up_coef = (e[:,:,3]-e[:,:,0]).max(axis=1)
        run.check(np.all(down_coef<=u+4*B+1e-12) and np.all(up_coef<=2*B+1e-12)
                  and np.min(lo)>=-2*B-1e-12 and np.max(hi)<=2*B+1e-12,"Row-sum envelope mismatch.")
        out.update({f"{arm}_{name}":a for name,a in {
            "pole_eV":e,"free_min_eV":lo,"free_max_eV":hi,"gram_error_per_node":g,
            "residual_eV_per_node_rank":r,"native_scored_norm_and_weights":tr[:,:3],
            "native_leakage_lowest_outside_upper":native,"crossed_leakage_ceiling_conditional":crossed,
            "pole_trace_meV_A":x,"native_mechanical_trace_meV_A":1e3*records[arm]["energy"],
            "finite_down_width_eV":down_coef,"finite_up_width_eV":up_coef}.items()})
        summary["arms"][arm] = {"max_hopping_row_sum_eV":B,"min_lowest_to_next_eV":float(np.diff(e,axis=2)[:,:,0].min()),
            "max_independent_static_gram_error":float(g.max()),"max_independent_static_residual_eV":float(r.max()),
            "native_norm_drift":run.maxabs(norm-1),"native_peak_leakages_lowest_outside_upper":native.max(axis=1),
            "sampled_pole_excursion_meV_A":float(np.ptp(x))}
        print(arm,run.js(summary["arms"][arm]),flush=True)
    for prep in ARMS:
        result = {}
        for method in ("unsplit_global","split_global","split_finite_slices"):
            excursions, errors = {}, {}
            for arm in ARMS:
                B = summary["arms"][arm]["max_hopping_row_sum_eV"]
                label = "native_leakage_lowest_outside_upper" if arm==prep else "crossed_leakage_ceiling_conditional"
                lowest,outside,upper = out[f"{arm}_{label}"]
                ref = out[f"{arm}_pole_eV"][:,:,0]@p
                if method=="unsplit_global":
                    lower,hi = (u+4*B)*lowest,2*B*lowest
                elif method=="split_global":
                    lower,hi = (u+4*B)*outside,2*B*upper
                else:
                    lower,hi = out[f"{arm}_finite_down_width_eV"]*outside,out[f"{arm}_finite_up_width_eV"]*upper
                outer_lo,outer_hi = ref-lower,ref+hi
                excursions[arm] = factor*np.array([max(0.,outer_lo.max()-outer_hi.min()),
                                                   outer_hi.max()-outer_lo.min()])
                errors[arm] = factor*(lower.max()+hi.max())
                out[f"{prep}_{arm}_{method}_energy_error_interval_eV"] = np.stack((-lower,hi),axis=1)
            a,b = excursions["nominal"],excursions["raw"]
            interval = np.array([b[0]-a[1],b[1]-a[0]])
            D = summary["arms"]["raw"]["sampled_pole_excursion_meV_A"]-summary["arms"]["nominal"]["sampled_pole_excursion_meV_A"]
            result[method] = {"pole_contrast_meV_A":D,"sum_uniform_allowance_meV_A":sum(errors.values()),
                "uniform_bound_negative_margin_meV_A":-D-sum(errors.values()),
                "samplewise_conditional_contrast_interval_meV_A":interval,
                "samplewise_upper_sign_margin_meV_A":-interval[1]}
        summary["comparisons"][prep]=result
    return out,summary


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out",type=Path,required=True,help="A new directory for compact results (no wavefunctions).")
    args = ap.parse_args()
    run.check(not args.out.exists(),"Use a fresh output directory.")
    verify_upstream()
    model,w,u,axes,tau,_ = run.context()
    records,sources = load()
    with threadpool_limits(limits=1):
        out,summary = analyze(records,model,w,u,axes,tau)
    summary.update(inputs=sources,verdict="Feasibility only; floating-point inputs are not enclosures.")
    args.out.mkdir(parents=True)
    np.savez_compressed(args.out/"sampled_64.npz",**out)
    (args.out/"results.json").write_text(json.dumps(run.js(summary),indent=2,allow_nan=False)+"\n")
    print(json.dumps(run.js(summary),indent=2))


if __name__=="__main__":
    main()

"""Independent read-only checks beyond the sealed 128² verifier.

Only the initial and final wavefunctions were saved. Direct spectral
and spatial checks cover those two times, not the five interior snapshots.
"""

import argparse
from pathlib import Path

import numpy as np
from scipy.integrate import cumulative_simpson
from threadpoolctl import threadpool_limits

from two_particle import check_molecular_pair_spectral_robustness as rob
from two_particle import run_molecular_pair_common_preparation_box as box
from two_particle import verify_molecular_pair_common_preparation_box as sealed


def endpoint(h,w,u,tau,axes,k,p,s,z,n,edges):
    kin = rob.run.Hamiltonian(h,u,tau,box.pilot.D,box.pilot.F,k,n,False)
    e,v,ge,res,*_ = rob.spectral_frame(h,rob.PacketBands(h,n),w,u,k,kin,s)
    coeff = np.einsum("bqijr,bqij->br",v.conj(),z)
    group = np.einsum("bqijr,br->bqij",v,coeff)
    other = z-group

    def fft(x):
        return np.fft.ifft2(x.reshape(len(p),n,n,4,4),axes=(1,2),norm="ortho")

    r,seam = rob.run.distances(n,tuple(tau.ravel()),tuple(axes))
    b,q = fft(group),fft(other)
    weight = lambda x: np.einsum("b,bxyij->xyij",p,x)
    prob = np.stack([weight(abs(fft(z))**2),weight(abs(b)**2),weight(abs(q)**2),
                     weight(2*np.real(b.conj()*q))])
    np.testing.assert_allclose(prob[0],prob[1:].sum(axis=0),rtol=0.,atol=2e-15)
    metrics = np.column_stack((prob.sum(axis=(1,2,3,4)),(prob*r*r).sum(axis=(1,2,3,4)),
                              prob[:,seam].sum(axis=(1,2,3))))
    hist = np.stack([np.histogram(r.ravel(),edges,weights=x.ravel())[0] for x in prob])
    return metrics,hist,e,ge,res,abs(coeff)**2


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--extract",type=Path,help="New diagnostic NPZ; never copies wavefunctions.")
    args = ap.parse_args()
    if args.extract and args.extract.exists():
        raise FileExistsError(args.extract)
    rob.verify_upstream()
    sealed.main()
    model,w,u,axes,tau,_ = rob.run.context()
    results = sealed.record(box.OUT/"results.json")
    extract = {"case_source_preparations":np.array(["nominal","raw"]),
               "case_receiving_hoppings":np.array(["raw","nominal"]),
               "trace_columns":np.array(["norm","rms_A","seam","mechanical_energy_eV","scaled_current_eV_A"]),
               "component_order":np.array(["total","group","outside","interference"]),
               "metric_order":np.array(["mass","second_moment_A2","seam"])}
    with threadpool_limits(limits=1):
        for prep,recv in (("nominal","raw"),("raw","nominal")):
            path = box.OUT/f"{recv}_from_{prep}.npz"
            with np.load(path,allow_pickle=False) as z:
                for name in ("s","trace","radial_s","radial_bins_A","radial","component_metrics","lowest",
                             "radial_initial_64","component_metrics_initial_64","k","weights"):
                    extract[f"{prep}_{name}"] = z[name]
                t,j,tr,x = (z[name] for name in ("micro_s","micro_current","trace","x"))
                stride = (len(t)-1)//256
                integral = cumulative_simpson(j,x=t,initial=0.)
                half = cumulative_simpson(j[::2],x=t[::2],initial=0.)
                work_trace = -(tr[:,3]-tr[0,3])/(2*np.linalg.norm(box.pilot.D/axes))
                observed = [rob.run.maxabs(x-work_trace),rob.run.maxabs(tr[:,4]-j[::stride]),
                            rob.run.maxabs(half-integral[::2])]
                expected = [results[prep]["gates"][key] for key in ("work","current_eV_A","current_integration")]
                np.testing.assert_allclose(observed,expected,rtol=0.,atol=5e-16)
                print(prep,"work/current/integration (eV Å):",observed)
                for name,idx in (("initial",0),("final",-1)):
                    m,h,e,g,r,occ = endpoint(model[recv],w,u,tau,axes,z["k"],z["weights"],
                        float(z["radial_s"][idx]),z[name],box.N,z["radial_bins_A"])
                    np.testing.assert_allclose(m,z["component_metrics"][idx],rtol=2e-9,atol=5e-10)
                    np.testing.assert_allclose(h,z["radial"][idx],rtol=0.,atol=3e-11)
                    np.testing.assert_allclose(z["weights"]@occ[:,0],z["lowest"][idx],rtol=0.,atol=3e-11)
                    for tag,data in (("direct_metrics",m),("direct_radial",h),("energy_eV",e),
                                     ("gram_error",g),("residual_eV",r),("rank_prob",occ)):
                        extract[f"{prep}_{name}_{tag}"] = data
                    print(prep,name,"max Gram/residual (eV)",g.max(),r.max(),
                          "direct seam interference",m[-1,-1])
    if args.extract:
        with args.extract.open("xb") as stream:
            np.savez_compressed(stream,**extract)


if __name__=="__main__":
    main()

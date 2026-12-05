"""Fixed-size spatial follow-up for the two retained crossed preparations."""

import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from threadpoolctl import threadpool_limits

from two_particle import run_molecular_pair_common_preparation as pilot
from two_particle.plot_molecular_pair_manuscript import record
from two_particle.run_molecular_pair_short_arc import density


run = pilot.run
OUT = run.BASE/"common_preparation_c_box128"
LOCK = Path(__file__).with_name("molecular_pair_common_preparation_box_registration.sha256")
N = 128
MONITOR = (0,16,32,64,128,192,256)
BINS = np.arange(0.,2049.,4.)


def source(h,w,u,tau,n):
    k,p = run.quad_rule(2)
    band = run.Instantaneous(h,w,u,k,n,pilot.D,tau)
    z = band.initial(band.at(0.))
    _,swap = run.relative(n)
    run.check(run.maxabs(np.linalg.norm(z.reshape(len(k),-1),axis=1)-1)<1e-11
              and run.maxabs(z-z[:,swap].swapaxes(-1,-2))<1e-11,"Source replay state quality.")
    return z,k,p


def spatial(z,p,n,geom):
    r,seam = geom
    real = np.fft.ifft2(z.reshape(len(p),n,n,4,4),axes=(1,2),norm="ortho")
    values = np.einsum("b,bxyij->xyij",p,abs(real)**2)
    return values,(float(values.sum()),float((values*r*r).sum()),float(values[seam].sum()))


def components(z,k,p,w,u,h,tau,axes,n,s,geom,band=None,kin=None):
    if band is None:
        band = run.Instantaneous(h,w,u,k,n,pilot.D,tau)
    if kin is None:
        kin = run.Hamiltonian(h,u,tau,pilot.D,pilot.F,k,n,False)
    cell = z*kin.temporal_phase(s).conj()
    basis = band.at(s)
    coeff = np.einsum("bqijr,bqij->br",basis.conj(),cell)
    group = np.einsum("bqijr,br->bqij",basis,coeff)
    orth = cell-group
    probs, metrics = zip(*(spatial(a,p,n,geom) for a in (cell,group,orth)),strict=True)
    hists = [np.histogram(geom[0].ravel(),BINS,weights=a.ravel())[0] for a in probs]
    total,inside,outside = hists
    hist = np.stack([total,inside,outside,total-inside-outside])
    a = np.asarray(metrics)
    run.check(run.maxabs(hist[:3].sum(axis=1)-a[:,0])<2e-11
              and abs(a[1,0]+a[2,0]-a[0,0])<2e-11,"Spatial projection closure.")
    return hist,np.vstack((a,a[0]-a[1]-a[2])),float(p@abs(coeff[:,0])**2),orth


def travel(h, axes, k, p, orth):
    from scipy.constants import physical_constants
    hbar = physical_constants["reduced Planck constant in eV s"][0]
    kin = run.Hamiltonian(h,0.,np.zeros((4,2)),pilot.D,pilot.F,k,N,True)
    # Field-shifted cell Bloch group velocities (dE/dp_c), no donor commutator:
    # an instantaneous band eigenstate has zero diagonal of that commutator.
    e,v = np.linalg.eigh(kin.one(0.))
    deriv = np.einsum("...ij,...ir,...jr->...r",kin.one(0.,1),v.conj(),v).real
    _,swap = run.relative(N)
    second = v[:,swap]
    coeff = v.conj().swapaxes(-1,-2)@orth@second.conj()
    weights = p[:,None,None,None]*abs(coeff)**2
    t = np.pi*hbar/(8*pilot.F)
    delta = (deriv[..., :,None]-deriv[:,swap,None,:])*axes[1]*t/hbar
    upper = 2*sum(abs(r[1])*np.linalg.norm(m,2) for r,m in h.items())*axes[1]*t/hbar
    max_on_scan = max(float(np.ptp(np.einsum("...ij,...ir,...jr->...r",
            kin.one(s,1), vv.conj(),vv).real)) for s in np.linspace(0,1/8,17)
            for _,vv in (np.linalg.eigh(kin.one(s)),))
    return {"duration_ps":t*1e12,"half_box_c_A":N*axes[1]/2,
            "initial_free_ballistic_tail_rms_c_A":float(np.sqrt(np.sum(weights*delta**2)/weights.sum())),
            "sampled_global_free_velocity_spread_times_duration_A":max_on_scan*axes[1]*t/hbar,
            "kinetic_cell_velocity_uniform_scale_A":upper}


def calculate(engine,model,w,u,tau,axes,prep,receive,previous,quench):
    n=N
    old,k0,p0,*_ = pilot.load(prep,64,2)
    replay,k,p = source(model[prep],w,u,tau,64)
    same = run.maxabs(replay-old)
    run.check(same<1e-11 and np.array_equal(k,k0) and np.array_equal(p,p0),"Archived source replay mismatch.")
    z,k,p = source(model[prep],w,u,tau,n)
    h = model[receive]
    kin = run.Hamiltonian(h,u,tau,pilot.D,pilot.F,k,n,False)
    band = run.Instantaneous(h,w,u,k,n,pilot.D,tau)
    geom = run.distances(n,tuple(tau.ravel()),tuple(axes))
    geom64 = run.distances(64,tuple(tau.ravel()),tuple(axes))
    hist64, metrics64, _, _ = components(old,k,p,w,u,h,tau,axes,64,0.,geom64)
    h0,m0,l0,orth = components(z,k,p,w,u,h,tau,axes,n,0.,geom,band,kin)
    ballistics = travel(h,axes,k,p,orth)
    print(f"{receive} from {prep}: source replay error {same:.3g}; travel {ballistics}",flush=True)
    a = engine.run(h,u,tau,pilot.D,axes,pilot.F,k,p,n,pilot.REF,"peierls",z)
    print(f"{receive} from {prep}: native CF4 {a['seconds']:.1f} s",flush=True)
    norm_factor = np.linalg.norm(pilot.D/axes)
    rows,hists,parts,lowest = [],[h0],[m0],[l0]
    for i,s in enumerate(run.CLOCK):
        state = run.expand(a,i,n)
        _,(mass,r2,seam) = spatial(state,p,n,geom)
        energy = density(state,kin.action(kin.one(s))(state),p)
        j = np.pi/norm_factor*density(state,kin.action(kin.one(s,1),velocity=True)(state),p)
        rows.append((mass,np.sqrt(r2),seam,energy,j))
        if i in MONITOR[1:]:
            hh,mm,ll,_ = components(state,k,p,w,u,h,tau,axes,n,s,geom,band,kin)
            hists.append(hh); parts.append(mm); lowest.append(ll)
    rows,parts = np.asarray(rows),np.asarray(parts)
    key = f"{receive}_from_{prep}"
    np.savez_compressed(OUT/f"{key}.npz",s=run.CLOCK,trace=rows,micro_s=a["s"],micro_current=a["current"],
                        x=a["dense"],k=k,weights=p,initial=z,final=state,radial_s=run.CLOCK[list(MONITOR)],
                        radial_bins_A=BINS,radial=hists,component_metrics=parts,lowest=lowest,
                        radial_initial_64=hist64,component_metrics_initial_64=metrics64)
    with np.load(pilot.OUT/f"{key}_U_64_2_4096_peierls.npz",allow_pickle=False) as old_output:
        dx = run.maxabs(a["dense"]-old_output["x"])
    x = a["dense"]
    gates = {"norm":run.maxabs(rows[:,0]-1),"seam":float(rows[:,2].max()),
             "current_eV_A":run.maxabs(rows[:,4]-a["current"][::pilot.REF//256]),
             "work":run.maxabs(x+(rows[:,3]-rows[0,3])/(2*norm_factor)),
             "current_integration":a["half_error"]}
    terms = previous["cases"][f"{receive}/{prep}"]["U"]["terms"].copy()
    terms.update(box=dx,work=max(terms["work"],gates["work"]),
                 integration=max(terms["integration"],gates["current_integration"]))
    allowance = sum(terms.values())
    native = previous["contrasts"][prep]["U"]
    prior = previous["cases"][f"{receive}/{prep}"]["U"]["allowance"]
    b = native["allowance_eV_A"]-2*prior+2*allowance
    contrast = (float(np.ptp(x))-native["native_excursion_eV_A"])*(1 if prep=="nominal" else -1)
    limit = quench["cases"][f"{prep}/c/0.20"]["budget_limit_eV_A"]
    gate_passed = (np.isfinite(rows).all() and np.isfinite(x).all() and gates["norm"]<1e-9
                   and gates["seam"]<1e-7 and gates["current_eV_A"]<1e-10 and allowance<limit)
    return {"gates":gates,"allowance_terms":terms,"allowance_limit_eV_A":limit,
            "contrast_eV_A":contrast,"contrast_allowance_eV_A":b,
            "cross_resolution_sign_passed":bool(gate_passed and abs(contrast)>b),
            "rms_max_A":float(rows[:,1].max()),"group_weight_at_diagnostics":parts[:,1,0].tolist(),
            "component_seams_at_diagnostics":parts[:,:,2].tolist(),"travel":ballistics,
            "source_replay_error":same,"seconds_native":a["seconds"]}


def main():
    run.verify_manifest(run.ROOT,LOCK)
    run.verify_manifest(pilot.OUT,pilot.OUT/"SHA256SUMS")
    for path in (pilot.free.ARMS["nominal"],pilot.free.ARMS["raw"],pilot.free.OUT):
        run.verify_manifest(path,path/"SHA256SUMS")
    previous = record(pilot.OUT/"results.json")
    q = record(pilot.free.OUT/"results.json")
    pairs = (("nominal","raw"),("raw","nominal"))
    run.check(not previous["both_reversals_resolved"] and all(not previous["contrasts"][p]["U"]["passed"]
              for p,_ in pairs),"Crossed input not eligible.")
    model,w,u,axes,tau,_=run.context()
    OUT.mkdir()
    results={}
    with TemporaryDirectory(dir=run.PREFERRED_TEMP) as d, threadpool_limits(limits=1):
        engine = run.Kernel(Path(d))
        for prep,receive in pairs:
            results[prep]=calculate(engine,model,w,u,tau,axes,prep,receive,previous,q)
            (OUT/"results.json").write_text(json.dumps(run.js(results),indent=2,allow_nan=False)+"\n")
            print(json.dumps({prep:results[prep]},indent=2),flush=True)
    (OUT/"SHA256SUMS").write_text("".join(f"{run.digest(p)}  {p.name}\n" for p in sorted(OUT.iterdir())))


if __name__=="__main__":
    main()

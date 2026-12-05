"""Independently score the production arrays and optionally seal the verdict."""

import argparse
import json
from math import pi

import numpy as np
from scipy.integrate import cumulative_simpson
from threadpoolctl import threadpool_limits

from two_particle.run_molecular_pair_quench_production import (
    ARMS, LEVELS, LOCK, OUT, PILOT_KEY, PROTOCOL, initial_path, matched, raw, run, validation,
)
from two_particle.run_molecular_pair_short_arc import density


def eq(a,b):
    np.testing.assert_allclose(a,b,rtol=2e-12,atol=3e-18)


def err(a,b):
    return float(np.max(np.abs(a-b)))


def load(path, sidecar=False):
    if sidecar:
        matched.verify_checked(path)
    with np.load(path,allow_pickle=False) as z:
        return {k:z[k] for k in z.files}


def static_check(h,tau,axes,d,f,n,order,u,source,steps,v):
    assert v["source_filename"]==source.name and v["source_sha256"]==run.digest(source)
    z=load(source)
    x,k,w=z["initial"],z["k"],z["weights"]
    kk,ww=run.quad_rule(order)
    valid=(np.array_equal(k,kk) and np.array_equal(w,ww) and np.array_equal(z["score_s"],run.CLOCK)
           and x.shape==(len(w),n*n,4,4) and np.isfinite(x).all())
    assert v["grid_passed"]==valid
    if not valid:
        assert not v["passed"]
        return False
    before=z[f"{steps}_peierls_trace"][0,5]
    q,swap=run.relative(n)
    r=np.array(list(h)); t=np.array(list(h.values()))
    proj=(r[:,None,None,:]+tau[None,None,:,:]-tau[None,:,None,:])@d
    p=pi*k[:,None,:]+q[None,:,:]
    a=np.exp(1j*(p@r.T))
    kin=(a@t.reshape(-1,16)).reshape(x.shape)
    vel=(a@(1j*proj*t).reshape(-1,16)).reshape(x.shape)
    left=np.einsum("bqil,bqjl->bqij",x,x.conj(),optimize=True)
    right=np.einsum("bqli,bqlj->bqij",x,x.conj(),optimize=True)
    reduced=lambda op:float(w@np.einsum("bqij,bqji->b",left,op).real+
                            w@np.einsum("bqij,bqji->b",right,op[:,swap]).real)
    direct=run.Hamiltonian(h,0.,tau,d,f,k,n,False)
    en=density(x,direct.action(direct.one(0.))(x),w)
    norm=np.linalg.norm(d/axes)
    j=pi/norm*sum(d[i]*density(x,direct.action(direct.one(0.,i),velocity=True)(x),w) for i in range(2))
    p0=np.diagonal(x,axis1=-2,axis2=-1).sum(axis=1)/n
    gap=u*float(w@np.sum(abs(p0)**2,axis=1))
    for k_,a_,b_ in (("post_quench_energy_eV",en,v["post_quench_energy_eV"]),
                     ("interacting_energy_eV",before,v["interacting_energy_eV"]),
                     ("removed_contact_energy_eV",gap,v["removed_contact_energy_eV"]),
                     ("scaled_initial_current_eV_A",j,v["scaled_initial_current_eV_A"])):
        np.testing.assert_allclose(a_,b_,rtol=2e-13,atol=2e-16,err_msg=k_)
    errs=(err(x,x[:,swap].swapaxes(-1,-2)),err(left,right[:,swap]),
          err(np.linalg.norm(x.reshape(len(w),-1),axis=1),1),abs(en-reduced(kin)),
          abs(j-pi/(2*norm)*reduced(vel)),abs(before-en-gap),
          *(err(np.trace(rho,axis1=-2,axis2=-1).sum(axis=1),1) for rho in (left,right)),
          *(err(rho,rho.conj().swapaxes(-1,-2)) for rho in (left,right)),
          *(-float(np.linalg.eigvalsh(rho).min()) for rho in (left,right)))
    passed=max(errs)<1e-11
    assert v["passed"]==passed
    return passed


def level(a,steps,norm,static,saved):
    s=a["s"]; j=a["reduced_micro_current"]
    assert np.array_equal(s,np.linspace(0,1/8,steps+1))
    assert np.array_equal(run.CLOCK,a["score_s"]) and j.shape==s.shape
    full=cumulative_simpson(j,x=s,initial=0.)
    half=cumulative_simpson(j[::2],x=s[::2],initial=0.)
    x=full[::steps//256]
    e=a["reduced_kinetic_energy"]
    ex=(e[0]-e)/(2*norm)
    eq(x,a["reduced_D_eV_A"]); eq(ex,a["reduced_energy_D_eV_A"])
    vals={"half":err(full[::2],half),"energy":err(x,ex),
          "literal_current":err(j[::steps//256],a["reduced_scored_current"]),
          "trace_drift":err(a["reduced_trace_per_fiber"],1),"origin_energy":abs(e[0]-static["post_quench_energy_eV"]),
          "peak_to_peak_eV_A":float(np.ptp(x))}
    for k,v in vals.items():
        eq(v,saved[k])
    ok=vals["trace_drift"]<1e-9 and vals["literal_current"]<1e-10 and vals["origin_energy"]<1e-11
    assert ok==saved["passed"]
    return x,vals["half"],vals["energy"],ok


def sign(x,b):
    return "unresolved" if abs(x)<=b else ("positive" if x>0 else "negative")


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--field-meV",type=float,choices=(.20,.10))
    cli.add_argument("--seal",action="store_true")
    args=cli.parse_args()
    assert not (args.seal and args.field_meV is not None)
    run.verify_manifest(run.ROOT,LOCK)
    if (OUT/"SHA256SUMS").is_file():
        run.verify_manifest(OUT,OUT/"SHA256SUMS")
    for d in (*ARMS.values(),validation.OUT,run.PACKET):
        run.verify_manifest(d,d/"SHA256SUMS")
    with threadpool_limits(limits=1):
        review(args)


def review(args):
    r=json.loads((OUT/"results.json").read_text())
    asserts=(r["registry_sha256"]==run.digest(LOCK),r["protocol_sha256"]==run.digest(PROTOCOL),
             r["kernels_sha256"]==run.digest(validation.SOURCE))
    assert all(asserts)
    b={a:json.loads((p/"results.json").read_text()) for a,p in ARMS.items()}
    p=json.loads((run.PACKET/"results.json").read_text())
    h,_,u,axes,tau,_=run.context()
    cases=r["cases"]; contrasts=r["contrasts"]
    accepted={}; budget={}; reference={}; signs={}
    fields=(args.field_meV,) if args.field_meV is not None else (.20,.10)
    for f0 in fields:
        f=next(x for x in run.SETTINGS if x*1e3==f0)
        fld=f"{f0:.2f}"
        for label,d in run.DIRECTIONS.items():
            norm=np.linalg.norm(d/axes)
            limit=.05*abs(p["raw_contrasts"][label]["signed_eV_A"])
            for a in ARMS:
                tag=f"{a}/{label}/{fld}"; stem=tag.replace("/","_")
                q=cases[tag]
                eq(q["budget_limit_eV_A"],limit)
                isteps=b[a]["cases"][f"{label}/{fld}"]["steps"]
                static=[static_check(h[a],tau,axes,d,f,n,o,u,initial_path(a,label,f,n,o),isteps,q["preparations"][f"{n}_{o}"])
                        for n,o in dict.fromkeys(LEVELS.values())]
                if not all(static):
                    assert not q["passed"] and q["failure"]=="Archived preparation gate."
                    accepted[tag]=False
                    continue
                dop=load(OUT/f"{stem}_dop853.npz",True)
                if "solver_failure" in q["dop853"]:
                    assert not q["passed"] and not q["dop853"]["passed"]
                    accepted[tag]=False
                    continue
                nodes=np.array([(0,0),(16,8),(48,56)])
                np.testing.assert_array_equal(dop["relative_grid_indices"],nodes)
                np.testing.assert_array_equal(dop["score_s"],run.CLOCK)
                k=load(initial_path(a,label,f,64,2))["k"]
                qv=2*pi*nodes/64
                eq(dop["momentum_rad"],pi*k[:,None,:]+qv)
                de=np.linalg.norm(dop["one_leg_temporal"]-dop["dop853_temporal"],axis=(-2,-1))
                eq(de,dop["error"]); eq(de.max(),q["dop853"]["state_norm_error"])
                sp=bool(np.isfinite(de).all() and de.max()<1e-7)
                assert sp==q["dop853"]["passed"]
                if not sp:
                    assert not q["passed"] and q["failure"]=="One-electron DOP853 gate."
                    accepted[tag]=False
                    continue
                pilot=tag==PILOT_KEY
                assert q["pilot_reused"]==pilot
                t={}; ref_data=None
                for s,(n,o) in LEVELS.items():
                    file=(validation.OUT/f"{s}.npz") if pilot else (OUT/f"{stem}_{s}.npz")
                    ar=load(file,not pilot)
                    steps=run.SETTINGS[f][0 if s=="coarse" else 1]
                    t[s]=level(ar,steps,norm,q["preparations"][f"{n}_{o}"],q["level_scores"][s])
                    if s=="reference" and pilot:
                        ref_data=ar
                x=t["reference"][0]
                half=max(t[s][1] for s in ("reference","box32","quad3"))
                energy=max(t[s][2] for s in ("reference","box32","quad3"))
                if pilot:
                    archive=json.loads((validation.OUT/"results.json").read_text())
                    assert archive["passed"]
                    z=cumulative_simpson(ref_data["direct_micro_current"],x=ref_data["s"],initial=0.)
                    zhalf=cumulative_simpson(ref_data["direct_micro_current"][::2],x=ref_data["s"][::2],initial=0.)
                    half=max(half,err(z[::2],zhalf))
                    zd=z[::run.SETTINGS[f][1]//256]
                    energy=max(energy,err(zd,ref_data["direct_energy_D_eV_A"]))
                    correction={"direct_reduced_measured":err(zd,x)}
                else:
                    correction={"implementation_reserve":1e-9}
                terms={"time":err(x,t["coarse"][0]),"grid":err(x,t["box32"][0]),
                       "packet":err(t["box32"][0],t["quad3"][0]),"current_integration":half,
                       "energy_identity":energy}|correction
                assert terms.keys()==q["budget_terms_eV_A"].keys()
                for key,val in terms.items():
                    eq(val,q["budget_terms_eV_A"][key])
                budget[tag]=sum(terms.values())
                eq(budget[tag],q["allowance_eV_A"])
                accepted[tag]=all(v[3] for v in t.values()) and budget[tag]<limit
                assert accepted[tag]==q["passed"]
                reference[tag]=x
                print(tag,"pass",accepted[tag],"budget/limit (eV Å)",budget[tag],limit,
                      "DOP853 error",de.max(),"F A^0 (meV Å)",1e3*np.ptp(x))
            for a in ("raw","matched"):
                k=f"{a}/{label}/{fld}"; nom=f"nominal/{label}/{fld}"
                c=contrasts[k]
                if not (accepted[k] and accepted[nom]):
                    assert not c["qualified"] and c["blocked_cases"]==[x for x in (nom,k) if not accepted[x]]
                    signs[k]="unqualified"
                    print(k,"comparison unqualified"); continue
                assert c["qualified"]
                z=load(OUT/f"comparison_{a}_{label}_{fld}.npz",True)
                eq(z["score_s"],run.CLOCK)
                v={}
                for name,tag in ((a,k),("nominal",nom)):
                    idx=b[name]["cases"][f"{label}/{fld}"]
                    ui=load(initial_path(name,label,f,64,2))[f"{idx['steps']}_peierls_dense"]
                    eq(z[name+"_interacting_eV_A"],ui)
                    eq(z[name+"_quenched_eV_A"],reference[tag])
                    v[name] = (ui,idx["allowance_eV_A"],reference[tag],budget[tag])
                dis= []
                for kind,index in (("interacting",0),("quenched",2)):
                    aa,bb=v[a][index],v["nominal"][index]
                    eq(z[f"{kind}_contrast_trace_eV_A"],aa-bb)
                    contrast=np.ptp(aa)-np.ptp(bb)
                    allowance=2*(v[a][index+1]+v["nominal"][index+1])
                    eq(contrast,c[kind]["contrast_eV_A"])
                    eq(allowance,c[kind]["allowance_eV_A"])
                    assert sign(contrast,allowance)==c[kind]["sign"]
                    dis.append((contrast,allowance))
                effect=dis[0][0]-dis[1][0]; bound=dis[0][1]+dis[1][1]
                eq(c["interaction_diagnostic_eV_A"],effect)
                eq(c["interaction_allowance_eV_A"],bound)
                signs[k]=sign(effect,bound)
                assert signs[k]==c["interaction_sign"]
                print(k,"ΔU, Δ0, I, I allowance (meV Å):",*[1e3*x for x in (dis[0][0],dis[1][0],effect,bound)],signs[k])
    print("Verified",sum(accepted.values()),"passing cases out of",len(accepted))
    if args.field_meV is None:
        assert r["complete"] and set(cases)==set(accepted) and set(contrasts)==set(signs)
        assert len(accepted)==18 and len(signs)==12
    if args.seal:
        sums=OUT/"SHA256SUMS"
        assert not sums.exists()
        files=sorted(OUT.glob("*.npz"))
        for path in files:
            matched.verify_checked(path)
        expected={path.name for path in files}|{path.name+".sha256" for path in files}|{"results.json"}
        assert {x.name for x in OUT.iterdir()}==expected
        raw.write_json(OUT/"verification.json",{"verified_results_sha256":run.digest(OUT/"results.json"),
                       "registry_sha256":run.digest(LOCK),"passed_cases":accepted,"comparison_signs":signs})
        sums.write_text("".join(f"{run.digest(p)}  {p.name}\n" for p in sorted(OUT.iterdir()) if p!=sums))
        run.verify_manifest(OUT,sums)
        print("Production verdict sealed.")


if __name__=="__main__":
    main()

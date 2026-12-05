"""Read-only rescore of the sealed one-case finite-time validation."""

import json
from math import pi

import numpy as np
from scipy.integrate import cumulative_simpson

from two_particle.run_molecular_pair_quench_validation import (
    D, FIELD, INITIAL, N, OUT, PREP, PREPARATION, PROTOCOL, SOURCE, run,
)


def ok(a,b):
    np.testing.assert_allclose(a,b,rtol=2e-12,atol=2e-18)


def sup(a):
    return float(np.max(np.abs(a)))


def read(name):
    with np.load(OUT/f"{name}.npz",allow_pickle=False) as z:
        return {key:z[key] for key in z.files}


def displacement(a, key, norm):
    s = a["s"]
    mesh = len(s)-1
    current = a[f"{key}_micro_current"]
    assert np.array_equal(s,np.linspace(0,1/8,mesh+1))
    assert np.array_equal(a["score_s"],run.CLOCK)
    assert np.isfinite(current).all()
    i = cumulative_simpson(current,x=s,initial=0.)
    dense = i[::mesh//256]
    energy = a[f"{key}_kinetic_energy"]
    check = (energy[0]-energy)/(2*norm)
    ok(dense,a[f"{key}_D_eV_A"])
    ok(check,a[f"{key}_energy_D_eV_A"])
    assert check[0]==0.
    half = cumulative_simpson(current[::2],x=s[::2],initial=0.)
    return dense, sup(i[::2]-half), sup(check-dense)


def main():
    run.verify_manifest(run.ROOT,PREPARATION)
    run.verify_manifest(PREP,PREP/"SHA256SUMS")
    run.verify_manifest(run.OUT,run.OUT/"SHA256SUMS")
    run.verify_manifest(OUT,OUT/"SHA256SUMS")
    found = {row.split("  ",1)[1] for row in (OUT/"SHA256SUMS").read_text().splitlines()}
    assert {f.name for f in OUT.iterdir()}==found|{"SHA256SUMS"}
    r=json.loads((OUT/"results.json").read_text())
    for key,path in (("protocol_sha256",PROTOCOL),("preparation_sha256",PREPARATION),
                     ("initial_archive_sha256",INITIAL),("one_leg_source_sha256",SOURCE),
                     ("direct_source_sha256",run.SOURCE),
                     ("runner_sha256",SOURCE.with_name("run_molecular_pair_quench_validation.py"))):
        assert r[key]==run.digest(path)
    assert r["quench_U_eV"]==0 and r["case"]=="nominal/diagonal/0.20"
    _,_,u,axes,tau,_=run.context()
    norm=np.linalg.norm(D/axes)
    src=json.loads((PREP/"results.json").read_text())
    a,dp=read("reference"),read("dop853_q0")
    zr,jr,er=displacement(a,"reduced",norm)
    zd,jd,ed=displacement(a,"direct",norm)
    ok(a["reduced_kinetic_energy"][0],src["kinetic_energy_eV"])
    ok(a["direct_kinetic_energy"][0],src["kinetic_energy_eV"])
    # The archived interacting mechanical energy differs by U times contact
    # weight. It must not be the energy used in either quench trace.
    with np.load(INITIAL,allow_pickle=False) as old:
        z=old["initial"]
        co=np.diagonal(z,axis1=-2,axis2=-1).sum(axis=1)/N
        contact=old["weights"]@np.sum(abs(co)**2,axis=-1)
        jump=u*contact
        old_e=old["4096_peierls_trace"][0,5]
    ok(old_e-src["kinetic_energy_eV"],jump)
    phase=np.exp(1j*pi/8*(tau@D))
    gauge=phase[:,None]*phase.conj()
    ds=[np.linalg.norm((gauge*a[f"reduced_final_density_{leg}_scalar"]-
                        a[f"direct_final_density_{leg}_temporal"]).ravel())**2
        for leg in ("plus","minus")]
    ok(np.sqrt(sum(ds)),a["density_frobenius_error"][-1])
    dop=np.linalg.norm(dp["one_leg_temporal"]-dp["dop853_temporal"],axis=(-2,-1))
    ok(dop,dp["state_norm_error"])
    density=sup(a["density_frobenius_error"])
    current=sup(a["reduced_scored_current"]-a["direct_scored_current"])
    difference=sup(zr-zd)
    for k,x in (("density_frobenius_error",density),("current_agreement_eV_A",current),
                ("displacement_agreement_eV_A",difference),("energy_error_eV_A",er),
                ("direct_energy_error_eV_A",ed),("half_current_error_eV_A",jr),
                ("direct_half_current_error_eV_A",jd)):
        ok(r["reference"][k],x)
    ok(sup(dop),r["q0_dop853_state_norm"])
    checks={"density":density<1e-8,"current":current<1e-8,"displacement":difference<1e-9,"dop853_q0":sup(dop)<1e-7}
    assert checks==r["method_gates"]
    if all(checks.values()):
        c,_,_=displacement(read("coarse"),"reduced",norm)
        b,jb,eb=displacement(read("box32"),"reduced",norm)
        q,jq,eq=displacement(read("quad3"),"reduced",norm)
        terms=dict(time=sup(zr-c),box=sup(zr-b),packet=sup(b-q),
                   current_integration=max(jd,jr,jb,jq),energy_identity=max(ed,er,eb,eq),
                   implementation=difference)
        for k,x in terms.items():
            ok(x,r["budget_terms_eV_A"][k])
        budget=sum(terms.values())
        packet=json.loads((run.PACKET/"results.json").read_text())
        allowance=.05*abs(packet["raw_contrasts"]["diagonal"]["signed_eV_A"])
        ok(allowance,r["budget_limit_eV_A"])
        ok(budget,r["budget_eV_A"])
        assert r["passed"]==(budget<allowance)
        print("Budget (eV Å):",budget,"limit:",allowance,"terms:",terms)
    else:
        assert not r["passed"] and not ({"coarse.npz","box32.npz","quad3.npz"}&found)
    print("Checks:",checks,"post-quench energy (eV):",src["kinetic_energy_eV"],"removed contact energy (eV):",jump)
    print("Density, current, displacement, DOP853 errors:", density,current,difference,sup(dop))
    print("Peak nonzero scaled current (eV Å):",sup(a["reduced_scored_current"]))
    print("Verified one-case verdict:",r["passed"])


if __name__ == "__main__":
    main()

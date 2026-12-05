"""Static first gate for the one-case same-state interaction quench."""

import json
from math import pi

import numpy as np
from threadpoolctl import threadpool_limits

from two_particle import run_molecular_pair_nominal_qualification as run
from two_particle.run_molecular_pair_raw_reversal import NOMINAL, save_arrays, write_json
from two_particle.run_molecular_pair_short_arc import density


OUT = run.BASE/"quench_validation"/"preparation"
PROTOCOL = run.ROOT/"MOLECULAR_PAIR_INTERACTION_QUENCH_PROTOCOL.md"
MATCHED = run.ROOT/"two_particle"/"molecular_pair_matched_reversal.sha256"
FIELD = .0002
N = 64
D = run.DIRECTIONS["diagonal"]
TOL = 1e-11
INITIAL = run.OUT/"nominal_diagonal_0.20_n64.npz"


def blocks(state):
    """Both one-electron density blocks, in their respective momenta."""
    x = state.swapaxes(-1,-2)
    return state@x.conj(), x@state.conj()


def contraction(rho, op, weights):
    y = weights@np.einsum("bqij,bqji->b",rho,op,optimize=True)
    run.check(abs(y.imag)<TOL,"Reduced contraction is not real.")
    return float(y.real)


def main():
    run.check(not OUT.exists(),"Use a fresh quench-preparation archive.")
    for m in (MATCHED,NOMINAL):
        run.verify_manifest(run.ROOT,m)
    run.verify_manifest(run.OUT,run.OUT/"SHA256SUMS")
    h,_,_,axes,tau,_ = run.context()
    h = h["nominal"]
    q,swap = run.relative(N)
    with np.load(INITIAL, allow_pickle=False) as src:
        state,k,weights = (src[name] for name in ("initial","k","weights"))
    ck,cw = run.quad_rule(2)
    run.check(np.array_equal(ck,k) and np.array_equal(cw,weights) and
              state.shape==(len(k),N*N,4,4),"Wrong archived packet.")
    momenta = [pi*k[:,None,:]+sign*q[None,:,:] for sign in (1,-1)]
    r = np.array(list(h))
    t = np.array(list(h.values()))
    bonds = (r[:,None,None,:] + tau[None,None,:,:] - tau[None,:,None,:])@D
    norm = np.linalg.norm(D/axes)
    with threadpool_limits(limits=1):
        rp,rm = blocks(state)
        reduced_energies,current = [],[]
        for p,rho in zip(momenta,(rp,rm),strict=True):
            phases = np.exp(1j*(p@r.T))
            kinetic = (phases@t.reshape(-1,16)).reshape(rho.shape)
            flow = (phases@(1j*bonds*t).reshape(-1,16)).reshape(rho.shape)
            reduced_energies.append(contraction(rho,kinetic,weights))
            current.append(contraction(rho,flow,weights))
        kin = run.Hamiltonian(h,0.,tau,D,FIELD,k,N,False)
        ed = density(state,kin.action(kin.one(0.))(state),weights)
        jd = pi/norm*sum(D[i]*density(state,kin.action(kin.one(0.,i),velocity=True)(state),weights) for i in range(2))
        rho = (rp,rm)
        scores = {
            "trace_error":max(run.maxabs(np.trace(x,axis1=-2,axis2=-1).sum(axis=1)-1) for x in rho),
            "hermiticity_error":max(run.maxabs(x-x.swapaxes(-1,-2).conj()) for x in rho),
            "max_negative_eigenvalue_magnitude":max(0.,-min(float(np.linalg.eigvalsh(x).min()) for x in rho)),
            "exchange_error":max(run.maxabs(state-state[:,swap].swapaxes(-1,-2)),run.maxabs(rp-rm[:,swap])),
            "energy_error_eV":abs(sum(reduced_energies)-ed),
            "current_error_eV_A":abs(pi/(2*norm)*sum(current)-jd),
        }
    result = {"validation_case":"nominal/diagonal/0.20","protocol_sha256":run.digest(PROTOCOL),
              "matched_manifest_sha256":run.digest(MATCHED),"source_state_sha256":run.digest(INITIAL),
              "scores":scores,"kinetic_energy_eV":ed,"scaled_initial_current_eV_A":jd,
              "passed":all(x<TOL for x in scores.values()),"propagated":False}
    OUT.mkdir(parents=True)
    save_arrays(OUT/"reduced_initial.npz",{"k":k,"weights":weights,"p_plus":momenta[0],"p_minus":momenta[1],
                                         "rho_plus":rp,"rho_minus":rm})
    write_json(OUT/"results.json",result)
    (OUT/"SHA256SUMS").write_text("".join(f"{run.digest(p)}  {p.name}\n" for p in sorted(OUT.iterdir())))
    print(json.dumps(run.js(result),indent=2),flush=True)
    run.check(result["passed"],"Failed static reduction gate; do not propagate.")


if __name__ == "__main__":
    main()

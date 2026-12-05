"""Check a grouped analytical leakage bound and estimate a sharper coupling.

No trajectory is propagated. The sampled coupling uses floating-point
static projectors and is deliberately not treated as a validated input.
"""

import argparse
import json
from decimal import Decimal
from fractions import Fraction as Q
from pathlib import Path

import numpy as np
from threadpoolctl import threadpool_limits

from two_particle import certify_molecular_pair_static_pilot as iv
from two_particle import check_molecular_pair_spectral_robustness as rob


SAMPLES = np.linspace(0,.125,5)


def leakage_bound(m1,m2,g,d):
    """Rational upper bound, provided d covers sup ||(1-P) H' P||."""
    return (Q(".0002")/iv.PI[0]*(2*d/g**2+Q(1,8)*(m2/g**2+(6*m1*d+d*d)/g**3)))**2


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,required=True)
    args = p.parse_args()
    if args.out.exists():
        raise FileExistsError(args.out)
    rob.run.verify_manifest(rob.run.ROOT,iv.LOCK)
    rob.verify_upstream()
    h,u,b = iv.exact_model()
    tau_c = [Q(p[1]) for p in json.loads(iv.MODEL.read_text(),parse_float=Decimal)["tau_fractional_ac"]]
    model,w,_,_,tau,_ = rob.run.context()
    k,_ = rob.run.quad_rule(2)
    result = {"scope":"No propagation. Only crude bound uses exact arithmetic; sampled improvements are conditional.",
              "sample_s":SAMPLES.tolist(),"arms":{}}
    with threadpool_limits(limits=1):
        for arm in rob.ARMS:
            def moment(n):
                return max(sum(abs(Q(r["h_eV"][arm]))*abs(r["R"][1]+tau_c[r["j"]]-tau_c[i])**n
                               for r in h if r["i"]==i) for i in range(4))
            g = u-2*b[arm]
            m1,m2 = (2*iv.PI[1]**n*moment(n) for n in (1,2))
            crude = leakage_bound(m1,m2,g,m1)
            padding = (m2+2*m1**2/g)/64
            h0 = model[arm]
            bands = rob.PacketBands(h0,rob.N)
            kin = rob.run.Hamiltonian(h0,float(u),tau,rob.pilot.D,rob.pilot.F,k,rob.N,False)
            rows = []
            for s in SAMPLES:
                _,v,*_ = rob.spectral_frame(h0,bands,w,float(u),k,kin,float(s))
                shaped = v.reshape(len(k),-1,4)
                # Hamiltonian.action(...,velocity=True) takes the mean of the
                # two legs. H' is minus pi times their sum.
                apply = kin.action(kin.one(s,1),velocity=True)
                y = -2*np.pi*np.stack([apply(v[...,j]) for j in range(4)],axis=-1).reshape(shaped.shape)
                outside = y-shaped@(shaped.conj().swapaxes(-1,-2)@y)
                rows.append(np.linalg.norm(outside,axis=(1,2)).tolist())
            sampled = Q(float(np.max(rows)))
            d = sampled+padding
            result["arms"][arm] = {"group_gap_lower_eV":str(g),
                "first_derivative_upper_eV":float(iv.I.rat(m1).u),"second_derivative_upper_eV":float(iv.I.rat(m2).u),
                "crude_group_leakage_upper":float(iv.I.rat(crude).u),
                "estimated_frobenius_coupling_per_sample_node_eV":rows,
                "coupling_half_cell_padding_eV":float(iv.I.rat(padding).u),
                "padded_coupling_not_validated_eV":float(iv.I.rat(d).u),
                "leakage_if_coupling_enclosed_at_that_value":float(iv.I.rat(leakage_bound(m1,m2,g,d)).u),
                "leakage_if_coupling_certified_at_1_38_eV":float(iv.I.rat(leakage_bound(m1,m2,g,Q("1.38"))).u)}
    with args.out.open("x") as f:
        json.dump(result,f,indent=2,allow_nan=False)
        f.write("\n")
    print(json.dumps(result,indent=2))


if __name__=="__main__":
    main()

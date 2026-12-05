"""Read-only exact re-reduction of the static extension records.

This checks grids, the registered pilot comparison, interval reductions,
and analytical constants. It does not recompute the interval inertias.
"""

from decimal import Decimal
from fractions import Fraction as Q
import json
from pathlib import Path

import numpy as np

from two_particle import certify_molecular_pair_static_extension as ext


ROOT = ext.ROOT
REPORTS = ROOT/"reports/molecular_pair_spectral_robustness"


def check_coupling():
    a = json.loads((REPORTS/"group_leakage_enclosure.json").read_text())
    hops,u,b = ext.iv.exact_model()
    model = json.loads(ext.iv.MODEL.read_text(),parse_float=Decimal)
    tau = [Q(p[1]) for p in model["tau_fractional_ac"]]
    for arm,rec in a["arms"].items():
        assert rec["samples"].keys()=={f"{j}/{k}" for j in ext.COUPLE for k in range(4)}
        assert all(r["gram_row_defect_upper"]<1e-6 and r["group_projector_error_upper"]<1e-8
                   for r in rec["samples"].values())
        M = []
        for d in (1,2):
            totals = [Q(0)]*4
            for h in hops:
                i,k = h["i"],h["j"]
                totals[i] += abs(Q(h["h_eV"][arm]))*abs(h["R"][1]+tau[k]-tau[i])**d
            M.append(2*ext.iv.PI[1]**d*max(totals))
        m1,m2 = M
        g = u-2*b[arm]
        d = Q(max(r["coupling_upper_eV"] for r in rec["samples"].values()))+(m2+2*m1**2/g)/64
        p = ext.ad.leakage_bound(m1,m2,g,d)
        assert d<=Q(rec["D_upper_eV"])<=Q("1.38")
        assert p<=Q(rec["native_below_group_leakage_upper"])<Q("1e-7")
        assert rec["passes_both_unchanged_targets"]
        print(arm,"coupling upper, leakage upper",rec["D_upper_eV"],rec["native_below_group_leakage_upper"])


def check_poles():
    data = json.loads((REPORTS/"full_pole_enclosures.json").read_text())
    pilot = json.loads(ext.PILOT.read_text())
    frames = data["frames"]
    assert frames.keys()=={f"{a}/{j}/{k}" for a in ext.rob.ARMS for j in ext.SCORE for k in range(4)}
    for name,rec in pilot["frames"].items():
        assert frames[name]["test_energies_eV"]==rec["test_energies_eV"]
    assert all([r["count"] for r in f["levels_above_tests"]]==[4,3,3]
               and min(r["inertia_margin"] for r in f["levels_above_tests"])>0 for f in frames.values())
    axes = json.loads(ext.iv.MODEL.read_text(),parse_float=Decimal)["axes_A"]
    factor = 500*Q(axes["c"])
    pp = {}
    with np.load(ext.iv.EXTRACT,allow_pickle=False) as centers:
        for arm in ext.rob.ARMS:
            averages = []
            for j in ext.SCORE:
                lo,hi = [],[]
                for k in range(4):
                    a,b,c = map(Q,frames[f"{arm}/{j}/{k}"]["test_energies_eV"])
                    e = Q(float(centers[arm+"_pole_eV"][j,k,0]))
                    assert a<=e-Q("2e-8") and b>=e+Q("2e-8")
                    assert b-a<Q("4.000001e-8") and c-b>Q(".01999997")
                    lo.append(a); hi.append(b)
                averages.append((sum(lo)/4,sum(hi)/4))
            l,h = zip(*averages,strict=True)
            lo = factor*max(0,max(l)-min(h))
            hi = factor*(max(h)-min(l))
            pp[arm] = lo,hi
            rec = data["arms"][arm]
            a,b = rec["sampled_pole_excursion_bounds_meV_A"]
            assert Q(a)<=lo<=hi<=Q(b)
    low,high = pp["raw"][0]-pp["nominal"][1],pp["raw"][1]-pp["nominal"][0]
    a,b = data["pole_contrast_bounds_meV_A"]
    assert Q(a)<=low<=high<=Q(b)<=Q("-2.08") and data["passes_unchanged_pole_target"]
    print(len(frames),"pole frames, contrast interval",a,b)


def main():
    ext.rob.run.verify_manifest(ROOT,ext.LOCK)
    check_coupling()
    check_poles()


if __name__=="__main__":
    main()

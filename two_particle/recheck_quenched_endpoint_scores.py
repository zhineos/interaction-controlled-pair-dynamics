"""Numerics-free rational replay of the report produced after semantic replay."""

import argparse
from fractions import Fraction as Q
import json
from pathlib import Path
import sys


ARMS = ("nominal","raw")


def recheck(d):
    """Rebuild the packet intervals and excursions from the underlying scores."""
    m = d["scores_per_source_arm"]
    if m < 2 or d["scope"] == "registered-physical" and m != 257:
        raise ValueError("Invalid report score grid.")
    inputs = d["fiber_score_inputs"]
    raw = set(inputs)
    if raw != {f"{a}/{b}/{k}/{j}" for a in ARMS for b in ARMS for k in range(4) for j in range(m)}:
        raise ValueError("Missing or unexpected fiber score.")
    launch, norms = d["launch_phase_radii"], d["receiving_row_norm_eV"]
    if set(launch) != {f"{b}/{k}" for b in ARMS for k in range(4)} or set(norms) != set(ARMS):
        raise ValueError("Incomplete launch or kinetic data.")
    packet, ranges, allowances = {}, {}, {}
    c = Q(d["c_length_A"])
    if c<=0:
        raise ValueError("Invalid length.")
    for a in ARMS:
        B = Q(norms[a])
        for b in ARMS:
            p = []
            for j in range(m):
                lo = hi = Q(0)
                for k in range(4):
                    key = f"{a}/{b}/{k}/{j}"
                    launch_allowance = 4*B*Q(launch[f"{b}/{k}"])
                    err = Q(inputs[key]["shared_propagator_error"])
                    e = (1+err)**2-1
                    propagation_allowance = 2*B*((1+e)**2-1)
                    L,U = map(Q,inputs[key]["contraction_eV"])
                    if min(B,Q(launch[f"{b}/{k}"]))<0 or not 0<=err<=Q("2e-7") or L>U:
                        raise ValueError("Unqualified fiber score.")
                    rad = launch_allowance+propagation_allowance
                    lo += L-rad
                    hi += U+rad
                    allowances[key] = {"preparation_eV":str(launch_allowance),
                                       "propagation_eV":str(propagation_allowance),
                                       "contraction_width_eV":str(U-L)}
                p.append((lo/4,hi/4))
                if (hi-lo)/4 > Q("6e-6"):
                    raise ValueError("Unqualified packet interval.")
            label = f"{a}/{b}"
            packet[label] = [list(map(str,row)) for row in p]
            # Enumerating min/max endpoints is independent of the order of samples.
            low,high = zip(*p,strict=True)
            ranges[label] = (max(0,max(low)-min(high))*500*c,(max(high)-min(low))*500*c)
    contrast = {b:(ranges[f"raw/{b}"][0]-ranges[f"nominal/{b}"][1],
                   ranges[f"raw/{b}"][1]-ranges[f"nominal/{b}"][0]) for b in ARMS}
    checks = {"packet_energy_intervals_eV":packet,"fiber_allowances":allowances,
              "excursion_meV_A":{key:list(map(str,pair)) for key,pair in ranges.items()},
              "contrast_meV_A":{key:list(map(str,pair)) for key,pair in contrast.items()},
              "status":"certified-positive-quenched-contrasts" if all(l>0 for l,_ in contrast.values())
                       else "inconclusive"}
    if any(d[k]!=v for k,v in checks.items()):
        raise ValueError("Exact rational re-reduction differs from the semantic replay report.")
    return checks["status"]


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("report",type=Path)
    a = p.parse_args()
    sys.set_int_max_str_digits(65536)
    print("Rational re-reduction reproduced:",recheck(json.loads(a.report.read_text())))

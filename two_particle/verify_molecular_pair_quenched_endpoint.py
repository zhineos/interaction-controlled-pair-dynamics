"""Exact-rational reduction of validated U=0 contraction records.

The future run must independently replay the one-leg generators, state
defects, jumps, launch data and contractions before calling this reducer.
This file is not an execution registration or a numerical solver.
"""

from fractions import Fraction as Q


ARMS = ("nominal","raw")
PROP_CAP = Q("2e-7")
ENERGY_WIDTH = Q("6e-6")


def energy_radius(row_norm, launch, plus, minus):
    """Retain the registered radius, which dominates the one-leg observable error."""
    if min(row_norm,launch,plus,minus)<0:
        raise ValueError("Negative error allowance.")
    e = plus+minus+plus*minus
    # Each marginal has summed trace one, so the propagation part only
    # needs B sum_leg e_leg (2+e_leg). Since e>=e_leg the sealed radius
    # 2B e(2+e) bounds it without requiring numerical A to be unitary.
    return 4*row_norm*launch,2*row_norm*e*(2+e)


def excursion(energy, scale):
    l,u = zip(*energy,strict=True)
    return scale*max(0,max(l)-min(u)),scale*(max(u)-min(l))


def packet_reduction(rows, launch, row_norm, length=Q("8.4161"), samples=257):
    # launch is verified source/fiber data, and row_norm is the verified
    # receiving-arm kinetic bound from the fixed model.
    keys = {(a,b,k,j) for a in ARMS for b in ARMS for k in range(4) for j in range(samples)}
    if set(rows)!=keys or set(launch)!={(b,k) for b in ARMS for k in range(4)} or set(row_norm)!=set(ARMS):
        raise ValueError("Missing or unexpected fiber/score records.")
    intervals,errors = {},{}
    for key,row in rows.items():
        a,b,k,_ = key
        lo,hi = map(Q,row["contraction_eV"])
        # One plus-leg table covers both physical legs by permutation.
        leg = Q(row["shared_propagator_error"])
        if not lo<=hi or not 0<=leg<=PROP_CAP:
            raise ValueError(f"Contraction or one-leg guard failed: {key}")
        launch_allow,prop_allow = energy_radius(Q(row_norm[a]),Q(launch[b,k]),leg,leg)
        radius = launch_allow+prop_allow
        intervals[key] = (lo-radius,hi+radius)
        errors[key] = {"preparation_eV":launch_allow,"propagation_eV":prop_allow,
                       "contraction_width_eV":hi-lo}
    packet,e_range = {},{}
    for receiver in ARMS:
        for source in ARMS:
            trace = [tuple(sum(intervals[receiver,source,k,j][i] for k in range(4))/4
                           for i in (0,1)) for j in range(samples)]
            if any(u-l>ENERGY_WIDTH for l,u in trace):
                raise ValueError(f"Packet energy width guard failed: {receiver}/{source}")
            packet[receiver,source] = trace
            e_range[receiver,source] = excursion(trace,500*length)
    contrasts = {}
    for source in ARMS:
        raw,nom = (e_range[a,source] for a in ("raw","nominal"))
        contrasts[source] = (raw[0]-nom[1],raw[1]-nom[0])
    return {"packet_energy_intervals_eV":packet,"fiber_allowances":errors,
            "excursion_meV_A":e_range,"contrast_meV_A":contrasts,
            "passes":all(lo>0 for lo,_ in contrasts.values())}

"""Prepropagation packet/tube registration. This module has no time integrator."""

from itertools import product
import json
from math import pi

import numpy as np
from scipy.integrate import quad
from threadpoolctl import threadpool_limits

from ambient_cooling.run_band_projection_audit import bloch, check
from two_particle.check_molecular_pair_field import DIRECTIONS, OUT as PREFLIGHT, gradients, point
from two_particle.check_molecular_pair_spectrum import ROOT, inputs, maxabs
from two_particle.molecular_pair_spectrum import Bands, Kernel, relative
from two_particle.run_molecular_pair_spectrum import digest, guesses, js


PROTOCOL = ROOT/"MOLECULAR_PAIR_SHORT_ARC_PROTOCOL.md"
FIELD_MANIFEST = ROOT/"two_particle"/"molecular_pair_field_preflight.sha256"
BASE = PREFLIGHT.parent/"short_arc"
OUT = BASE/"packet_registration"
TUBE = 129
SAMPLES = 257
WIDTH = 1/768
FIELDS = (0.0001, 0.0002)


class PacketBands(Bands):
    """Use exact small Bloch matrices at nonrational Gaussian nodes."""
    def at(self, k):
        pp = relative(self.n)[0]+pi*k
        return np.linalg.eigh(bloch(self.h, *pp.T))


def quad_rule(order):
    def moment(n):
        return quad(lambda x: x**n*np.cos(pi*x/2)**4, -1, 1, epsabs=1e-14)[0]
    z = moment(0)
    variance = moment(2)/z
    if order == 2:
        x = np.sqrt(variance)
        nodes, weights = [-x, x], [.5, .5]
    elif order == 3:
        x = np.sqrt(moment(4)/moment(2))
        p = variance/(2*x**2)
        nodes, weights = [-x, 0., x], [p, 1-2*p, p]
    else:
        raise ValueError("Unregistered packet quadrature order.")
    check(maxabs(np.array([sum(w*x**n for w,x in zip(weights,nodes,strict=True))-moment(n)/z
                          for n in range(2*order)])) < 1e-13, "Gaussian moment check failed.")
    return WIDTH*np.array(list(product(nodes, repeat=2))), np.prod(list(product(weights, repeat=2)), axis=1)


def verify_manifest(root, path):
    for line in path.read_text().splitlines():
        sha, name = line.split("  ")
        check(digest(root/name) == sha, f"Changed input {name}.")


def context():
    verify_manifest(ROOT, FIELD_MANIFEST)
    verify_manifest(PREFLIGHT, PREFLIGHT/"SHA256SUMS")
    r = json.loads((PREFLIGHT/"results.json").read_text())
    h, raw, _ = inputs()
    from two_particle.run_molecular_pair_spectrum import OUT as ZERO
    scale = json.loads((ZERO/"results.json").read_text())["b2_bandwidth_scale"]
    arms = {"nominal": h, "raw": raw, "matched": {x: scale*t for x,t in raw.items()}}
    return arms, r["W_eV"], r["U_eV"], np.asarray(r["axes_A"]), np.asarray(r["tau_ac"]), r["model"]


def scan(h, w, u, d, tau, cont):
    b = PacketBands(h, 16)
    axes = gradients(h, tau)
    t = np.linspace(0, 1/8, TUBE)
    offset = WIDTH*np.array(list(product((-1, 0, 1), repeat=2)))
    k = np.concatenate([o-t[:, None]*d for o in offset])
    rows = []

    def data(box, p):
        a, _ = point(box, p, w, u, axes, d)
        return np.r_[a["E"], np.linalg.norm(a["operator"][2, 1:, 0]), a["out_of_group_frobenius_eV"]]

    for p in k:
        rows.append(data(b, p))
    x = np.asarray(rows)
    gap = x[:, 1]-x[:, 0]
    ids = set(np.r_[np.arange(0,len(k),TUBE), np.arange(TUBE-1,len(k),TUBE),
                    np.argmin(gap), np.argmax(x[:, -2]), np.argmax(x[:, -1])])
    ids = sorted(ids)
    bx = PacketBands(h, 32)
    refine = np.asarray([data(bx, k[i]) for i in ids])
    de = maxabs(x[ids,:4]-refine[:,:4])
    dc = maxabs(x[ids,4:]-refine[:,4:])

    def lip(v):
        return sum(abs(v@r)*np.linalg.norm(t, 2) for r,t in h.items())

    pad = 2*pi*lip(d)*(t[1]-t[0])+2*pi*WIDTH*(lip(np.array([1,0]))+lip(np.array([0,1])))
    g = float(gap.min()-pad-2*de)
    c1, cb = x[:,-2:].max(axis=0)+dc
    check(g>0, "No positive lower bound on the occupied-tube internal gap.")
    scale = .05*pi*g*g/c1
    scale_b = .05*pi*cont*cont/cb
    passed = de <= 1e-8*w and dc <= 1e-6 and g>1e-3*w and max(FIELDS)<min(scale,scale_b)
    return {"passed": passed, "sampled_min_gap_eV": gap.min(), "guarded_gap_eV": g,
            "gap_allowance_eV": pad, "refined_energy_error_eV": de, "refined_coupling_error_eV": dc,
            "max_coupling_eV": [c1,cb], "planning_scale_eV": [scale,scale_b],
            "high_field_indicators": [max(FIELDS)*c1/(pi*g*g),max(FIELDS)*cb/(pi*cont*cont)]}, {
            "K": k, "tube":x, "refined_indices":ids, "refined":refine}


def forecast(h,w,u,d,axes,order,n,t):
    k0, weight = quad_rule(order)
    box = PacketBands(h,n)
    clock = []
    for k in k0:
        path = k-t[:,None]*d
        g = guesses(h,path,u)
        values = [Kernel(box,p,w).roots(u,a)[0][0] for p,a in zip(path,g,strict=True)]
        clock.append(values)
    e = weight@np.asarray(clock)
    return -(e-e[0])/(2*np.linalg.norm(d/axes))


def main():
    check(not OUT.exists(),"Use a fresh packet-registration archive.")
    OUT.mkdir(parents=True)
    h,w,u,axes,tau,earlier = context()
    rec = {"field_eV": FIELDS, "U_eV":u, "W_eV":w, "width_cycles":WIDTH,
           "protocol_sha256":digest(PROTOCOL),"static_manifest_sha256":digest(FIELD_MANIFEST),"arms":{}}
    t = np.linspace(0,1/8,SAMPLES)
    arrays = {"s":t}
    with threadpool_limits(limits=1):
        for name, terms in h.items():
            rec["arms"][name]={}
            for label,d in DIRECTIONS.items():
                cont = earlier[name][label]["certified_continuum_bound_eV"]
                stats, tube=scan(terms,w,u,d,tau,cont)
                a,b=[forecast(terms,w,u,d,axes,order,16,t) for order in (2,3)]
                high = forecast(terms,w,u,d,axes,3,32,t[::8])
                stats.update(prediction_pp_eV_A=np.ptp(a), prediction_end_eV_A=a[-1],
                             prediction_static_error_eV_A=maxabs(a-b)+maxabs(b[::8]-high))
                rec["arms"][name][label]=stats
                arrays.update({f"{name}_{label}_{k}":v for k,v in {"order2":a,"order3":b,"box32_order3":high,**tube}.items()})
                print(name,label,js(stats),flush=True)
    contrasts = {}
    for label in DIRECTIONS:
        n,r=(rec["arms"][name][label] for name in ("nominal","raw"))
        delta=r["prediction_pp_eV_A"]-n["prediction_pp_eV_A"]
        contrasts[label]={"signed_eV_A":delta,"passed":n["prediction_static_error_eV_A"]+
                          r["prediction_static_error_eV_A"] < .01*abs(delta)}
    rec["raw_contrasts"]=contrasts
    rec["all_passed"]=all(a["passed"] for d in rec["arms"].values() for a in d.values()) and all(
        a["passed"] for a in contrasts.values())
    np.savez_compressed(OUT/"packet_forecasts_and_tubes.npz", **arrays)
    (OUT/"results.json").write_text(json.dumps(js(rec),indent=2,allow_nan=False)+"\n")
    (OUT/"SHA256SUMS").write_text("".join(f"{digest(p)}  {p.name}\n" for p in sorted(OUT.iterdir())))
    print("All packet prepropagation gates passed:",rec["all_passed"],flush=True)


if __name__ == "__main__":
    main()

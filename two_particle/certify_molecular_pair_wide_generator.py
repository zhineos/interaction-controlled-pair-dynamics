"""Four-interval generator pilot; store validated mechanical scoring matrices."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
import json
from math import prod
from pathlib import Path

import numpy as np

from two_particle import certify_molecular_pair_reduced_generator as gen


C, I, ext = gen.C, gen.I, gen.ext
ROOT = gen.ROOT
BASE = Path(__file__).parent
LOCK = BASE/"molecular_pair_wide_generator_pilot_registration.sha256"
PARENT = BASE/"molecular_pair_reduced_generator_pilot.sha256"
STATIC = BASE/"molecular_pair_static_certification_extension.sha256"
REPORTS = ROOT/"reports/molecular_pair_spectral_robustness"
POLES = REPORTS/"full_pole_enclosures.json"
ARM, NODE, FIRST, WIDTH = "nominal", 3, 128, 4
CELLS = 1000
TARGETS = (Q("5e-9"),Q("2e-6"),Q("5.2e-9"),Q("3e-7"))
KEYS = ("generator","connection")


def verify_inputs():
    for manifest in (LOCK,PARENT,gen.LOCK,STATIC,ext.LOCK):
        ext.rob.run.verify_manifest(ROOT,manifest)
    ext.rob.verify_upstream()


def seed():
    gen.ARM,gen.NODE,gen.J0,gen.SPAN = ARM,NODE,FIRST,Q(WIDTH,2048)
    gen.seed()
    gamma = gen.U-2*gen.B
    assert gamma/gen.U>Q(".43075745")>gen.LOWER_S**2 and gen.M1/gamma<2


def node_product_upper():
    n = gen.DEGREE
    assert CELLS%(2*n)==0
    steps = [k*(CELLS//n) for k in range(n+1)]
    upper = max(prod(max(abs(m-k),abs(m+1-k)) for k in steps)
                for m in range(CELLS//2))
    return Q(upper,CELLS**(n+1))


def interpolation(x):
    dx = [x-Q(k,gen.DEGREE) for k in range(gen.DEGREE+1)]
    coeff = [prod(dx[k]/Q(j-k,gen.DEGREE) for k in range(gen.DEGREE+1) if k!=j)
             for j in range(gen.DEGREE+1)]
    return coeff,abs(prod(dx))


def load_center(item):
    return C(I.pt(item["real"]),I.pt(item["imag"]))


def score_polynomials(points,j,norms):
    coeff,pr = interpolation(Q(j-FIRST,WIDTH))
    trunc = pr*(gen.SPAN/gen.RHO)**(gen.DEGREE+1)
    values = []
    for key,bound in zip(KEYS,norms,strict=True):
        mixed = sum_intervals([load_center(p[key+"_center"]).scale(I.rat(w))
                               for w,p in zip(coeff,points,strict=True) if w])
        err = sum(abs(w)*Q(p[key+("_error_upper_eV" if key=="generator" else "_error_upper")])
                  for w,p in zip(coeff,points,strict=True))
        values.append((mixed,err+trunc*bound))
    (h,eh),(c,ec) = values
    mixed = h+C(-c.i,c.r).scale(gen.ETA)+gen.ONE.scale(I.rat(gen.U))
    m = C.pt(gen.sym(mixed.center()))
    return m,gen.norm(m-mixed)+eh+gen.hi(gen.ETA)*ec


def sum_intervals(terms):
    total = terms[0]
    for term in terms[1:]:
        total = total+term
    return total


def score_projector(m,em,poles,trial=None):
    a,b,c = map(Q,poles["test_energies_eV"])
    assert b-a<Q("4.000001e-8") and c-b>Q(".01999997")
    levels = poles["levels_above_tests"]
    assert [t["count"] for t in levels]==[4,3,3]
    assert min(t["inertia_margin"] for t in levels)>0
    if trial is None:
        eig,v = np.linalg.eigh(m.center())
        mu,w = Q(float(eig[0])),C.pt(v[:,0:1])
    else:
        mu,w = Q(trial["trial_eigenvalue_eV"]),load_center(trial["trial_vector"])
    assert a<mu<b
    nw = Q(float(ext.frob(w).l))
    assert nw>Q(".99")
    res = gen.norm(m@w-w.scale(I.rat(mu)))
    # Compare the exact rank-one projector to the projector on
    # w / ||w|| (not the unnormalized outer product).
    ep = (res/nw+em)/(c-mu)
    return {"trial_eigenvalue_eV":float(mu),"trial_vector":gen.record(w),
            "trial_norm_lower":float(nw),"trial_residual_upper_eV":gen.out_hi(res),
            "projector_error_upper":gen.out_hi(ep)}


def reduce(points,trials=None):
    n = gen.DEGREE
    assert len(points)==n+1
    for i,p in enumerate(points):
        assert Q(p["s"])==Q(FIRST,2048)+gen.SPAN*Q(i,n)
        h,c = [load_center(p[k+"_center"]).center() for k in KEYS]
        assert np.array_equal(h,h.conj().T) and np.array_equal(c,-c.conj().T)
        assert all(0<=Q(v)<Q("1e-8") for v in
                   (*p["adjoint_defect"].values(),p["gram_derivative_residual"]))
        assert 0<=Q(p["gauge_derivative_difference_upper_eV"])<Q("1e-9")
        assert 0<=Q(p["generator_error_upper_eV"]) and 0<=Q(p["connection_error_upper"])
    factor = node_product_upper()
    assert factor<=Q("4.32e-6")
    lebesgue = gen.lebesgue()
    norms = gen.analytic_norms(gen.U,gen.B,gen.M1,gen.LAMBDA)
    remainders = [q*factor*(gen.SPAN/gen.RHO)**(n+1) for q in norms]
    errors = [lebesgue*Q(max(p[key] for p in points))+r for key,r in
              zip(("generator_error_upper_eV","connection_error_upper"),remainders,strict=True)]
    pole = json.loads(POLES.read_text())["frames"]
    scores = []
    for j in range(FIRST,FIRST+WIDTH+1):
        m,em = score_polynomials(points,j,norms)
        rank = score_projector(m,em,pole[f"{ARM}/{j}/{NODE}"],
                               None if trials is None else trials[j-FIRST])
        scores.append({"j":j,"mechanical_center_eV":gen.record(m),
                       "mechanical_error_upper_eV":gen.out_hi(em),**rank})
    totals = [*map(gen.out_hi,errors),max(p["mechanical_error_upper_eV"] for p in scores),
              max(p["projector_error_upper"] for p in scores)]
    return {
        "scope":"Static one wide slab, no propagation.", "arm":ARM, "node":NODE,
        "slab_s":[str(Q(k,2048)) for k in (FIRST,FIRST+WIDTH)],
        "contour_nodes":gen.M,"polynomial_degree":n,"product_cells":CELLS,
        "node_product_upper":gen.out_hi(factor),"lebesgue_upper":gen.out_hi(lebesgue),
        "analytic_disk_radius":str(gen.RHO),
        "analytic_remainder_upper_generator_and_connection":list(map(gen.out_hi,remainders)),
        "slab_generator_error_upper_eV":totals[0],"slab_connection_error_upper":totals[1],
        "max_mechanical_error_upper_eV":totals[2],"max_projector_error_upper":totals[3],
        "passes":all(Q(t)<u for t,u in zip(totals,TARGETS,strict=True)),
        "points":points,"scores":scores}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--out",type=Path)
    group.add_argument("--verify",type=Path)
    parser.add_argument("--workers",type=int,default=3,choices=(1,2,3))
    args = parser.parse_args()
    if args.out is not None and args.out.exists():
        raise FileExistsError(args.out)
    verify_inputs()
    seed()
    if args.verify:
        recorded = json.loads(args.verify.read_text())
        # Replay from the stored interval nodes and trial vectors,
        # with neither resolvent solves nor numerical eigensolves.
        report = reduce(recorded["points"],trials=recorded["scores"])
        assert report==recorded
    else:
        with ProcessPoolExecutor(max_workers=args.workers,initializer=seed) as pool:
            points = list(pool.map(gen.compute_point,range(gen.DEGREE+1)))
        report = reduce(points)
        ext.save(args.out,report)
    print({k:v for k,v in report.items() if k not in ("points","scores")},flush=True)


if __name__=="__main__":
    main()

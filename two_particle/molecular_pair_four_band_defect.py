"""Continuous polynomial-defect building blocks; no physical-run entry point."""

from fractions import Fraction as Q

import numpy as np

from two_particle import certify_molecular_pair_reduced_generator as gen


C, I = gen.C, gen.I


def affine_cardinals(n, left, width):
    """Exact coefficients of Lagrange cardinals at x = left + width*y."""
    assert n>0 and 0<=left<left+width<=1
    for j in range(n+1):
        coeff = [Q(1)]
        for k in range(n+1):
            if j!=k:
                den = Q(j-k,n)
                a,b = (left-Q(k,n))/den,width/den
                coeff = [p*a+q*b for p,q in zip(coeff+[Q(0)],[Q(0)]+coeff,strict=True)]
        yield coeff


def sum_intervals(xs):
    it = iter(xs)
    out = next(it)
    for term in it:
        out = out+term
    return out


def restrict_generator(centers, left, width):
    """Outward coefficient boxes for the restricted polynomial, not for H itself."""
    n = len(centers)-1
    weights = list(affine_cardinals(n,left,width))
    return [sum_intervals(c.scale(I.rat(w[d])) for c,w in zip(centers,weights,strict=True))
            for d in range(n+1)]


def rhs_coefficients(generator, ds):
    """Coefficient boxes for -i ds (Hpoly-U I)/eta on a unit local variable."""
    pi_low,pi_high = gen.iv.PI
    scale = I.rat(ds*pi_low/Q(".0002"),ds*pi_high/Q(".0002"))
    return [C(g.i,-g.r).scale(scale) for g in generator]


def candidate(rhs, start, degree):
    """Untrusted Taylor coefficients as exact binary64 vectors."""
    b = [coef.center() for coef in rhs]
    out = [start.center()]
    for k in range(degree):
        a = sum(b[j]@out[k-j] for j in range(min(k+1,len(b))))/(k+1)
        out.append(a)
    return [C.pt(a) for a in out]


def defect_bounds(coeffs, rhs, ds, generator_error):
    """Return (nominal-polynomial defect integral, generator perturbation).

    Both are in state-amplitude units. `generator_error` must enclose
    the true generator error on the full piece in operator norm.
    """
    assert ds>0 and generator_error>=0
    n,m = len(coeffs)-1,len(rhs)-1
    zero = C.pt(np.zeros_like(coeffs[0].center()))
    defects = []
    for k in range(n+m+1):
        prod = sum_intervals(rhs[j]@coeffs[k-j] for j in range(max(0,k-n),min(k,m)+1))
        diff = coeffs[k+1].scale(I.rat(Q(k+1))) if k<n else zero
        defects.append(gen.norm(diff-prod))
    pol = sum(e/(i+1) for i,e in enumerate(defects))
    amp = sum(gen.norm(a)/(i+1) for i,a in enumerate(coeffs))
    perturb = ds*gen.iv.PI[1]/Q(".0002")*generator_error*amp
    return pol,perturb


def endpoint_and_jump(coeffs, next_start=None):
    """Enclose exact polynomial endpoint minus the next stored start."""
    endpoint = sum_intervals(coeffs)
    if next_start is None:
        next_start = C.pt(endpoint.center())
    return next_start,gen.norm(endpoint-next_start)


def native_launch_error(trial, projector_error):
    """Error to the exact native lowest state, with its phase aligned."""
    n = gen.ext.frob(trial)
    assert n.l>0 and projector_error>=0
    norm_error = max(abs(gen.hi(n)-1),abs(Q(float(n.l))-1))
    return norm_error+Q("1.415")*projector_error


def score_amplitude(approx, trial, launch, evolution, jumps, projector_error):
    """Score the exactly normalized trial complement; return all error terms."""
    assert min(launch,evolution,jumps,projector_error)>=0
    den = trial.abs2().reshape(-1).sum0()
    assert den.l>0
    coef = (trial.adj()@approx).scale(I.rat(Q(1))/den)
    raw = gen.norm(approx-trial@coef)
    projector = projector_error*gen.norm(approx)
    return (raw,launch,evolution,jumps,projector)


def packet_probability_upper(fibers):
    """Four equal weights; inputs are unpacked additive amplitude terms."""
    assert len(fibers)==4
    assert all(len(f)==5 and min(f)>=0 for f in fibers)
    return sum(sum(f)**2 for f in fibers)/4

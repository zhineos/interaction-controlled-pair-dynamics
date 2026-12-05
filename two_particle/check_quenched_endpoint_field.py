"""Outward nonzero-field cross-check in the cell-to-donor gauge (no propagation)."""

from fractions import Fraction as Q

import numpy as np

from two_particle import molecular_pair_quenched_endpoint as k


FIELD_SCORES = (73, 193)


def phase(lo, hi):
    return k.iv.phase(*k.iv.interval_mul(k.iv.PI,(lo,hi)))


def overlaps(a,b):
    return all(np.all((x.l <= y.u) & (y.l <= x.u)) for x,y in ((a.r,b.r),(a.i,b.i)))


def reference(hops,tau,node,grid,side,s):
    """Build the cell gauge and d/ds in that gauge, then differentiate D† h D.

    Unlike the production polynomial, this does not put donor displacement
    in a hop's phase rate. The second returned matrix is d/dy, y=(s-s0)/STEP.
    """
    size = len(tau)
    cell, cellprime = (k.C.pt(np.zeros((len(grid),size,size))) for _ in range(2))
    for i,j,(a,b),t in hops:
        lo = hi = -s*b
        for r,v in zip((a,b),node,strict=True):
            low,high = sorted(r*x for x in v)
            lo,hi = lo+low,hi+high
        # Direct dictionary of modular roots of unity; no use of grid_phases.
        index = (grid[:,0]*a + grid[:,1]*b) % side
        roots = k.iv.stack([phase(Q(2*(int(m) if 2*m<side else int(m)-side),side),
                                  Q(2*(int(m) if 2*m<side else int(m)-side),side))
                            for m in range(side)])
        term = (phase(lo,hi) * roots[index]).scale(k.I.rat(t))
        deriv = k.i_pow(term,1).scale(k.I.rat(*k.iv.interval_mul(k.iv.PI,(-k.STEP*b,)*2)))
        for target,value in ((cell,term),(cellprime,deriv)):
            u = target[:,i,j] + value
            for dest,source in ((target.r.l,u.r.l),(target.r.u,u.r.u),
                                (target.i.l,u.i.l),(target.i.u,u.i.u)):
                dest[:,i,j] = source

    donor = [phase(-s*t,-s*t) for t in tau]
    h, hs = (k.C.pt(np.zeros((len(grid),size,size))) for _ in range(2))
    for i in range(size):
        for j in range(size):
            d = donor[i].conj()*donor[j]
            prod_derivative = k.i_pow(cell[:,i,j],1).scale(k.I.rat(*k.iv.interval_mul(
                k.iv.PI,(-k.STEP*(tau[j]-tau[i]),)*2)))
            for target,value in ((h,d*cell[:,i,j]),(hs,d*(cellprime[:,i,j]+prod_derivative))):
                for dest,source in ((target.r.l,value.r.l),(target.r.u,value.r.u),
                                    (target.i.l,value.i.l),(target.i.u,value.i.u)):
                    dest[:,i,j] = source
    return h,hs


def check(hops,tau,node,grid,side,*,negative_control=False):
    """Check all momentum blocks at the two fixed nonzero score indices."""
    for score in FIELD_SCORES:
        s = Q(score,2048)
        expected = reference(hops,tau,node,grid,side,s)
        actual,_ = k.hopping_polynomial(hops,tau,node,grid,side,s,degree=1)
        if not all(overlaps(a,b) for a,b in zip(actual,expected,strict=True)):
            raise ValueError(f"Nonzero donor-phase or derivative check failed at score {score}.")
        if negative_control and score == FIELD_SCORES[0]:
            omit,_ = k.hopping_polynomial(hops,[Q(0)]*len(tau),node,grid,side,s,degree=1)
            if any(overlaps(a,b) for a,b in zip(omit,expected,strict=True)):
                raise ValueError("Dropping donor phases must fail both nonzero-field checks.")
    return list(FIELD_SCORES)

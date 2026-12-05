"""Quenched one-leg kernels and continuous-defect replay; no physical-run entry point."""

from fractions import Fraction as Q
from functools import lru_cache
from math import factorial

import numpy as np

from two_particle import molecular_pair_four_band_defect as defect


C, I = defect.C, defect.I
iv = defect.gen.iv
STEP, H_DEGREE, STATE_DEGREE = Q(1,8192),8,16


def inversion(grid, side):
    """q -> -q on the periodic grid, in the supplied order (including Nyquist points)."""
    grid = np.asarray(grid)
    if side<1 or grid.shape!=(side**2,2) or not np.issubdtype(grid.dtype,np.integer):
        raise ValueError("Expected a complete integer square momentum grid.")
    keys = [tuple(int(v)%side for v in row) for row in grid]
    ids = {key:i for i,key in enumerate(keys)}
    if len(ids)!=len(keys):
        raise ValueError("Momentum grid has duplicate periodic points.")
    perm = np.array([ids[tuple(-v%side for v in row)] for row in keys])
    if not np.array_equal(perm[perm],np.arange(len(keys))):
        raise ValueError("Momentum inversion must be an involution.")
    return perm


def transpose(x):
    axes = (*range(x.r.l.ndim-2),x.r.l.ndim-1,x.r.l.ndim-2)
    return C(x.r.transpose(*axes),x.i.transpose(*axes))


def adjoint(x):
    return transpose(x.conj())


def squared_norm(x):
    return x.abs2().reshape(-1).sum0()


def uniform_frobenius(x):
    # Maximum of block norms, not the Frobenius norm of the whole grid.
    a = x.abs2().reshape(len(x.r.l),-1).transpose(1,0).sum0().sqrt()
    return Q(float(a.u.max()))


def trace(x):
    def diagonal(a):
        return I(np.moveaxis(np.diagonal(a.l,axis1=-2,axis2=-1),-1,0),
                 np.moveaxis(np.diagonal(a.u,axis1=-2,axis2=-1),-1,0)).sum0()
    return C(diagonal(x.r),diagonal(x.i))


def aligned_density(source, perm):
    """Both normalized marginals in the plus-leg momentum order."""
    r = squared_norm(source)
    if not r.l>0:
        raise ValueError("Source norm is not separated from zero.")
    left = source@adjoint(source)
    right = transpose(source)@source.conj()
    return (left+right[perm]).scale(I.rat(Q(1))/r)


def direct_initial_energy(source, kinetic, perm):
    """Original tensor-space contraction, useful as a separate launch check."""
    action = kinetic@source+source@transpose(kinetic[perm])
    return (source.conj()*action).r.reshape(-1).sum0()/squared_norm(source)


def energy_operator(kinetic, endpoint):
    return adjoint(endpoint)@kinetic@endpoint


def contraction(operator, density):
    e = trace(operator@density).sum0()
    if not e.i.l<=0<=e.i.u:
        raise ValueError("A Hermitian trace must be real.")
    return Q(float(e.r.l)),Q(float(e.r.u))


@lru_cache(maxsize=4)
def grid_phases(side):
    return iv.stack([iv.phase(*iv.interval_mul(iv.PI,(Q(2*j,side),)*2))
                     for j in range(-(side//2),(side+1)//2)])


def i_pow(z, k):
    return (z,C(-z.i,z.r),C(-z.r,-z.i),C(z.i,-z.r))[k%4]


def hopping_polynomial(hops, tau_c, node_coordinates, grid, side, start, step=STEP, degree=H_DEGREE):
    """Return outward plus-leg polynomial coefficients and uniform physical remainder.

    `hops` are rows (i,j,R,t),
    with exact rational real hoppings. The exact Gaussian node is
    supplied as two rational intervals. This function neither opens
    a frozen molecular file nor launches a propagation.
    """
    hops = list(hops)
    table = {(i,j,*R):Q(t) for i,j,R,t in hops}
    if len(table)!=len(hops) or any(table.get((j,i,-a,-b))!=t for (i,j,a,b),t in table.items()):
        raise ValueError("Reciprocal hopping table is not Hermitian.")
    if not step>0 or degree<0:
        raise ValueError("Invalid time slab or degree.")
    cols = [C.pt(np.zeros((len(grid),len(tau_c),len(tau_c)))) for _ in range(degree+1)]
    rows = [Q(0)]*len(tau_c)
    phases = grid_phases(side)
    for (i,j,a,b),t in table.items():
        displacement = Q(b)+tau_c[j]-tau_c[i]
        arc = -step*displacement
        lo,hi = iv.interval_mul(iv.PI,(arc,arc))
        rows[i] += abs(t)*max(abs(lo),abs(hi))**(degree+1)/factorial(degree+1)
        low = high = -start*displacement
        for direction,ends in zip((a,b),node_coordinates,strict=True):
            x,y = sorted(direction*v for v in ends)
            low,high = low+x,high+y
        offset = iv.phase(*iv.interval_mul(iv.PI,(low,high))).scale(I.rat(t))
        plus = offset*phases[(grid@np.array([a,b])+side//2)%side]
        for k,m in enumerate(cols):
            # lo and hi have the same sign (or are both zero).
            alo,ahi = sorted((lo**k/factorial(k),hi**k/factorial(k)))
            v = m[:,i,j]+i_pow(plus,k).scale(I.rat(alo,ahi))
            for dst,src in ((m.r.l,v.r.l),(m.r.u,v.r.u),(m.i.l,v.i.l),(m.i.u,v.i.u)):
                dst[:,i,j] = src
    return cols,max(rows)


def dyadic_center(x):
    if (not np.array_equal(x.r.l,x.r.u) or not np.array_equal(x.i.l,x.i.u)
            or not np.all(np.isfinite(x.r.l)) or not np.all(np.isfinite(x.i.l))):
        raise ValueError("Recorded candidate is not a finite dyadic point.")
    return x


def replay_piece(generator, tail, left, coeffs, right, step=STEP):
    """Validate an entire continuous piece and its right endpoint jump.

    Inputs are outward generator coefficient boxes and a uniform
    operator-norm tail bound (eV), independently recomputed from the
    hop list; state coefficients and endpoints are stored dyadic
    matrices. Return separate state-amplitude error allowances.
    """
    if tail<0 or step<=0 or len(coeffs)!=STATE_DEGREE+1 or len(generator)!=H_DEGREE+1:
        raise ValueError("Not a registered piece.")
    for state in (left,right,*coeffs):
        dyadic_center(state)
        if state.r.l.shape!=generator[0].r.l.shape:
            raise ValueError("Propagator has the wrong shape.")
    if not np.array_equal(left.center(),coeffs[0].center()):
        raise ValueError("Piece launch does not match its checkpoint.")
    rhs = defect.rhs_coefficients(generator,step)
    n,m = STATE_DEGREE,H_DEGREE
    zero = C.pt(np.zeros_like(left.center()))
    polynomial = Q(0)
    for k in range(n+m+1):
        prod = defect.sum_intervals(rhs[j]@coeffs[k-j] for j in range(max(0,k-n),min(k,m)+1))
        derivative = coeffs[k+1].scale(I.rat(Q(k+1))) if k<n else zero
        polynomial += uniform_frobenius(derivative-prod)/(k+1)
    integrated_size = sum(uniform_frobenius(x)/(i+1) for i,x in enumerate(coeffs))
    perturbation = step*iv.PI[1]/Q(".0002")*tail*integrated_size
    jump = uniform_frobenius(defect.sum_intervals(coeffs)-right)
    return polynomial,perturbation,jump


def candidate_piece(generator, left, step=STEP):
    """Untrusted candidates. Use replay_piece for the validated allowances."""
    z = defect.candidate(defect.rhs_coefficients(generator,step),left,STATE_DEGREE)
    return z,C.pt(defect.sum_intervals(z).center())


def replay_sequence(initial, pieces, prior=(Q(0),Q(0),Q(0))):
    """Accumulate allowances from already authenticated consecutive pieces."""
    if len(prior)!=3 or min(prior)<0:
        raise ValueError("Invalid cumulative checkpoint allowances.")
    totals = tuple(map(Q,prior))
    state = dyadic_center(initial)
    for generator,tail,coeffs,right in pieces:
        local = replay_piece(generator,tail,state,coeffs,right)
        totals = tuple(x+y for x,y in zip(totals,local,strict=True))
        state = right
    return state,totals

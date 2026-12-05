"""Corrected deferred-momentum free controls. CLI runs operator checks only."""

import json
from math import pi

import numpy as np
from scipy.integrate import cumulative_simpson, solve_ivp
from scipy.linalg import expm
from threadpoolctl import threadpool_limits

from ambient_cooling.run_band_projection_audit import bloch, check
from two_particle.check_molecular_pair_short_arc import FIELDS, WIDTH, context, quad_rule
from two_particle.check_molecular_pair_spectrum import maxabs
from two_particle.run_molecular_pair_short_arc import A, B, SQ3


def one_electron(k0, h, tau, d):
    """Each call binds its own initial canonical momentum, including deferred calls."""
    r = np.array(list(h))
    static = np.exp(1j*pi*(r@k0))
    t = np.array(list(h.values()))
    bond = r[:, None, None, :]+tau[None, None, :, :]-tau[None, :, None, :]

    def one(s, axis=None):
        v = t*static[:, None, None]*np.exp(-1j*pi*s*(bond@d))
        return np.sum(v if axis is None else v*1j*bond[..., axis], axis=0)

    return one


def static_check(h, tau):
    k, _ = quad_rule(2)
    d = np.array([1, 1])
    deferred = [one_electron(x, h, tau, d) for x in k]
    derivative = [{r: 1j*(r[j]+tau[None, :, j]-tau[:, None, j])*t for r, t in h.items()}
                  for j in range(2)]
    errors = []
    for mode, one in zip(k, deferred, strict=True):
        for s in (0, 1/32, 1/8):
            q = pi*(mode-s*d)
            phase = np.exp(1j*pi*s*(tau@d))
            for axis, terms in enumerate((h,*derivative)):
                expect = phase[:, None]*bloch(terms, *q)*phase.conj()
                errors.append(maxabs(one(s, None if axis == 0 else axis-1)-expect))
    distinct = maxabs(deferred[0](0)-deferred[-1](0))
    check(max(errors) < 1e-13 and distinct > 1e-5, "Deferred controls lost momentum dependence.")
    return {"deferred_operator_max_error_eV": max(errors), "first_last_distinct_eV": distinct}


def free_controls(h, w, axes, tau, out):
    """Successor to the frozen runner's controls, for future explicit authorization."""
    F = FIELDS[-1]
    d = np.array([1, 1])
    k, weights = quad_rule(2)
    s = np.linspace(0, 1/8, 257)
    rows = []
    for k0 in k:
        one = one_electron(k0, h, tau, d)
        z = np.linalg.eigh(one(0))[1][:, 0]
        integ = solve_ivp(lambda x, y: -1j*pi/F*(one(x)@y), (0,1/8), z, t_eval=s,
                          method="DOP853", rtol=2e-11, atol=2e-12)
        check(integ.success, "Independent one-electron integration failed.")
        v, cf = z, [z]
        for l, r in zip(s[:-1], s[1:], strict=True):
            mid, off, dt = (l+r)/2, SQ3*(r-l)/6, pi*(r-l)/F
            a, b = one(mid-off), one(mid+off)
            v = expm(-1j*dt*(A*a+B*b))@(expm(-1j*dt*(B*a+A*b))@v)
            cf.append(v)
        rows.append((one, z, integ.y.T, np.asarray(cf)))
    a, b = rows[0], rows[-1]

    def rhs(x, y):
        return -1j*pi/F*((np.kron(a[0](x),np.eye(4))+np.kron(np.eye(4),b[0](x)))@y)

    pair = solve_ivp(rhs, (0,1/8), np.kron(a[1], b[1]), t_eval=s,
                     method="DOP853", rtol=2e-11, atol=2e-12)
    check(pair.success, "Independent zero-interaction pair integration failed.")
    product = np.asarray([np.kron(x,y) for x,y in zip(a[2],b[2],strict=True)])
    err = maxabs(pair.y.T-product)
    vhat = d/axes
    vhat /= np.linalg.norm(vhat)
    currents = []
    for interp in (2,3):
        v = np.asarray([[sum(vhat[j]*axes[j]*np.vdot(z, row[0](x,j)@z).real for j in range(2))
                         for x,z in zip(s,row[interp],strict=True)] for row in rows])
        currents.append(cumulative_simpson(pi*(weights@v), x=s, initial=0.))
    # The translated orthogonal envelopes share the same one-body current.
    x, y = currents
    np.savez_compressed(out/"free_controls.npz", s=s, single_dop853_eV_A=x, single_cf4_eV_A=y,
                        separated_product_eV_A=x, product_vector=product, pair_direct_vector=pair.y.T)
    return {"passed": bool(err<1e-7 and maxabs(x-y)<1e-5*w), "pair_factorization_error": err,
            "single_trace_crosscheck_eV_A": maxabs(x-y), "separated_translation_cells": int(8/WIDTH),
            "single_endpoint_eV_A": x[-1], "separated_endpoint_eV_A": x[-1]}


if __name__ == "__main__":
    with threadpool_limits(limits=1):
        h, _, _, _, tau, _ = context()
        print(json.dumps(static_check(h["nominal"], tau), indent=2))

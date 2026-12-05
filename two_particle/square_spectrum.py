"""Independent real-space and relative-coordinate checks for the square Hubbard pair."""

from itertools import product

import numpy as np
from scipy.linalg import eigh
from scipy.optimize import brentq


HOPS = ((1, 0), (0, 1), (-1, 0), (0, -1))
INTERACTIONS = (6., 10., 15., 40., 80.)


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def dispersion(k):
    return -2*np.cos(k).sum(axis=-1)


def relatives(n):
    x = 2*np.pi*np.arange(n)/n
    return np.array(np.meshgrid(x, x, indexing="ij")).transpose(1, 2, 0)


def energy_grid(K, q):
    return -4 * (np.cos(K/2) * np.cos(q)).sum(axis=-1)


def bound(eps, u):
    """Momentum amplitudes have Euclidean norm one on the quadrature mesh."""
    top = float(np.max(eps))
    e = brentq(lambda x: u*np.mean(1/(x-eps))-1, top+1e-13, top+u+1,
               xtol=1e-13, rtol=1e-14)
    inv = 1/(e-eps)
    phi = inv/np.linalg.norm(inv)
    return float(e), phi


def real_space(shape, periodic):
    """Assemble literal two-spin bitstring hopping matrices direction by direction."""
    cells = np.array(list(product(*(range(n) for n in shape))))
    labels = {tuple(r): i for i, r in enumerate(cells)}
    n = len(cells)
    bits = [(1 << i) | (1 << (n+j)) for i in range(n) for j in range(n)]
    index = {b: i for i, b in enumerate(bits)}
    hops = np.zeros((4, n*n, n*n))
    for c, mask in enumerate(bits):
        for orb in range(2*n):
            if not mask & (1 << orb):
                continue
            p = mask ^ (1 << orb)
            for d, delta in enumerate(HOPS):
                r = cells[orb % n] + delta
                if not periodic and any((r < 0) | (r >= shape)):
                    continue
                to = labels[tuple(r % shape)] + n*(orb//n)
                q = p | (1 << to)
                phase = ((mask & ((1 << orb)-1)).bit_count() + (p & ((1 << to)-1)).bit_count()) % 2
                hops[d, index[q], c] -= (-1.)**phase
    double = np.eye(n).ravel()
    return cells, labels, hops, double


def finite_preflight():
    shape = (4, 3)
    cells, labels, hops, double = real_space(shape, True)
    n = len(cells)
    ks = 2*np.pi*cells/shape
    chosen = (0, 1, 3, 6, 8)
    energy_error = weight_error = completeness = spin_error = invariance = 0.
    for u in (0., 4., 16.):
        whole = hops.sum(axis=0)+u*np.diag(double)
        for j in chosen:
            k = ks[j]
            iso = np.zeros((n*n, n), complex)
            for a, r in enumerate(cells):
                for b, x in enumerate(cells):
                    d = labels[tuple((x-r) % shape)]
                    iso[n*a+b, d] = np.exp(1j*r@k)/np.sqrt(n)
            full = iso.conj().T@whole@iso
            invariance = max(invariance, float(np.linalg.norm(whole@iso-iso@full)))
            er, vr = eigh(full)
            eps = dispersion(ks)+dispersion(k-ks)
            ef = np.linalg.eigvalsh(np.diag(eps)+(u/n)*np.ones((n, n)))
            energy_error = max(energy_error, float(np.max(abs(er-ef))))
            completeness = max(completeness, float(abs(np.sum(abs(vr[0])**2)-1)))
            if u:
                e, v = bound(eps, u)
                energy_error = max(energy_error, abs(er[-1]-e))
                weight_error = max(weight_error, float(abs(abs(vr[0, -1])**2-abs(v.sum())**2/n)))
                state = (iso@vr[:, -1]).reshape(n, n)
                spin_error = max(spin_error, float(np.linalg.norm(state-state.T)))
    require(max(energy_error, weight_error) < 1e-10 and completeness < 1e-12
            and max(invariance, spin_error) < 1e-10, "Independent real-space spectrum preflight failed.")
    return {"energy_error_t": energy_error, "pole_weight_error": weight_error, "contact_resolution_error": completeness,
            "total_momentum_block_invariance": invariance, "bound_exchange_symmetry_error": spin_error}


def measure(k, grid, u):
    eps = energy_grid(k, grid)
    e, phi = bound(eps, u)
    n = len(grid)
    g = np.fft.ifft2(phi, norm="ortho")
    x = np.fft.fftfreq(n)*n
    r = np.hypot(x[:, None], x)
    z = float(abs(g[0, 0])**2)
    res = float(np.linalg.norm((eps-e)*phi + u*np.mean(phi)))
    return (e, z, float(np.sum(r*abs(g)**2)), res)


def spectrum_audit():
    g, x, m = map(np.asarray, ((0., 0.), (np.pi, 0.), (np.pi, np.pi)))
    path = np.concatenate([np.linspace(a, b, 25, endpoint=i == 2)
                           for i, (a, b) in enumerate(((g, x), (x, m), (m, g)))])
    q, q2 = relatives(96), relatives(192)
    edge = 4*np.sum(abs(np.cos(path/2)), axis=1)
    arrays = {"K": path, "continuum_edge": edge}
    notes = {}
    for u in INTERACTIONS:
        a, b = (np.array([measure(k, mesh, u) for k in path]) for mesh in (q, q2))
        de, dz = np.max(abs(a-b), axis=0)[:2]
        p1d = max(abs(measure(np.array([k, np.pi]), q2, u)[0]-
                      np.sqrt(u**2+16*np.cos(k/2)**2)) for k in (0., np.pi/3, np.pi))
        e = b[:, 0]
        approximated = u+8/u+4*np.sum(np.cos(path), axis=1)/u
        width = float(np.ptp(e))
        rel = float(abs(width-16/u)/(16/u))
        require(max(de, dz) < 1e-8 and b[:, 3].max() < 1e-9 and p1d < 1e-9
                and np.min(e-edge) > 0, "Bound band failed spectrum gate.")
        notes[str(int(u))] = {
            "gamma_energy_t": float(e[0]), "M_energy_t": float(e[50]), "width_t": width,
            "min_gap_to_same_K_continuum_t": float(np.min(e-edge)),
            "gap_to_global_scattering_top_t": float(e.min()-8),
            "gamma_contact_weight": float(b[0, 1]), "maximum_mean_separation_a": float(b[:, 2].max()),
            "energy_mesh_error_t": float(de), "contact_weight_mesh_error": float(dz),
            "max_eigenpair_residual_t": float(b[:, 3].max()), "one_dimensional_formula_error_t": float(p1d),
            "strong_coupling_width_relative_error": rel,
            "strong_coupling_max_dispersion_error_t": float(np.max(abs(e-approximated))),
        }
        arrays[f"U{int(u)}"] = b
    require(notes["80"]["strong_coupling_width_relative_error"] < notes["40"]["strong_coupling_width_relative_error"]
            < .02, "Strong-coupling bandwidth did not converge at the registered scale.")
    return notes, arrays

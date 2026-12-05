"""Zero-field molecular preflight: weighted moments and a finite-torus spectrum."""

from hashlib import sha256
from itertools import product
import json

import numpy as np
from scipy.linalg import block_diag, eigh
from scipy.optimize import brentq
from scipy.sparse import csr_matrix, diags, eye, kron
from threadpoolctl import threadpool_limits

from ambient_cooling.run_band_projection_audit import SOURCE, SOURCE_SHA256, bloch, blocks, check
from ambient_cooling.run_mori import pair_graph, records
from two_particle.triangular_spectrum import BONDS, moment_path


ROOT = SOURCE.parent.parent
OUT = ROOT / "data" / "molecular_pair_dynamics" / "preflight"
MOMENTA = np.pi*np.array([(0, 0), (1, 0), (0, 1), (1, 1), (7/16, 11/16), (13/16, 3/16)])
SHAPE = (4, 3)
TOTALS = ((0, 0), (1, 0), (1, 1), (0, 1))


def maxabs(x):
    return float(np.max(abs(x), initial=0.))


def inputs():
    raw = SOURCE.read_bytes()
    check(sha256(raw).hexdigest() == SOURCE_SHA256, "Molecular input is not the registered archive.")
    row = next(x for x in json.loads(raw)["rows"] if (x["temperature_K"], x["conformer"]) == (100, "ordered"))
    h = blocks(row["measured"]["10_bohr"]["molecular_blocks"])
    check(not h[0, 0].diagonal().any(), "The registered contact expansion requires zero site terms.")
    geo = records()[100]
    graph = pair_graph(geo, geo.lengths)
    edges = {(i, j, *r) for r, t in h.items() for i, j in zip(*t.nonzero(), strict=True)}
    check(edges == graph.keys(), "Archived signed blocks do not match the registered orbit map.")
    flip = {r: t.copy() for r, t in h.items()}
    for (i, j, a, c), orbit in graph.items():
        if orbit == "b2":
            flip[a, c][i, j] *= -1
    check(all(np.array_equal(abs(flip[r]), abs(t)) and np.array_equal(flip[r], flip[-r[0], -r[1]].T)
              for r, t in h.items()), "Reversal changed magnitudes or reciprocal transposes.")
    return h, flip, graph


def grid(shape):
    cells = np.array(list(product(*(range(n) for n in shape))))
    return cells, 2*np.pi*cells/shape


def bandwidth(h):
    extrema = []
    for size in (256, 512):
        k = 2*np.pi*np.arange(size)/size
        e = np.linalg.eigvalsh(bloch(h, k[:, None], k[None, :]))
        extrema.append([float(e.min()), float(e.max())])
    w = extrema[1][1]-extrema[1][0]
    check(maxabs(np.subtract(*extrema)) <= 2e-5*w, "Four-band width not converged.")
    return w, extrema


def triangles(h, flip, graph):
    neighbors = {i: [] for i in range(4)}
    for i, j, a, c in graph:
        neighbors[i].append((j, a, c))
    loop = {}
    for i, j, a, c in graph:
        first = (i, j, a, c)
        for k, b, d in neighbors[j]:
            second = (j, k, b, d)
            third = (k, i, -a-b, -c-d)
            if third not in graph:
                continue
            points = [(i, 0, 0), (j, a, c), (k, a+b, c+d)]
            # Quotient by translations, choice of starting vertex and orientation.
            key = min(tuple(sorted((v, x-x0, y-y0) for v, x, y in points)) for _, x0, y0 in points)
            family = tuple(sorted(graph[e] for e in (first, second, third)))
            vals = [float(np.prod([m[x, y][v, w] for v, w, x, y in (first, second, third)])) for m in (h, flip)]
            check(abs(vals[0]-(-1)**family.count("b2")*vals[1]) < 1e-15,
                  "Loop product was not changed as registered.")
            loop.setdefault(key, (family, vals))
    check(len(loop) == 8 and all(x[0] in (("b1", "long", "short"), ("b2", "long", "short"))
                                 for x in loop.values()), "Unexpected triangle shell.")
    return [{"vertices": k, "family": x[0], "product_eV3": x[1]} for k, x in sorted(loop.items())]


def multiply(a, b):
    out = {}
    for (i, j), x in a.items():
        for (u, v), y in b.items():
            k = i+u, j+v
            out[k] = out.get(k, 0)+x@y
    return out


def path_moments(h, k):
    h2 = multiply(h, h)
    h3 = multiply(h, h2)
    a = {r: 2*t**2 for r, t in h.items()}
    b = {r: 6*t*h2[r] for r, t in h.items()}
    a[0, 0] += 2*np.diag(h2[0, 0].diagonal())
    b[0, 0] += 2*np.diag(h3[0, 0].diagonal())
    return np.asarray([bloch(x, *k.T) for x in (a, b)])


def free(h, q, k):
    n = len(h[0, 0])
    ident = np.eye(n)
    return np.kron(bloch(h, *q.T), ident)+np.kron(ident, bloch(h, *(k-q).T))


def quadrature(h, k):
    q = grid((16, 16))[1]
    n = len(h[0, 0])
    contact = np.arange(n)*(n+1)
    rows = []
    for point in k:
        t = free(h, q, point)
        t2 = t@t
        rows.append([(x[:, contact][:, :, contact]).mean(axis=0) for x in (t2, t2@t)])
    return np.asarray(rows).swapaxes(0, 1)


def moments(h, flipped, w):
    vals = [path_moments(m, MOMENTA) for m in (h, flipped)]
    qerr = [max(maxabs(v-quadrature(m, MOMENTA)[j]) for v, m in zip(
        (x[j] for x in vals), (h, flipped), strict=True)) for j in range(2)]
    g = np.exp(1j*np.array([.23, -.41, .67, -.9]))
    g2 = g**2
    rephased = {r: g.conj()[:, None]*t*g for r, t in h.items()}
    ferr = [maxabs(a-g2.conj()[:, None]*b*g2) for a, b in zip(
        path_moments(rephased, MOMENTA), vals[0], strict=True)]
    control = []
    for eta in (0., -1., 1.):
        ref = {(0, 0): np.zeros((1, 1))}
        for bond, t in zip(BONDS, (1., 1., eta), strict=True):
            ref[tuple(bond)] = ref[tuple(-bond)] = np.array([[-t]])
        mu2, mu3 = moment_path(MOMENTA, np.array([1., 1., eta]), 1.)
        coeff = np.array([mu2-1, mu3])
        for solver in (path_moments, quadrature):
            control.append(maxabs(solver(ref, MOMENTA)[..., 0, 0]-coeff))
    check(max(control) < 1e-11*8**2 and all(max(qe, fe) <= 1e-11*w**(j+2)
          for j, (qe, fe) in enumerate(zip(qerr, ferr, strict=True))) and np.array_equal(vals[0][0], vals[1][0]),
          "Strong-coupling coefficient preflight failed.")
    return vals, {"quadrature_max_error": qerr, "gauge_max_error": ferr, "rank_one_control_max_error": max(control),
                  "raw_delta_M2_max_eV2": maxabs(vals[1][0]-vals[0][0]),
                  "raw_delta_M3_max_eV3": maxabs(vals[1][1]-vals[0][1])}


def real_space(h, cells, u):
    """Assemble product-basis electron Hamiltonian before resolving momentum."""
    idx = {tuple(r): i for i, r in enumerate(cells)}
    n = 4*len(cells)
    t = np.zeros((n, n))
    for i, r in enumerate(cells):
        for d, x in h.items():
            j = idx[tuple((r+d) % SHAPE)]
            t[4*i:4*i+4, 4*j:4*j+4] += x
    p = np.eye(n).ravel()
    return kron(csr_matrix(t), eye(n))+kron(eye(n), csr_matrix(t))+u*diags(p), idx


def lifts(cells, idx, k, q):
    n = len(cells)
    i, a, j, b = np.indices((n, 4, n, 4))
    delta = (cells[i]-cells[j]) % SHAPE
    rd = np.array([idx[tuple(x)] for x in delta.reshape(-1, 2)]).reshape(delta.shape[:-1])
    col = 16*rd+4*a+b
    small = csr_matrix(((np.exp(1j*(cells@k))[j]/np.sqrt(n)).ravel(),
                        (np.arange((4*n)**2), col.ravel())), shape=((4*n)**2, 16*n))
    fourier = np.exp(1j*cells@q.T)/np.sqrt(n)
    return small, kron(csr_matrix(fourier), eye(16), format="csr")


def poles(t, u):
    e, v = np.linalg.eigh(t)
    top = float(e.max())
    sites = 5*np.arange(4)
    d = v[:, sites, :]
    nq = len(t)

    def secular(x):
        return np.einsum("qif,qf,qjf->ij", d, 1/(x-e), d.conj(), optimize=True)/nq

    es = [brentq(lambda x: u*np.linalg.eigvalsh(secular(x))[i]-1., top+1e-10, top+u+1e-10,
                 xtol=1e-14, rtol=1e-14) for i in range(4)]
    vec = []
    for i, x in enumerate(es):
        a = np.linalg.eigh(secular(x))[1][:, i]
        y = (v@((d.conj().swapaxes(-1, -2)@a)/(x-e))[..., None])[..., 0].ravel()
        vec.append(y/np.linalg.norm(y))
    return np.asarray(es), np.column_stack(vec), top


def groups(e, tol):
    starts = [0, *(np.flatnonzero(np.diff(e) > tol)+1), len(e)]
    return [slice(i, j) for i, j in zip(starts[:-1], starts[1:], strict=True)]


def finite(h, w, arrays, label):
    u = 2*w
    cs, q = grid(SHAPE)
    total, idx = real_space(h, cs, u)
    nq, sites = len(cs), 5*np.arange(4)
    contact = np.tile(np.eye(16)[:, sites], (nq, 1))/np.sqrt(nq)
    summary = []
    for i, point in enumerate(TOTALS):
        k = 2*np.pi*np.array(point)/SHAPE
        rel, fft = lifts(cs, idx, k, q)
        real = (rel.conj().T@(total@rel)).toarray()
        t = free(h, q, k)
        mom = block_diag(*t)+u*(contact@contact.T)
        er, vr = eigh(real)
        em, vm = eigh(mom)
        ep, vp, top = poles(t, u)
        rm = vr[sites]
        mm = contact.T@vm
        pm = contact.T@vp
        energy = max(maxabs(mom-(fft.conj().T@(real@fft))), maxabs(er-em), maxabs(ep-em[-4:]))
        residue = max(maxabs(rm[:, s]@rm[:, s].conj().T-mm[:, s]@mm[:, s].conj().T)
                      for s in groups(em, 1e-10*w))
        for s in groups(ep, 1e-10*w):
            j = slice(s.start+len(em)-4, s.stop+len(em)-4)
            residue = max(residue, maxabs(pm[:, s]@pm[:, s].conj().T-mm[:, j]@mm[:, j].conj().T))
        psi = (rel@(fft@vp)).reshape(4*nq, 4*nq, 4)
        exchange = float(np.max(np.linalg.norm((psi-psi.transpose(1, 0, 2)).reshape(-1, 4), axis=0)))
        norms = maxabs(vp.conj().T@vp-np.eye(4))
        resid = float(np.max(np.linalg.norm(mom@vp-vp*ep, axis=0)))
        check(energy < 1e-10*w and max(residue, exchange, norms) < 1e-10 and resid < 1e-9*w,
              f"Finite independent spectrum check failed at {label} {point}.")
        summary.append({"K_grid_index": point, "direct_gap_eV": float(ep[0]-top),
                        "upper_poles_eV": ep.tolist(), "energy_error_eV": energy,
                        "residue_error": residue, "exchange_error": exchange,
                        "orthonormality_error": norms, "pole_residual_eV": resid})
        tag = f"{label}_{i}"
        arrays[tag+"_spectrum"], arrays[tag+"_contact"], arrays[tag+"_upper_vectors"] = em, mm, vp
    return summary


def main():
    check(not OUT.exists(), "Use a fresh molecular preflight archive.")
    with threadpool_limits(limits=1):
        h, flipped, graph = inputs()
        widths, edges = zip(*(bandwidth(m) for m in (h, flipped)), strict=True)
        w = widths[0]
        loops = triangles(h, flipped, graph)
        coeff, errors = moments(h, flipped, w)
        arrays = {"moment_samples": MOMENTA, "M2_M3_nominal": coeff[0], "M2_M3_b2_reversed": coeff[1]}
        info = {"nominal_W_eV": w, "raw_b2_reversed_W_eV": widths[1], "single_electron_edges_eV": edges,
                "U_eV": 2*w, "finite_shape": SHAPE, "input_sha256": SOURCE_SHA256,
                "nominal_finite_checks": finite(h, w, arrays, "nominal"),
                "raw_b2_reversed_finite_checks": finite(flipped, w, arrays, "b2_reversed"), "moments": errors}
    OUT.mkdir(parents=True)
    (OUT/"preflight.json").write_text(json.dumps(info, indent=2)+"\n")
    (OUT/"loops.json").write_text(json.dumps(loops, indent=2)+"\n")
    np.savez_compressed(OUT/"finite_spectra.npz", **arrays)
    (OUT/"SHA256SUMS").write_text("".join(f"{sha256(p.read_bytes()).hexdigest()}  {p.name}\n"
                                        for p in sorted(OUT.iterdir())))
    print(json.dumps(info, indent=2))


if __name__ == "__main__":
    main()

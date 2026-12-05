"""Four-contact secular solver and zero-field observables for the molecular model."""

from functools import lru_cache
from math import pi

import numpy as np
from scipy.linalg import eigvalsh
from scipy.optimize import brentq

from ambient_cooling.run_band_projection_audit import bloch, check
from two_particle.check_molecular_pair_spectrum import grid, maxabs


CONTACT = 5*np.arange(4)
UPPER = np.triu_indices(4, 1)
E_DIAG = np.arange(4)
TRIM = np.array([[0, 0], [.5, 0], [0, .5], [.5, .5]])


@lru_cache(maxsize=None)
def relative(n):
    cells, p = grid((n, n))
    swap = np.ravel_multi_index((-cells.T) % n, (n, n))
    return p, swap


def normsum(h, power):
    weight = np.array([np.linalg.norm(t, 2) for t in h.values()])
    return np.sum(np.abs(list(h))**power*weight[:, None], axis=0)


def continuum_cap(h, n, legs):
    return float(legs*(2*pi/n)**2*np.sum(normsum(h, 2))/8)


def _round_points(k):
    # All requested K have rational reduced coordinates with denominators
    # dividing 384 (including curvature offsets); accept their reciprocal images.
    i = np.rint(np.asarray(k)*384).astype(int)
    check(maxabs(i/384-k) < 2e-14, "Unexpected reduced total-momentum grid.")
    return i


class Bands:
    def __init__(self, h, n):
        self.h, self.n = h, n
        self.cache = {}
        self.swap = relative(n)[1]
        self.remainder = continuum_cap(h, n, 2)
        if n == 32:
            # 24, 48 and 96 meshes share six K/2 offsets in each axis.
            # Each offset is computed once; other offset classes are on demand.
            for a in range(6):
                for c in range(6):
                    key = (4*a, 4*c)
                    self.cache[key] = self._eigens(key)

    def _eigens(self, key):
        pp = relative(self.n)[0]+pi*np.array(key)/384
        return np.linalg.eigh(bloch(self.h, *pp.T))

    def at(self, k):
        # k is in cycles per folded cell, in a cell-periodic gauge.
        f = _round_points(k)
        step = 768//self.n
        key = tuple(f % step)
        if key not in self.cache:
            result = self._eigens(key)
            if len(self.cache) < 128 and self.n <= 64:
                self.cache[key] = result
        else:
            result = self.cache[key]
        shift = tuple(f//step)
        return tuple(np.roll(a.reshape((self.n, self.n)+a.shape[1:]), tuple(-x for x in shift),
                             axis=(0, 1)).reshape(a.shape) for a in result)


class Kernel:
    def __init__(self, bands, k, width):
        self.n, self.swap, self.w = bands.n, bands.swap, width
        e, self.v = bands.at(k)
        self.z = self.v[self.swap]
        self.amp = (self.v[:, :, :, None]*self.z[:, :, None, :]).reshape(-1, 4, 16)
        self.levels = (e[:, :, None]+e[self.swap, None, :]).reshape(-1)
        self.top = float(self.levels.max())
        self.rem = bands.remainder
        norm = self.n**2
        a = self.amp.swapaxes(1, 2).reshape(-1, 4)
        up = a[:, UPPER[0]]*a[:, UPPER[1]].conj()
        self.weights = np.ascontiguousarray(np.concatenate((abs(a)**2, up.real, up.imag), axis=1).T/norm)

    def matrices(self, x, slope=False):
        inv = 1/(np.asarray(x).reshape(-1, 1)-self.levels)
        m = inv@self.weights.T
        y = self.unpack(m)
        return (y, self.unpack(inv**2@self.weights.T)) if slope else y

    @staticmethod
    def unpack(m):
        out = np.empty((len(m), 4, 4), complex)
        out[:, E_DIAG, E_DIAG] = m[:, :4]
        out[:, UPPER[0], UPPER[1]] = m[:, 4:10]+1j*m[:, 10:]
        out[:, UPPER[1], UPPER[0]] = out[:, UPPER[0], UPPER[1]].conj()
        return out

    def roots(self, u, guess):
        a = self.top+1e-9*self.w
        b = self.top+u+1e-9*self.w
        cut = self.top+self.rem+1e-3*self.w
        ranks = np.flatnonzero(u*np.linalg.eigvalsh(self.matrices(a)[0]) > 1.)
        guard = u*np.linalg.eigvalsh(self.matrices(cut)[0]) > 1.
        root_e = np.full(4, np.nan)
        if not len(ranks):
            return root_e, guard
        # Safeguarded, simultaneously scored Newton roots of the ordered Hermitian secular eigenvalues.
        lo, hi = np.full(len(ranks), a), np.full(len(ranks), b)
        g = np.asarray(guess)[ranks]
        x = np.where((g > a) & (g < b), g, (lo+hi)/2)
        idx = np.arange(len(ranks))
        for _ in range(16):
            mat, der = self.matrices(x, slope=True)
            ev, vec = np.linalg.eigh(mat)
            val = u*ev[idx, ranks]-1.
            q = vec[idx, :, ranks]
            grad = u*np.einsum("ij,ijk,ik->i", q.conj(), der, q).real
            step = val/grad
            done = abs(step) <= 5e-14*self.w
            if np.all(done):
                break
            lo = np.where(val > 0, x, lo)
            hi = np.where(val <= 0, x, hi)
            new = x+step
            x = np.where(done, x, np.where((new > lo) & (new < hi), new, (lo+hi)/2))
        # A scalar bracket is retained for a shallow or poorly conditioned pole.
        for i in np.flatnonzero(~done):
            rank = ranks[i]
            x[i] = brentq(lambda z: u*np.linalg.eigvalsh(self.matrices(z)[0])[rank]-1., a, b,
                         xtol=5e-15*self.w, rtol=1e-14)
        root_e[ranks] = x
        check(np.all(np.diff(root_e[np.isfinite(root_e)]) >= -1e-11*self.w), "Ordered secular roots swapped.")
        check(np.array_equal(root_e > cut, guard) or maxabs((root_e-cut)[(root_e > cut) != guard]) < 1e-11*self.w,
              "Secular count and resolved poles disagree.")
        return root_e, guard

    def solve(self, u, guess, real=False):
        e, guard = self.roots(u, guess)
        ids = np.flatnonzero(np.isfinite(e))
        b = self.levels.reshape(-1, 16)
        st = len(ids)
        y = np.empty((len(b), 16, st), complex)
        tol = 1e-10*self.w
        groups, ee = [], e.copy()
        for rank in ids:
            if groups and e[rank]-e[groups[-1][0]] <= tol:
                groups[-1].append(rank)
            else:
                groups.append([rank])
        for group in groups:
            ee[group] = np.mean(e[group])
        # Obtain the contact null vectors in one diagonalization per group.
        ev = self.matrices([ee[g[0]] for g in groups])
        vec = np.linalg.eigh(ev)[1]
        for j, ranks in enumerate(groups):
            ic = np.searchsorted(ids, ranks)
            pre = self.amp.conj().swapaxes(1, 2) @ vec[j][:, ranks]
            y[:, :, ic] = pre/(ee[ranks][None, None, :]-b[:, :, None])
        fy = y.reshape(-1, st) if st else np.empty((len(self.levels), 0), complex)
        for g in groups:
            if len(g) == 1:
                j = np.searchsorted(ids, g[0])
                fy[:, j] /= np.linalg.norm(fy[:, j])
            else:
                j = np.searchsorted(ids, g)
                # Symmetric orthogonalization within a coincident root projector.
                d, v = np.linalg.eigh(fy[:, j].conj().T@fy[:, j])
                check(d.min() > 0, "Rank-deficient degenerate residue.")
                fy[:, j] = fy[:, j]@((v/np.sqrt(d))@v.conj().T)
        selected = guard[ids]
        ortho_initial = maxabs(fy[:, selected].conj().T@fy[:, selected]-np.eye(selected.sum()))
        if ortho_initial > 1e-11:
            # Near, but distinct, poles can have accurate energies and residuals
            # before their reconstructed eigenvectors meet the orthogonality gate.
            # Rediagonalize the *full* finite Hamiltonian in this same span.
            f, _ = np.linalg.qr(fy[:, selected])
            f3 = f.reshape(len(b), 16, -1)
            c = np.sum(self.amp@f3, axis=0)/self.n
            acted = b[:, :, None]*f3+u/self.n*(self.amp.conj().swapaxes(1, 2)@c)
            hsmall = f.conj().T@acted.reshape(f.shape)
            evals, v = np.linalg.eigh((hsmall+hsmall.conj().T)/2)
            check(maxabs(evals-e[ids[selected]]) < 1e-10*self.w, "Ritz and secular energies disagree.")
            fy[:, selected] = f@v
            ee[ids[selected]] = evals
        contact = np.sum(self.amp@y, axis=0)/self.n
        res = (b[:, :, None]-ee[ids][None, None, :])*y+u/self.n*(self.amp.conj().swapaxes(1, 2)@contact)
        swap_y = y.reshape(-1, 4, 4, st)[self.swap].swapaxes(1, 2)
        r = np.linalg.norm(res, axis=(0, 1))
        sx = np.sqrt(np.sum(abs(y.reshape(-1, 4, 4, st)-swap_y)**2, axis=(0, 1, 2)))
        # Only poles above the continuum guard are qualified by these checks.
        ortho = maxabs(fy[:, selected].conj().T@fy[:, selected]-np.eye(selected.sum()))
        check(max(maxabs(r[selected])/self.w, 10*maxabs(sx[selected]), 10*ortho) <= 1e-9,
              f"Resolved root failed residual/exchange/orthogonality: {r}, {sx}, {ortho}")
        out = {"E": e, "E_residue": ee, "resolved": guard, "edge": self.top, "edge_remainder": self.rem,
               "contact": np.full((4, 4), np.nan+1j*np.nan), "residual": np.full(4, np.nan),
               "exchange": np.full(4, np.nan), "orthogonality": ortho,
               "orthogonality_before_Ritz": ortho_initial, "groups": groups}
        out["contact"][:, ids], out["residual"][ids], out["exchange"][ids] = contact, r, sx
        if real:
            u0 = self.v[:, None, :, :] @ y.reshape(-1, 4, 4, st).transpose(0, 3, 1, 2) @ self.z[:, None].swapaxes(-2, -1)
            z = np.fft.ifft2(u0.reshape(self.n, self.n, st, 4, 4), axes=(0, 1), norm="ortho")
            out["state"] = z.transpose(0, 1, 3, 4, 2)
            check(maxabs(out["state"][0, 0, E_DIAG, E_DIAG]-contact) < 1e-11,
                  "Fourier and secular contact vectors disagree.")
        return out


@lru_cache(maxsize=8)
def distances(n, positions, axes):
    x = np.fft.fftfreq(n)*n
    r = np.stack(np.meshgrid(x, x, indexing="ij"), axis=-1)
    d = np.asarray(positions).reshape(4, 2)
    delta = r[:, :, None, None, :]+(d[:, None, :]-d[None, :, :])
    distance = np.linalg.norm(delta*np.asarray(axes), axis=-1)
    seam = np.any((r < -n/2+2) | (r >= n/2-2), axis=-1)
    return distance, seam


def spatial(out, positions, axes):
    z = out["state"]
    d, seam = distances(len(z), tuple(np.asarray(positions).ravel()), tuple(axes))
    p = abs(z)**2
    wp = abs(out["contact"])**2
    cols = np.flatnonzero(np.isfinite(out["E"]))
    prob = np.full((4, 8), np.nan)
    for rows in out["groups"]:
        g = np.searchsorted(cols, rows)
        x = p[..., g].mean(axis=-1)   # normalized projector, not an arbitrary eigenvector
        donor = np.mean(wp[:, rows], axis=-1)
        prob[rows] = [float(donor.sum()), *donor, np.sum(x*d), np.sqrt(np.sum(x*d*d)), np.sum(x[seam])]
    return prob


def _slice(n, d):
    return slice(max(0, -d), n-max(0, d)), slice(max(0, d), n-max(0, -d))


def ritz(out, h, k, u):
    """Lower bound from compact singlet trial subspaces of decreasing rank."""
    z = out["state"]
    n = len(z)
    r = n//4
    z = np.fft.fftshift(z, axes=(0, 1))[n//2-r:n//2+r+1, n//2-r:n//2+r+1].copy()
    z = (z+z[::-1, ::-1].swapaxes(2, 3))/2
    y = np.zeros_like(z)
    m, _, _, _, st = z.shape
    bound = np.full(4, u)  # the four-dimensional contact trial alone
    if st == 0:
        return bound
    for (a, c), t in h.items():
        phase = np.exp(1j*pi*(k[0]*a+k[1]*c))
        da, sa = _slice(m, a)
        dc, sc = _slice(m, c)
        y[da, dc] += phase*np.einsum("ij,xyjbv->xyibv", t, z[sa, sc])
        y[sa, sc] += phase*np.einsum("ij,xyajv->xyaiv", t, z[da, dc])
    y[r, r, E_DIAG, E_DIAG] += u*z[r, r, E_DIAG, E_DIAG]
    z, y = z.reshape(-1, st), y.reshape(-1, st)
    a, b = z.conj().T@y, z.conj().T@z
    check(maxabs(a-a.conj().T) < 1e-11, "Nonwrapping trial energy lost Hermiticity.")
    for i in range(st):
        if eigvalsh(b[i:, i:])[0] > 1e-8:
            bound[4-st+i] = max(u, float(eigvalsh(a[i:, i:], b[i:, i:])[0]))
    return bound

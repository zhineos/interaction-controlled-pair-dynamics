"""Recover spatial endpoint maps from qualified-run snapshots; no propagation."""

from math import pi

import numpy as np
from threadpoolctl import threadpool_limits

from ambient_cooling.run_band_projection_audit import check
from two_particle.check_molecular_pair_short_arc import context, quad_rule, verify_manifest
from two_particle.molecular_pair_spectrum import distances
from two_particle.run_molecular_pair_propagation_qualification import BINS, DIRECTION, OUT
from two_particle.run_molecular_pair_short_arc import Instantaneous


def main():
    verify_manifest(OUT, OUT/"SHA256SUMS")
    h, w, u, axes, tau, _ = context()
    k, weights = quad_rule(2)
    shift = (tau[:, None, 0]+tau[None, :, 0])
    output = {"cell_axes_A": axes, "centroids": tau, "s": [0, 1/8]}
    with threadpool_limits(limits=1):
        for n, name in ((16, "time_4096"), (32, "box_32"), (64, "box_64")):
            path = OUT/f"{name}.npz"
            if not path.exists():
                continue
            space, _ = distances(n, tuple(tau.ravel()), tuple(axes))
            basis = Instantaneous(h["nominal"], w, u, k, n, DIRECTION, tau)
            with np.load(path, allow_pickle=False) as saved:
                for i, (s, tag) in enumerate(((0., "initial"), (1/8, "final_peierls"))):
                    z = saved[tag]*np.exp(-1j*pi*s*shift)
                    v = basis.at(s)
                    a = np.einsum("bqijr,bqij->br", v.conj(), z)
                    proj = np.einsum("bqijr,br->bqij", v, a)
                    for vec, label in ((z, "total"), (z-proj, "outside_group")):
                        wave = np.fft.ifft2(vec.reshape(len(k), n, n, 4, 4), axes=(1, 2), norm="ortho")
                        p = np.sum(weights[:, None, None, None, None]*abs(wave)**2, axis=0)
                        expected = saved[label+"_hist"][0 if i == 0 else -1]
                        hist = np.histogram(space.ravel(), BINS, weights=p.ravel())[0]
                        check(np.max(abs(hist-expected)) < 1e-11, "Saved endpoint radial histogram changed.")
                        output[f"box_{n}_{label}_{i}"] = np.fft.fftshift(p, axes=(0, 1))
            output[f"box_{n}_cells"] = np.arange(-n//2, n//2)
    path = OUT.parent/"propagation_spatial_endpoints.npz"
    check(not path.exists(), "Use a fresh spatial endpoint archive.")
    np.savez_compressed(path, **output)


if __name__ == "__main__":
    main()

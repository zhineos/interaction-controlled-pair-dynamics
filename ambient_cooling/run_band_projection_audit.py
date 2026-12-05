"""Compare archived 10-bohr four-molecule and static two-dimer bands, ambient only."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np


SOURCE = Path(__file__).resolve().with_name("mori_comparison.json")
SOURCE_SHA256 = "5bd62428549dc2c19a173be23060717799922c83e93c4baa0d36bee245896484"
GRIDS = (160, 320, 640)
ACCURACY_MEV = (1, 5, 10, 25)
SHELL = 0.025


def check(ok, message):
    if not ok:
        raise ValueError(message)


def blocks(rows):
    out = {tuple(d["R_ac"]): np.array(d["matrix_eV"]) for d in rows}
    check(len(out) == len(rows)
          and all(np.array_equal(v, out[-i, -j].T) for (i, j), v in out.items()),
          "Archived blocks do not have unique displacements or reciprocal transposes.")
    return out


def bloch(terms, x, y):
    h = sum(np.exp(1j * (i*x + j*y))[..., None, None] * v for (i, j), v in terms.items())
    return h


def adjoint(a):
    return a.swapaxes(-1, -2).conj()


def maxabs(a):
    return float(np.max(abs(a)))


def projector(m):
    # Keep the exact archived T(0) intradimer sign; magnitudes differ by
    # up to one last digit from the separately serialized scalar hoppings.
    check(m[0, 0][0, 1] == m[0, 0][2, 3] != 0, "Unequal or zero local dimer hoppings.")
    s = np.sign(m[0, 0][0, 1])
    p = np.array([[1, 0], [s, 0], [0, 1], [0, s]]) / np.sqrt(2)
    q = np.array([[1, 0], [-s, 0], [0, 1], [0, -s]]) / np.sqrt(2)
    check(maxabs(p.T @ p - np.eye(2)) < 1e-14 and maxabs(q.T @ p) < 1e-14,
          "Invalid local dimer states.")
    return p, q


def unfolded(p, x, y):
    """Scalar dispersion on the doubled reciprocal zone of the static model."""
    d0, d1, t = p[0, 0][0, 0], p[0, 1][0, 0], p[0, 0][0, 1]
    return d0 + 2*d1*np.cos(y) + 4*t*np.cos(x/2)*np.cos(y/2)


def algebra_checks(m, d, p, q):
    check(m.keys() == d.keys(), "Inconsistent real-space blocks.")
    archive_roundoff = max(maxabs(p.T @ m[r] @ p - d[r]) for r in m)
    check(archive_roundoff < 1.01e-8, "Archived projection differs from the stated Ritz projection.")
    x, y = np.meshgrid(2*np.pi*(np.arange(13)+.21)/13, 2*np.pi*(np.arange(15)+.37)/15,
                       indexing="ij")
    h, k = bloch(m, x, y), bloch(d, x, y)
    herm = max(maxabs(h-adjoint(h)), maxabs(k-adjoint(k)))
    period = max(maxabs(bloch(t, x+a, y+b)-a0)
                 for t, a0 in ((m, h), (d, k)) for a, b in ((2*np.pi, 0), (0, 2*np.pi)))

    def unitary_rephase(h0, u):
        return u.conj()[..., :, None] * h0 * u[..., None, :]

    # Include both constant site phases and integer cell reassignment.
    u = np.exp(1j*(np.array([.1, -.4, 2., 1.2])
                   + x[..., None]*np.array([0, 1, 0, -1])
                   + y[..., None]*np.array([1, 0, -1, 1])))
    v = np.exp(1j*np.array([.4, -1.3]))
    shifted = unitary_rephase(h, u)
    rotated_p = u.conj()[..., :, None] * p * v
    gauge = max(maxabs(np.linalg.eigvalsh(shifted)-np.linalg.eigvalsh(h)),
                maxabs(np.linalg.eigvalsh(adjoint(rotated_p) @ shifted @ rotated_p)
                       - np.linalg.eigvalsh(p.T @ h @ p)),
                maxabs(np.linalg.eigvalsh(unitary_rephase(k, v))-np.linalg.eigvalsh(k)))
    y0 = unfolded(d, x, y)
    fold = np.sort(np.stack((y0, unfolded(d, x+2*np.pi, y)), axis=-1), axis=-1)
    folding_period = max(maxabs(y0-unfolded(d, x+2*np.pi, y+2*s*np.pi)) for s in (1, -1))
    unfolding_error = maxabs(fold - np.linalg.eigvalsh(k))

    # The static model's natural exchange of A and B has this cell phase.
    # A particular molecular lift (keep the internal labels) is not presumed to be a symmetry.
    phase = np.exp(.5j*(y-x))
    exchange = np.zeros_like(k)
    exchange[..., 0, 1], exchange[..., 1, 0] = phase, phase.conj()
    mol_exchange = np.einsum("...ij,ab->...iajb", exchange, np.eye(2)).reshape(h.shape)
    dimer_commute = maxabs(k @ exchange - exchange @ k)
    mol_commute = maxabs(h @ mol_exchange - mol_exchange @ h)
    check(max(herm, period, gauge, folding_period, unfolding_error, dimer_commute) < 1e-12,
          "Bloch, gauge or unfolding test failed.")
    # An isolated-dimer Ritz projection alone is what causes the spectral error.
    check(maxabs(q.T @ h @ p) > 1e-3, "Unexpectedly no mixing with discarded states.")
    return {"max_archived_block_roundoff_eV": archive_roundoff, "max_hermiticity_error_eV": herm,
            "max_bloch_periodicity_error_eV": period, "max_gauge_spectral_error_eV": gauge,
            "max_refolded_scalar_error_eV": unfolding_error,
            "max_unfolded_reciprocal_periodicity_error_eV": folding_period,
            "max_two_dimer_exchange_commutator_entry_eV": dimer_commute,
            "max_molecular_label_preserving_lift_commutator_entry_eV": mol_commute}


def fermi_level(e, levels):
    edges = np.partition(e.ravel(), (levels-1, levels))[levels-1:levels+1]
    return float(np.mean(edges))


def summarize(values):
    return {"state_count": int(values.size), "rms_eV": float(np.sqrt(np.mean(values**2))),
            "max_abs_eV": maxabs(values), "min_abs_eV": float(np.min(abs(values))),
            "mean_signed_eV": float(np.mean(values)),
            "fraction_within_meV": {str(a): float(np.mean(abs(values) <= a/1000)) for a in ACCURACY_MEV}}


def extrema(e, grid):
    def point(idx):
        return [float(grid[i]/np.pi) for i in idx]

    def find(a, function):
        i = np.unravel_index(function(a), a.shape)
        return {"energy_eV": float(a[i]), "ka_kc_over_pi": point(i)}

    return {"molecular_E3": {"min": find(e[..., 2], np.argmin), "max": find(e[..., 2], np.argmax)},
            "molecular_E4": {"min": find(e[..., 3], np.argmin), "max": find(e[..., 3], np.argmax)},
            "min_direct_gap_E3_minus_E2": find(e[..., 2]-e[..., 1], np.argmin),
            "largest_upper_band_splitting": find(e[..., 3]-e[..., 2], np.argmax)}


def zones(grid, abs_error, centered_error, shell):
    """Map near-level reliability into quartile bins of |ka|, |kc|."""
    bins = np.minimum((4*abs(grid)/np.pi + 1e-12).astype(int), 3)
    rows = []
    for a in range(4):
        for c in range(4):
            sel = ((bins == a)[:, None] & (bins == c)[None, :])[..., None] & shell
            vals = abs_error[sel]
            rows.append({"abs_ka_kc_bin_indices": [a, c], "shell_state_count": int(vals.size),
                         "shell_max_eV": maxabs(vals) if vals.size else None,
                         "shell_fraction_within_10_meV": float(np.mean(vals <= .01)) if vals.size else None,
                         "level_centered_fraction_within_10_meV": (
                             float(np.mean(abs(centered_error[sel]) <= .01)) if vals.size else None)})
    return rows


def mesh(m, d, p, q, n, detail):
    grid = np.linspace(-np.pi, np.pi, n, endpoint=False)
    x, y = grid[:, None], grid[None, :]
    h = bloch(m, x, y)
    if detail:
        e, vec = np.linalg.eigh(h)
    else:
        e = np.linalg.eigvalsh(h)
    dimer = np.linalg.eigvalsh(bloch(d, x, y))
    exact = e[..., 2:]
    ef, dp = fermi_level(e, 3*n*n), fermi_level(dimer, n*n)
    delta = exact - dimer
    check(np.min(delta) >= -5e-8, "Upper Ritz interlacing failed beyond archived rounding.")
    check(np.max(e[..., 1]) < ef, "Lower bands are not fully occupied; half-filled dimer comparison invalid.")
    shell = abs(exact-ef) <= SHELL
    centered = delta - (ef-dp)
    tiled = abs(delta).max(axis=-1)
    idx = np.unravel_index(np.argmax(tiled), tiled.shape)
    table = {
        "mesh": n, "molecular_filling_level_eV": ef, "dimer_filling_level_eV": dp,
        "min_direct_gap_eV": float(np.min(e[..., 2]-e[..., 1])),
        "indirect_gap_eV": float(np.min(e[..., 2])-np.max(e[..., 1])),
        "molecular_upper_pair_span_eV": float(exact.max()-exact.min()),
        "projected_upper_pair_span_eV": float(dimer.max()-dimer.min()),
        "raw_errors_all": summarize(delta), "raw_errors_exact_shell": summarize(delta[shell]),
        "level_centered_errors_exact_shell": summarize(centered[shell]),
        "k_fraction_both_bands_within_10_meV": float(np.mean(tiled <= .01)),
        "max_error_ka_kc_over_pi": [float(grid[i]/np.pi) for i in idx],
    }
    if detail:
        n_vs = adjoint(vec[..., :, 2:]) @ p
        principal = np.linalg.eigvalsh(n_vs @ adjoint(n_vs))[..., 0]
        coupling = q.T @ h @ p
        norm = np.sqrt(np.linalg.eigvalsh(adjoint(coupling) @ coupling)[..., -1])
        # Weyl + a bound on each Bloch derivative. The distance to a nearest
        # point in one coordinate is at most pi/n, including at a periodic seam.
        def cell_bound(terms):
            return float(sum((abs(i)+abs(j))*np.linalg.norm(v, 2)
                             for (i, j), v in terms.items()) * np.pi/n)

        mol_cell, dimer_cell = cell_bound(m), cell_bound(d)
        err_cell = mol_cell + dimer_cell
        boxes = {}
        for radius in (.025, .05, .10):
            check(abs(radius*n/2 - round(radius*n/2)) < 1e-12,
                  "Reporting-box boundaries must be grid points.")
            boxes[f"{radius:.3f}"] = {}
            for name, ax, ay in (("Gamma", abs(x), abs(y)),
                                 ("S", np.pi-abs(x), np.pi-abs(y))):
                select = (ax <= radius*np.pi+1e-12) & (ay <= radius*np.pi+1e-12)
                box_error = maxabs(delta[select])
                boxes[f"{radius:.3f}"][name] = {
                    "sampled_max_abs_error_eV": box_error,
                    "continuous_max_abs_error_upper_bound_eV": box_error + err_cell,
                    "continuous_min_upper_band_distance_from_filling_level_lower_bound_eV":
                        float(np.min(abs(exact[select]-ef))) - 2*mol_cell}
        # The filling quantile moves by at most mol_cell when replacing every
        # band value on the torus by the nearest mesh value (same weights).
        # Include this allowance in addition to the motion of E3/E4 themselves.
        expanded_shell = abs(exact-ef) <= SHELL + 2*mol_cell
        table.update({
            "band_extrema": extrema(e, grid),
            "min_subspace_squared_principal_overlap": float(principal.min()),
            "min_subspace_squared_principal_overlap_in_shell_at_k": float(principal[shell.any(axis=-1)].min()),
            "max_discarded_coupling_spectral_norm_eV": float(norm.max()),
            "max_discarded_coupling_spectral_norm_in_shell_at_k_eV": float(norm[shell.any(axis=-1)].max()),
            "max_upper_pair_splitting_eV_on_zone_edges": {
                "molecular_ka_pi": maxabs(exact[0, :, 1]-exact[0, :, 0]),
                "molecular_kc_pi": maxabs(exact[:, 0, 1]-exact[:, 0, 0]),
                "projected_ka_pi": maxabs(dimer[0, :, 1]-dimer[0, :, 0]),
                "projected_kc_pi": maxabs(dimer[:, 0, 1]-dimer[:, 0, 0]),
            },
            "max_abs_projection_error_eV_on_zone_edges": {
                "ka_pi": maxabs(delta[0, :, :]), "kc_pi": maxabs(delta[:, 0, :]),
            },
            "maximum_error_eV_in_sampled_corner_abs_ka_kc_ge_3pi_over_4": maxabs(
                delta[(abs(x) >= .75*np.pi-1e-12) & (abs(y) >= .75*np.pi-1e-12)]
            ),
            "shell_momentum_bins": zones(grid, abs(delta), centered, shell),
            "continuous_gap_lower_bounds_eV": {
                "direct": table["min_direct_gap_eV"] - 2*mol_cell,
                "indirect": table["indirect_gap_eV"] - 2*mol_cell,
            },
            "nearest_mesh_eigenvalue_bound_eV": {"molecular": mol_cell, "projected": dimer_cell},
            "continuous_raw_abs_error_lower_bound_in_exact_shell_eV": (
                float(np.min(abs(delta[expanded_shell]))) - err_cell),
            "boxes_by_halfwidth_over_pi_in_each_component": boxes,
        })
        for name, i, j in (("Gamma", n//2, n//2), ("X", 0, n//2),
                           ("S", 0, 0), ("Z", n//2, 0)):
            table.setdefault("special_points", {})[name] = {
                "molecular_bands_eV": e[i, j].tolist(), "dimer_bands_eV": dimer[i, j].tolist()}
    return table


def audit():
    raw = SOURCE.read_bytes()
    check(sha256(raw).hexdigest() == SOURCE_SHA256, "Archived Mori input has changed.")
    data = json.loads(raw)
    check(data["molecular_basis"] == ["A1", "A2", "B1", "B2"]
          and data["dimer_basis"] == ["A", "B"], "Unexpected archived basis.")
    rows = []
    for row in data["rows"]:
        t, label = row["temperature_K"], row["conformer"]
        if (t, label) not in ((298, "A"), (298, "B"), (100, "ordered")):
            continue
        d0 = row["measured"]["10_bohr"]
        m, d = (blocks(d0[k]) for k in ("molecular_blocks", "projected_dimer_blocks"))
        p, q = projector(m)
        checks = algebra_checks(m, d, p, q)
        meshes = [mesh(m, d, p, q, n, n == GRIDS[-1]) for n in GRIDS]
        rows.append({"temperature_K": t, "conformer": label, "algebra_checks": checks,
                     "unfolded_signed_terms_eV": {"site_energy": float(d[0, 0][0, 0]),
                                                  "stack": float(d[0, 1][0, 0]),
                                                  "diagonal": float(d[0, 0][0, 1])},
                     "meshes": meshes})
    check(len(rows) == 3, "Incomplete endpoint branches.")
    return {"source_sha256": SOURCE_SHA256, "cutoff_bohr_archived": 10,
            "spectral_metric": "orthonormal effective model (S=I), no refit",
            "exact_shell_halfwidth_eV": SHELL,
            "bins_are_quartiles_of_abs_ka_kc_over_pi": [0, .25, .5, .75, 1],
            "rows": rows}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.parse_args()
    print(json.dumps(audit(), indent=2))


if __name__ == "__main__":
    main()

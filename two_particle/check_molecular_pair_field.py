"""Molecular electric-field preflight, using only static zero-field operators."""

import argparse
from hashlib import sha256
import json
from math import pi

import numpy as np
from scipy.integrate import cumulative_simpson
from threadpoolctl import threadpool_limits

from ambient_cooling.run_band_projection_audit import bloch, check
from two_particle.check_molecular_pair_spectrum import ROOT, inputs, maxabs
from two_particle.molecular_pair_spectrum import Bands, Kernel, relative
from two_particle.plot_molecular_pair_spectrum import verify
from two_particle.run_molecular_pair_spectrum import digest, guesses, js


OUT = ROOT/"data"/"molecular_pair_dynamics"/"field_preflight"
INITIAL = OUT.with_name("field_preflight_initial_units")
PROTOCOL = ROOT/"MOLECULAR_PAIR_FIELD_PROTOCOL.md"
BASE_MANIFEST = ROOT/"two_particle"/"molecular_pair_spectrum.sha256"
STEPS = 384
ARCS = {"short": STEPS//8, "full": STEPS}
DIRECTIONS = {"a": np.array([1, 0]), "c": np.array([0, 1]), "diagonal": np.array([1, 1])}


def polar(a):
    u, s, vh = np.linalg.svd(a)
    return u@vh, float(np.min(s)**2)


def gradients(h, tau):
    delta = tau[None, :, :]-tau[:, None, :]
    return [{r: 1j*(r[j]+delta[:, :, j])*m for r, m in h.items()} for j in range(2)]


def derivative_check(h, tau, deriv, direction):
    # Direct finite difference in the physical orbital gauge, not in the
    # site-cell-only convention. Test off-diagonal entries too.
    q = np.array([[.36, -.8], [1.1, .58], [-.72, 2.31]])
    eps = 1e-6

    def physical(k):
        d = np.exp(1j*k@tau.T)
        return d.conj()[..., :, None]*bloch(h, *k.T)*d[..., None, :]

    d = np.exp(1j*q@tau.T)
    analytical = -pi*sum(v*bloch(b, *q.T) for v, b in zip(direction, deriv, strict=True))
    analytical = d.conj()[..., :, None]*analytical*d[..., None, :]
    return maxabs((physical(q-pi*eps*direction)-physical(q+pi*eps*direction))/(2*eps)-analytical)


def site_phase(tau, k):
    avg = (tau[:, None]+tau[None, :])/2
    return np.exp(-2j*pi*(avg@k))


def point(b, k, w, u, deriv, direction):
    state = Kernel(b, k, w).solve(u, guesses(b.h, k[None], u)[0], real=True)
    z = state.pop("state")
    check(np.all(state["resolved"]), "Bound group no longer resolves as four states.")
    n = b.n
    p = relative(n)[0]
    q, qp = pi*k+p, pi*k-p
    wave = np.fft.fft2(z, axes=(0, 1), norm="ortho").reshape(n*n, 4, 4, 4).transpose(0, 3, 1, 2)
    v = wave.transpose(0, 2, 3, 1).reshape(-1, 4)

    def moved(blocks):
        a = bloch(blocks, *q.T)[:, None]
        c = bloch(blocks, *qp.T)[:, None]
        y = a@wave + wave@c.swapaxes(-2, -1)
        return y.transpose(0, 2, 3, 1).reshape(-1, 4)/2

    acted = [moved(blocks) for blocks in deriv]   # derivatives wrt K phase in radians
    path_action = -2*pi*sum(f*y for f, y in zip(direction, acted, strict=True))
    operators = np.asarray([v.conj().T@y for y in [*acted, path_action]])
    check(maxabs(operators-operators.swapaxes(-2, -1).conj()) < 1e-10*w, "Non-Hermitian coupling.")
    outside = path_action-v@operators[2]
    record = {k: state[k] for k in ("E", "E_residue", "contact", "residual", "edge")}
    return record | {"operator": operators, "out_of_group_frobenius_eV": float(np.linalg.norm(outside))}, z


def compare_mesh(lo, hi, x, y):
    # Put both sets of four columns in the same gauge and finite overlap box
    # before comparing the projected operator, including degenerate pairs.
    crop = np.fft.fftshift(y, axes=(0, 1))[16:48, 16:48]
    a = np.fft.fftshift(x, axes=(0, 1)).reshape(-1, 4)
    t, sv = polar(a.conj().T@crop.reshape(-1, 4))
    return (maxabs(lo["E"]-hi["E"]),
            max(np.linalg.norm(t.conj().T@a@t-b, 2)
                for a, b in zip(lo["operator"], hi["operator"], strict=True)),
            abs(lo["out_of_group_frobenius_eV"]-hi["out_of_group_frobenius_eV"]), sv)


def forecast(raw, direction, axes, end, stride):
    idx = np.arange(0, end+1, stride)
    s = idx/STEPS
    de = raw["E"][idx, 0]-raw["E"][0, 0]
    vector = direction/axes
    norm = np.linalg.norm(vector)
    epar = vector/norm
    eperp = np.array([-epar[1], epar[0]])
    # hbar times the Cartesian group velocity, with physical reciprocal axes.
    v = raw["operator"][idx, :2, 0, 0].real*axes
    expected = -de/(2*norm)
    # s is a fraction of a cycle: hbar ds/dt=F/pi, not 2F.
    integrated = cumulative_simpson(pi*v, x=s, axis=0, initial=0.)
    xpar = integrated@epar
    return {"longitudinal": expected, "transverse_dispersion": integrated@eperp,
            "max_integral_discrepancy_eV_A": maxabs(expected-xpar),
            "energy_range_eV": float(np.ptp(de))}


def evaluate_arcs(high, direction, axes, w, rec):
    gap = np.diff(high["E"], axis=1)[:, 0]
    lip = rec["rank1_gap_lipschitz_allowance_eV"]
    cont_bound = rec["certified_continuum_bound_eV"]
    ok = rec["group_preflight_passed"]
    result = {}
    for name, end in ARCS.items():
        lo = gap[:end+1].min()-lip-2*rec["mesh_energy_error_eV"]
        cout = high["out_of_group_frobenius_eV"][:end+1].max()
        row = {"single_band_centerline_passed": False, "minimum_rank1_gap_eV": gap[:end+1].min(),
               "minimum_rank1_gap_s": int(np.argmin(gap[:end+1]))/STEPS, "rank1_gap_guarded_eV": lo,
               "ranked_lowest_energy_range_eV": np.ptp(high["E"][:end+1, 0]),
               "out_of_group_coupling_max_eV": cout,
               "group_F_scale_eV_not_registered": .05*pi*cont_bound**2/cout}
        if ok and lo > 1e-3*w:
            a, b0 = [forecast(high, direction, axes, end, stride) for stride in (1, 2)]
            error = max(a["max_integral_discrepancy_eV_A"], b0["max_integral_discrepancy_eV_A"],
                        maxabs(a["longitudinal"][::2]-b0["longitudinal"]),
                        abs(np.ptp(a["longitudinal"])-np.ptp(b0["longitudinal"])))
            row["velocity_integral_and_mesh_error_eV_A"] = error
            if error <= 1e-3:
                coupled = np.linalg.norm(high["operator"][:end+1, 2, 1:, 0], axis=1)
                row.update({"single_band_centerline_passed": True,
                            "endpoint_longitudinal_times_F_eV_A": a["longitudinal"][-1],
                            "peak_to_peak_times_F_eV_A": float(np.ptp(a["longitudinal"])),
                            "endpoint_transverse_dispersion_times_F_eV_A": a["transverse_dispersion"][-1],
                            "rank1_to_other_bound_coupling_max_eV": float(coupled.max()),
                            "rank1_F_scale_eV_not_registered": .05*pi*lo**2/max(coupled)})
                high[f"{name}_longitudinal_times_F"] = a["longitudinal"]
                high[f"{name}_transverse_dispersion_times_F"] = a["transverse_dispersion"]
        result[name] = row
    return result


def trace(h, w, u, tau, axes, direction, cont_bound):
    b = {n: Bands(h, n) for n in (32, 64)}
    deriv = gradients(h, tau)
    deriv_error = derivative_check(h, tau, deriv, direction)
    se = {n: [] for n in b}
    prev = {n: [] for n in b}
    fine, coarse, errors, start = {n: [] for n in b}, {n: [] for n in b}, [], {}
    for j in range(STEPS+1):
        k = -(j/STEPS)*direction
        items = {}
        for n in b:
            rec, z = point(b[n], k, w, u, deriv, direction)
            se[n].append(rec)
            f = (site_phase(tau, k)[None, None, :, :, None]*z).reshape(-1, 4)
            if j:
                fine[n].append(prev[n][-1].conj().T@f)
            if j and j % 2 == 0:
                coarse[n].append(prev[n][-2].conj().T@f)
            prev[n] = (prev[n]+[f])[-2:]
            if not j:
                start[n] = f
            items[n] = (rec, z)
        errors.append(compare_mesh(items[32][0], items[64][0], items[32][1], items[64][1]))
    # A K -> K - 2πd cycle relabels relative momentum by -πd.
    def seam(n):
        cell = np.arange(n)
        phase = (-1.)**(direction[0]*cell[:, None]+direction[1]*cell[None, :])
        sewing = phase[:, :, None, None]*site_phase(tau, -direction)
        sewn = sewing[..., None]*start[n].reshape(n, n, 4, 4, 4)
        return polar(sewn.reshape(-1, 4).conj().T@prev[n][-1])[1]

    seams = {n: seam(n) for n in b}
    raw = {n: {key: np.stack([d[key] for d in v]) for key in v[0]} for n, v in se.items()}
    errs = np.asarray(errors)
    err = errs[:, :3].max(axis=0)
    sv = {n: np.array([polar(a)[1] for a in fine[n]]) for n in b}
    sv_coarse = {n: np.array([polar(a)[1] for a in coarse[n]]) for n in b}
    ok = (err[0] <= 1e-8*w and max(err[1:]) <= 1e-6 and np.min(errs[:, 3]) >= 1-1e-9
          and min(v.min() for v in sv.values()) >= .99
          and max(abs(v-1) for v in seams.values()) <= 1e-9 and deriv_error < 1e-8*w)
    high = raw[64]
    path_norm = sum(abs(direction@r)*np.linalg.norm(m, 2) for r, m in h.items())
    lip = 2*pi*path_norm/STEPS
    rec = {"group_preflight_passed": ok, "derivative_error_eV": deriv_error,
           "mesh_energy_error_eV": err[0], "mesh_projected_operator_error_eV": err[1],
           "mesh_group_coupling_error_eV": err[2], "min_mesh_projector_overlap_squared": errs[:, 3].min(),
           "min_neighbor_overlap_squared": {n: v.min() for n, v in sv.items()},
           "min_neighbor_overlap_squared_coarse": {n: v.min() for n, v in sv_coarse.items()},
           "sewn_overlap_squared": seams, "rank1_gap_lipschitz_allowance_eV": lip,
           "certified_continuum_bound_eV": cont_bound}
    rec["arcs"] = evaluate_arcs(high, direction, axes, w, rec)
    arrays = {"s": np.arange(STEPS+1)/STEPS, "mesh_errors_and_overlap": errs}
    for n, p in raw.items():
        arrays.update({f"q{n}_{key}": val for key, val in p.items()})
        for name, links in (("fine", fine[n]), ("coarse", coarse[n])):
            arrays[f"q{n}_{name}_links"] = np.asarray(links)
            arrays[f"q{n}_{name}_polar"] = np.stack([polar(x)[0] for x in links])
    return rec, arrays


def write_summary(summary):
    (OUT/"results.json").write_text(json.dumps(js(summary), indent=2, allow_nan=False)+"\n")
    (OUT/"SHA256SUMS").write_text("".join(f"{sha256(x.read_bytes()).hexdigest()}  {x.name}\n"
                                        for x in sorted(OUT.iterdir())))


def replay():
    """Apply the documented cycles/radians correction without any eigensolves."""
    for line in (INITIAL/"SHA256SUMS").read_text().splitlines():
        sha, file = line.split("  ")
        check(digest(INITIAL/file) == sha, f"Altered original preflight: {file}")
    summary = json.loads((INITIAL/"results.json").read_text())
    check(summary["zero_field_manifest_sha256"] == digest(BASE_MANIFEST), "Zero-field reference changed.")
    check(summary["protocol_sha256"] == digest(INITIAL.with_name("field_preflight_initial_protocol.md")),
          "Original protocol record changed.")
    summary["initial_run_manifest_sha256"] = digest(INITIAL/"SHA256SUMS")
    summary["initial_protocol_sha256"] = summary["protocol_sha256"]
    summary["protocol_sha256"] = digest(PROTOCOL)
    w, axes = summary["W_eV"], np.asarray(summary["axes_A"])
    OUT.mkdir()
    for arm, traces in summary["model"].items():
        for label, rec in traces.items():
            f = f"{arm}_{label}.npz"
            with np.load(INITIAL/f, allow_pickle=False) as z:
                raw = dict(z)
            prefix = "q64_"
            high = {k.removeprefix(prefix): v for k, v in raw.items() if k.startswith(prefix)}
            rec["initial_units_short_error_eV_A"] = rec["arcs"]["short"]["velocity_integral_and_mesh_error_eV_A"]
            rec["arcs"] = evaluate_arcs(high, DIRECTIONS[label], axes, w, rec)
            raw.update({prefix+k: v for k, v in high.items()})
            np.savez_compressed(OUT/f, **raw)
    write_summary(summary)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--replay-units", action="store_true", help="Recompute forecasts from the first static archive.")
    args = parser.parse_args()
    check(not OUT.exists(), "Use a fresh field preflight archive.")
    if args.replay_units:
        replay()
        return
    for line in BASE_MANIFEST.read_text().splitlines():
        sha, file = line.split("  ")
        check(digest(ROOT/file) == sha, f"Altered zero-field record: {file}")
    saved = verify()
    w, u = saved["W_eV"], saved["runs"]["nominal"]["U2"]["U_eV"]
    check(abs(u-2.36119564) < 1e-14, "Common U changed.")
    tau, axes = np.asarray(saved["centroids_fractional_ac"]), np.asarray(saved["cell_axes_A"])
    OUT.mkdir()
    with threadpool_limits(limits=1):
        h, raw, _ = inputs()
        matched = {r: saved["b2_bandwidth_scale"]*t for r, t in raw.items()}
        result = {}
        for name, t in (("nominal", h), ("raw", raw), ("matched", matched)):
            gap = saved["runs"][name]["U2"]["isolation"]["contact_only_global_gap_lower_eV"]
            result[name] = {}
            for label, v in DIRECTIONS.items():
                rec, arrays = trace(t, w, u, tau, axes, v, gap)
                result[name][label] = rec
                np.savez_compressed(OUT/f"{name}_{label}.npz", **arrays)
                print(name, label, js(rec), flush=True)
    summary = {"protocol_sha256": digest(PROTOCOL), "zero_field_manifest_sha256": digest(BASE_MANIFEST),
               "U_eV": u, "W_eV": w, "axes_A": axes, "tau_ac": tau, "model": result}
    write_summary(summary)


if __name__ == "__main__":
    main()

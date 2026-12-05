"""Bounded one-case qualification. Never launches production or controls."""

import json
from math import pi

import numpy as np
from scipy.integrate import cumulative_simpson, solve_ivp
from threadpoolctl import threadpool_limits

from ambient_cooling.run_band_projection_audit import check
from two_particle.check_molecular_pair_short_arc import BASE, OUT as PACKET, context, quad_rule, verify_manifest
from two_particle.check_molecular_pair_spectrum import ROOT, maxabs
from two_particle.molecular_pair_spectrum import E_DIAG, distances, relative
from two_particle.run_molecular_pair_short_arc import (
    A, B, SQ3, Hamiltonian, Instantaneous, diagnostics, exponential, polynomial, stats,
)
from two_particle.run_molecular_pair_spectrum import digest, js


OUT = BASE/"propagation_qualification"
PROTOCOL = ROOT/"MOLECULAR_PAIR_PROPAGATION_QUALIFICATION_PROTOCOL.md"
ORIGINAL = ROOT/"two_particle"/"molecular_pair_short_arc.sha256"
F = .0002
DIRECTION = np.array([1, 0])
CLOCK = np.linspace(0, 1/8, 257)
LEVELS = (256, 512, 1024, 2048, 4096)
BINS = np.array([0, 2, 5, 10, 20, 40, 60, 80, 120, 180, 260, 400, 600, np.inf])
GAUGES = ("peierls", "scalar")


class Literal:
    """Independent two-leg assembly for the DOP853 and differential tests."""
    def __init__(self, h, u, k, tau, n):
        q = relative(n)[0]
        plus = pi*k[:, None, :]+q
        minus = pi*k[:, None, :]-q
        self.ct = np.asarray([1j*(r[0]+tau[None, :, 0]-tau[:, None, 0])*t for r, t in h.items()])
        self.shift = tau[:, None, 0]+tau[None, :, 0]
        self.cell_disp = np.asarray(list(h))[:, 0, None, None]
        self.disp = self.cell_disp+tau[None, :, 0]-tau[:, None, 0]
        self.terms = np.asarray(list(h.values()))
        self.base = [np.exp(1j*kleg@np.array(list(h)).T) for kleg in (plus, minus)]
        self.u, self.n = u, n

    def matrix(self, s, scalar, current=False):
        angle = self.cell_disp if scalar else self.disp
        terms = (self.ct if current else self.terms)*np.exp(-1j*pi*s*angle)
        return [(b@terms.reshape(-1, 16)).reshape(*b.shape[:-1], 4, 4) for b in self.base]

    def apply(self, s, z, scalar):
        a, b = self.matrix(s, scalar)
        out = np.einsum("bqij,bqjl->bqil", a, z)+np.einsum("bqij,bqlj->bqil", z, b)
        out[:, :, E_DIAG, E_DIAG] += (self.u/self.n**2)*z[:, :, E_DIAG, E_DIAG].sum(axis=1)[:, None]
        if scalar:
            out += F*self.shift*z
        return out

    def scaled_current(self, s, z, scalar, weights, axis):
        a, b = self.matrix(s, scalar, current=True)
        dz = a@z+z@b.swapaxes(-2, -1)
        return .5*pi*axis*float(weights@np.sum((z.conj()*dz).real, axis=(1, 2, 3)))


def differential(h, u, k, tau):
    r = Literal(h, u, k, tau, 8)
    g = lambda s: np.exp(1j*pi*s*r.shift)
    p = Hamiltonian(h, u, tau, DIRECTION, F, k, 8, False)
    c = Hamiltonian(h, u, tau, DIRECTION, F, k, 8, True)
    rng = np.random.default_rng(251125)
    rows = []
    for s in np.linspace(0, 1/8, 5):
        v = rng.normal(size=(len(k), 64, 4, 4))+1j*rng.normal(size=(len(k), 64, 4, 4))
        v /= np.linalg.norm(v)
        prop = r.apply(s, g(s)*v, False)
        cell = r.apply(s, v, True)
        fd = (g(s+2**-18)-g(s-2**-18))/(2**-17)
        matrix = np.linalg.norm(prop-g(s)*cell+F*r.shift*g(s)*v)
        time = np.linalg.norm(prop-g(s)*cell-1j*F/pi*fd*v)
        cross = max(np.linalg.norm(r.apply(s, v, a.scalar)-a.action(a.one(s))(v)) for a in (p, c))
        rows.append({"s": s, "operator_norm_eV": matrix, "differential_norm_eV": time,
                     "literal_vs_original_norm_eV": cross})
    return rows


def one_score(kin, inst, s, z, weights, axes, geom, radial):
    basis = inst.at(s)
    d = diagnostics(kin, s, z, basis, weights, kin.n, axes, geom)
    if not radial:
        return d, None, None
    cell = z if kin.scalar else z*kin.temporal_phase(s).conj()
    a = np.einsum("bqijr,bqij->br", basis.conj(), cell)
    tail = cell-np.einsum("bqijr,br->bqij", basis, a)
    stats_radial = []
    for x in (cell, tail):
        psi = np.fft.ifft2(x.reshape(len(weights), kin.n, kin.n, 4, 4), axes=(1, 2), norm="ortho")
        p = np.sum(weights[:, None, None, None, None]*abs(psi)**2, axis=0)
        hist = np.histogram(geom[0].ravel(), BINS, weights=p.ravel())[0]
        check(maxabs(np.array(hist.sum()-p.sum())) < 1e-10, "Radial histogram not normalized.")
        stats_radial.append(hist)
    return d, stats_radial[0], stats_radial[1]


def gauge_metrics(psi, other, traces, displacement):
    a, b = (np.asarray(x).reshape(len(x), len(x[0]), -1) for x in (psi, other))
    ab = np.sum(a.conj()*b, axis=(1, 2))
    phase = np.exp(-1j*np.angle(ab))
    diff = a-b
    return {"state_norm": float(np.max(np.linalg.norm(diff.reshape(len(a), -1), axis=1))),
            "fibre_norm": float(np.max(np.linalg.norm(diff, axis=2))),
            "phase_aligned_state_norm": float(np.max(np.linalg.norm((a-b*phase[:, None, None]).reshape(len(a), -1), axis=1))),
            "population": maxabs(traces[0][:, 1:3]-traces[1][:, 1:3]),
            "displacement_eV_A": maxabs(displacement[0]-displacement[1])}


def dop(h, w, u, tau, axes, k, p, inst, tol, scalar):
    n = 8
    scalar_kin = Hamiltonian(h, u, tau, DIRECTION, F, k, n, scalar)
    op = Literal(h, u, k, tau, n)
    initial = inst.initial(inst.at(0.))
    shape = initial.shape
    x0 = np.r_[initial.ravel(), 0j]
    geom = distances(n, tuple(tau.ravel()), tuple(axes))

    def rhs(s, pack):
        z = pack[:-1].reshape(shape)
        hz = op.apply(s, z, scalar)-u*z
        return np.r_[(-1j*pi/F*hz).ravel(), op.scaled_current(s, z, scalar, p, axes[0])]

    out = solve_ivp(rhs, (0, 1/8), x0, method="DOP853", rtol=tol[0], atol=tol[1], t_eval=CLOCK,
                    max_step=1/1024)
    check(out.success, "Full-space DOP853 integration failed.")
    raw = out.y[:-1].T.reshape((len(CLOCK),)+shape)
    rows, wave = [], []
    for s, z in zip(CLOCK, raw, strict=True):
        score, *_ = one_score(scalar_kin, inst, s, z, p, axes, geom, False)
        rows.append(score)
        # Undo the extra fixed shift, not a fitted phase. Transform the scalar wavefunction.
        wave.append(z*np.exp(-1j*pi/F*s*u/2)*(scalar_kin.temporal_phase(s) if scalar else 1))
    return {"score": np.asarray(rows), "state": np.asarray(wave), "current": out.y[-1].real,
            "evals": out.nfev}


def integrate(h, u, tau, axes, k, p, inst, n, steps, gauges, keep, radial=True):
    """Original CF4, with streaming microstep currents and fixed output scoring."""
    T = {g: Hamiltonian(h, u, tau, DIRECTION, F, k, n, g == "scalar") for g in gauges}
    s = np.linspace(0, 1/8, steps+1)
    stride = steps//256
    dt = pi*s[1]/F
    dgeom = distances(n, tuple(tau.ravel()), tuple(axes))
    initial = inst.initial(inst.at(0.))
    q = {g: initial.copy() for g in gauges}
    wave = {g: [] for g in gauges} if keep else None
    micro = {g: [] for g in gauges}
    rows = {g: [] for g in gauges}
    radial_rows, tail_rows, pair_metrics = [], [], []
    shift = u/2
    rad = {g: (abs(A)+abs(B))*(2*sum(np.linalg.norm(t, 2) for t in h.values())+shift+
                               maxabs(kin.field_offset)) for g, kin in T.items()}
    coeff = {g: polynomial(dt*r) for g, r in rad.items()}
    for j, x in enumerate(s):
        score = j % stride == 0
        if score:
            blobs = {}
        for g, kin in T.items():
            z = q[g]
            if score:
                d, tot, tail = one_score(kin, inst, x, z, p, axes, dgeom, radial and g == "peierls")
                rows[g].append(d)
                micro[g].append(pi*d[6])
                blobs[g] = z*kin.temporal_phase(x) if kin.scalar else z
                if keep:
                    wave[g].append(blobs[g].copy())
                if tot is not None:
                    radial_rows.append(tot)
                    tail_rows.append(tail)
            else:
                v = kin.action(kin.one(x, 0), velocity=True)(z)
                micro[g].append(pi*axes[0]*(p@np.sum((z.conj()*v).real, axis=(1, 2, 3))))
            if j < steps:
                mid = (x+s[j+1])/2
                off = SQ3*s[1]/6
                a, b = kin.one(mid-off), kin.one(mid+off)
                for ca, cb in ((B, A), (A, B)):
                    z = exponential(kin.action(ca*a+cb*b, .5), z, shift/2, rad[g], coeff[g])
                q[g] = z
        if score and len(gauges) == 2:
            a, b = (blobs[g] for g in GAUGES)
            d = np.linalg.norm((a-b).reshape(len(k), -1), axis=1)
            align = np.exp(-1j*np.angle(np.vdot(a, b)))
            pair_metrics.append([np.linalg.norm(d), d.max(), np.linalg.norm(a-align*b)])
    archive = {"radial_bins_A": BINS, "s": CLOCK, "micro_s": s, "initial": initial, "final_peierls": q["peierls"]}
    measure = {}
    for g in gauges:
        row, v = np.asarray(rows[g]), np.asarray(micro[g])
        dense = cumulative_simpson(v, x=s, initial=0.)[::stride]
        coarse = cumulative_simpson(v[::stride], x=CLOCK, initial=0.)
        half = cumulative_simpson(v[::2], x=s[::2], initial=0.)
        hi = cumulative_simpson(v, x=s, initial=0.)
        energy = -(row[:, 5]-row[0, 5])*axes[0]/2
        # Compare identical propagated solutions; no second state trajectory enters this quadrature score.
        for key, value in (("score", row), ("micro_current", v), ("dense", dense), ("coarse", coarse), ("energy", energy)):
            archive[g+"_"+key] = value
        measure[g] = {"fine_energy_closure_eV_A": maxabs(dense-energy), "fixed_grid_energy_closure_eV_A": maxabs(coarse-energy),
                      "fixed_vs_fine_current_eV_A": maxabs(coarse-dense), "half_vs_fine_current_eV_A": maxabs(half-hi[::2]),
                      "chebyshev_terms": len(coeff[g])}
    if len(gauges) == 2:
        g = np.asarray(pair_metrics)
        a, b = (archive[x+"_score"] for x in gauges)
        measure["gauge"] = dict(zip(("state_norm", "fibre_norm", "phase_aligned_state_norm"), g.max(axis=0), strict=True))
        measure["gauge"].update(population=maxabs(a[:, 1:3]-b[:, 1:3]),
                                displacement_eV_A=maxabs(archive["peierls_dense"]-archive["scalar_dense"]))
        archive["gauge_errors"] = g
        archive["final_scalar"] = q["scalar"]
    if radial:
        archive["total_hist"] = np.asarray(radial_rows)
        archive["outside_group_hist"] = np.asarray(tail_rows)
    return archive, measure, None if wave is None else {g: np.asarray(x) for g, x in wave.items()}


def originals_gate(run, forecast):
    x = {g: stats({"trace": run[g+"_score"], "long_eV_A": run[g+"_dense"],
                   "energy_eV_A": run[g+"_energy"]}, forecast) for g in GAUGES if g+"_score" in run}
    for t in x.values():
        t["except_seam_passed"] = bool(t["initial_lowest"] >= .9999 and t["lowest_min"] >= .99 and t["bound_min"] >= .999
                                        and t["norm_err"] < 1e-9 and t["rms_max_A"] <= 2 and
                                        t["rms_max_A"]-t["rms_initial_A"] <= .5 and t["relative_trace_error"] < .01)
    return x


def stage_a(h, w, u, tau, axes, k, p):
    identity = differential(h, u, k, tau)
    if any(max(float(v) for k, v in r.items() if k != "s") >= 1e-12 for r in identity):
        return {"passed": False, "differential": identity}
    base = Instantaneous(h, w, u, k, 8, DIRECTION, tau)
    low = [dop(h, w, u, tau, axes, k, p, base, (2e-10, 2e-12), g == "scalar") for g in GAUGES]
    hi = [dop(h, w, u, tau, axes, k, p, base, (2e-12, 2e-14), g == "scalar") for g in GAUGES]
    state_change = max(np.max(np.linalg.norm((a["state"]-b["state"]).reshape(len(CLOCK), -1), axis=1))
                       for a, b in zip(low, hi, strict=True))
    current_change = max(maxabs(a["current"]-b["current"]) for a, b in zip(low, hi, strict=True))
    g = gauge_metrics(*(x["state"] for x in hi), [x["score"] for x in hi], [x["current"] for x in hi])
    archive, cf, vectors = integrate(h, u, tau, axes, k, p, base, 8, 256, GAUGES, True)
    cf_dop = {name: gauge_metrics(vectors[name], x["state"], [archive[name+"_score"], x["score"]],
                                  [archive[name+"_dense"], x["current"]]) for name, x in zip(GAUGES, hi, strict=True)}
    for name, item in zip(GAUGES, hi, strict=True):
        archive[name+"_dop_score"] = item["score"]
        archive[name+"_dop_current"] = item["current"]
        archive[name+"_dop_state_snapshots"] = item["state"][::32]
    np.savez_compressed(OUT/"stage_a.npz", **archive)
    return {"passed": bool(g["state_norm"] < 1e-5 and g["population"] < 1e-6 and state_change < 1e-7 and current_change < 1e-7),
            "differential": identity, "dop853_gauge": g, "dop853_refinement_state_norm": state_change,
            "dop853_refinement_current_eV_A": current_change, "dop853_evaluations": [[a["evals"] for a in v] for v in (low, hi)],
            "cf4_256_gauge": cf["gauge"], "cf4_256_vs_dop853": cf_dop}


def time_stage(h, w, u, tau, axes, k, p, forecast, static_error, packet_error, budget):
    inst = Instantaneous(h, w, u, k, 16, DIRECTION, tau)
    old, oldwave, results, previous, nondecrease = None, None, {}, None, 0
    for nstep in LEVELS:
        run, d, wave = integrate(h, u, tau, axes, k, p, inst, 16, nstep, GAUGES, True)
        d["physical"] = originals_gate(run, forecast)
        d["except_seam_passed"] = bool(all(x["except_seam_passed"] for x in d["physical"].values()) and
                                       d["gauge"]["state_norm"] < 1e-5 and d["gauge"]["population"] < 1e-6)
        if old is not None:
            change = max(maxabs(run[g+"_dense"]-old[g+"_dense"]) for g in GAUGES)
            d["step_change_eV_A"] = change
            d["same_gauge_state_change_norm"] = max(
                np.max(np.linalg.norm((wave[g]-oldwave[g]).reshape(len(CLOCK), -1), axis=1)) for g in GAUGES)
            error = (change+d["gauge"]["displacement_eV_A"]+max(d[g]["fine_energy_closure_eV_A"] for g in GAUGES)
                     +max(d[g]["half_vs_fine_current_eV_A"] for g in GAUGES)+static_error+packet_error)
            d["time_numerical_budget_eV_A"] = error
        results[str(nstep)] = d
        np.savez_compressed(OUT/f"time_{nstep}.npz", **run)
        print("B", nstep, js(d), flush=True)
        scale = (d["gauge"]["state_norm"], max(d[g]["fine_energy_closure_eV_A"] for g in GAUGES))
        failed = previous is not None and any(x >= y and x > tol for x, y, tol in
                                               zip(scale, previous, (1e-5, budget), strict=True))
        nondecrease = nondecrease+1 if failed else 0
        old, oldwave, previous = run, wave, scale
        if nondecrease >= 2:
            return {"passed": False, "levels": results, "stop": "two consecutive above-tolerance nondecreases"}, old
    accepted = all(results[str(n)]["except_seam_passed"] for n in LEVELS[-2:])
    error = results[str(LEVELS[-1])]["time_numerical_budget_eV_A"]
    return {"passed": bool(accepted and error < budget), "levels": results}, old


def radial_info(run):
    result = {}
    for tag in ("total", "outside_group"):
        x = run[tag+"_hist"]
        result[tag] = {"max_outside_A": {str(i): np.max(x[:, np.flatnonzero(BINS == i)[0]:].sum(axis=1))
                                         for i in (10, 20, 40, 60)}, "peak_mass": np.max(x.sum(axis=1)),
                       "minimum_mass": np.min(x.sum(axis=1))}
    return result


def box_stage(h, w, u, tau, axes, k, p, forecast, first, budget, time_error):
    boxes = {16: first}
    results = {"16": radial_info(first)}
    for n in (32, 64):
        inst = Instantaneous(h, w, u, k, n, DIRECTION, tau)
        box, d, _ = integrate(h, u, tau, axes, k, p, inst, n, LEVELS[-1], ("peierls",), False)
        d["physical"] = originals_gate(box, forecast)["peierls"]
        results[str(n)] = d | radial_info(box)
        boxes[n] = box
        np.savez_compressed(OUT/f"box_{n}.npz", **box)
        print("C", n, js(results[str(n)]), flush=True)
    comparisons = {}
    for a, b in ((16, 32), (32, 64)):
        x, y = boxes[a], boxes[b]
        c = {tag+"_L1": np.max(np.sum(abs(x[tag+"_hist"]-y[tag+"_hist"]), axis=1)) for tag in ("total", "outside_group")}
        c["displacement_eV_A"] = maxabs(x["peierls_dense"]-y["peierls_dense"])
        c["outside_group_relative_to_peak_mass"] = c["outside_group_L1"]/results[str(b)]["outside_group"]["peak_mass"]
        comparisons[f"{a}_{b}"] = c
    final = comparisons["32_64"]
    final_budget = time_error+final["displacement_eV_A"]
    ok = all(results[str(n)]["physical"]["physics_passed"] for n in (32, 64))
    return {"passed": bool(ok and final_budget < budget and max(final["total_L1"], final["outside_group_L1"]) < 1e-7),
            "box": results, "comparisons": comparisons, "final_numerical_budget_eV_A": final_budget,
            "outside_group_shape_10pct_passed": bool(final["outside_group_relative_to_peak_mass"] < .1)}


def main():
    check(not OUT.exists(), "Use a fresh propagation-qualification archive.")
    verify_manifest(ROOT, ORIGINAL)
    verify_manifest(PACKET, PACKET/"SHA256SUMS")
    old = json.loads((BASE/"evolution"/"results.json").read_text())
    rec = json.loads((PACKET/"results.json").read_text())
    with np.load(PACKET/"packet_forecasts_and_tubes.npz", allow_pickle=False) as a:
        forecast = a["nominal_a_order2"].copy()
    terms, w, u, axes, tau, _ = context()
    h = terms["nominal"]
    k, p = quad_rule(2)
    budget = .05*abs(rec["raw_contrasts"]["a"]["signed_eV_A"])
    static_error = rec["arms"]["nominal"]["a"]["prediction_static_error_eV_A"]
    packet_error = old["runs"]["nominal"]["a"]["0.20"]["packet_quadrature_error_eV_A"]
    OUT.mkdir()
    result = {"F_eV": F, "U_eV": u, "nominal_allowance_eV_A": budget, "protocol_sha256": digest(PROTOCOL),
              "historical_sha256": digest(ORIGINAL)}
    with threadpool_limits(limits=1):
        result["A"] = stage_a(h, w, u, tau, axes, k, p)
        print("A", js(result["A"]), flush=True)
        if result["A"]["passed"]:
            result["B"], first = time_stage(h, w, u, tau, axes, k, p, forecast, static_error, packet_error, budget)
            if result["B"]["passed"]:
                result["C"] = box_stage(h, w, u, tau, axes, k, p, forecast, first, budget,
                                        result["B"]["levels"]["4096"]["time_numerical_budget_eV_A"])
    print("Stages:", {key: result[key]["passed"] for key in ("A","B","C") if key in result}, flush=True)
    (OUT/"results.json").write_text(json.dumps(js(result), indent=2, allow_nan=False)+"\n")
    (OUT/"SHA256SUMS").write_text("".join(f"{digest(f)}  {f.name}\n" for f in sorted(OUT.iterdir())))


if __name__ == "__main__":
    main()

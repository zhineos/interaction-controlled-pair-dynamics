"""Run only the registered molecular-network zero-field study."""

from hashlib import sha256
import json
from time import perf_counter

import numpy as np
from threadpoolctl import threadpool_limits

from ambient_cooling.run_band_projection_audit import SOURCE_SHA256, check
from ambient_cooling.run_mori import BASIS, CORE, positions, records, transform
from two_particle.check_molecular_pair_spectrum import (
    MOMENTA, OUT as PREFLIGHT, ROOT, bandwidth, free, grid, inputs, maxabs, path_moments, triangles,
)
from two_particle.molecular_pair_spectrum import Bands, Kernel, TRIM, continuum_cap, normsum, relative, ritz, spatial


OUT = ROOT/"data"/"molecular_pair_dynamics"/"zero_field"
PROTOCOL = ROOT/"MOLECULAR_PAIR_DYNAMICS_PROTOCOL.md"
PROTOCOL_SHA = "66f20221d3cf019d8be786052ddfcc76105dab53cab37f4219cd70f17e0c1f86"
CORNER_ORDER = [0, 1, 3, 2, 0]
PATH = np.vstack([np.linspace(a, b, 16, endpoint=False) for a, b in zip(
    TRIM[CORNER_ORDER[:-1]], TRIM[CORNER_ORDER[1:]], strict=True)]+[TRIM[:1]])
FIXED = np.vstack((PATH, MOMENTA[-2:]/(2*np.pi)))
KEYS = ("E", "E_residue", "resolved", "edge", "edge_remainder", "contact", "residual", "exchange", "orthogonality",
        "orthogonality_before_Ritz")
OBS = ("contact_total", "A1", "A2", "B1", "B2", "mean_A", "rms_A", "seam")
MASS_UNIT = 7.61996423  # hbar^2 / m_e, eV Å²


def digest(p):
    return sha256(p.read_bytes()).hexdigest()


def js(x):
    if isinstance(x, dict):
        return {k: js(v) for k, v in x.items()}
    if isinstance(x, (list, tuple, np.ndarray)):
        return [js(v) for v in x]
    if isinstance(x, np.generic):
        return js(x.item())
    return None if isinstance(x, float) and not np.isfinite(x) else x


def read_preflight():
    for line in (PREFLIGHT/"SHA256SUMS").read_text().splitlines():
        sha, file = line.split("  ")
        check(digest(PREFLIGHT/file) == sha, f"Altered preflight file: {file}")
    return json.loads((PREFLIGHT/"preflight.json").read_text())


def pack(rows):
    return {key: np.stack([r[key] for r in rows]) for key in KEYS}


def guesses(h, k, u):
    a, b = path_moments(h, 2*np.pi*k)
    return u+np.linalg.eigvalsh(a/u+b/u**2)


def solve_set(b, w, points, u, real=False, pos=None, axes=None):
    guess = guesses(b.h, points, u)
    out = []
    for k, g in zip(points, guess, strict=True):
        row = Kernel(b, k, w).solve(u, g, real=real)
        if real:
            row["spatial"] = spatial(row, pos, axes)
            row.pop("state")
        out.append(row)
    return pack(out) | ({"spatial": np.stack([r["spatial"] for r in out])} if real else {})


def principal_stats(z):
    count = z["resolved"].sum(axis=1)
    common = np.all(z["resolved"], axis=0)
    e = np.where(z["resolved"], z["E"], np.nan)
    widths = np.full(4, np.nan)
    widths[common] = np.ptp(e[:, common], axis=0)
    gap = np.min(e[:, common]-z["edge"][:, None]) if np.any(common) else np.nan
    indirect = np.min(e[:, common]) if np.any(common) else np.nan
    local_gap = e-z["edge"][:, None]
    return {"min_resolved": int(count.min()), "max_resolved": int(count.max()),
            "resolved_count_histogram": np.bincount(count, minlength=5),
            "ranked_width_eV": widths, "ranked_energy_min_eV": np.min(e, axis=0),
            "ranked_energy_max_eV": np.max(e, axis=0),
            "four_band_span_eV": np.max(e)-np.min(e) if np.all(common) else np.nan,
            "min_sampled_direct_gap_uniform_ranks_eV": gap,
            "min_sampled_direct_gap_all_resolved_roots_eV": np.nanmin(local_gap) if np.any(np.isfinite(e)) else np.nan,
            "lowest_sampled_energy_uniform_ranks_eV": indirect}


def momentum_gate(a, b, w):
    wa, wb = a["ranked_width_eV"], b["ranked_width_eV"]
    ea, eb = (s["min_sampled_direct_gap_uniform_ranks_eV"] for s in (a, b))
    diff = abs(wa-wb)
    gap_delta = abs(ea-eb) if np.isfinite(ea+eb) else None
    ea, eb = (s["min_sampled_direct_gap_all_resolved_roots_eV"] for s in (a, b))
    local_delta = abs(ea-eb) if np.isfinite(ea+eb) else None
    ok = (np.array_equal(np.isfinite(wa), np.isfinite(wb)) and gap_delta is not None
          and local_delta is not None and max(np.nanmax(diff), gap_delta, local_delta) <= 1e-3*w)
    return {"passed": ok, "ranked_width_change_eV": diff, "min_gap_change_eV": gap_delta,
            "min_gap_change_all_resolved_eV": local_delta}


def zone(h, w, us, n, eps_cap):
    k = grid((n, n))[0]/n
    b = Bands(h, 32)
    g = [guesses(h, k, u) for u in us]
    weak = [u-2*eps_cap <= 1e-3*w for u in us]
    rows, bound = ([[] for _ in us] for _ in range(2))
    for i, p in enumerate(k):
        f = Kernel(b, p, w)
        for j, u in enumerate(us):
            z = f.solve(u, g[j][i], real=weak[j])
            y = ritz(z, h, p, u) if weak[j] else np.full(4, u)
            z.pop("state", None)
            rows[j].append(z)
            bound[j].append(y)
    return [(k, pack(r), np.asarray(x)) for r, x in zip(rows, bound, strict=True)]


def isolation(h, w, u, n, z, bound, eps_cap):
    overhead = 2*np.pi*np.sum(normsum(h, 1))/n
    direct = np.min(bound-(z["edge"]+z["edge_remainder"])[:, None], axis=0)-overhead
    indirect = np.min(bound, axis=0)-2*eps_cap-overhead/2
    # U is uniform in K and needs no grid Lipschitz correction.
    direct = np.maximum(direct, u-2*eps_cap)
    indirect = np.maximum(indirect, u-2*eps_cap)
    # An indirect certificate is also a direct lower bound.
    direct = np.maximum(direct, indirect)
    return {"certified_rank_count": int(np.count_nonzero(direct > 1e-3*w)),
            "ranked_direct_gap_lower_eV": direct, "ranked_indirect_gap_lower_eV": indirect,
            "K_Lipschitz_gap_allowance_eV": overhead,
            "contact_only_global_gap_lower_eV": u-2*eps_cap}


def extremum(x, typ, w):
    v = np.nanmin(x) if typ == "min" else np.nanmax(x)
    return int(np.flatnonzero(abs(x-v) <= 2e-13*w)[0])


def refine_set(k, z, w):
    e = np.where(z["resolved"], z["E"], np.nan)
    low = np.min(np.where(np.isfinite(e), e-z["edge"][:, None], np.inf), axis=1)
    critical = [extremum(low, "min", w)]
    uniform = z["resolved"].all(axis=0)
    if uniform.any():
        critical.append(extremum(np.min(e[:, uniform]-z["edge"][:, None], axis=1), "min", w))
    if not np.all(uniform):
        critical.append(int(np.argmin(z["resolved"].sum(axis=1))))
    extrema = {}
    for j in range(4):
        if np.isfinite(e[:, j]).any():
            extrema[j] = [tuple(k[extremum(e[:, j], t, w)]) for t in ("min", "max")]
    fixed = dict.fromkeys(map(tuple, FIXED))
    fixed.update(dict.fromkeys(map(tuple, k[critical])))
    fixed.update(dict.fromkeys(p for pair in extrema.values() for p in pair))
    return np.asarray(list(fixed)), extrema


def relative_gate(a, ai, b, bi, w):
    am, bm = a["resolved"][ai], b["resolved"][bi]
    same = np.array_equal(am, bm)
    keep = am & bm
    ea, eb = a["E"][ai][keep], b["E"][bi][keep]
    ga, gb = ea-a["edge"][ai], eb-b["edge"][bi]
    # At each K, the true free edge belongs to both one-sided edge intervals.
    # Compare the induced gap intervals as well as reporting raw movement.
    ra, rb = a["edge_remainder"][ai], b["edge_remainder"][bi]
    gapdist = maxabs(np.maximum(0., np.maximum(ga-ra, gb-rb)-np.minimum(ga, gb)))
    xa, xb = a["spatial"][ai][keep], b["spatial"][bi][keep]
    diff = {"energy_eV": maxabs(ea-eb), "gap_interval_distance_eV": gapdist, "raw_gap_change_eV": maxabs(ga-gb),
            "contact": maxabs(xa[:, :5]-xb[:, :5]), "distance_A": maxabs(xa[:, 5:7]-xb[:, 5:7]),
            "seam": maxabs(xb[:, 7])}
    flags = {"rank_count": same, "energy": diff["energy_eV"] <= 1e-5*w, "direct_gap": gapdist <= 1e-3*w,
             "contact": diff["contact"] <= 1e-5, "distance": diff["distance_A"] <= 1e-3, "seam": diff["seam"] <= 1e-7}
    return {"passed": all(flags.values()), "flags": flags, "changes": diff, "counts": [am.sum(), bm.sum()]}


def relative_scan(arm, tag, h, w, u, n, k, z, pos, axes):
    pts, ext = refine_set(k, z, w)
    a, b = [solve_set(Bands(h, nq), w, pts, u, True, pos, axes) for nq in (32, 64)]
    tests = [relative_gate(a, i, b, i, w) for i in range(len(pts))]
    fails = [i for i, test in enumerate(tests) if not test["passed"]]
    c = solve_set(Bands(h, 128), w, pts[fails], u, True, pos, axes) if fails else None
    rescues = {i: relative_gate(b, i, c, j, w) for j, i in enumerate(fails)}
    spread = {}
    probe = {tuple(p): i for i, p in enumerate(pts)}
    index = {i: j for j, i in enumerate(fails)}
    clean = lambda i: rescues[i]["passed"] if i in rescues else tests[i]["passed"]
    for j, pair in ext.items():
        ii = [probe[p] for p in pair]
        if all(clean(i) for i in ii):
            spread[str(j+1)] = sum(abs(a["E"][i, j]-(c["E"][index[i], j] if i in index else b["E"][i, j])) for i in ii)
    save = {"K": pts, "rescue_indices": np.asarray(fails, dtype=int)}
    for size, datum in ((32, a), (64, b), (128, c)):
        if datum is not None:
            save.update({f"q{size}_{key}": val for key, val in datum.items()})
    np.savez_compressed(OUT/f"{arm}_{tag}_K{n}_validation.npz", **save)
    ispath = np.array([probe[tuple(p)] for p in PATH])
    obs = b["spatial"][ispath].copy()
    obs[~b["resolved"][ispath]] = np.nan
    # Summarize only converged final rank observables.
    for t, i in enumerate(ispath):
        if i in rescues:
            obs[t] = c["spatial"][index[i]]
            obs[t, ~c["resolved"][index[i]]] = np.nan
        if not clean(i):
            obs[t] = np.nan
    return {"passed": all(clean(i) for i in range(len(pts))),
            "samples": len(pts), "initial_failures": fails, "remaining_failures": [i for i in fails if not clean(i)],
            "K": pts, "q32_q64": tests, "q64_q128": {str(i): t for i, t in rescues.items()},
            "ranked_extrema_relative_error_eV": spread,
            "observable_order": OBS, "path_min": np.nanmin(obs, axis=0), "path_max": np.nanmax(obs, axis=0)}


def curvature(h, w, u, axes):
    solver = Bands(h, 64)
    shifts = np.array([[0, 0], [1, 0], [-1, 0], [0, 1], [0, -1], [1, 1], [1, -1], [-1, 1], [-1, -1]])
    rows = []
    for k in TRIM:
        stencils = []

        def stencil(j):
            d = np.pi/j
            z = solve_set(solver, w, k+shifts/(2*j), u)
            v = z["E"]
            eligible = z["resolved"].all(axis=0)
            for i in range(4):
                other = np.delete(v, i, axis=1)
                internal = np.min(np.where(np.isfinite(other), abs(other-v[:, [i]]), np.inf))
                free_gap = np.min(v[:, i]-z["edge"]-z["edge_remainder"])
                tr = maxabs(v[[1, 3, 5, 6], i]-v[[2, 4, 8, 7], i])
                eligible[i] &= internal > 1e-3*w and free_gap > 1e-3*w and tr < 1e-10*w
            tensor = np.empty((4, 2, 2))
            tensor[:, 0, 0] = (v[1]+v[2]-2*v[0])/d**2
            tensor[:, 1, 1] = (v[3]+v[4]-2*v[0])/d**2
            tensor[:, 0, 1] = tensor[:, 1, 0] = (v[5]-v[6]-v[7]+v[8])/(4*d**2)
            out = tensor*axes[:, None]*axes
            stencils.append({"pi_over": j, "energy_eV": v, "eligible": eligible, "H_eV_A2": out})

        def passes(a, b):
            x, y = a["H_eV_A2"], b["H_eV_A2"]
            err = np.linalg.norm(x-y, axis=(1, 2))
            nrm = np.linalg.norm(y, axis=(1, 2))
            return a["eligible"] & b["eligible"] & (err <= .05*nrm), err

        stencil(48)
        stencil(96)
        ok, err = passes(*stencils)
        initial = ok.copy()
        if np.any(stencils[-2]["eligible"] & stencils[-1]["eligible"] & ~ok):
            stencil(192)
            new, errnew = passes(*stencils[-2:])
        else:
            new, errnew = ok, err
        r = []
        for rank in range(4):
            attempt = 1 if initial[rank] or len(stencils) == 2 else 2
            good, uncert = (initial[rank], err[rank]) if attempt == 1 else (new[rank], errnew[rank])
            if good:
                hess = stencils[attempt]["H_eV_A2"][rank]
                principal = np.linalg.eigvalsh(hess)
                inverse = principal/MASS_UNIT
                mass = [MASS_UNIT/q if abs(q) > max(uncert, 1e-8) else None for q in principal]
                r.append({"qualified": True, "principal_inverse_mass_in_1_over_me": inverse,
                          "principal_mass_in_me": mass, "H_eV_A2": hess, "step_error_eV_A2": uncert,
                          "pi_over": stencils[attempt]["pi_over"]})
            else:
                eligible = all(t["eligible"][rank] for t in stencils[:2])
                r.append({"qualified": False, "reason": "step" if eligible else "unresolved_or_not_isolated"})
        rows.append({"K": k, "ranks": r, "stencils": stencils})
    return rows


def run_arm(name, h, w, ratios, eps_cap, pos, axes):
    base = zone(h, w, [v*w for v in ratios], 48, eps_cap)
    res = {}
    for ratio, (k, z, bound) in zip(ratios, base, strict=True):
        low = dict((key, arr.reshape((48, 48)+arr.shape[1:])[::2, ::2].reshape((-1,)+arr.shape[1:]))
                   for key, arr in z.items())
        p24, p48 = principal_stats(low), principal_stats(z)
        comparison = momentum_gate(p24, p48, w)
        tag = f"U{ratio:g}"
        np.savez_compressed(OUT/f"{name}_{tag}_K48.npz", K=k, ritz_lower=bound, **z)
        iso = isolation(h, w, ratio*w, 48, z, bound, eps_cap)
        r48 = relative_scan(name, tag, h, w, ratio*w, 48, k, z, pos, axes)
        n = 48
        allstats = {"K24": p24, "K48": p48}
        if not comparison["passed"]:
            (k, z, bound), = zone(h, w, [ratio*w], 96, eps_cap)
            n = 96
            np.savez_compressed(OUT/f"{name}_{tag}_K96.npz", K=k, ritz_lower=bound, **z)
            allstats["K96"] = principal_stats(z)
            iso = isolation(h, w, ratio*w, n, z, bound, eps_cap)
        refined = relative_scan(name, tag, h, w, ratio*w, n, k, z, pos, axes) if n == 96 else r48
        final_comparison = comparison if n == 48 else momentum_gate(p48, allstats["K96"], w)
        item = {"U_eV": ratio*w, "final_K_size": n, "momentum_meshes": allstats, "K24_K48_gate": comparison,
                "momentum_gate": final_comparison, "isolation": iso, "relative_gate": refined,
                "curvature": curvature(h, w, ratio*w, axes),
                "max_resolved_root_residual_eV": maxabs(z["residual"][z["resolved"]]),
                "max_resolved_exchange": maxabs(z["exchange"][z["resolved"]]),
                "max_orthogonality_before_Ritz": maxabs(z["orthogonality_before_Ritz"]),
                "max_orthogonality_after_Ritz": maxabs(z["orthogonality"]),
                "secular_points_Ritz_refined": int(np.count_nonzero(z["orthogonality_before_Ritz"] > 1e-11))}
        if n == 96:
            item["relative_gate_K48"] = r48
        res[tag] = item
        print(name, tag, "K", n, "certified ranks", iso["certified_rank_count"],
              "widths meV", 1e3*allstats[f"K{n}"]["ranked_width_eV"],
              "q failures", refined["initial_failures"], "remaining", refined["remaining_failures"], flush=True)
    return res


def auxiliary(nom, raw, w, pos, axes, normal_mass):
    u = 2*w
    phase = np.exp(1j*np.array([.23, -.41, .67, -.9]))
    variants = ({r: t/2 for r, t in nom.items()}, {r: phase.conj()[:, None]*t*phase for r, t in nom.items()})
    results, arrays = {}, {}
    orig = solve_set(Bands(nom, 64), w, FIXED, u, True, pos, axes)
    for name, h, scale, subset in (("co_scale", variants[0], .5, FIXED), ("gauge", variants[1], 1., MOMENTA/(2*np.pi))):
        band = Bands(h, 64)
        ans = solve_set(band, w, subset, u*scale, True, pos, axes)
        ref = orig if name == "co_scale" else solve_set(Bands(nom, 64), w, subset, u, True, pos, axes)
        delta = (maxabs(ans["E"]/scale-ref["E"]), maxabs((ans["E"]-ans["edge"][:, None])/scale-
                 (ref["E"]-ref["edge"][:, None])), maxabs(ans["spatial"]-ref["spatial"]))
        source = Bands(nom, 64)
        probability = 0.
        for k in MOMENTA/(2*np.pi):
            x = Kernel(source, k, w).solve(u, guesses(nom, k[None], u)[0], real=True)
            y = Kernel(band, k, w).solve(u*scale, guesses(h, k[None], u*scale)[0], real=True)
            check(x["groups"] == y["groups"], "Gauge/co-scale changed the spectral grouping.")
            for group in x["groups"]:
                probability = max(probability, maxabs(np.sum(abs(x["state"][..., group])**2, axis=-1)
                                                      -np.sum(abs(y["state"][..., group])**2, axis=-1)))
        check(max(delta[0]/w, delta[1]/w, delta[2], probability) < 1e-9, f"{name} physical check failed.")
        results[name] = {"energy_eV": delta[0], "gap_eV": delta[1], "observable_difference": delta[2],
                         "group_probability_max_entry_difference": probability}
        arrays.update({name+"_"+key: val for key, val in ans.items()})
    scaled_mass = curvature(variants[0], w/2, u/2, axes)
    md = []
    for old, scaled in zip(normal_mass, scaled_mass, strict=True):
        for x, y in zip(old["ranks"], scaled["ranks"], strict=True):
            check(x["qualified"] == y["qualified"], "Co-scale changed curvature qualification.")
            if x["qualified"]:
                md.append(maxabs(x["H_eV_A2"]-2*y["H_eV_A2"]))
    results["co_scale"]["curvature_rescaled_max_difference_eV_A2"] = max(md)
    check(max(md) < 1e-8, "Co-scale changed rescaled curvature.")
    p, swap = relative(32)
    kk = MOMENTA[-1]
    r = np.random.default_rng(13013).standard_normal((len(p), 4, 4))+0j
    antisym = r-r[swap].swapaxes(-2, -1)
    antisym /= np.linalg.norm(antisym)
    t = free(raw, p+kk/2, kk)
    y = (t@antisym.reshape(-1, 16, 1)).reshape(-1, 4, 4)
    ferr = max(maxabs(y+y[swap].swapaxes(-2, -1)), maxabs(np.diag(antisym.sum(axis=0))/32),
               maxabs(np.diag(y.sum(axis=0))/32))
    check(ferr < 1e-12, "Antisymmetric contact or kinetic invariance failed.")
    results["antisymmetric_contact_and_free_error"] = ferr
    np.savez_compressed(OUT/"auxiliary.npz", K=FIXED, gauge_K=MOMENTA/(2*np.pi), **arrays)
    return results


def strong(nom, raw, w):
    result, save = {}, {"K": FIXED}
    cache = {name: {n: Bands(h, n) for n in (32, 64)} for name, h in (("nominal", nom), ("raw", raw))}
    for ratio in (4, 8, 16):
        u = w*ratio
        ee, e32, cub, item = [], [], [], {}
        for name, h in (("nominal", nom), ("raw", raw)):
            a, b = path_moments(h, 2*np.pi*FIXED)
            quadratic = u+np.linalg.eigvalsh(a/u)
            cubic = u+np.linalg.eigvalsh(a/u+b/u**2)
            solved = {n: solve_set(cache[name][n], w, FIXED, u) for n in (32, 64)}
            exact = solved[64]["E"]
            ee.append(exact)
            e32.append(solved[32]["E"])
            cub.append(cubic)
            item[name] = {"max_err_quadratic_eV": maxabs(exact-quadratic),
                          "max_err_cubic_eV": maxabs(exact-cubic),
                          "mesh_delta_eV": maxabs(exact-e32[-1])}
            save.update({f"{name}_{ratio}_q{n}_{k}": val for n, d in solved.items() for k, val in d.items()})
            save.update({f"{name}_{ratio}_quadratic": quadratic, f"{name}_{ratio}_cubic": cubic})
        center = lambda a: a-a[0]
        sign, coarse, cubic_sign = (center(x[1]-x[0]) for x in (ee, e32, cub))
        peak, error = maxabs(sign), maxabs(sign-cubic_sign)
        reliable = peak > max(5*maxabs(sign-coarse), 1e-10*w)
        item["raw_centered_contrast"] = {"exact_peak_eV": peak, "prediction_peak_eV": maxabs(cubic_sign),
                                       "peak_error_eV": error, "relative_error": error/peak,
                                       "numerically_resolved": reliable, "lowest_band_peak_eV": maxabs(sign[:, 0]),
                                       "lowest_band_max_error_eV": maxabs(sign[:, 0]-cubic_sign[:, 0])}
        result[str(ratio)] = item
        print("strong", ratio, item, flush=True)
    for name in ("nominal", "raw"):
        a, b = result["8"][name], result["16"][name]
        item = result["16"][name]
        ok = []
        for method, (lo, hi) in (("quadratic", (2.5, 5.5)), ("cubic", (5, 11))):
            x, y = a[f"max_err_{method}_eV"], b[f"max_err_{method}_eV"]
            item[f"{method}_reduction_factor"] = x/y
            ok.append(lo <= x/y <= hi or max(x, y) < 1e-8*w)
        item["strong_scaling_passed"] = all(ok) and b["max_err_cubic_eV"] < b["max_err_quadratic_eV"]
    x = result["16"]["raw_centered_contrast"]
    x["passed_10pct_gate"] = x["relative_error"] <= .1 if x["numerically_resolved"] else None
    np.savez_compressed(OUT/"strong.npz", **save)
    return result


def geometry_compare(results, w):
    a = results["nominal"]["U2"]
    rows = {}
    for k in ("raw", "matched"):
        b = results[k]["U2"]
        good = all(x["isolation"]["certified_rank_count"] == 4 and x["relative_gate"]["passed"] and
                   x["momentum_gate"]["passed"] for x in (a, b))
        dw = [x["momentum_meshes"][f"K{x['final_K_size']}"]["ranked_width_eV"] for x in (a, b)]
        width_delta = dw[1]-dw[0]
        sigma = sum(x["momentum_gate"]["ranked_width_change_eV"][0]+x["relative_gate"][
            "ranked_extrema_relative_error_eV"].get("1", np.inf) for x in (a, b))
        threshold = max(1e-3*w, 5*sigma)
        rows[k] = {"ranked_width_change_eV": width_delta, "sigma_num_eV_rank1": sigma, "threshold_eV_rank1": threshold,
                   "qualified_rank1_contrast": good and abs(width_delta[0]) > threshold, "numerical_and_isolation_pass": good}
    return rows


def main():
    check(digest(PROTOCOL) == PROTOCOL_SHA, "Registered protocol changed.")
    check(not OUT.exists(), "Use a fresh zero-field output directory.")
    pre = read_preflight()
    OUT.mkdir()
    start = perf_counter()
    with threadpool_limits(limits=1):
        h, raw, graph = inputs()
        w, edges = bandwidth(h)
        wr, edgesr = bandwidth(raw)
        check(max(abs(w-pre["nominal_W_eV"]), abs(wr-pre["raw_b2_reversed_W_eV"])) < 1e-12,
              "Preflight bandwidths changed.")
        ratio = w/wr
        matched = {r: ratio*t for r, t in raw.items()}
        geo = records()[100]
        pos = np.asarray([transform(positions(geo, CORE[:8]), op).mean(axis=0)[[0, 2]] for op in BASIS])
        axes = geo.lengths[[0, 2]]
        runs = {}
        for name, t, us, edge in (("nominal", h, (1, 2, 4, 8), edges[-1][1]),
                                  ("raw", raw, (2,), edgesr[-1][1]), ("matched", matched, (2,), ratio*edgesr[-1][1])):
            runs[name] = run_arm(name, t, w, us, edge+continuum_cap(t, 512, 1), pos, axes)
        info = {"protocol_sha256": PROTOCOL_SHA, "source_sha256": SOURCE_SHA256,
                "preflight_sha256": digest(PREFLIGHT/"SHA256SUMS"), "W_eV": w, "W_raw_eV": wr,
                "band_edges_eV": [edges, edgesr], "b2_bandwidth_scale": ratio,
                "cell_axes_A": axes, "centroids_fractional_ac": pos, "structures_sha256": geo.digest,
                "runs": runs, "geometry": geometry_compare(runs, w),
                "controls": auxiliary(h, raw, w, pos, axes, runs["nominal"]["U2"]["curvature"]),
                "strong": strong(h, raw, w)}
    (OUT/"signed_loops.json").write_text(json.dumps(triangles(h, raw, graph), indent=2)+"\n")
    (OUT/"results.json").write_text(json.dumps(js(info), indent=1, allow_nan=False)+"\n")
    (OUT/"SHA256SUMS").write_text("".join(f"{digest(x)}  {x.name}\n" for x in sorted(OUT.iterdir())))
    print("Geometry comparison:", js(info["geometry"]), flush=True)
    print(f"Zero-field run finished in {perf_counter()-start:.1f} s.", flush=True)


if __name__ == "__main__":
    main()

"""Synthetic transport benchmark for the U=0 quenched endpoint (no physical data).

Times the registered one-leg kernels on a full 64x64 relative grid with a
*synthetic* Hermitian four-orbital, 24-hop table scaled to the frozen model's
receiving row-sum bound, and records storage sizes and the per-microstep error
allowances. It opens no frozen model, source archive or production record and
launches no molecular propagation. Its only purpose is to fix the executable
registration's wall, storage and checkpoint policy *before* any physical run.

Usage (from the repository root):
  python3 -B -m two_particle.benchmark_molecular_pair_quenched_endpoint \
      --steps 3 --out reports/molecular_pair_spectral_robustness/quenched_endpoint_benchmark_<date>.json
"""
import argparse
import json
import os
import platform
import sys
import time
from fractions import Fraction as Q
from pathlib import Path

import numpy as np

from two_particle import molecular_pair_quenched_endpoint as k
from two_particle import verify_molecular_pair_quenched_endpoint as v

SIDE, ORBITALS, HOPS, FIBERS, ARMS, SOURCES = 64, 4, 24, 4, 2, 2
MICROSTEPS, PER_SCORE = 1024, 4
ROW_SUM = Q(".672047")          # receiving row-sum bound scale used by the sealed reducer
SEED = 20261202


def synthetic_hops(rng):
    """12 reciprocal pairs on 4 orbitals; rational amplitudes; row sums rescaled to about ROW_SUM."""
    pairs, seen = [], set()
    while len(pairs) < HOPS // 2:
        i, j = map(int, rng.integers(0, ORBITALS, 2))
        a, b = map(int, rng.integers(-1, 2, 2))
        if (i == j and (a, b) == (0, 0)) or (i, j, a, b) in seen or (j, i, -a, -b) in seen:
            continue
        seen.add((i, j, a, b))
        pairs.append([i, j, (a, b), Q(int(rng.integers(30, 150)), 1000) * int(rng.choice([-1, 1]))])
    rows = [Q(0)] * ORBITALS
    for i, j, _, t in pairs:
        rows[i] += abs(t)
        rows[j] += abs(t)
    scale = ROW_SUM / max(rows)
    hops = []
    for i, j, (a, b), t in pairs:
        t = Q(round(t * scale * 10**6), 10**6)
        hops += [(i, j, (a, b), t), (j, i, (-a, -b), t)]
    return hops


def nbytes(x):
    return sum(getattr(getattr(x, part), side).nbytes for part in ("r", "i") for side in ("l", "u"))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--steps", type=int, default=3, help="consecutive synthetic microsteps to time")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    out = Path(a.out)
    if out.exists():
        sys.exit(f"{out} exists; benchmarks are never overwritten")
    rng = np.random.default_rng(SEED)
    hops = synthetic_hops(rng)
    tau = [Q(int(x), 64) for x in rng.integers(0, 64, ORBITALS)]
    # Tight rational enclosures, like the sealed exact Gaussian node (width 2**-50).
    node = tuple((Q(int(x), 997), Q(int(x), 997) + Q(1, 2**50)) for x in rng.integers(-300, 300, 2))
    grid = np.indices((SIDE, SIDE)).reshape(2, -1).T - SIDE // 2
    perm = k.inversion(grid, SIDE)
    raw = rng.normal(size=(SIDE**2, ORBITALS, ORBITALS)) + 1j * rng.normal(size=(SIDE**2, ORBITALS, ORBITALS))
    dyadic = lambda x: np.ldexp(np.round(np.ldexp(x, 20)), -20)
    source = k.C.pt(dyadic(raw.real) + 1j * dyadic(raw.imag))          # dyadic synthetic representative
    density = k.aligned_density(source, perm)

    state = k.C.pt(np.broadcast_to(np.eye(ORBITALS, dtype=complex), (SIDE**2, ORBITALS, ORBITALS)).copy())
    timing = {"generator_s": [], "candidate_s": [], "replay_s": [], "contraction_s": []}
    totals, steps = (Q(0), Q(0), Q(0)), []
    for n in range(a.steps):
        start = n * k.STEP
        t0 = time.perf_counter(); gen, tail = k.hopping_polynomial(hops, tau, node, grid, SIDE, start)
        t1 = time.perf_counter(); coeffs, right = k.candidate_piece(gen, state)
        t2 = time.perf_counter(); local = k.replay_piece(gen, tail, state, coeffs, right)
        t3 = time.perf_counter(); e = k.contraction(k.energy_operator(gen[0], state), density)
        t4 = time.perf_counter()
        for key, dt in zip(timing, (t1 - t0, t2 - t1, t3 - t2, t4 - t3)):
            timing[key].append(dt)
        totals = tuple(x + y for x, y in zip(totals, local))
        steps.append({"polynomial_defect": float(local[0]), "hamiltonian_remainder": float(local[1]),
                      "jump": float(local[2]), "contraction_width_eV": float(e[1] - e[0])})
        state = right
        print(f"microstep {n}: generator {t1-t0:.1f}s candidate {t2-t1:.1f}s replay {t3-t2:.1f}s "
              f"contraction {t4-t3:.2f}s; allowances {[f'{float(x):.2e}' for x in local]}", flush=True)

    mean = {key: sum(vals[1:] or vals) / len(vals[1:] or vals) for key, vals in timing.items()}
    per_step = mean["generator_s"] + mean["candidate_s"] + mean["replay_s"]
    runs = ARMS * FIBERS                                        # one plus-leg table per receiving arm and fiber
    scores = MICROSTEPS // PER_SCORE + 1
    serial_h = runs * (MICROSTEPS * per_step + scores * SOURCES * mean["contraction_s"]) / 3600
    state_mb = nbytes(state) / 2**20
    coeff_mb = (k.STATE_DEGREE + 1) * state_mb
    per_step_total = sum(float(x) for x in totals) / a.steps
    report = {
        "kind": "synthetic transport benchmark; no frozen model, source archive or production record opened",
        "seed": SEED, "grid": f"{SIDE}x{SIDE}", "orbitals": ORBITALS, "hops": len(hops),
        "row_sum_scale_eV": str(ROW_SUM), "microsteps_timed": a.steps,
        "registered_shape": {"microsteps": MICROSTEPS, "step": str(k.STEP), "per_score": PER_SCORE,
                             "scores": scores, "arms": ARMS, "fibers": FIBERS, "sources": SOURCES,
                             "hamiltonian_degree": k.H_DEGREE, "state_degree": k.STATE_DEGREE},
        "platform": {"python": sys.version.split()[0], "numpy": np.__version__, "machine": platform.machine(),
                     "system": platform.system(), "processor": platform.processor(), "cpus": os.cpu_count()},
        "seconds_per_microstep_mean": mean, "seconds_per_microstep_total": per_step,
        "serial_estimate_hours": serial_h,
        "parallel_estimate_hours_8_workers": serial_h / min(runs, 8),
        "storage_MB": {"dyadic_state_interval_form": state_mb, "state_coefficients_per_microstep": coeff_mb,
                       "all_endpoints_every_microstep": state_mb * MICROSTEPS * runs / 2 / 1,
                       "all_coefficients_every_microstep": coeff_mb * MICROSTEPS * runs},
        "synthetic_allowances_per_microstep": steps,
        "synthetic_cumulative_extrapolated_to_1024": per_step_total * MICROSTEPS,
        "registered_one_leg_cap": str(v.PROP_CAP),
        "note": ("Allowances depend on the synthetic table and are a feasibility indicator only; the "
                 "registered 2e-7 cap and 6e-6 eV packet width are not tuned to them."),
    }
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("x") as fh:
        json.dump(report, fh, indent=1)
        fh.write("\n")
    print(json.dumps({k_: report[k_] for k_ in ("seconds_per_microstep_total", "serial_estimate_hours",
                                                 "parallel_estimate_hours_8_workers", "storage_MB",
                                                 "synthetic_cumulative_extrapolated_to_1024")}, indent=1))


if __name__ == "__main__":
    main()

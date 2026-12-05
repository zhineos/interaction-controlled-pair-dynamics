# Crossed-preparation pilot verdict: not qualified

The separately registered \(c\)-axis pilot at \(F=0.20\) meV was completed.
Within each row the same saved state and weights were used in both hopping
Hamiltonians without projection. The two \(U=0\) contrasts pass; both
retained-\(U\) crossed arms fail the preregistered relative seam condition.
The nominal and raw native results and gates are unchanged.

| Common source state | Retained \(U\) contrast | Allowance | Retained qualification | Quenched contrast | Allowance | Quenched qualification |
|---|---:|---:|---|---:|---:|---|
| Nominal | −2.100772 | 0.010671 | Fail: seam | +0.463213 | 0.008310 | Pass |
| Raw | −2.099678 | 0.001650 | Fail: seam | +0.520023 | 0.008868 | Pass |

Contrasts and allowances are in meV Å. The negative values are provisional,
not qualified signs on a spatially converged model. Sensitivity allowances
are not certified errors and do not override a failed gate.

| Receiving arm / source | Initial group probability | Minimum group probability | Minimum lowest-pole probability | Peak RMS separation (Å) | Peak seam at \(64^2\) |
|---|---:|---:|---:|---:|---:|
| Raw / nominal | 0.9999428383 | 0.9999428363 | 0.9999423559 | 2.2951 | \(8.424\times10^{-6}\) |
| Nominal / raw | 0.9999428370 | 0.9999428342 | 0.9999424160 | 2.1895 | \(1.006\times10^{-5}\) |

The seam threshold was \(10^{-7}\), missed on both \(32^2\) and \(64^2\).
Gauge, norm, direct-current and allowance tests did not fail. The very
small initial outside-group weight (about \(5.72\times10^{-5}\)) is
compatible with a broad tail; the seam and RMS data do not establish a
spatially converged tail shape. No initial-state or bound-survival gate
was imposed on the crossed arms. No rescue was registered for this pilot.
A follow-up would first need a new larger-box protocol or a validated
observable bound insensitive to the wrapping component. Do not relax
the gate after seeing the result or start an intermediate-\(U\) scan.

The first startup hit the inherited Python list read-back error before
scoring a trajectory. The preserved traceback and separately pinned
adapter implement an NPZ round trip only; the solver and gates were not
changed. The local results and per-level traces are under
`data/molecular_pair_dynamics/short_arc/common_preparation_c/`, with
`SHA256SUMS`. To rescore the archived currents without new propagation:

```sh
python3 -B -m two_particle.verify_molecular_pair_common_preparation
```

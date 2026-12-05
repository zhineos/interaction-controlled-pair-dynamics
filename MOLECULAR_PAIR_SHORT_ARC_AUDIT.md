# Molecular-network electric-field motion: first short arc

**The nominal short-arc run does not qualify.** All six reference
traces are within 0.51% of the frozen dispersion forecast, and the
sampled bound and localization observables pass. However, **every
reference box fails the seam gate**, both propagated gauge comparisons
fail, and three nominal cases exceed their numerical error budgets.
The registered stop was applied before either sign-reversal arm.
The predicted directional contrast is still a forecast, neither
confirmed nor contradicted by this run.

## Nominal outcome

The excursion columns give positive peak-to-peak magnitudes in Å.
Signed endpoint motion is opposite the field. All six cases are
unqualified despite their close agreement with the forecast.

| Direction | \(F\) (meV) | Forecast (Å) | Reference (Å) | Max trace error | Peak seam probability | Numerical allowance / limit (meV Å) |
|---|---:|---:|---:|---:|---:|---:|
| \(a\) | 0.10 | 55.292 | 55.010 | 0.509% | \(1.04\times10^{-6}\) | **0.05450 / 0.01668** |
| \(a\) | 0.20 | 27.646 | 27.770 | 0.455% | \(2.39\times10^{-7}\) | **0.18129 / 0.01668** |
| \(c\) | 0.10 | 176.886 | 176.720 | 0.094% | \(1.18\times10^{-6}\) | 0.05212 / 0.10497 |
| \(c\) | 0.20 | 88.443 | 88.484 | 0.047% | \(3.16\times10^{-7}\) | 0.08772 / 0.10497 |
| Equal-drop diagonal | 0.10 | 175.839 | 175.556 | 0.161% | \(2.17\times10^{-6}\) | 0.03541 / 0.07787 |
| Equal-drop diagonal | 0.20 | 87.920 | 88.005 | 0.098% | \(7.69\times10^{-7}\) | **0.15453 / 0.07787** |

The seam limit is \(10^{-7}\). In the reference data, the lowest-
band population stays above 0.9999955 and the group population
above 0.9999956 at the scored times. The maximum RMS separation
is 0.464 Å and the maximum norm error is \(1.26\times10^{-12}\).
The failed seam check occurs in a small tail; it does not show
physical dissociation. The uncertainty in that tail is precisely
why these data do not qualify.

At 0.20 meV the \(a\) and diagonal propagated gauges disagree
by \(6.95\times10^{-3}\) and \(4.21\times10^{-3}\) in the full
state norm after the prescribed phase mapping (limit \(10^{-5}\)).
The corresponding population differences are \(1.10\times10^{-5}\)
and \(4.95\times10^{-6}\) (limit \(10^{-6}\)). Displacement is less
sensitive: the largest gauge difference is 0.01007 meV Å. The
largest current-versus-energy displacement discrepancy in the
temporal reference runs is 0.03387 meV Å. These errors, together
with the box/step changes, leave neither \(a\)-axis run close to
its 0.01668 meV Å nominal allowance, even though its total
excursion passes the 1% test.

**Stop:** no raw/matched evolution, free controls, further box
or step refinement, or full cycle was run. The exact gauge
operator identity passes; this does not substitute for a
converged time propagation. Any retry would need a separate
nominal numerical qualification, not a relaxed contrast or
survival gate.

![Nominal short-arc traces and deviations from the frozen forecasts](two_particle/figures/molecular_pair_short_arc.png)

## Packet and fields

Both drops, **0.10 and 0.20 meV** per nonzero primitive-axis
projection, pass the [prepropagation registration](MOLECULAR_PAIR_SHORT_ARC_PROTOCOL.md)
and [run lock](MOLECULAR_PAIR_SHORT_ARC_RUN_LOCK.md). All nine
model/direction tubes qualify; the smallest guarded internal
gap is 15.139 meV. The highest planning ratio at 0.20 meV is
0.03358 versus the 0.05 gate. Durations are 2.585 and 1.292 ps.
The weight is a compact \(\cos^4\) density in each reciprocal
coordinate, of support halfwidth \(1/768\) cycles. Two- versus
three-node quadrature and relative-box differences in the
packet-averaged forecast are at most \(1.11\times10^{-12}\)
eV Å, before time evolution.

The frozen raw-minus-nominal contrasts in \(F\)-scaled
peak-to-peak excursion are +0.33354, −2.09931 and −1.55735
meV Å for \(a\), \(c\) and equal-drop diagonal, respectively.
The initial state is a wavepacket of exact lowest-band singlets,
not a bare doublon.

## Evolution and independent checks

Each total-momentum quadrature component evolves in the full
relative-coordinate and 16-channel orbital space. The
fourth-order commutator-free propagator uses a converged
Chebyshev exponential of the complete kinetic-plus-contact
operator at each step. A small open-cell operator test matches
direct bond phases to gauge conjugation within
\(4.9\times10^{-16}\) eV; a dense exponential independently
checks the Chebyshev implementation within \(3.8\times10^{-16}\).
The direct bulk gauge and current-derivative operator checks
also pass. Those static identities are distinct from the
measured scalar/Peierls propagation comparisons.

The temporal gauge uses the physical donor offsets in each
hopping phase. The scalar calculation instead uses accelerated
cell-gauge momenta plus a diagonal intra-cell potential. Scoring
compares current-integrated displacement to the independently
evaluated change of kinetic-plus-interaction energy. Lowest-band
and whole-group probabilities use separate instantaneous
projectors; an interaction-diagonal occupancy is not used to
infer survival.

## Reproduction and scope

Use fresh output directories under `data/molecular_pair_dynamics/short_arc/`:

```sh
python3 -B -m two_particle.check_molecular_pair_short_arc
python3 -B -m two_particle.run_molecular_pair_short_arc
python3 -B -m two_particle.plot_molecular_pair_short_arc
```

The registration archive contains the momentum tubes and fixed
forecasts. The evolution archive contains complete signed traces,
initial and final vectors, error budgets and machine-readable
gates. See the [checksums](two_particle/molecular_pair_short_arc.sha256).
The zero-field and static field-preflight artifacts,
including the failed all-band cubic gate, are untouched. No full
cycle, frequency classification, further interaction scan, or
finite-density calculation was undertaken.

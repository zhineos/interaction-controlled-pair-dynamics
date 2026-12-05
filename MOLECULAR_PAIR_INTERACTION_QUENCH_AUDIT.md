# Same-state interaction quench: validation audit

**The registered one-case finite-time validation passes.**
The [one-case registration](MOLECULAR_PAIR_INTERACTION_QUENCH_PROTOCOL.md)
uses the saved nominal diagonal packet at 0.20 meV on \(64^2\).
The reduced and direct \(U=0\) evolutions start from exactly the
same archived interacting state. This qualifies the method on
one case. It does not test a raw-minus-nominal quench contrast.

## Finite-time gates

| Check | Maximum discrepancy or allowance | Registered limit | Result |
|---|---:|---:|---|
| Reduced vs. direct density, aggregate Frobenius norm | \(1.49\times10^{-12}\) | \(10^{-8}\) | Pass |
| Scaled longitudinal current (eV Å) | \(3.23\times10^{-12}\) | \(10^{-8}\) | Pass |
| Integrated displacement (eV Å) | \(8.89\times10^{-16}\) | \(10^{-9}\) | Pass |
| One-leg state vs. DOP853 at \(q=0\) (four packet fibers) | \(2.01\times10^{-9}\) | \(10^{-7}\) | Pass |
| Combined displacement allowance (eV Å) | \(1.9854\times10^{-6}\) | \(7.7868\times10^{-5}\) | Pass |

The peak scored scaled current is \(1.2232\times10^{-2}\)
eV Å, so the finite-time check is not an agreement between
initially vanishing currents. The reduced solver evolves
factors of the one-electron density in the scalar convention.
Exchange gives the minus-leg block from the opposite relative
momentum; each leg uses its own momentum and the center-of-mass
current is their average. The reference evolves all sixteen
relative orbital channels in Peierls gauge. Both reduced
density blocks are compared after mapping the orbital phases.
The independent DOP853 check uses four columns of the
one-electron propagator at the \(q=0\) node of each packet fiber.

The mechanical energy reference is **0.01153654 eV immediately
after the quench**, not the 2.36690884 eV of the interacting
initial state. The removed contact energy is 2.35537230 eV.
It is not counted as field work. The independent replay
verified this jump from the archived contact weight and checked
that both energy-derived displacement traces start at zero.

The \(32^2\)-to-\(64^2\) relative-momentum quadrature change,
\(1.9827\times10^{-6}\) eV Å, dominates the allowance and is
much larger than the solver discrepancy. The time, packet,
current-integration, energy-identity and implementation
contributions are \(1.83\times10^{-10}\), \(9.91\times10^{-10}\),
\(1.56\times10^{-9}\), \(1.49\times10^{-11}\), and
\(8.89\times10^{-16}\) eV Å, respectively. The total is
about 39 times below the registered limit. This is not
evidence that the same quadrature is adequate in every case.
At the reference settings the native reduced evolution took
12.0 s versus 109.5 s for the direct evolution on this machine,
excluding Python-side checks and archive writes.

## Initial preparation checks

| Initial reduced-state check | Discrepancy |
|---|---:|
| Unit summed trace per momentum fiber | \(9.10\times10^{-15}\) |
| Hermiticity | 0 |
| Negative-eigenvalue magnitude | 0 |
| Exchange symmetry | \(1.04\times10^{-17}\) |
| Kinetic energy versus direct two-electron contraction (eV) | \(1.04\times10^{-17}\) |
| Scaled physical current versus direct contraction (eV Å) | \(1.61\times10^{-17}\) |

All are below \(10^{-11}\) in the registered units.

## Reproduction and stopping point

From the project root with the sealed upstream archives and
fresh output subdirectories:

```sh
python3 -B -m two_particle.check_molecular_pair_quench_preparation
python3 -B -m two_particle.run_molecular_pair_quench_validation
python3 -B -m two_particle.verify_molecular_pair_quench_validation
```

The read-only verifier independently recomputes the current
integrals, energy-identity traces, endpoint gauge-mapped
density discrepancy, DOP853 discrepancy, and the component
allowances from the sealed arrays. The 257-point density
discrepancy series, endpoint densities, microstep currents,
and other scores remain local under
`data/molecular_pair_dynamics/short_arc/quench_validation/`.
The [validation manifest](two_particle/molecular_pair_quench_validation.sha256)
pins this audit, the source, and both validation stages.

**Stopped after the nominal diagonal case.** No other quench
trajectory, independent free preparation, or other extension
was run. The production comparison requires its own registration.

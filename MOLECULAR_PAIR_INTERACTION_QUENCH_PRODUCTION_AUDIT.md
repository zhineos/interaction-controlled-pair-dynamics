# Production audit: same-state interaction quench

**All 18 trajectories and all 12 comparisons qualify.**
At both fields, removing \(U\) reverses all three raw
excursion contrasts. For the bandwidth-matched arm, it
reverses the \(a\)-axis enhancement and weakens the \(c\)
and diagonal enhancements without reversing them. The
[production registration](MOLECULAR_PAIR_INTERACTION_QUENCH_PRODUCTION_PROTOCOL.md)
and scoring rules were pinned before propagation.

## Excursion contrasts at both fields

The contrast columns and allowances are in meV Å. Positive
\(\mathcal I\) means that retaining \(U\) raises the arm-minus-
nominal contrast relative to the same-state quench, not that
it increases every arm's absolute motion.

| Arm minus nominal | Direction | \(F\) (meV) | \(\Delta^U\) | \(\Delta^0\) | Allowance on \(\Delta^0\) | \(\mathcal I\) | Allowance on \(\mathcal I\) |
|---|---|---:|---:|---:|---:|---:|---:|
| Raw | \(a\) | 0.10 | +0.333551 | −0.551991 | 0.010718 | +0.885542 | 0.010720 |
| Raw | \(a\) | 0.20 | +0.333512 | −0.553926 | 0.005254 | +0.887438 | 0.005261 |
| Raw | \(c\) | 0.10 | −2.099259 | +0.495435 | 0.003962 | −2.594694 | 0.003965 |
| Raw | \(c\) | 0.20 | −2.099233 | +0.495474 | 0.008393 | −2.594707 | 0.008405 |
| Raw | Equal-drop diagonal | 0.10 | −1.557375 | +0.121119 | 0.003060 | −1.678494 | 0.003063 |
| Raw | Equal-drop diagonal | 0.20 | −1.557425 | +0.121286 | 0.006189 | −1.678711 | 0.006203 |
| Matched | \(a\) | 0.10 | +4.268323 | −0.298467 | 0.005887 | +4.566790 | 0.005890 |
| Matched | \(a\) | 0.20 | +4.268277 | −0.298475 | 0.009507 | +4.566752 | 0.009514 |
| Matched | \(c\) | 0.10 | +8.247835 | +1.021889 | 0.005323 | +7.225946 | 0.005326 |
| Matched | \(c\) | 0.20 | +8.247932 | +1.021897 | 0.010729 | +7.226034 | 0.010744 |
| Matched | Equal-drop diagonal | 0.10 | +9.109496 | +0.696869 | 0.005036 | +8.412626 | 0.005040 |
| Matched | Equal-drop diagonal | 0.20 | +9.109598 | +0.696576 | 0.006430 | +8.413022 | 0.006446 |

All signs are resolved under the registered numerical
accounting. The quenched contrasts exceed their allowances
by at least a factor of 19.6, and the interaction diagnostics
by at least 82.6 (rounded). Free evolution from these prepared
states still responds to the hopping-sign change. The quench
shows that retaining interactions reorganizes that response
rather than merely switching it on. It does not establish
what independently prepared free electrons would do.

## Numerical qualification

All 54 archived preparations pass the static checks, with
maximum residual \(1.38\times10^{-14}\) in the corresponding
scored units. The
[nominal diagonal validation](MOLECULAR_PAIR_INTERACTION_QUENCH_AUDIT.md)
is reused at 0.20 meV after passing the additional static
and momentum-spot checks. The largest DOP853 state discrepancy
is \(2.01\times10^{-9}\) versus \(10^{-7}\). Maximum trace
drift, direct contraction check, and kinetic reference
mismatch are \(5.56\times10^{-12}\), \(1.61\times10^{-16}\)
eV Å, and \(2.26\times10^{-17}\) eV, respectively.

The largest per-arm allowance is \(5.15\times10^{-6}\)
eV Å for raw \(a\) at 0.10 meV, versus that case's
\(1.67\times10^{-5}\) eV Å limit (a factor of 3.24).
The relative-momentum grid change contributes
\(5.12\times10^{-6}\) eV Å there. Across the study the
largest time, packet, current integration, and energy
identity terms are \(1.04\times10^{-9}\), \(4.61\times10^{-8}\),
\(1.94\times10^{-8}\), and \(1.65\times10^{-10}\) eV Å,
respectively. No extra settings or grids were used.

## Scope and scoring

The quenched and interacting evolution within each arm start
from the same archived packet. The quench removes only \(U\)
during evolution. The three Hamiltonians retain their own
preparations. The reduced method checks exchange, state and
density norm, positivity, and current and energy contractions on
each archived numerical realization. The one-electron check
includes \(q=0\) and the two predetermined nonzero opposite
relative momenta on all two-node fibers. The pilot is eligible
for reuse only if it meets these additional production checks.

The current integral and post-quench mechanical-energy identity
use the original physical field and arc. \(\Delta^U\) and
\(\Delta^0\) each subtract two individually scored excursions;
\(\mathcal I=\Delta^U-\Delta^0\). Every excursion contributes
twice its arm's uniform trace allowance. The implementation
reserve for an arm without a direct reference is not an
empirically established uniform bound. The numerical allowance
is not a confidence interval. There is no expected sign, and an
unresolved difference is not evidence of equivalence.

## Reproduction and archive

The original launch stopped before scoring a trajectory:
fresh reduction stages returned a Python list for trace drift,
whereas reloaded stages returned NumPy arrays. Both completed
startup checkpoints (the nominal \(a\) DOP853 and coarse
stages at 0.20 meV), the traceback, and the empty case ledger
were preserved at
`data/molecular_pair_dynamics/short_arc/quench_production_startup_interruption/`.
The locked driver and scorer are unchanged. The
[pinned recovery wrapper](two_particle/molecular_pair_quench_production_recovery.sha256)
verifies and reads back every stage using the archived array
schema before handing it to the scorer. No numerical values
or gates were changed.

From the project root with the sealed upstream data and startup
interruption archive, execute the same two commands serially
for either a restart or a fresh production output folder:

```sh
python3 -B -m two_particle.resume_molecular_pair_quench_production --field-meV 0.20
python3 -B -m two_particle.resume_molecular_pair_quench_production --field-meV 0.10
python3 -B -m two_particle.verify_molecular_pair_quench_production --seal
```

The independent verifier recomputed the static gates, current
integrals, energy checks, allowances, contrasts and interaction
diagnostics, then sealed the arrays and verdict. The recovered
startup checkpoints still match their original checksums.
The local archive is
`data/molecular_pair_dynamics/short_arc/quench_production/`.
The [registration lock](two_particle/molecular_pair_quench_production_registration.sha256)
pins the code, protocol and upstream manifests. The
[production manifest](two_particle/molecular_pair_quench_production.sha256)
pins the audit, recovery lock and sealed result.

**Stopped at the production verdict.** No independently
prepared free states, full cycles, or other physical
extensions were run.

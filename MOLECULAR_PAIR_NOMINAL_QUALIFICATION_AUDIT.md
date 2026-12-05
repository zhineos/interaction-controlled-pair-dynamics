# Molecular-network short arc: nominal qualification

**All six nominal cases pass the registered gates.** The
reference time step was sufficient in every direction at both
fields; no time rescue was needed. The largest forecast trace
error was 0.00133% against the 1% limit. Even the tightest
case-specific numerical margin was greater than \(10^4\).
This qualifies the nominal baseline, not the predicted sign
contrast. Neither reversal was run.

## Case-by-case results

The measured excursion is the \(64^2\) Peierls peak-to-peak
longitudinal displacement with the two-node packet rule. Forecast
error is the largest scored trace error as a percentage of the
corresponding frozen forecast excursion, not the difference between
the two excursion columns. Bound-group survival and seam probability
are the worst over all four accepted reference checks. Gauge-state
error is the maximum phase-mapped norm discrepancy on \(32^2\).
The budget and its limit use \(F\)-scaled displacement.

| Direction | \(F\) (meV) | Frozen excursion (Å) | Measured excursion (Å) | Max forecast error | Gauge-state error | Min bound-group survival | Max seam probability | Budget (meV Å) | Limit (meV Å) | Verdict |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| \(a\) | 0.10 | 55.292 | 55.291618 | 0.000257% | \(8.45\times10^{-9}\) | 0.99999999998 | \(1.83\times10^{-12}\) | \(4.495\times10^{-7}\) | 0.01668 | Pass |
| \(a\) | 0.20 | 27.646 | 27.646066 | 0.00103% | \(1.68\times10^{-8}\) | 0.99999999993 | \(7.39\times10^{-12}\) | \(1.626\times10^{-6}\) | 0.01668 | Pass |
| \(c\) | 0.10 | 176.886 | 176.886118 | 0.000318% | \(8.97\times10^{-9}\) | 0.99999999991 | \(8.02\times10^{-12}\) | \(8.179\times10^{-7}\) | 0.10497 | Pass |
| \(c\) | 0.20 | 88.443 | 88.443060 | 0.00130% | \(1.81\times10^{-8}\) | 0.99999999966 | \(3.26\times10^{-11}\) | \(3.253\times10^{-6}\) | 0.10497 | Pass |
| Equal-drop diagonal | 0.10 | 175.839 | 175.839712 | 0.000325% | \(9.37\times10^{-9}\) | 0.99999999991 | \(9.01\times10^{-12}\) | \(8.347\times10^{-7}\) | 0.07787 | Pass |
| Equal-drop diagonal | 0.20 | 87.920 | 87.920135 | 0.00133% | \(1.87\times10^{-8}\) | 0.99999999963 | \(3.83\times10^{-11}\) | \(3.310\times10^{-6}\) | 0.07787 | Pass |

The physical scores and error budgets were recomputed from the
saved trace, mechanical energy, and microstep current arrays.
The final saved states in each reference gauge comparison reproduce the
archived phase-mapped state error. All accepted runs also pass
initial preparation, lowest-band survival, norm and localization:
the lowest scored lowest-band population is 0.99999937235, the
largest norm error is \(4.83\times10^{-12}\), and the largest
RMS separation and increase are 0.438 Å and 0.1073 Å. The
largest gauge population difference is \(5.57\times10^{-12}\)
against \(10^{-6}\). The endpoint displacement is opposite the
field in every case.

The budget adds absolute discrepancies for time, box, packet,
gauge, current/energy, current integration and the static forecast;
it does not subtract one error from another. The maximum time,
box and packet-quadrature displacement changes across the six
cases are \(9.72\times10^{-10}\), \(1.42\times10^{-10}\), and
\(3.41\times10^{-12}\) eV Å, respectively. Halving the current
sampling gives the largest budget contribution in every case,
at most \(2.27\times10^{-9}\) eV Å. The budget margins on \(a\)
are about 37,100 and 10,260 at 0.10 and 0.20 meV. See
`data/molecular_pair_dynamics/short_arc/nominal_qualification/results.json`
for each term and the population, RMS and seam comparisons.

## Scope and comparison

This batch applies the
[six-case numerical registration](MOLECULAR_PAIR_NOMINAL_QUALIFICATION_PROTOCOL.md)
to the frozen nominal lattice. It changes numerical settings, not
the Hamiltonian, molecular coordinates, \(U\), abrupt field
switch-on, packet, forecasts, fields or comparison thresholds.
The original [failed nominal run](MOLECULAR_PAIR_SHORT_ARC_AUDIT.md)
and the [single-case numerical diagnosis](MOLECULAR_PAIR_PROPAGATION_QUALIFICATION_AUDIT.md)
are reproducible and unchanged.

The double-precision compiled kernel implements the same pair of
CF4 Chebyshev exponentials as the archived Python runner. It
eliminates only redundant exchange images in relative momentum,
not any of the unbound spectrum or internal orbital channels.
The scalar equation is evolved separately. The two gauges are
compared on \(32^2\), time is refined at that fixed box, and
momentum quadrature is independently refined there. The
\(64^2\) Peierls run then isolates the relative-box comparison.
Current integration uses all microsteps but scoring uses the
original 257 outputs. The \(0.10\)-meV arc lasts twice as long,
so it uses twice the step count. The starting steps correspond
to \(U\Delta t/\hbar=2.264\) and 1.132 at either field.

On the independent implementation replay, the largest
\(8^2/256\) difference between the Python and compiled states
is \(2.08\times10^{-12}\) in norm and the largest displacement
difference is \(1.70\times10^{-16}\) eV Å. These checks compare
the actual two propagated gauges, not a replay constructed by
rotating a single trajectory. They are software checks, not
qualification of the old coarse settings.

For \(a\) at 0.20 meV, the \(32^2\) and \(64^2\) compiled
Peierls traces also agree with the earlier Python traces to
\(1.91\times10^{-17}\) and \(1.30\times10^{-17}\) eV Å,
respectively, below the registered \(10^{-10}\) eV Å limit.

## Interruption and stopping point

The first process reached its wall-time limit during the last
case (diagonal, 0.10 meV), after saving the \(32^2\) time
checkpoint. The restart verified that checkpoint and ran only
the missing \(64^2\) and three-node propagations at the original
reference resolution. The checkpoint and the first five verdicts
are unchanged; the partial results are preserved in
`interrupted_results.json` in the local archive.

The nominal-first gate now permits a **separately registered raw
comparison**. It does not qualify the raw solver settings or
confirm enhancement along \(a\) and suppression along the other
two directions. No raw or matched propagation, free control,
full cycle or tail analysis was performed in this batch.

## Reproduction and archive

From the project root with a fresh
`data/molecular_pair_dynamics/short_arc/nominal_qualification/`,
and `clang++` available:

```sh
python3 -B -m two_particle.run_molecular_pair_nominal_qualification
```

For the observed interruption only, with the five finished
cases and the 0.10-meV diagonal \(32^2\) checkpoint in place:

```sh
python3 -B -m two_particle.resume_molecular_pair_nominal_qualification
```

The runner verifies the upstream manifests, builds the native
kernel in a temporary directory and records the build flags
and compiler. The raw archive retains scored traces, fine
currents, energy-identity traces, gauge diagnostics, initial
and final vectors, and separate case-specific error budgets.
The [manifest](two_particle/molecular_pair_nominal_qualification.sha256)
pins the audit, registration, code and verified local archive
manifest.

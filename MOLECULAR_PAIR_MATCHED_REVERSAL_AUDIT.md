# Molecular pair short arc: bandwidth-matched reversal

**All six trajectories pass.** At both drops, restoring the
nominal one-electron bandwidth increases excursion relative
to nominal by about **77.20% along \(a\), 46.63% along \(c\),
and 51.81% along the equal-drop diagonal**. The raw suppression
along \(c\) and the diagonal does not survive this rescaling,
as the frozen matched forecast predicted.

## What is matched

The [registration](MOLECULAR_PAIR_MATCHED_REVERSAL_PROTOCOL.md)
uses the original scale \(r=1.2853363301786673\) on all raw
reversed hoppings. It restores the nominal single-electron
four-band width \(W=1.18059782\) eV without changing \(U\), the
crystal geometry, or the preparation protocol. It does not
restore the nominal band shapes or microscopic hopping
magnitudes. The quadratic projected moment changes by the
known factor \(r^2\), so the matched response is not another
sign-only test.

## Excursions and contrasts

The values are \(F\)-scaled longitudinal peak-to-peak excursions
or differences of excursions, all in meV Å. All six rows
were independently recomputed from the local \(64^2\)
Peierls traces on the 257-point scoring grid.

| Direction | \(F\) (meV) | Frozen matched excursion | Measured matched excursion | Matched minus nominal | Matched minus raw | Trajectory |
|---|---:|---:|---:|---:|---:|---|
| \(a\) | 0.10 | 9.797475 | 9.797485 | +4.268323 | +3.934772 | Pass |
| \(a\) | 0.20 | 9.797475 | 9.797490 | +4.268277 | +3.934765 | Pass |
| \(c\) | 0.10 | 25.936417 | 25.936447 | +8.247835 | +10.347093 | Pass |
| \(c\) | 0.20 | 25.936417 | 25.936544 | +8.247932 | +10.347165 | Pass |
| Equal-drop diagonal | 0.10 | 26.693462 | 26.693467 | +9.109496 | +10.666871 | Pass |
| Equal-drop diagonal | 0.20 | 26.693462 | 26.693625 | +9.109598 | +10.667023 | Pass |

The matched pass concerns its own forecast and the original
trajectory and raw-contrast-based numerical gates. The two
comparative columns are diagnostics, not a new 20% acceptance
gate. Both contrasts have the frozen sign in every case; the
largest relative discrepancy is 0.00144%.

## Independent trajectory checks

All cases pass at the reference steps, with no time rescue
(8192 steps at 0.10 meV; 4096 at 0.20 meV). The worst
forecast trace error is 0.000635% versus 1%. Gauge-state
and gauge-population discrepancies are at most
\(2.43\times10^{-8}\) and \(2.42\times10^{-12}\),
respectively, and the maximum seam probability is
\(9.55\times10^{-11}\). The minimum lowest-band and
whole-group survival are 0.9999997527 and 0.99999999926.
The maximum norm error is \(2.78\times10^{-12}\); the
largest RMS separation and rise are 0.604 and 0.111 Å.

| Direction | \(F\) (meV) | Measured allowance (meV Å) | Frozen \(0.05D_F\) limit (meV Å) |
|---|---:|---:|---:|
| \(a\) | 0.10 | \(7.93\times10^{-7}\) | 0.01668 |
| \(a\) | 0.20 | \(2.22\times10^{-6}\) | 0.01668 |
| \(c\) | 0.10 | \(1.01\times10^{-6}\) | 0.10497 |
| \(c\) | 0.20 | \(3.91\times10^{-6}\) | 0.10497 |
| Equal-drop diagonal | 0.10 | \(1.15\times10^{-6}\) | 0.07787 |
| Equal-drop diagonal | 0.20 | \(4.44\times10^{-6}\) | 0.07787 |

The tightest allowance is over 7,500 times below its
case-specific original limit. The largest separate time,
relative-box and packet-quadrature trace discrepancies are
\(2.12\times10^{-9}\), \(2.22\times10^{-10}\), and
\(2.83\times10^{-12}\) eV Å, respectively. The sealed
archive retains all budget terms, stage arrays, and common-grid
comparison traces.

## Interpretation

The sealed raw contrast is still the magnitude-preserving
sign test. Compared with the raw Hamiltonian, rescaling the
hoppings at fixed \(U\) changes \(U/W\) and both the quadratic
and cubic pair terms; it turns both suppressions into
enhancements and leaves an anisotropic response. Compared
with nominal, the matched Hamiltonian has the same one-electron
bandwidth and \(U\) but markedly different driven excursions.
Thus \(W\) alone does not determine the response. These
comparisons do not establish that the pattern requires
interactions during propagation. **Stopped at the matched
verdict.** Quench and independent free preparations are
distinct future comparisons.

## Reproduction

From the project root with the sealed nominal, raw, and packet
archives, run serially:

```sh
python3 -B -m two_particle.run_molecular_pair_matched_reversal --field-meV 0.20
python3 -B -m two_particle.run_molecular_pair_matched_reversal --field-meV 0.10
```

Stage digests are verified before reuse. All traces and
checkpoints remain local at
`data/molecular_pair_dynamics/short_arc/matched_reversal/`.
The [manifest](two_particle/molecular_pair_matched_reversal.sha256)
links the registration, audit, code, upstream raw result,
and verified archive.
No free controls, interaction quench, channel-decomposition
propagation, or full cycles are part of this batch.

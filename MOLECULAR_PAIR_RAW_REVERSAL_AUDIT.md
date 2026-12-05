# Molecular pair short arc: raw \(b_2\) sign reversal

**All six raw trajectories and all six contrasts pass.** At
both fields, the raw \(b_2\) sign reversal increases the
short-arc excursion along \(a\) by about **6.03%** and reduces
it along \(c\) and the equal-drop diagonal by **11.87%** and
**8.86%**, respectively. The largest relative contrast error
is **0.00719%** against the registered 20% tolerance.

## Driven comparison

\(\Delta_{\rm dyn}\) is the difference of the two peak-to-peak
excursions multiplied by \(F\), not the range of the difference
trace. Both arms use the archived two-node \(64^2\) Peierls traces
on the same 257-point grid. The largest discrepancy between the
entire measured and forecast difference traces is
\(1.68\times10^{-4}\) meV Å. This is a diagnostic, not an
extra acceptance gate.

| Direction | \(F\) (meV) | Forecast contrast (meV Å) | Measured contrast (meV Å) | Excursion change | Relative contrast error | Combined allowance / limit (meV Å) | Contrast |
|---|---:|---:|---:|---:|---:|---:|---|
| \(a\) | 0.10 | +0.33353584 | +0.33355111 | +6.0326% | 0.00458% | \(9.13\times10^{-7}\) / 0.03335 | Pass |
| \(a\) | 0.20 | +0.33353584 | +0.33351185 | +6.0318% | 0.00719% | \(3.21\times10^{-6}\) / 0.03335 | Pass |
| \(c\) | 0.10 | −2.09930795 | −2.09925871 | −11.8679% | 0.00235% | \(1.60\times10^{-6}\) / 0.20993 | Pass |
| \(c\) | 0.20 | −2.09930795 | −2.09923319 | −11.8677% | 0.00356% | \(6.36\times10^{-6}\) / 0.20993 | Pass |
| Equal-drop diagonal | 0.10 | −1.55735140 | −1.55737509 | −8.8568% | 0.00152% | \(1.69\times10^{-6}\) / 0.15574 | Pass |
| Equal-drop diagonal | 0.20 | −1.55735140 | −1.55742494 | −8.8570% | 0.00472% | \(6.73\times10^{-6}\) / 0.15574 | Pass |

All signs agree with the forecasts. Every combined allowance
is more than \(10^4\) times below its registered limit.

## Independent raw trajectory gates

The raw runs qualify at 8192 steps for 0.10 meV and 4096 for
0.20 meV. No time rescue was needed. The forecast error,
bound-group survival and seam entries below are worst cases
across the accepted runs for each row. Gauge state is scored
on \(32^2\); the reported excursion uses \(64^2\).

| Direction | \(F\) (meV) | Raw excursion (Å) | Max forecast trace error | Gauge-state error | Min bound-group survival | Max seam probability | Raw allowance / limit (meV Å) | Trajectory |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| \(a\) | 0.10 | 58.627129 | 0.000314% | \(7.54\times10^{-9}\) | 0.999999999976 | \(2.77\times10^{-12}\) | \(4.64\times10^{-7}\) / 0.01668 | Pass |
| \(a\) | 0.20 | 29.313625 | 0.00125% | \(1.52\times10^{-8}\) | 0.999999999923 | \(1.12\times10^{-11}\) | \(1.59\times10^{-6}\) / 0.01668 | Pass |
| \(c\) | 0.10 | 155.893531 | 0.000416% | \(8.42\times10^{-9}\) | 0.999999999932 | \(9.13\times10^{-12}\) | \(7.81\times10^{-7}\) / 0.10497 | Pass |
| \(c\) | 0.20 | 77.946894 | 0.00169% | \(1.84\times10^{-8}\) | 0.999999999731 | \(3.65\times10^{-11}\) | \(3.10\times10^{-6}\) / 0.10497 | Pass |
| Equal-drop diagonal | 0.10 | 160.265961 | 0.000399% | \(8.70\times10^{-9}\) | 0.999999999914 | \(1.11\times10^{-11}\) | \(8.54\times10^{-7}\) / 0.07787 | Pass |
| Equal-drop diagonal | 0.20 | 80.133010 | 0.00162% | \(1.75\times10^{-8}\) | 0.999999999656 | \(4.59\times10^{-11}\) | \(3.42\times10^{-6}\) / 0.07787 | Pass |

All initial lowest-band populations exceed 0.9999; the minimum
lowest-band survival is 0.9999993865. The maximum gauge-population
and norm errors are \(5.56\times10^{-12}\) and
\(4.84\times10^{-12}\), respectively. The largest RMS separation
is 0.443 Å and the largest increase is 0.0851 Å. The largest
time, box and quadrature displacement discrepancies are
\(1.33\times10^{-9}\), \(1.14\times10^{-10}\), and
\(7.74\times10^{-13}\) eV Å, respectively. The raw budgets are
computed case by case, not taken from the nominal arm.

## Frozen comparison and preparation

The [raw registration](MOLECULAR_PAIR_RAW_REVERSAL_PROTOCOL.md)
uses the qualified nominal baseline and changes only the four
directed \(b_2\) entries (including reciprocal partners) in the
same four-orbital basis. The hopping support, all magnitudes,
donor positions, \(U\), initial packet rule, fields, and scoring
window are unchanged. No one-electron bandwidth rescaling was
applied.

| Initial momenta (\(32^2\)) | Minimum selected squared overlap | Largest alternative squared overlap | Nominal/raw lowest contact probability |
|---|---:|---:|---:|
| \(\Gamma\) | 0.999942876 | \(1.46\times10^{-26}\) | 0.997533754 / 0.997182702 |
| Two-node packet | 0.999942837 | \(1.45\times10^{-9}\) | 0.997533733 / 0.997182684 |
| Three-node packet | 0.999942773 | \(3.79\times10^{-9}\) | 0.997533699 / 0.997182655 |

Packet contact entries are minima over the nodes. At \(\Gamma\),
both spatial singlets are **inversion-odd** and exchange-even.
At nonzero packet momentum the tested inversion maps to the
opposite node, not to a parity sector at the original momentum.
The maximum exchange and inversion state residuals are
\(2.97\times10^{-16}\) and \(1.05\times10^{-13}\), respectively.
The selected states are mutual best matches at every tested
node, and their contact-space squared overlap exceeds
0.999999998. This identifies the corresponding preparations
without claiming that they are identical or tracing an
unregistered interpolation.

## Checkpoint verification and stopping point

The first process timed out after saving the \(32^2\) checkpoint
for the last case (diagonal, 0.10 meV). That was not a failed
numerical gate. Before reusing it, a separate check verified
the grids, initial states, endpoint observables in both gauges,
current and energy traces, gauge mapping, and time budget.
At 8192 steps the checkpoint gauge-state error is
\(8.70\times10^{-9}\) and the time-only budget is
\(8.32\times10^{-10}\) eV Å. The pre-reuse file digest was
recorded and verified externally before launching the unchanged
runner. `stage()` does not itself verify a checkpoint digest
on reload; the sealed archive alone would not prove the
pre-reuse check.

Only the missing \(64^2\) and three-node runs were performed
after restart. `interrupted_results.json` preserves the initial
five outcomes, and `checkpoint_reuse_receipt.json` and
`SHA256SUMS.before_resume` preserve the external checks. The
pre-reuse hashes still match. The final sealed arrays were read
back to recompute both sets of gates and all six contrasts.

The result confirms the registered directional prediction for
prepared repulsively bound pairs on this fixed network and
short arc. It is not a frequency, finite-density, or material
transport result. The original numerical failure and the
failed all-rank cubic accuracy gate are unchanged; the forecast
here came from exact poles. **Stopped at the raw verdict.**
No matched reversal, free controls, full-cycle propagation, or
tail analysis was started.

## Reproduction

From the project root, with the local nominal and packet archives:

```sh
python3 -B -m two_particle.run_molecular_pair_raw_reversal --preflight-only
python3 -B -m two_particle.run_molecular_pair_raw_reversal
```

The first command has no propagation. The second uses the same
solver and convergence tests as the nominal qualification
with the raw Hamiltonian and frozen raw forecasts. It saves the
raw traces, current samples, gauge comparisons and stage
checkpoints in `data/molecular_pair_dynamics/short_arc/raw_reversal/`.
The [manifest](two_particle/molecular_pair_raw_reversal.sha256)
pins this audit, the protocol, the runner, the nominal manifest,
and the local raw archive manifest.

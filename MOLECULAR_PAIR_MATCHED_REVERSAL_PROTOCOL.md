# Molecular pair short arc: bandwidth-matched \(b_2\) reversal

**Registered 26 November 2026 before matched propagation.**
The [raw reversal](MOLECULAR_PAIR_RAW_REVERSAL_AUDIT.md) passed
all six comparisons and is sealed. Do not rerun it or the
nominal arm. This batch uses the pre-existing
[bandwidth match](MOLECULAR_PAIR_DYNAMICS_PROTOCOL.md#1-frozen-input-and-comparison-arms):
multiply **all** raw reversed hoppings by
\(r=W_{\rm nominal}/W_{\rm raw}=1.2853363301786673\), from the
frozen four-band single-electron widths. Do not fit, retune or
match a pair-band width. Keep the donor positions, \(U=2.36119564\)
eV, lowest-bound-band preparation rule, momentum packet, abrupt
switch-on, \((1,0),(0,1),(1,1)\) directions, both drops, and
0 to \(1/8\) short arc unchanged.

Relative to raw, the match changes every hopping magnitude and
preserves the sign pattern. Relative to nominal, it changes both
the \(b_2\) signs and the magnitudes. In particular
\(M_2^{\rm matched}=r^2M_2^{\rm nominal}\) and
\(M_3^{\rm matched}=r^3 M_3^{\rm raw}\). This comparison tests
whether equalizing \(W\) changes the response; it does not isolate
an interaction-only mechanism or establish a decomposition into
independent causal contributions.

## Frozen predictions and existing gates

Read the exact finite-packet traces from the frozen packet archive.
The scaled excursions and contrasts below are rounded, in meV Å,
and are the same at both drops:

| Direction | Matched \(F A\) | Matched minus nominal | Matched minus raw |
|---|---:|---:|---:|
| \(a\) | 9.797475 | +4.268316 | +3.934780 |
| \(c\) | 25.936417 | +8.247813 | +10.347121 |
| Equal-drop diagonal | 26.693462 | +9.109525 | +10.666877 |

The frozen matched forecast is enhancement in **all three**
directions relative to nominal. It does not predict that \(c\)
or diagonal suppression will survive bandwidth matching.

Use the qualified CF4 kernel without a bound-band projection.
Use both gauges on \(32^2\), compare \(32^2\) and \(64^2\)
in Peierls gauge at accepted resolution, and independently
compare two- and three-node quadrature on \(32^2\). Keep all
original [short-arc physical gates](MOLECULAR_PAIR_SHORT_ARC_PROTOCOL.md#pass-criteria-per-geometry-direction-field),
including \(<1\%\) trace error against the **matched** forecast,
and the existing \(10^{-5}\) state and \(10^{-6}\) population
gauge limits. Score the original 257 outputs with the microstep
current integral and independent mechanical-energy check.

| \(F\) (meV) | Coarse steps | Reference steps | Sole time rescue |
|---:|---:|---:|---:|
| 0.10 | 4096 | 8192 | 16384 |
| 0.20 | 2048 | 4096 | 8192 |

Keep the same time-only stop and rescue rule as in the
[raw registration](MOLECULAR_PAIR_RAW_REVERSAL_PROTOCOL.md).
A spatial or final budget failure does not unlock a further
refinement. As in the original matched-arm scorer, retain
the strict \(0.05D_F\) allowance where **\(D_F\) remains the
absolute raw-minus-nominal frozen contrast** in that direction.
Do not use the larger matched contrast to relax it. Charge
the independently measured time, box, packet, gauge, energy,
current-integration and static terms.

For each qualified case, report the matched-vs-nominal and
matched-vs-raw differences in peak-to-peak excursion on the
common grid, their signs, and agreement with the frozen
matched forecasts. The original scorer did not apply the raw
20% comparative gate to the matched arm; these contrasts are
diagnostics and do not create a new pass condition. Archive
failed cases, if any, without selecting other states or fields.

Write each stage with a local digest and verify that digest
before any checkpoint reuse. The two fields may be executed
as separate serial jobs without changing the registration.
Stop after all six matched outcomes. Do not start free
particles, an interaction quench, a channel-decomposition
propagation, full cycles, or any other numerical extension.

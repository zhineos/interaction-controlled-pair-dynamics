# Four-interval generator and scoring-projector pilot passed

The separately [registered pilot](../../MOLECULAR_PAIR_WIDE_GENERATOR_PILOT.md)
passed on the **full** slab \([128/2048,132/2048]\) for the nominal
arm, packet fiber 3, \(64^2\), \(c\), \(F=0.20\) meV. There were
1,056 contour evaluations, with no slab refinement or propagation.
The sealed raw-arm single-interval pilot did not change.

| Enclosure error | Outward upper bound (display rounded up) | Pilot limit |
| --- | ---: | ---: |
| Shifted generator, uniform on slab | \(3.871436\times10^{-10}\) eV | \(5\times10^{-9}\) eV |
| Connection, uniform on slab | \(2.077606\times10^{-7}\) | \(2\times10^{-6}\) |
| Mechanical matrix, maximum over 5 scores | \(2.514124\times10^{-11}\) eV | \(5.2\times10^{-9}\) eV |
| Lowest-rank projector, maximum over 5 scores | \(1.257211\times10^{-9}\) | \(3\times10^{-7}\) |

The exact integer product calculation gives
\(\max_{0\le x\le1}\prod_{k=0}^{10}|x-k/10|\le4.313981\times10^{-6}\).
Together with the disk derivative bound it gives analytic interpolation
remainders below \(6.211\times10^{-11}\) eV and
\(2.470\times10^{-10}\) for the generator and connection. These
remainders are added to the amplified validated nodal errors. The
reported continuous enclosures do not rely on comparisons at
off-interpolation points.

All five mechanical matrices are stored explicitly in
`wide_generator_pilot.json`. At each score, exact rational cardinal
factors and the actual product of eleven distances give
score-specific interpolation errors. The mechanical matrix is
obtained by **adding back** \(i\eta V^\dagger V'\) and \(UI_4\)
to the shifted generator. The rank-one projector is never taken
from the evolution generator.

In the reduced mechanical matrix \(M\) there is one eigenvalue
between the two sealed static tests \(a<b\); the other three are
above the third test \(c\). The candidate value \(\mu\) satisfies
\(a<\mu<b\). If \(w\) is the stored vector, \(\widehat M\) the
mechanical center and \(e_M\) its error, the exact complement applied
to \(w/\|w\|\) has norm at most
\[
\frac{\|(\widehat M-\mu I)w\|/\|w\|+e_M}{c-\mu}.
\]
In rank one this bounds the difference between the exact lowest
projector and the projector onto the normalized trial vector. The
score stores the vector, its norm lower bound, and the original
mechanical residual. This argument uses the sealed static inertia
counts, plus the new outward small-matrix arithmetic, not a
numerical eigengap estimate.

The replay re-reduced the node enclosures and score residuals
without rerunning contour actions or eigensolves. A separate
floating-point secular-frame check at scores 129 and 131 gave
mechanical discrepancies below \(2.68\times10^{-14}\) eV and
projector discrepancies below \(2.59\times10^{-13}\). Those
comparisons are corroboration, not extra error bounds.

## Production readiness and limits

With shared endpoints, the proposed four-interval layout needs
492,288 contour evaluations for both arms and all four fibers,
versus 1,966,848 at the original width. At the approximately
295-second wall time observed for 1,056 evaluations with three
workers, a straight extrapolation is about **38 hours** at the same
throughput, excluding additional production work. This is a
planning estimate, not a performance bound.

The defect and scoring building blocks in
`two_particle/molecular_pair_four_band_defect.py` passed four
synthetic tests, including an interior defect invisible at the
endpoints and a passing weighted packet with one fiber above the
packet threshold. `PairMotionFourBandDefect.lean` checks six lemmas
without `sorryAx`: continuous defect transport, jump accumulation,
mechanical residual transfer under spectral coercivity, occupation
error, packet weighting and the scalar interpolation cell bound.
These checks do not certify any propagated molecular state or
formalize the Cauchy/divided-difference estimate.

Production is not yet registered. Its executable must bind each
checksummed slab checkpoint to its arm, fiber, rational time
coordinates, upstream manifest and predecessor; reuse endpoints
without double-counting; and freeze the contour budget, polynomial
degree, microstep count, timeout and inconclusive stopping rules.
At each score, retain the separate launch, integrated evolution,
jump and projector amplitude errors. Square the resulting fiber
amplitude bounds and average with the registered four equal
weights. The unchanged gate is \(8.95\times10^{-7}\) for each
packet score in both arms. There is no new per-fiber probability
gate. No propagated state, higher-rank occupation, or excursion
sign is claimed here.

From the project root:

```sh
python3 -B -m two_particle.certify_molecular_pair_wide_generator --verify reports/molecular_pair_spectral_robustness/wide_generator_pilot.json
python3 -B -m unittest two_particle.test_molecular_pair_four_band_defect
```

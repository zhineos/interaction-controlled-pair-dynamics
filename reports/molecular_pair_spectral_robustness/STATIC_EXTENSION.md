# Static pole and outside-group inputs complete

The static extension closes the full sampled pole contrast and the
native outside-group leakage input of the existing **finite-grid**
certificate. The higher-rank leakage input is not yet validated; no
driven contrast sign is certified. Neither crossed seam failure was
reclassified. No time evolution was run in this extension.

| Input | Result | Registered requirement |
| --- | --- | --- |
| \(64^2\) lowest-pole frames | 2,056/2,056; 6,168 inertia tests | Counts \(4,3,3\) at each frame |
| Minimum isolated lowest-to-next separation at scored frames | \(>0.01999997\) eV | Positive |
| Sampled pole contrast (meV Å) | \([-2.099644590,-2.098971301]\), displayed outward | Upper endpoint \(\le-2.08\) |
| Nominal coupling \(D=\sup_s\|(I-P)H'P\|\) | \(\le1.343364\) eV | \(\le1.38\) eV |
| Raw coupling \(D\) | \(\le1.352091\) eV | \(\le1.38\) eV |
| Native weight outside the upper group, nominal | \(\le9.3660\times10^{-8}\) | \(\le10^{-7}\) |
| Native weight outside the upper group, raw | \(\le9.4856\times10^{-8}\) | \(\le10^{-7}\) |

The previous exact preparation infidelity bound
\(5.716326279057\times10^{-5}\) still applies. The two coupling
enclosures cover the **whole arc**, not just the 40 static checks,
because of the between-sample derivative bound.

## Static pole method

The fast contact calculation uses candidates from the two
one-electron diagonalizations. For a trial eigenbasis \(W\) with
verified Gram defect \(g<1\), its polar unitary satisfies
\(\|W-U_W\|\le g\). A verified eigenstate residual for \(W\), plus
\(g(\|h\|+\|\Lambda\|)\), bounds the perturbation from \(h\)
to \(U_W\Lambda U_W^\dagger\). The two leg perturbations add.
The resolvent identity bounds the resulting contact-resolvent
error; a separate \((2+e)e\) factor accounts for using the
nonunitary tensor trial basis, where \(e=2g+g^2\) bounds the
tensor basis error. Neither diagonalizer nor numerical inverse
is accepted as exact. The final inertia uses the pilot's verified
congruence and signed Gershgorin discs. The smallest disc distance
from zero was \(8.4874\times10^{-9}\).

All 16 pilot test energies and counts reproduced. As an additional
static check, the pilot's direct inverse-action method was applied
to nominal frame \(j=37,k=2\) and raw frame \(j=203,k=3\);
both returned \(4,3,3\) at the same test energies.

The stored interval endpoints are dyadic. The read-only checker
recomputes packet averages and the two sampled peak-to-peak
intervals in exact rational arithmetic and checks that they fit
the reported outward interval. This is independent reduction of
the brackets, not independent recomputation of all inertias.

## Coupling enclosure

For each trial four-column matrix \(V\), enclose
\(g=\|V^\dagger V-I\|\) and \(R=HV-V\Lambda\). Every exact
excluded eigenvalue is at most \(2B\). In the excluded space each
column obeys
\[
\|Qv_i\|\le\|r_i\|/(\lambda_i-2B).
\]
The corresponding trial projector \(\widehat P\) is obtained by
orthonormalizing \(V\); \(\|P-\widehat P\|=\|Q\widehat P\|\) for
these equal-dimensional groups. Hence its error is bounded by
\(\|R\|_{\rm F}/[(\min_i\lambda_i-2B)\sqrt{1-g}]\).
The largest projector error upper bound across the 40 samples
was \(5.77\times10^{-14}\).

The interval evaluation encloses \((I-VV^\dagger)H'V\) directly.
Orthonormalization and the Gram defect bound give a trial-group
coupling upper bound of
\(\|(I-VV^\dagger)H'V\|_{\rm F}/\sqrt{1-g}+M_1g\).
Add \(2M_1\|P-\widehat P\|\) for the exact group.
The physical bond derivative keeps the donor offset explicitly
even though its matrix is expressed in the cell frame.
Finally add the uniform half-cell pad
\((M_2+2M_1^2/\gamma)/64\) to the largest certified sample, and
apply the previously derived Kato bound. The interval arithmetic
has the same IEEE-754 assumptions as the pilot.

## Remaining task

`PairMotionAdiabaticGroup.lean` checks six lemmas with standard
axioms only. These include the projected differential equation,
the Duhamel forcing integral, transfer to higher-rank amplitude,
the contact-frame lower bound and the rational acceptance
arithmetic. It does not validate an evolved four-component state.
The separate [four-band design](../../MOLECULAR_PAIR_FOUR_BAND_CERTIFICATION_DESIGN.md)
sets out the next implementation: first enclose a smooth generator
on a continuous slab, then register and validate a four-band
integration under the unchanged \(10^{-6}\) full higher-rank
threshold. No reduced evolution, native reconstruction, larger box,
or intermediate interaction has been run.

Replay commands (use fresh output paths):

```sh
python3 -B -m two_particle.certify_molecular_pair_static_extension poles --out <new-poles.json>
python3 -B -m two_particle.certify_molecular_pair_static_extension coupling --out <new-coupling.json>
python3 -B -m two_particle.verify_molecular_pair_static_extension
```

# \(128^2\) crossed-preparation follow-up: both seam gates still fail

Both registered retained-\(U\) cases at \(c,\ 0.20\) meV completed,
with no new native or quenched propagation. Replaying each native source
rule on \(64^2\) reproduced the archived array exactly. The same source
rule initialized \(128^2\) without projecting onto the receiving band.
The capped follow-up is complete.

| Source / receiver | Peak total seam \(64^2\) | Peak total seam \(128^2\) | \(128^2/10^{-7}\) | Retained raw-minus-nominal contrast (meV Å) | Contrast allowance (meV Å) |
|---|---:|---:|---:|---:|---:|
| Nominal / raw | \(8.424\times10^{-6}\) | \(3.050\times10^{-6}\) | 30.5 | −2.100822 | 0.008643 |
| Raw / nominal | \(1.006\times10^{-5}\) | \(5.625\times10^{-6}\) | 56.3 | −2.099415 | 0.001680 |

The negative signs remain **provisional**, with the native comparison
kept at \(64^2\). The sup differences of the crossed displacement traces
under box refinement were \(6.89\times10^{-5}\) and \(2.76\times10^{-4}\)
meV Å. Norm, direct current and displacement-budget checks passed;
none overrides the failed seam. Peak total RMS separation rises to
3.721 and 4.224 Å. It is a diagnostic, not the native 2 Å gate.

At all seven diagnostic times the receiving group weight remains about
0.999943. The group's seam contribution is below \(7\times10^{-32}\),
and at times with appreciable seam the outside-group component accounts
for that seam, including the explicitly measured interference term.
At the endpoint, the outside-group mass is \(5.72\times10^{-5}\) in
both cases. Its conditional RMS separation is 489 or 556 Å, and the
upper edges of the conditional median and 90th-percentile bins are
(448, 724) and (516, 804) Å. These are torus distributions; since the
seam fails, they are not the infinite-volume tail shape.

The initial outside-group state gives free ballistic relative \(c\)-axis
RMS scales of 1756 and 2588 Å when its initial band velocities are
held over the 1.292 ps arc. These estimates neglect the field changing
velocity and retained interactions; they are planning scales, not
propagation bounds. Both exceed the \(128^2\) half-width of 539 Å.
The observations support the broad-tail explanation of the failed gate,
but do not justify extrapolating a passing grid size from two boxes.
A larger calculation or a validated tail-insensitive observable bound
needs a separate protocol; the interaction scan stays blocked.

Data: `data/molecular_pair_dynamics/short_arc/common_preparation_c_box128/`.
`component_metrics` axes are sample, component (total, group, outside,
interference), metric (mass, second moment in Å², seam mass); `radial`
uses the same component order with Å bin edges. The full crossed
propagation was not repeated by another solver. Read-only checks:

```sh
python3 -B -m two_particle.verify_molecular_pair_common_preparation_box
python3 -B -m two_particle.plot_molecular_pair_common_preparation_box
```

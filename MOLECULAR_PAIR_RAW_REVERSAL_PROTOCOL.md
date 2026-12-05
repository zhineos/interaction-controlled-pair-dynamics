# Molecular pair short arc: raw \(b_2\) sign reversal

**Registered before raw propagation.** The [nominal qualification](MOLECULAR_PAIR_NOMINAL_QUALIFICATION_AUDIT.md)
passed all six cases. Use those archived nominal results without
rerunning them. This registration changes only the signs of the
four directed entries in the frozen \(b_2\) bond orbit, including
both transpose partners. Do not rescale any hopping magnitude.
Keep the same molecular network, physical donor offsets,
\(U=2.36119564\) eV, and the original
[packet, field, and acceptance registration](MOLECULAR_PAIR_SHORT_ARC_PROTOCOL.md).
The raw arm is a model comparison, not a proposed material change.

## Initial-state correspondence (no propagation)

Verify the raw block support, magnitudes, and sign mask against
the pinned 10-bohr orbit map. Use the same exchange-even spatial
singlet, total momentum and lowest isolated bound pole preparation
in each arm. At \(\Gamma\) verify the common molecular inversion
on the hopping blocks and measure the inversion eigenvalue of
the selected state in each arm. On the packet nodes, inversion
interchanges \(K\) and \(-K\), and is not a parity label at
general \(K\).

At \(\Gamma\) and all nodes of both packet quadratures on \(32^2\),
archive the full four-by-four squared cross-overlap matrix in
the common orbital frame, the onsite-contact probability of
each bound state, and squared cross-overlaps after normalization
in the contact space. Check singlet exchange and the inversion
mapping residuals (\(<10^{-9}\) in normalized state norm).
Require matching inversion parity at \(\Gamma\) and a mutual
maximum overlap for the two selected states within the four
bound states at each tested momentum. This is a correspondence
check, not equality of the states or proof of an interpolating
branch. If ambiguous, report it and stop before propagation;
do not change the preparation, count another rank or search
an interpolation. Record contact weights without introducing
a new transport threshold.

## Six independent raw qualifications

Use the same double-precision CF4 kernel, both independently
propagated gauges, microstep current integration and the 257
scored times \(0\le s\le1/8\). Apply the
[nominal numerical protocol](MOLECULAR_PAIR_NOMINAL_QUALIFICATION_PROTOCOL.md)
to the raw Hamiltonian and its own frozen forecast. Use the
two-node rule on fixed \(32^2\) for both gauges, compare \(32^2\)
with \(64^2\) using the Peierls gauge, and compare the two- and
three-node rules separately on \(32^2\).

| Drop \(F\) (meV) | Coarse steps | Reference steps | Sole time rescue |
|---:|---:|---:|---:|
| 0.10 | 4096 | 8192 | 16384 |
| 0.20 | 2048 | 4096 | 8192 |

Apply the same time gate, including the state-norm \(10^{-5}\)
and population \(10^{-6}\) gauge tolerances. Use the sole
rescue only if that case's time gate fails; a failed spatial,
quadrature, budget, or contrast check does not unlock further
refinement. Score the full original physical gates, including
seam \(<10^{-7}\), on both accepted \(32^2\) gauges and the
two refined Peierls runs. The raw numerical budget adds the
measured time, box, packet, gauge, energy-identity, current
quadrature, and frozen static uncertainty terms; it must be
\(<0.05 D_F\) per case. Do not substitute nominal errors.

## Frozen comparison

Read exact \(\Delta_{\rm pred}\) values from the checksummed
packet archive. The rounded values, at either drop, are:

| Direction | Raw change in \(F\)-scaled excursion (meV Å) | Relative change |
|---|---:|---:|
| \(a\) | +0.33354 | +6.0% |
| \(c\) | −2.09931 | −11.9% |
| Equal-drop diagonal | −1.55735 | −8.9% |

Use the two-node \(64^2\) Peierls result in each accepted arm.
On the common 257-point grid, compute the two peak-to-peak
excursions \(A\) separately and then
\(\Delta_{\rm dyn}=F(A_{\rm raw}-A_{\rm nominal})\).
Do not use the peak-to-peak range of the difference trace.
Keep both signed displacement traces and their difference and
report the largest difference from the frozen contrast trace
as a diagnostic. For each qualified comparison require
\(\operatorname{sgn}\Delta_{\rm dyn}=\operatorname{sgn}\Delta_{\rm pred}\),
\(\lvert\Delta_{\rm dyn}-\Delta_{\rm pred}\rvert/D_F<0.20\)
and the sum of measured raw and nominal numerical allowances
\(<0.10D_F\), with \(D_F=\lvert\Delta_{\rm pred}\rvert\).
An unqualified raw arm cannot support a contrast claim.

Archive all six outcomes, including failures, and checkpoint
each numerical stage locally with checksums and provenance.
Stop at the raw verdict. No bandwidth-matched reversal,
free-control propagation, full cycle, tail analysis, or
physical parameter scan is authorized by this registration.

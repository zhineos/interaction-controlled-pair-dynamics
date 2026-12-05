# Molecular pair transport: short-arc run registration

**25 November 2026.** This is the first driven test following the
[static preflight](MOLECULAR_PAIR_FIELD_PREFLIGHT.md). Keep its three
four-molecule arms, physical donor positions, absolute
\(U=2.36119564\) eV, and directions \(d=(1,0),(0,1),(1,1)\).
Stop at \(s=Ft/(\pi\hbar)=1/8\); no full cycles, harmonic scores,
additional couplings, or changes to the zero-field cubic verdict.

## Preparation and field gate (no propagation)

- Prepare the lowest bound singlet at each initial momentum in
  the smooth real, separable envelope
  \(f(k)\propto\prod_i\cos^2(\pi k_i/(2\delta))\) for
  \(|k_i|\le\delta=1/768\) reciprocal cycles, zero outside.
  Choose phases by positive overlap of the initial singlet with
  its \(\Gamma\) state in the physical orbital frame. For diagonal
  momentum observables and changes in the integrated current,
  different bulk canonical momenta do not interfere.
  Integrate with the two-node Gaussian quadrature of the
  \(\cos^4\) weight in each axis, checking against its three-node
  rule; both are normalized to unit packet weight.
- Provisional common primitive-axis drops: **0.10 and 0.20 meV**.
  Before propagation, qualify the entire tube on a \(3\times3\)
  offset mesh spanning \([-\delta,\delta]^2\), at 129 equally
  spaced short-arc fractions. Use \(16^2\) relative cells for this
  scan and check the \(32^2\) relative grid at both ends, the
  smallest-gap and largest-coupling nodes on each tube. Subtract
  the nearest-node gap allowance
  \(2\pi L_d\Delta s+2\pi\delta(L_a+L_c)\), with
  \(L_v=\sum_R |v\cdot R|\|h_R\|_2\), and twice the sampled
  relative-grid energy error. Require the lower result to exceed
  \(10^{-3}W\), the energy differences to be below \(10^{-8}W\),
  and resolved rank and group coupling differences at the mesh
  checks below \(10^{-6}\) eV. Report the maximum sampled physical
  bound-rank coupling \(C=\|P_{\rm b\setminus1}H'_s P_1\|\) and
  its continuum counterpart. Both provisional drops must satisfy
  \(FC/(\pi g^2)<0.05\) using the guarded tube gap (and the
  frozen continuum gap for the group check). This is a planning
  diagnostic, not an analytic survival bound. If a drop is not
  qualified, stop; do not substitute another.
- Archive the exact packet-averaged signed displacement
  \(F\Delta X_\parallel(s)\) and its peak-to-peak range as in the
  field protocol, on 257 output points. Compare quadrature orders
  and compare \(16^2/32^2\) relative boxes on every eighth output
  point before freezing forecasts.
  For the raw geometric contrast in each direction use the absolute
  difference of the two packet-averaged excursions, \(D_F\), in
  \(F\)-scaled units. Require static prediction uncertainty
  \(<0.01D_F\). Use the two-node forecast for scoring; retain the
  three-node curve as an independent convergence check.

## Full two-electron dynamics and qualifications

Propagate all 16 relative orbital channels and the contact
interaction, not a projected bound Hamiltonian. The bulk temporal
Peierls gauge uses both electrons' physical bond vectors, including
the donor offsets. As an independent gauge control also propagate
the scalar-gauge characteristic: the same accelerated momentum
with cell-only Fourier phases, plus the explicit diagonal
\(F\,d\cdot(\tau_\alpha+\tau_\beta)\). Relate the two states by the
product of donor phases. For the scalar energy identity evaluate
the instantaneous kinetic plus interaction energy and the
longitudinal displacement separately from current integration.
There is no COM torus in this bulk calculation; the relative torus
and total-momentum quadrature are refined separately.

Use a fourth-order two-exponential commutator-free integrator,
with each exponential evaluated by a converged Chebyshev series.
The standard grid is \(8^2\) relative cells and 128 equal steps
and current output intervals. The reference is \(16^2\) and 256
steps/intervals; use the two-node packet rule in both. On both
nominal \(a\)-axis fields separately change steps alone, boxes
alone, and then the two- to three-node packet quadrature at the
reference settings. Check the scalar/Peierls trace, populations,
and wavefunction on nominal \(a\) and diagonal at the higher
field at reference settings. Verify both gauge operators on a
small open cell set before propagation. No refinements beyond
these are implied. Archive all original failures.

### Pass criteria (per geometry, direction, field)

- Initial lowest-band population \(\ge0.9999\); lowest-band
  and whole bound-group survival \(\ge0.99\) and \(\ge0.999\)
  at all scored times. Norm error \(<10^{-9}\). RMS projected
  separation \(\le2\) Å and no rise above its initial value by more
  than 0.5 Å, with relative seam probability \(<10^{-7}\) on the
  reference grid. Use the complete bound projector, not contact
  probability as a survival proxy.
- The maximum longitudinal trace error must be \(<1\%\) of the
  packet-averaged predicted excursion. Across each raw/nominal
  pair the peak-to-peak contrast must have the correct sign and
  agree within \(0.20D_F\). For each direction/field, compare the
  full traces on the common output grid: the sum of nominal and
  raw numerical allowances must be \(<0.10D_F\). Use the measured
  coarse-to-reference difference (or summed separate changes if
  larger) and add the measured prediction, current/energy,
  gauge, and momentum-quadrature discrepancies. A comparison
  may fail even if each individual trace passes.
- Run and score **all nominal cases first**. Do not start raw
  cases if nominal dynamics or its per-arm numerical allowance
  (\(0.05D_F\)) fails. Score the raw comparison before starting
  the matched reversal; do not use the matched arm to rescue it.
- Independent short-arc controls: nominal equal-drop diagonal
  at 0.20 meV, one electron in the lowest free band near
  \(\Gamma\), plus a noninteracting spin-singlet separated
  preparation built from two translated copies of the free
  packet. Check independent one-electron propagation and the
  tensor-product two-electron reference, retaining any free
  displacement rather than imposing a no-motion gate. These
  are not interacting scattering controls, and no frequency
  estimate is admissible on the short arc.

Preserve signed displacements, survival, relative separation,
checks and full traces locally with checksums. Stop after the
short arc even if it passes. No finite-density, pressure,
screened-interaction or superconductivity conclusion follows.

# Production registration: same-state interaction quench

**Registered 26 November 2026 before production.** This is
the bounded follow-up to the sealed
[one-case validation](MOLECULAR_PAIR_INTERACTION_QUENCH_AUDIT.md).
Freeze this protocol, the parameterized production source,
the read-only scorer, and the upstream manifests in
`two_particle/molecular_pair_quench_production_registration.sha256`.
Do not modify the validation source or archives.

## Cases and preparations

Use the sealed nominal, raw \(b_2\), and bandwidth-matched
Hamiltonians; directions \(a\), \(c\), equal-drop diagonal;
and drops 0.20 and 0.10 meV, in that field order. The
driver takes the Hamiltonian, direction, and physical drop
explicitly. The 18 existing interacting trajectories are
references, not reruns. For each case load the exact archived
two-node \(64^2\) initial vectors and weights. Use the
corresponding archived two- and three-node \(32^2\) preparations
for the grid and packet tests. Do not generate new packets.

At switch-on remove \(U\) from the propagator only. Keep the
original field, donor offsets, \(s=Ft/(\pi\hbar)\), short arc
\(0\le s\le1/8\), and 257 scored times. The mechanical energy
starts immediately **after** the quench, not at the interacting
expectation. No bound-band survival or localization gate applies.

## Qualification, before any contrast is scored

- Check **every** archived preparation, including both \(32^2\)
  grids: saved momentum nodes and weights, unit state norm per
  fiber, exchange symmetry of the full state, exchange relation
  of its two independently contracted density blocks, unit
  summed density trace per fiber, Hermiticity and positivity.
  Independently contract the initial \(U=0\) mechanical energy
  and physical center-of-mass current in the full state and in
  the reduced blocks. Use the validation's \(10^{-11}\) tolerance
  for the residuals and energy/current differences, the latter
  in eV and eV Å. Also check that the archived interacting
  mechanical energy differs from the post-quench kinetic energy
  by \(U\) times the exact archived contact weight at \(s=0\).
  Check this energy jump to \(10^{-11}\) eV. A failed preparation
  blocks that case rather than changing its state.
- At the reference steps independently compare the one-electron
  scalar-gauge solution with temporal DOP853 at all four primary
  packet fibers and the \(64^2\) relative-grid indices
  **\((0,0),(16,8),(48,56)\)**. The last two are opposite nonzero
  momenta. Keep the \(10^{-7}\) maximum state-norm tolerance
  after orbital-phase mapping. DOP853 uses `rtol=2e-12`,
  `atol=2e-13`. A failed replay blocks that case. The pilot may
  count only after all added static and spot checks pass and
  the sealed reference/archive, grid, and step choices match.
- Use the validated reduced kernel at 2048/4096 steps for
  0.20 meV and 4096/8192 for 0.10 meV. At fixed \(64^2\)
  compare the two time resolutions. At reference steps
  compare \(32^2/64^2\) and separately compare two versus
  three nodes at \(32^2\). Keep all half/full microstep current
  and post-quench mechanical-energy traces, including endpoints.
  Require fiber trace drift \(<10^{-9}\) and agreement of the
  compiled scored current with the separate two-leg density
  contraction to \(10^{-10}\) eV Å at each scored time. Check
  the initial kinetic energy against the static score within
  \(10^{-11}\) eV.
- Add the measured sup-norm displacement differences for
  time, grid, packet, and the largest reference current
  integration and energy-identity discrepancies. Charge the
  measured direct/reduced discrepancy for the eligible pilot.
  In other cases separately charge a \(10^{-9}\) eV Å
  **implementation reserve**, not a measured error or
  certified bound. The predetermined DOP853 spot checks
  do not turn that reserve into a uniform bound. Compare
  each total with the original \(0.05D_F\), using the absolute
  frozen raw **interacting** contrast as a numerical resolution
  scale. No rescue settings or additional grids are allowed.

## Contrasts and interaction diagnostics

Take each longitudinal peak-to-peak excursion \(A\) before
subtraction. A raw or matched contrast is qualified only where
both its quenched arms pass. Report the separate interacting
and quenched contrasts, along with their difference. Primary:
\[
\mathcal I_{\rm raw}
 =F[(A^U_{\rm raw}-A^U_{\rm nom})
    -(A^0_{\rm raw}-A^0_{\rm nom})].
\]
Use matched instead of raw for the secondary diagnostic.
Use absolute values in meV Å, not percentages of a contrast
near zero. For any arm's uniform displacement allowance \(b\),
charge \(2b\) to its peak-to-peak excursion. Add the terms for
the two arms of each contrast and all four arms of \(\mathcal I\).
These are numerical sensitivity allowances, not statistical
intervals or rigorous error bounds. Call a sign resolved only
when the absolute difference exceeds its allowance; otherwise
report **unresolved**, not negligible. There is no predicted
sign, no sign-based pass criterion, and no claim of equivalence
when an effect is unresolved.

Each arm compares the same state with and without interactions
during propagation. Cross-arm preparations are not identical,
so \(\mathcal I\) is not a universal decomposition of kinetic
and interaction effects. Preserve signed traces, stage digests,
scores, qualified comparisons and explicit reasons for failures.
Verify stored stage digests before reuse and independently
recompute the gates, contrasts and interaction diagnostics
before sealing. **Stop at the production verdict.** Do not
launch independent free preparations, full cycles, a \(U\) scan,
another geometry, finite-density or material calculations.

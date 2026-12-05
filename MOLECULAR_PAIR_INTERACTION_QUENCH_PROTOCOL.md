# Same-state interaction quench: one-case method validation

**Registered 26 November 2026 after sealing the
[bandwidth-matched result](MOLECULAR_PAIR_MATCHED_REVERSAL_AUDIT.md).**
This registration authorizes a single validation case, not
the full three-arm contrast study. Validate the reduced
calculation on **nominal, equal-drop diagonal, \(F=0.20\)
meV**. This drives both cell components and tests the
physical orbital phases in the two directions. No other
Hamiltonian, direction or drop is propagated in this validation.

## Same preparation, different evolution

Use the exact `initial` vectors and momentum weights from
the sealed nominal `nominal_diagonal_0.20_n64.npz` trace.
Keep the donor positions, lattice, hopping magnitudes and
signs, sudden switch-on, physical field, \(0\le s\le1/8\),
and 257 scoring points. At the switch-on set \(U=0\) **in
the propagator only**. Do not replace the prepared pair by
a free eigenstate, a product, or a dephased state. The
reference interacting trace already exists and is not rerun.
There is no \(U=0\) repulsive bound-band projector, so do not
score survival, localization or relative seam as quench
acceptance gates. The observable is longitudinal
center-of-mass displacement, not pair survival or refocusing.

## Exact reduced evolution for a one-body observable

For a fixed canonical momentum fiber with amplitudes
\(Z_{ij}(q)\), the individual momenta in radians at \(s=0\)
are \(p_\pm=\pi k_0\pm q\). In the scalar characteristic
their cell momenta are \(p_\pm-\pi s d\), half the
total-momentum shift in radians. The scalar Hamiltonian
has the one-leg diagonal field term \(F\,d\cdot\tau\).
The temporal form has the physical Peierls phase
\(\exp[-i\pi s\,d\cdot(R+\tau_j-\tau_i)]\) on each hop.
Thus neither leg is accelerated by the total pair shift.

The momentum-diagonal reduced blocks needed for current
and mechanical energy are
\[
 R_+(q)=Z(q) Z(q)^\dagger,\qquad
 R_-(q)=Z(q)^T Z(q)^* .
\]
At fixed \(k_0\), different \(q\)'s on a given leg have
orthogonal momenta on the other leg. For the packet,
only the canonical-momentum diagonal enters the specified
bulk one-body observables; use the archived packet weights.
This does not remove orbital coherence within any
\(R_\pm(q)\). In free evolution the exact reduced blocks are
\(V_\pm R_\pm V_\pm^\dagger\). Sum the two leg currents and
divide by two for the center-of-mass current. Use the same
physical bond current as the interacting scorer, including
donor offsets. Check the displacement independently with
the two-leg mechanical-energy identity. Do not infer
relative-coordinate probabilities from these reduced blocks.

## Independent validation and stop

1. From the archived \(64^2\) initial state, verify both
   reduced blocks are positive semidefinite, have unit
   summed trace on each fiber, respect exchange and give
   the same initial mechanical energy and physical
   longitudinal current as direct two-electron contractions.
   Tolerance: \(10^{-11}\) in trace, matrix symmetry,
   positivity (negative-eigenvalue magnitude) and in eV for
   energy (eV Å for the scaled current).
2. Evolve the one-electron unitaries and compare the reduced
   result with a direct \(U=0\) evolution of all sixteen
   relative orbital channels on the same \(64^2\) state.
   Use independent operator implementations and the two
   orbital-phase conventions. Compare phase-mapped reduced
   blocks reconstructed from the direct states, longitudinal
   current and integrated displacement, with absolute
   tolerances \(10^{-8}\) (aggregate density Frobenius norm,
   eV Å for scaled current) and \(10^{-9}\) eV Å
   (displacement) on the scoring grid. The direct evolution
   uses the existing 4096-step CF4 reference. Check the
   one-leg solver independently on the \(\Gamma\)-nearest
   relative node \(q=0\) of each archived packet fiber using
   adaptive DOP853 in the same case (state norm \(<10^{-7}\)).
3. Compare one-leg time integration at 2048 and 4096 steps,
   and its full and half-density current integrations.
   At 4096 compare archived \(32^2/64^2\) two-node states
   and the archived two-/three-node \(32^2\) states to
   test the momentum quadratures; these are numerical
   realizations of the same preparation rule. Archive
   each discrepancy separately. Sum absolute displacement
   discrepancies for time, relative grid, packet quadrature,
   current integration, energy identity, and direct-vs-reduced
   implementation. Require \(<0.05D_F\), using the frozen
   diagonal raw contrast only as a resolution scale, **not**
   as a prediction for the quench. There is no same-sign
   gate. If validation fails, archive it and stop; no new
   setting, refinement ladder or production runs are authorized.

Report the one-case method verdict and stop. A separate
registration is required for the six directions-by-fields
comparisons across nominal, raw and matched. Its primary
interaction diagnostic will be the difference of the
interacting and quenched raw-minus-nominal
\(F\)-scaled excursions, with each arm starting from its
own identical archived preparation in the two evolutions.
Independent free preparations, full cycles and interaction
sweeps are outside this validation.

# Molecular-network bound pairs in an electric field

**Registered 25 November 2026.** This registration authorizes only
the field-free trajectory and coupling preflight. Field strengths,
packet widths, propagation times and numerical settings must be
registered separately **after** that preflight and **before** any
time evolution. No parameter is chosen from time-evolution outcomes.

**Units erratum after the first static check.** The original draft
converted a reciprocal-cycle fraction as if it were a phase in
radians. The velocity-integral check caught the error. The corrected
cycle-to-time conversion and field-planning indicator are given
below; the original failed check and protocol are archived. No
path, sample, Hamiltonian, observable, or tolerance was changed.

## Frozen comparison

Use only the nominal, raw \(b_2\)-reversed, and bandwidth-matched
four-molecule arms in the [zero-field audit](MOLECULAR_PAIR_DISPERSION_AUDIT.md),
at the same absolute \(U=2.36119564\) eV. Verify its manifests and
use the exact four-contact secular solver, not the cubic truncated
Hamiltonian. The zero-field 10% all-band cubic gate remains failed.
This is an empty-lattice two-electron sector with hypothetical
onsite repulsion, not a transport prediction for material κ-Cl.

## A. Exact predictions before time evolution

Let \(F=e|\mathbf E\cdot\mathbf a|\) for the \(a\) axis or
\(F=e|\mathbf E\cdot\mathbf c|\) for the \(c\) axis. For the
equal-drop diagonal, set both positive projections equal to \(F\).
Use the archived orthogonal \(ac\) metric and unwrapped donor
centroids. The diagonal is **not** defined by a Cartesian angle of
45 degrees. In reduced momentum cycles, take
\(\mathbf k(s)=-s\,d\), starting at \(\Gamma\), with
\(d=(1,0),(0,1),(1,1)\) and \(s=Ft/(\pi\hbar)\) if a drive is later
applied. Fix the initial rank to the lowest bound singlet at
\(\Gamma\). Record two domains: the **short arc** \(0\le s\le1/8\)
and the **full nominal pair cycle** \(0\le s\le1\). Do not change
the arc or nominal initial rank after viewing the data.

For an isolated band and a momentum-narrow adiabatic preparation,
\[
F\,\Delta X_\parallel(s) =
-\frac{E_1(s)-E_1(0)}{2\sqrt{(d_a/a)^2+(d_c/c)^2}}.
\]
Register the signed endpoint displacement and peak-to-peak
excursion as \(F\)-scaled quantities (eV Å), not Angstrom values
at an unstated field. Cross-check the energy-difference prediction
by integrating the physical dispersion velocity with
\(F\,d\mathbf R_{\rm CM}/ds=\pi\hbar\mathbf v_{\rm CM}\). Also retain the
transverse **dispersion** contribution; it does not include any
Berry term or the effects of interband transfer. The energy width
on a trajectory is not the two-dimensional bandwidth. For a
domain that fails single-band qualification, archive the ranked
energy envelope as a spectral quantity only, not as a displacement
prediction. Before driving a finite-width packet, average the
prediction over its registered momentum distribution and check
the occupied momentum tube.

## B. Isolation, sewing, and physical coupling

Compute exact energies, four-band projectors and links on \(192\)
and \(384\) equal steps in \(s\) on relative \(32^2,64^2\) grids.
Use the established continuum certificate and record the smallest
internal gap between ranks 1 and 2. For a one-band forecast require
the gap after subtracting the between-node bound
\(2\pi\sum_R|d\cdot R|\|h_R\|_2/N_s\), plus twice the maximum
relative-grid energy change as a numerical allowance, to exceed
\(10^{-3}W\). The between-node bound holds for the finite relative
operator; the relative-grid allowance is a convergence check,
not an analytic infinite-lattice bound. At degenerate points
do not label individual eigenvectors by their ordering. Keep
the four-band projector and retain full links, including their
polar unitaries for possible multiband use.

For one electron the physical Bloch gauge includes
\(\exp(i q\cdot\tau_\alpha)\) in orbital \(\alpha\). With
\(h(q)=\sum_R h_R e^{iq\cdot R}\), the two-leg matrix of
\(\partial_s H\) can be evaluated in the cell gauge by weighting
each one-leg term with
\(-i\pi d\cdot(R+\tau_\beta-\tau_\alpha)\) and using
\(q_\pm=K/2\pm p\), with \(K=2\pi\mathbf k\). The onsite contact interaction
commutes with the donor position phases. Use these covariant
derivatives for within-group matrix elements and for
\(\|(1-P_{\rm b})(\partial_s H)P_{\rm b}\|_{\rm F}\), which
measures coupling out of the entire group. Verify the reciprocal
cycle sewing of the four-dimensional projector, with both the
relative-momentum relabeling and the intra-cell phases. Verify
the derivative against finite differences of the independent
physical Bloch expression. A cell-origin-only Peierls phase
is not an acceptable control.

**Preflight gates.** Require energy changes \(\le10^{-8}W\)
under relative-grid refinement, \(P_{\rm b}\) neighbor minimum
squared principal overlap \(\ge0.99\) on the fine path, and sewn
endpoint squared principal overlaps within \(10^{-9}\) of one.
Require within-group operator and out-of-group norm convergence
to \(10^{-6}\) eV, using basis-invariant comparisons at exact
degeneracies. Require the independent derivative check to
\(10^{-8}W\), and agreement of energy-derived and integrated
longitudinal excursion and its sampling refinement within
\(10^{-3}\) eV Å on a qualified domain. Archive failures rather
than adding a wider path or changing thresholds. For field
planning only, report the estimated \(F\) scale where
\(F C/(\pi g^2)=0.05\) using the measured coupling \(C\) and a
conservative gap \(g\). This is **not** a probability bound or a
registration of a field strength.

## C–F. Conditions for a later drive

Stop after A–B. A separate run registration must select two common
physical drops \(F\) based on the preflight, with a practical
propagation budget and an explicit nominal-first qualification.
It must fix the finite packet, momentum-tube forecast, open and
bulk gauges, observation windows, and step/box/packet convergence
and error bars on the predicted displacement. Run raw and matched
reversals only as separate, common-\(U\), common-field comparisons.
Use a multiband prediction for any full path with unresolved or
closed internal gaps; do not propagate a ranked energy curve
through a crossing as a single-band prediction.

The primary observable is the longitudinal center-of-mass trace
and excursion, compared to its preregistered prediction. Score
population within identifiable bound projectors separately from
total bound-group survival and dissociation. Retain relative
separation, seam probability, and single-electron and separated
two-electron controls. A doubled frequency alone does not
qualify binding; a diagonal field can produce this harmonic for
unbound carriers. For electron charge \(-e\) with \(e>0\), use
\(H_{\rm scalar}=H_0+e\mathbf E\cdot(\mathbf r_1+\mathbf r_2)\)
and the corresponding site-phase Peierls conjugation built from
the same physical intra-cell positions. Transform \(P_{\rm b}\)
by the same unitary. Check gauge agreement and the independent
scalar energy identity
\(\Delta\langle H_0\rangle+
2e\mathbf E\cdot\Delta\langle\mathbf R_{\rm CM}\rangle=0\).

Keep outputs in a new checksummed local archive. No \(U\) scan,
new hopping modification, higher-order repair, finite-density
run, pressure input, or material conductivity claim is in scope.

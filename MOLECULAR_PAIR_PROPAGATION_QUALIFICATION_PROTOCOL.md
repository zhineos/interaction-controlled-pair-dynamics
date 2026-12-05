# Molecular pair propagation: bounded numerical qualification

**Registered 25 November 2026 before evaluation.** The
[original short-arc failure](MOLECULAR_PAIR_SHORT_ARC_AUDIT.md),
[packet](MOLECULAR_PAIR_SHORT_ARC_PROTOCOL.md), and
[run lock](MOLECULAR_PAIR_SHORT_ARC_RUN_LOCK.md) remain frozen.
Only the nominal \(a\)-axis case at \(F=0.20\) meV is in this
diagnostic. Use the original exact initial singlet packet,
momentum quadrature, \(U\), field switch-on, forecast and end
time. Use the original 257-point scoring grid and original
physical, gauge and contrast thresholds. No new field, ramp,
geometry, interaction or finite-density calculation is authorized.

## A. Test the gauge equation and an independent integrator

At \(s=0,1/32,1/16,3/32,1/8\), apply the differential gauge
identity to deterministic complex test vectors (not eigenstates).
Use \(D=d\cdot(\tau_\alpha+\tau_\beta)\) and \(G=\exp(i\pi sD)\):
\[
H_{\rm P}G-GH_{\rm S}+FDG=0,\qquad
i(F/\pi)\partial_sG=-FDG .
\]
Require operator-action and differentiated residuals below
\(10^{-12}\) eV on unit-normalized test vectors, including an
independent finite difference of \(G\).

On \(8^2\), solve the full Hamiltonian in both gauges with DOP853,
using a separate literal bond-phase construction and an augmented
current integral. Use relative/absolute tolerances
\((2\times10^{-10},2\times10^{-12})\) and
\((2\times10^{-12},2\times10^{-14})\). Require refinement below
\(10^{-7}\) in aggregate full-state norm and \(10^{-7}\) eV Å
in scaled displacement. Compare with the original CF4 method at
256 steps in both gauges. Remove only the known constant
Hamiltonian shifts when comparing integrators; score the original
full-state \(10^{-5}\) and populations \(10^{-6}\) gauge gates,
not a fitted phase overlap. Phase-aligned and per-fiber errors
are additional diagnostics. If the independent solve fails its
refinement or gauge gates, do not enlarge the step or box study.

The late-bound `static` in the old free-control loop is a separate
issue. Provide a corrected one-electron operator/control implementation
that binds each initial momentum, and test deferred calls against
independent Bloch matrices (including current operators). Preserve
the original runner for reproduction. Do not run the free controls
in this qualification.

## B. Separate propagation from current quadrature

On fixed \(16^2\), evaluate CF4 at **256, 512, 1024, 2048 and
4096** steps in both gauges. At each level integrate the current
on the microstep grid and independently downsample the *same*
states to the original 257-point integration grid; also compare
the fine integral with half its own grid density. Keep the
257-point scoring grid for both gauges. Compare the integrals
with the separately computed mechanical-energy identity; archive
state, population, gauge-displacement and step-to-step
discrepancies. The score uses the fine-integrated current, not
an energy-derived displacement substituted for the measurement.

One nonmonotonic coarse-grid step is allowed, but stop for two
consecutive failures to decrease an above-tolerance gauge-state
or resolved-current/energy error. Require the final two levels
to pass the unmodified state, population and physical gates
apart from the relative seam (scored in C). For the final
step budget, sum the two-gauge maximum of the last step-to-step
displacement difference, the measured gauge displacement
difference, the worst fine current/energy closure,
and the worst half-to-full current sampling discrepancy at the
finest level. Add the frozen static forecast error and original
nominal \(a\)-axis 0.20-meV packet-quadrature discrepancy. Require
the result below the original per-arm \(0.05D_F\). There is no
step beyond 4096.

## C. Relative-coordinate convergence, only if B qualifies

Keep the qualified 4096-step temporal calculation and add only
\(32^2\) and \(64^2\); compare with \(16^2\) from B. Both refined
boxes must pass the unchanged physical and seam gates. Add the
\(32^2\to64^2\) displacement discrepancy to the step budget and
retain the original \(0.05D_F\) limit. Archive probabilities
outside 10, 20, 40 and 60 Å and complete radial histograms,
including the separate Fourier transform of
\((I-P_{\rm b}(s))\psi(s)\), on the original scoring grid.
Fixed radial bin edges in Å are 0, 2, 5, 10, 20, 40, 60, 80,
120, 180, 260, 400, 600, infinity. As additional diagnostics,
require both distributions to agree in absolute bin \(L^1\)
to \(10^{-7}\) and record relative discrepancies in the
subtracted component separately. Do not identify its spatial
shape as physical unless its box change is also below 10% of
its peak integrated weight and it is resolved above numerical
errors. A passed total survival check alone cannot resolve this.

Stop after this one nominal case, whatever the result. A passing
diagnostic can justify a separate six-case nominal registration;
it does not authorize reversing \(b_2\), running the controls,
or driving a full cycle. Preserve the data and all failures in a
new checksummed local archive.

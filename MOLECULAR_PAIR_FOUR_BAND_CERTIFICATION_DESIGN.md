# Design for a separate validated four-band calculation

**No reduced evolution has been launched.** This design does not
replace a frozen run registration with implementation and resource
limits. Its sole purpose is to validate native leakage into the
three upper pair ranks other than the lowest. It does not evolve a
crossed state, enlarge a box, or vary \(U\). Use the same two native
preparations, four equally weighted fibers, 257 samples, \(64^2\)
grid, \(c\) direction and \(F=0.20\) meV; do not relax the parent
\(10^{-6}\) probability threshold.

## Error from excluding the lower spectrum

In the fixed Kato frame, the true group component \(p\) and its
homogeneous four-dimensional approximation \(a\) differ by a
forcing term \(-P_0 K_D q\), where \(q\) is the exact lower spectral
component. Both start at the same native state. The inverse unitary
group propagator gives
\[
\|p(s)-a(s)\|\le \int_0^s \|P_0 K_D(v) q(v)\|\,dv
\le s\,D\sqrt{\epsilon_-}/\gamma.
\]
The contraction of the other-three-rank projector transfers this
bound to its amplitudes. The inequalities also hold in the packet
direct sum with the fixed weights. Use the conservative constants
\(\gamma\ge1.01710262\) eV, \(D\le1.38\) eV and
\(\epsilon_-\le10^{-7}\), giving an amplitude error below
\(5.364\times10^{-5}\) throughout the arc. A separately validated
reduced higher-rank probability of at most \(8.95\times10^{-7}\)
at every scored time suffices since
\[
(\sqrt{8.95\times10^{-7}}+5.364\times10^{-5})^2<10^{-6}.
\]
The target includes all numerical, frame, projector and launch
uncertainties of the reduced problem. No inference from the
archived higher-rank populations alone is licensed.

## A smooth four-column frame without internal eigenvector tracking

Let \(J\) be the orthonormal inclusion of the contact states and
\(P(s)\) the exact upper-group projector in physical gauge. Set
\[
G=J^\dagger P J,\qquad V=P J\,G^{-1/2}.
\]
For every unit contact vector, the instantaneous energy expectation
is \(U\), the lower spectrum is at most \(2B\), and the upper spectrum
is at most \(U+2B\). Thus its group weight is at least
\(1-2B/U>0.4307\). Consequently \(G\) has a uniform positive lower
bound and \(V\) is a smooth orthonormal frame, without assuming
separation between every pair of internal ranks. In this frame the
homogeneous equation is
\[
i\eta\,\dot a=(V^\dagger H V-i\eta V^\dagger \dot V)a .
\]
This formula is for the physical temporal gauge. If implemented in
cell-only coordinates, differentiate the donor-phase conjugation
too; do not identify the cell-frame derivative with the physical
one.

For validated evaluation, a Riesz contour around the upper group
can be fixed for the entire arc. A circle centered at \(U+B\) with
radius \(B+(U-2B)/2\) separates the group from the lower spectrum.
The projector \(P J\) follows by applying the resolvent to the four
contact columns and integrating; the Woodbury/contact formula
avoids a dense two-electron inverse. The projector derivative
follows from \(R H' R\), and \(\dot V\) can use the small Sylvester
equation for the derivative of \(G^{1/2}\). Compute the rank-one
projector of \(V^\dagger H V\) only where needed for scoring,
using independently validated isolation; its complement in
\(\mathbb C^4\) is the observable projector.

## Before a first reduced propagation

Validate the frame, generator and Hermiticity checks at a few fixed
static frames and on one continuous time slab; interval bounds at
isolated scoring times do not certify a generator between them.
Then separately freeze the contour quadrature error method,
continuous-time slab scheme, upper limits on subdivisions and
precision, residual integrator, and stopping rules. A validated
polynomial solution and interval integral of its defect in the
four-dimensional equation would bound the reduced-state error
directly. Check variant-independent geometric errors against the
fixed frame and use all 257 scored times. A result that is
inconclusive, or exceeds a cap, stays inconclusive. Do not silently
replace the bound with an ordinary four-band numerical integration.

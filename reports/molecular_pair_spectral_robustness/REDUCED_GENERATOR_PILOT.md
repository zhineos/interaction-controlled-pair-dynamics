# Continuous four-band generator: one-slab pilot passed

The registered raw-hopping case, packet node 0 on the \(64^2\) grid,
passed on **all of** \([128/2048,129/2048]\) in \(s\), at \(F=0.20\)
meV along \(c\). The run used 96 contour nodes at each of 11
interpolation points; there was no slab refinement or propagation.
The degree-ten polynomials are specified by the stored matrix values
and exact rational nodes in `reduced_generator_pilot.json`.

| Continuous operator-norm error | Outward upper bound (display rounded up) | Registered limit |
| --- | ---: | ---: |
| \(H_{\rm red}-UI_4\) | \(3.314831\times10^{-10}\) eV | \(5\times10^{-9}\) eV |
| \(V^\dagger V'\) | \(2.071917\times10^{-7}\) | \(2\times10^{-6}\) |

The exact contact Gram matrix satisfies \(G\succeq (1-2B/U)I_4
\succ 0.43075745 I_4\). Before symmetrization, the largest connection
skew-adjoint defect, Hamiltonian adjoint defect, and
\(C+C^\dagger-G'\) residual were below \(8.14\times10^{-16}\),
\(1.33\times10^{-16}\) eV, and \(8.07\times10^{-16}\), respectively.
The two cell-represented constructions of the physical derivative
agreed within \(3.56\times10^{-13}\) eV in Frobenius norm. The donor
commutator was not set to zero.

## Numerical enclosures at the interpolation points

Let \(w_j=r e^{2\pi i j/96}\), \(z_j=c_0+w_j\), and let \(d\) be the
spectral distance lower bound \((U-2B)/2\). The contact/Woodbury solves
are candidates, checked by enclosing the original-model residuals
\(r_x=(z_j-H)x-J\) and \(r_y=(z_j-H)y-H'x\). Their respective largest
Frobenius upper bounds were \(5.15\times10^{-14}\) and
\(1.98\times10^{-14}\) (with the source units of each solve).
The errors in \(R J\) and \(RH'RJ\) are bounded by
\(\|r_x\|_{\rm F}/d\) and
\((\|r_y\|_{\rm F}+M_1\|r_x\|_{\rm F}/d)/d\), respectively.
The exact contour weights are themselves enclosed.

For \(P\), the discrete scalar filter is
\([1-((E-c_0)/r)^{96}]^{-1}\); its uniform error is at most
\(1.164\times10^{-15}\). For \(P'\), expand
\(w(z-H)^{-1}H'(z-H)^{-1}\), \(z=c_0+w\), in a Laurent series
on the annulus between radii \(0.80\) and \(1.55\) eV. The exact
integral is the constant coefficient, and the trapezoid sum also
retains the nonzero multiples of 96. Cauchy bounds on the two
circles, summed as geometric tails, give an error at most
\(6.274\times10^{-10}\) in operator norm. The code uses separate
outward bounds for the two tails, and multiplies the operator
error bounds by \(\|J\|_{\rm F}=2\) for the four contact columns.
The resulting maximum Frobenius errors in \(A\) and \(A'\) are
below \(1.398\times10^{-13}\) and \(1.256\times10^{-9}\).

For the real arc, \(P'\) is off-diagonal with respect to \(P\);
its off-diagonal block solves a Sylvester equation between
separated Hermitian blocks of \(H\). The decaying-semigroup
integral bounds \(\|A'\|\le\|P'\|\le M_1/(U-2B)<2\), as used in
the \(C\) error estimate. The square root, inverse, and square-root
derivative use residual bounds rather than trusting the small
eigensolver. In particular, \(S(S-\widehat S)+(S-\widehat S)\widehat S
=G-\widehat S^2\) and the lower bounds on \(S,\widehat S\) enclose
the square-root error. The derivative uses \(SS'+S'S=G'\).

The calculation uses \(H'_{\rm ph}\) represented in cell
coordinates, not the derivative of the cell Hamiltonian. If \(D\)
maps cell to physical coordinates and \(DJ=JT\), then
\(A_{\rm ph}=D A_{\rm cell}T^\dagger\) and
\(A'_{\rm ph}=D(P'_{\rm ph}\ \text{represented in cell coordinates})J
T^\dagger\). Thus \(C\) and \(G'\) built from these two columns
transform by the same contact conjugation \(T\) as \(G\) and \(M\).
The final connection and mechanical term are both returned to the
physical contact convention. The exact connection is skew-Hermitian
by \(C+C^\dagger=G'=SS'+S'S\); hence the exact reduced generator is
Hermitian. The stored polynomial centers retain those symmetries
for real \(s\).

## Why the bound holds between points

In physical coordinates the hopping matrices are analytic in
complex \(s\). The exact hopping-rate sums and
\(\exp(x)\le(1-x)^{-1}\) bound \(\|H'\|\) on every complex disk
of radius \(1/128\) centered at a real slab point. Integrating the
derivative bounds the displacement of \(H\). The resolvent identity
then bounds the contour resolvent and projector displacement, which
keeps the Hermitian part of \(G(z)=J^\dagger P(z)J\) uniformly
positive on each disk, say by \(q^2 I_4\).

Use the analytic inverse square root
\(L(z)=\pi^{-1}\int_0^\infty t^{-1/2}(G(z)+tI)^{-1}\,dt\).
The accretive resolvent bound gives \(\|L\|\le1/q\) and
\(\|L'\|\le\|G'\|/(2q^3)\). The analytic continuation of the real
adjoint frame is \(L(z)J^\dagger P(z)\), **not** \(V(z)^\dagger\).
It supplies, with \(V(z)=P(z)JL(z)\), analytic continuations of
the connection and shifted generator. Their disk norm bounds are
less than \(240.106\) and \(60.381\) eV, respectively.

The degree-ten interpolation error is bounded by the order-eleven
Cauchy derivative bound times the product of distances to the
nodes divided by \(11!\) (the divided-difference bound). Using the
slab width for each distance gives remainders below
\(1.365\times10^{-11}\) for the connection and
\(3.433\times10^{-12}\) eV for the generator. The errors of the
stored nodal values are amplified by at most \(38.200958\),
a rational upper bound on the sum of the absolute cardinal
polynomials computed using 128 cells in the *interpolation
coordinate*; those cells do not split the generator slab or
require additional evaluations.

## Checks and scope

The read-only verifier re-reduces the bounds from the stored node
errors using exact rational arithmetic, checks the recorded symmetry
and gauge diagnostics and tests the exact lower bounds used in the
formulas. Its separate off-node comparison uses floating-point
eigenframes and finite differences: discrepancies of
\(3.29\times10^{-13}\) eV and \(4.95\times10^{-9}\), respectively,
are a check on conventions, not evidence for the continuous bound.

`PairMotionReducedGenerator.lean` checks seven algebraic or
conditional lemmas with standard axioms only. The contour lemma
takes roots-of-unity moment cancellation as a hypothesis; the sign
lemma takes the numerical enclosures as hypotheses. Lean does not
verify the numerical runtime or the analytic remainder estimate.
The validated numerics retain the parent IEEE-754 assumptions.

There is still no validated higher-rank occupation or exact driven
contrast sign. This pilot does not modify the finite-grid thresholds,
previous seam failures, or manuscript. Both hopping arms and all
four fibers must still be covered by a separately registered
evolution, with launch, continuous defect, jump, and scored
projector errors included. No box increase or interaction scan
was performed.

From the project root:

```sh
shasum -a 256 -c two_particle/molecular_pair_reduced_generator_pilot_registration.sha256
python3 -B -m two_particle.verify_molecular_pair_reduced_generator
```

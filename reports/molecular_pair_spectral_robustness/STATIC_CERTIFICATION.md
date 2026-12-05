# Static interval pilot: passed on the prescribed frames

This is a static result for the exact, sampled \(64^2\) model, **not a
certificate of the driven excursion sign**. The original production
and two failed seam studies remain sealed and unchanged.

| Input or check | Result |
| --- | --- |
| One-electron row sum \(B\) | \(0.67204651\) eV exactly for both arms |
| Gap from free upper edge to the four-pole group | At least \(U-2B=1.01710262\) eV |
| Prescribed static frames | 16/16; counts \(4,3,3\) at lower, upper and separation probes |
| Maximum width of lowest-pole bracket | Less than \(4.000001\times10^{-8}\) eV |
| Lowest-to-next separation at the tested frames | Greater than \(0.01999997\) eV |
| Exact weighted launch infidelity | At most \(5.716326279057\times10^{-5}\); passes \(6.0\times10^{-5}\) |

The full registered pole contrast still needs the untested frames.
Here the archived centers provided candidate test energies only. The
floating inverse and diagonalizer were also candidates, not oracles.

## Arithmetic and contact count

The frozen hopping decimals enter as rationals. The packet nodes use
the exact cosine-fourth moment; Machin's formula for \(\pi\),
alternating-series remainders, and rational Taylor remainders
enclose the Fourier phases. The remaining intervals use explicit
binary64 arithmetic and `nextafter`, assuming IEEE-754 nearest
rounding with gradual underflow, including correctly rounded basic
operations and square root. The checked path does not use BLAS for
an error bound or trust library trigonometric functions. This is
auditable interval code, not a Lean proof of the arithmetic runtime.

For each test energy \(E>2B\), write \(A=E-T>0\) and let \(J\) be the
isometric inclusion of the four contact states. The block matrix
\[
 \begin{pmatrix} A & \sqrt U\,J \\ \sqrt U\,J^\dagger & I \end{pmatrix}
\]
is congruent both to \(\operatorname{diag}(A,I-UJ^\dagger A^{-1}J)\)
and to \(\operatorname{diag}(E-H,I)\). Thus the negative contact
inertia counts levels above \(E\). For each relative momentum,
the inverse action error of the candidate \(X\) is bounded by
\(\|(E-T)X-J_q\|/(E-2B)\), with the appropriate local contact source
\(J_q\) (unit contact columns before averaging). The contact matrix
is the uniform average of these resolvent blocks. Its sign count
is checked by an interval congruence in a verified invertible basis
and diagonal-dominance disks avoiding zero. The smallest certified
disk separation from zero is about \(8.49\times10^{-9}\).

The launch vectors are the saved dyadic representatives. An explicit
finite Hamiltonian residual (at most \(2.59\times10^{-14}\) eV)
and the excluded-spectrum distance bound the angle to the corresponding
exact lowest eigenvector. Combining these angle bounds with the
outward-rounded normalized inner products yields the exact-state
infidelity bound, not just the saved-vector overlap.

`PairMotionCertification.lean` checks the two Schur congruences, a
finite spectral-weight residual inequality, and the integral error
estimate in an interaction frame. All four have only the standard
axiom dependencies. It does not prove Sylvester's law, evaluate the
interval arithmetic, or supply a dynamical residual.

## Analytical route for native outside-group leakage

Let \(\gamma\) separate the upper group from the rest, \(M_n\) bound
\(\|H^{(n)}\|\) in arc coordinates, \(D\) bound
\(\|(I-P)H'P\|\), with \(P\) now the **spectral group** projector,
and \(\eta=F/\pi\). A dimension-independent upper bound on leakage
amplitude from an initial group state is
\[
 \eta\!\left[
 \frac{2D}{\gamma^2}
 +s\left(\frac{M_2}{\gamma^2}+
          \frac{6M_1 D+D^2}{\gamma^3}\right)\right].
\]
For the derivation, transport \(P\) to a fixed projector by Kato's
unitary \(W'=KW,\ K=[P',P]\). The dressed Hamiltonian \(H_D\) is
block diagonal, \(\|H_D'\|\le M_1\), and \(\|K_D\|\le D/\gamma\).
Separated upper and lower spectra give a Sylvester inverse of norm
at most \(1/\gamma\) on the off-diagonal blocks (via the decaying
semigroup integral). Differentiating \([H,P]=0\) twice gives
\(\|K_D'\|\le(M_2+4M_1D/\gamma)/\gamma\). Solving
\([H_D,X]=K_D\) yields \(\|X\|\le D/\gamma^2\) and
\(\|X'\|\le M_2/\gamma^2+6M_1D/\gamma^3\). Integration by parts in
the block-diagonal propagator frame gives two endpoint \(X\) terms
and the integral of \(X'-XK_D\). The squared amplitude bound applies
to every packet fiber. This derivation is not formalized in Lean.

The physical-bond row sums give \(M_1\le1.754639\) eV and
\(M_2\le2.611727\) eV (rounded out). Using \(D=M_1\), the leakage
probability bound is \(1.59234\times10^{-7}\), too large for the
unchanged \(10^{-7}\) criterion. A validated \(D\le1.38\) eV
would give \(9.87342\times10^{-8}\), sufficient for this **one**
native input. As a feasibility check only, floating-point static
couplings at five samples per fiber, plus the analytical half-cell
pad \((M_2+2M_1^2/\gamma)/64\), suggest \(D\le1.344\) and
\(1.353\) eV. These are **not validated coupling bounds**.

Next, enclose the 40 coupling samples from a residual-bounded
four-column group subspace and validated physical derivatives,
and extend interval pole bracketing to the rest of the registered
frames. Even then, the bound on native leakage into higher pair
ranks is separate; the \(1.0171\) eV group gap cannot be used for
that much smaller internal separation. Native-only reconstruction,
new boxes, and the interaction scan were not started.

## Replay

```sh
python3 -B -m two_particle.certify_molecular_pair_static_pilot --out <fresh-pilot.json>
python3 -B -m two_particle.check_molecular_pair_adiabatic_route --out <fresh-adiabatic.json>
```

Use the pinned dependencies to check `PairMotionCertification.lean`.
The output files `static_interval_pilot.json` and `adiabatic_route.json`
record the separate verified and conditional quantities. The
startup correction is documented without changing any gates.

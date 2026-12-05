# Registered mathematical protocol: exact common-preparation quenched endpoint

**No propagation is authorized by this document.** This freezes the
mathematical target and numerical acceptance scheme for \(U=0\).
An executable registration must bind the verified retained-\(U\)
sign report (negative for both common preparations), exact source
input hashes, code, environment, fixed wall/storage budgets and
checkpoint policy before any quenched evolution. A partial,
inconclusive, or unreplayed retained result does not activate it.
The earlier fixed-within-arm quench and crossed numerical pilot
remain separate evidence.

## Frozen comparison

Use the same finite \(64^2\) relative grid, four packet fibers
(weights \(1/4\)), direction \(c\), \(F=0.20\) meV, and
\(s_j=j/2048\), \(0\le j\le256\), as the retained certificate.
For each source \(\beta\in\{\text{nominal},\text{raw}\}\), let
\(\psi_{\beta,k}\) be the normalized exact lowest upper-group
eigenstate in fiber \(k\) of its source Hamiltonian at \(s=0\)
and \(U_0=2.36119564\) eV. Use this **same** state in both
receiving hopping arms. Change only \(U\) in the generator to
zero. There is no free-band projection, new source optimization,
product-state assumption, orbital dephasing, or localization gate.
The relative box and packet quadrature are part of the finite
mathematical model, not error estimates for infinite volume.

Use the sealed static launch certificates to relate each archived
dyadic source representative \(W\) to the exact eigenstate. Verify
the source archive hash, coordinate order, fiber and orbital
convention, norm, residual and static spectral separation. Use
the mathematically normalized representative \(W/\|W\|\); perform
normalization by dividing its quadratic marginals by the enclosed
\(\|W\|^2\), not by assuming the stored vector has norm one.
The validated phase-aligned launch radius is \(d_{\beta,k}\);
it is a **whole fiber** bound and is not applied once per \(q\).

## Exact reduction and validated one-leg evolution

At fixed total canonical momentum \(k_0\) and relative momentum
\(q\), use the two canonical momenta \(p_\pm=\pi k_0\pm q\).
For hop \(R,i,j\), the shifted physical one-leg phase is
\[
e^{i p_\pm\cdot R}\,e^{-i\pi s(R_c+\tau_{j,c}-\tau_{i,c})}.
\]
Both legs see the same field sign and **half** the pair momentum
shift. Physical donor phases and the cell momentum indexing must
match the retained gauge convention. With \(\eta=F/\pi\), solve
\(i\eta V_\pm'=h_\pm(s)V_\pm,\ V_\pm(0)=I_4\).
Since \(H_0=h_+\otimes I+I\otimes h_-\), differentiation
shows the exact tensor propagator is \(V_+\otimes V_-\) even
when either leg does not commute with itself at two times.
No two-electron time integration is needed, and a receiving-arm
propagator serves both sources.

If \(W(q)\) is the \(4\times4\) orbital coefficient matrix,
the two momentum-diagonal marginals of the normalized
representative are
\[
R_+(q)=W(q)W(q)^\dagger/\|W\|^2,\qquad
R_-(q)=W(q)^T\overline{W(q)}/\|W\|^2.
\]
Check positivity by their Gram form, summed trace by their exact
construction, and validate an independent direct 16-channel
static energy contraction at \(s=0\) for every source/receiver
fiber. At later scores use only the one-leg contractions, including
all orbital coherences. The mathematical identity for the exact
state follows by partial tracing and the momentum diagonality of
the kinetic energy.

Use exactly 1,024 microsteps of width \(1/8192\), four per score.
Use binary64 outward interval arithmetic with the sealed exact
rational inputs and phase enclosures; no step or precision ladder.
On each microstep expand each hop in the unit coordinate \(y\)
to degree eight, retaining the physical donor rate. If
\(\omega=\pi(R_c+\tau_{j,c}-\tau_{i,c})\) and the step width is
\(h\), the absolute real-time phase remainder is bounded by
\((|\omega|h)^9/9!\). Sum the hopping-weighted remainders by row
to enclose the Hermitian operator error on the entire step.
Use degree-16 coefficient candidates for the \(4\times4\)
propagator. Enclose every coefficient of the continuous defect
\(\widetilde V_y'+i(h/\eta)h_{\rm poly}\widetilde V\) and integrate
the absolute bounds using \(1/(n+1)\) for \(y^n\). Add the
whole-step effect of the Hamiltonian remainder and all endpoint
jumps. Work in Frobenius norm for these matrix errors, which also
bounds operator norm. Exact unitary transport gives a cumulative
bound without a growth multiplier. At each scored time require
both legs' worst relative-node error to be at most
\(2\times10^{-7}\) for each receiving fiber. No archived
floating-point agreement qualifies a continuous error bound.

## Score from mechanical work

For receiving arm \(\alpha\), first enclose the representative
energy using the stored dyadic propagator centers \(A_\pm\):
\[
\widehat E_{\alpha|\beta,k}
=\sum_{q,\pm}\operatorname{tr}(h_\pm A_\pm R_\pm A_\pm^\dagger).
\]
This outward contraction includes energy-matrix, input
normalization, and contraction rounding errors. If \(e_\pm\)
bound the two propagators, use
\(e=e_++e_-+e_+e_-\), maximized over \(q\) in a fiber.
The tensor action difference has norm at most \(e\); orthogonality
of the relative blocks means there is no factor \(64^2\) on a
normalized initial state. With receiving row-sum bound \(B_\alpha\),
widen the energy enclosure by
\[
 4B_\alpha d_{\beta,k}+2B_\alpha e(2+e).
\]
The first term compares two exact unitary-evolved normalized
states, and the second compares the exact normalized
representative trajectory to its possibly nonunitary numerical
tensor product. Keep the terms separate. The full width of each
**packet** energy enclosure must be at most \(6\times10^{-6}\) eV.

For this direction the exact work identity is
\(F\Delta X_\parallel=-c(E(s)-E(0))/2\). Consequently the
sampled peak-to-peak excursion in \(\mathrm{meV\,\mathring A}\)
is \(500c\) times the range of the **packet-averaged** energy in
eV. First average the four same-time fiber intervals; do not
average their excursions. The receiving \(E(0)\) is the work
origin and cancels from the range. If the energy intervals are
\([l_j,u_j]\), use the range bounds
\[
[\max(0,\max_j l_j-\min_j u_j),\;\max_j u_j-\min_j l_j].
\]
For each fixed source subtract nominal excursion from raw
excursion by outward interval subtraction. Accept only if
**both** quenched contrast lower endpoints are strictly positive.
Retain all per-fiber and per-score error terms and require a
read-only re-reduction of the 257-point extrema. A failed guard
or nonpositive lower endpoint is inconclusive; retain the
evidence without refining the run or changing a gate.

## Crossover implication, not a scan

For each source fix its \(\psi_{\beta,k}\) independently of the
propagation parameter \(U\). At finite grid
\(H_\alpha(U,s)=H_\alpha(0,s)+UP_{\rm contact}\);
\(\|P_{\rm contact}\|=1\). Unitary Duhamel gives the uniform
state difference bound \(s|U-U'|/\eta\) for the same initial
vector. The mechanical energy is then continuous in \(U\),
as are the finite packet average, scored maximum, minimum and
contrast. A positive verified quenched sign and a negative
verified retained sign imply, **for each fixed preparation**,
some \(U_*\in(0,U_0)\) with zero sampled excursion contrast.
The roots for the two preparations need not coincide. This
proves neither uniqueness nor monotonicity nor a reversal of
motion. No intermediate-\(U\) scan, different direction or field,
infinite-volume extrapolation, or manuscript change is authorized.

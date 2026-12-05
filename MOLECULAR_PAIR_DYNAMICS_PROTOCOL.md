# Molecular-network pair dynamics: zero-field protocol

**Registered 25 November 2026, before numerical evaluation.** Can the
signed hopping paths of a four-molecule network change the mobility
of a repulsively bound pair at fixed single-electron bandwidth? The
first study is the **zero-field spectrum and strong-coupling
expansion**. No time evolution is authorized by this protocol.

## 1. Frozen input and comparison arms

Use the `100 K / ordered / measured / 10_bohr` four-molecule blocks
in [`ambient_cooling/mori_comparison.json`](ambient_cooling/mori_comparison.json),
SHA-256 `5bd62428549dc2c19a173be23060717799922c83e93c4baa0d36bee245896484`.
Keep the signed electron transfers, archived site order and folded
conducting \(ac\) cell. The four site diagonals are zero. Check
reciprocal blocks, the four donor labels and the signed contact orbit
map against the [Mori protocol](ambient_cooling/MORI_PROTOCOL.md).
Do not recompute overlaps, fit the hoppings, project out any orbitals,
or add a filled core. This is an otherwise empty layer with one up
and one down **electron**, not the filling or the temperature of a
simulated sample of κ-Cl. Use a common, hypothetical, positive
molecular onsite \(U\).

Define \(W=\max_{\mathbf k,n}\epsilon_n(\mathbf k)-
\min_{\mathbf k,n}\epsilon_n(\mathbf k)\) over **all four**
single-electron bands. Use the nominal \(512^2\) folded mesh value
in eV after verifying \(256^2\to512^2\) changes both edges by at most
\(2\times10^{-5}W\). This is not the upper-pair \(W_*\) from the
finite-density work. Register \(U/W=1,2,4,8\) for the nominal
spectrum. For the matched geometry comparison, fix \(U=2W\)
before evaluating the variant:

| Arm | Change | Purpose |
|---|---|---|
| Nominal | None | Primary four-molecule model |
| Raw \(b_2\) reversal | Reverse every signed transfer in the registered \(b_2\) orbit and its reverse, without changing their magnitudes | Same \(\lvert t_{ij}\rvert\) and absolute \(U\), hence identical quadratic pair Hamiltonian; record its actual \(U/W_{\rm arm}\) |
| Matched \(b_2\) reversal | Multiply all raw reversed hoppings by the single positive factor \(W/W_{\rm arm}\) | Same \(W\) and \(U\) as nominal; report the explicitly calculable effect of the rescaling on the quadratic term |
| Co-scale null | Halve nominal hoppings and \(U\) together at \(U/W=2\) | \(E\), gaps and curvature must halve; dimensionless energies, contact weights and spatial probabilities must agree |

Enumerate unoriented triangles using explicit orbital/cell labels
and signed products, counted per folded cell. Check that \(b_2\)
reversal changes the products on the \(b_2\)-short-long triangles
and leaves the \(b_1\)-short-long triangles and all magnitudes
unchanged. Check a pure orbital rephasing separately: it must not
alter any loop product or physical result. The sign reversal is an
artificial intervention, not a pressure or structural perturbation.
Use the existing [square](TWO_PARTICLE_BLOCH_BENCHMARK.md) and
[triangular](TRIANGULAR_PAIR_DYNAMICS_AUDIT.md) results as reference
limits, not as fits. A two-dimer reduction is outside this stage.

## 2. Exact zero-field spectrum and isolation

At fixed folded total momentum \(\mathbf K\), treat the opposite-spin
problem in a cell-periodic relative-coordinate basis. The free
matrix at relative momentum \(\mathbf q\) is
\[
T_{\mathbf K}(\mathbf q)=h(\mathbf q)\otimes I_4+
I_4\otimes h(\mathbf K-\mathbf q).
\]
The interaction is \(UP\), where \(P\) projects onto the four
same-donor contacts in the relative cell at zero separation.
Above the same-\(\mathbf K\) free upper edge
\(E_{\rm sc}(\mathbf K)=\max_{\mathbf q,n,m}
[\epsilon_n(\mathbf q)+\epsilon_m(\mathbf K-\mathbf q)]\),
solve for every unit eigenvalue of
\(U\,P(E-T_{\mathbf K})^{-1}P\). This is a four-dimensional secular
problem; its eigenvalues decrease with \(E\) outside the continuum.
Reconstruct the normalized state from the pole and verify the
unpenalized residual and spatial exchange symmetry. Only the
spatially symmetric states are spin singlets. Check that
antisymmetric states have zero contact weight and remain free.
Follow coincident poles as a whole eigenspace, not as assigned
orbital labels.

- **Coverage.** Use nested \(24^2,48^2\) \(\mathbf K\) meshes with
  \(32^2\) relative grids. The fixed validation set is the
  \(\Gamma\)-\(X\)-\(S\)-\(Z\)-\(\Gamma\) path (16 equal intervals
  per segment; \(X=(\pi,0)\), \(Z=(0,\pi)\), \(S=(\pi,\pi)\)) plus
  \(2\pi(7/32,11/32)\) and \(2\pi(13/32,3/32)\). For relative-grid
  refinement, include this set plus the \(48^2\) grid points attaining
  the smallest direct gap and the extrema of each resolved ranked
  branch; break ties lexicographically in the reduced coordinates.
  For cases not isolated on the coarse relative grid, also refine
  the point with the fewest resolved roots (same tie rule). Use
  \(32^2\to64^2\) relative grids; the sole rescue is \(128^2\) at the
  failed validation points. If the \(\mathbf K\) mesh fails the
  dispersion test, allow one \(96^2\) mesh with \(32^2\) relative
  grid and the same validation procedure. No further refinement
  is implied. Record the original failures.
- **Continuum certificate.** Report same-\(\mathbf K\) direct gap and
  the separate indirect gap to \(2\max_{\mathbf k,n}\epsilon_n\).
  A positive gap on a finite relative box alone is not enough. Bound
  the infinite free edge from above by adding a bilinear interpolation
  remainder for the free Hermitian matrix to the sampled maximum.
  For either \(\mathbf q\)-axis \(i\) with step \(\Delta q_i\), use
  \((\Delta q_i)^2\sup\|\partial_i^2T\|/8\) and sum the two bounds;
  the Fourier blocks bound the derivatives by absolute sums. Use
  \(U\) as a lower bound on the fourth pair level by the contact
  trial space (\(PTP=0\)). Where insufficient, use a finite-support
  singlet trial subspace from reconstructed pair states: cut all
  relative amplitudes with \(\|r\|_\infty>L/4\) in a relative box
  of side \(L\), orthonormalize, and evaluate the lowest Ritz
  value with the **nonwrapping** relative Hamiltonian. This supplies
  a lower bound via the min–max principle. To cover unsampled
  \(\mathbf K\), subtract \(2\sum_i L_i\pi/N_K\) from a sampled
  minimum direct gap lower bound on an \(N_K^2\) grid, using
  \(L_i=\sum_R |R_i|\|h_R\|_2\). In this gauge \(\mathbf K\) enters
  only the second free leg; the pair level and free edge each
  obey this Lipschitz bound. The uniform contact lower bound may
  instead be combined directly with a global free-edge upper bound.
- **Scoring.** A full group passes isolation only if four levels
  have a certified direct gap greater than \(10^{-3}W\) across the
  zone. Report resolved subsets as such. A root touching or within
  the gap resolution is not evidence of isolation; absence of a
  resolved root is not proof that a shallow state or a state in an
  internal continuum gap cannot exist. Count roots above the guard
  by the secular eigenvalues there, not by the four highest
  finite-box eigenvalues alone.

Report individual *ranked* band widths, group span separately,
the minimum gap, total and donor-resolved double occupancy,
projected \(ac\) mean and RMS separation using the archived
unwrapped donor centroids and the 100 K lattice metric, and
relative seam probability. The seam is the outer two relative-cell
layers in either direction. For a degenerate group use normalized
projector traces for probabilities and distances. Do not treat a
group span due to internal splittings as a measure of pair mobility.
Estimate the Cartesian curvature tensor by centered differences at
the four named momenta with reduced steps \(\pi/48,\pi/96\), testing
also at \(\pi/192\) only after a failed step check. Report inverse
effective mass \(\hbar^{-2}\nabla_{\mathbf K_{\rm cart}}^2 E\)
only at a stationary point of an isolated smooth branch (the
sampled branch separation must exceed \(10^{-3}W\) over the
stencil). Use time-reversal-invariant momenta, check the tensor
under refinement to 5% in norm, and leave unresolved or vanishing
principal curvatures un-inverted.

## 3. Strong-coupling prediction

Let \(D_i=\lvert i,i\rangle\) denote a molecular contact and \(Q=I-P\).
Since \(PTP=0\), the high-energy Schur equation contains
\[
PTQ(E-QTQ)^{-1}QTP.
\]
Expanding at \(E=U+O(\|T\|^2/U)\) gives the Hermitian effective
Hamiltonian through cubic hopping order:
\[
H_{\rm pair}=U I_4+\frac{M_2}{U}+\frac{M_3}{U^2}
+O(\|T\|^4/U^3),\qquad M_n=PT^nP \quad (n=2,3).
\]
Here the \(4\times4\) matrices are in the folded contact Bloch basis.
Before Fourier transforming in the contact cell, the corresponding
weighted real-space identities, with \(i,j\) including cell labels,
are
\[
\begin{aligned}
(M_2)_{ij}&=2\delta_{ij}(h^2)_{ii}+2h_{ij}^{\,2},\\
(M_3)_{ij}&=2\delta_{ij}(h^3)_{ii}+6h_{ij}(h^2)_{ij}.
\end{aligned}
\]
They follow by expanding \(T=h\otimes I+I\otimes h\). The quadratic
term includes an onsite shift as well as \(+2t_{ij}^2/U\) off
diagonal for real hopping; neither changes under the raw sign
reversal. The cubic term includes closed loops on the diagonal and
interference between a one-link hop and a two-link path off diagonal.
In the latter case the relative phase is set by
\((h^2)_{ij}h_{ji}=\sum_k h_{ik}h_{kj}h_{ji}\). Under a donor
rephase the off-diagonal contact matrix elements transform with
the **doubled site phases**; it is the closed-loop products and
pair eigenvalues, not individual complex entries, that are invariant.

Check \(M_2,M_3\) on the two raw geometries by comparing real-space
path convolution to \(16^2\) relative-momentum quadrature, at
\(\Gamma,X,Z,S\) and the two generic validation momenta.
Check the square triangle null and the signed triangular cubic
coefficient before scoring the molecular result. At \(U/W=4,8\)
and a strong-coupling-only \(16\), compare exact upper poles and
ordered eigenvalues through quadratic and cubic order on the
fixed validation set, including cases with internal degeneracies.
Use the same nominal \(W\) and absolute \(U\) in both raw arms.
Check the raw sign contrast after subtracting its value at \(\Gamma\)
to remove a rigid pair energy shift. Track whether the cubic term
predicts its sign and momentum dependence, not just one fitted
bandwidth.

## 4. Numerical gates and stopping rule

| Gate | Acceptance criterion |
|---|---|
| Independent finite problem | On a periodic \(4\times3\) molecular torus compare direct two-electron real-space blocks to the momentum solver at the allowed \(\mathbf K=2\pi(0,0),\,2\pi(1/4,0),\,2\pi(1/4,1/3),\,2\pi(0,1/3)\), for both raw arms at \(U=2W\). Diagonalize the full finite opposite-spin matrices in both representations, and reproduce the upper poles separately with the secular solver. Compare full spectra and the summed contact residues of degenerate groups; differences \(\le10^{-10}W\) in energies and \(\le10^{-10}\) in probabilities. Pole residual \(\le10^{-9}W\); exchange and normalization errors \(\le10^{-10}\). |
| Relative-grid convergence | At validation points, resolved energies and direct gaps after accounting for edge bounds change by at most \(10^{-5}W\) and \(10^{-3}W\), respectively. Contact probabilities change by at most \(10^{-5}\), mean and RMS distances by at most \(10^{-3}\) Å; refined seam probability \(\le10^{-7}\). Report which quantities fail if a shallow pole cannot be converged. |
| Total-momentum convergence | Each ranked bandwidth and the minimum sampled direct gap change by at most \(10^{-3}W\) on the two finest \(\mathbf K\) meshes used. Widths from meshes are sampled widths, not exact extrema. |
| Algebra and strong coupling | Real-space and quadrature \(M_n\) agree to \(10^{-11}W^n\), including the gauge and rank-one controls. For each raw arm, the maximum energy errors at \(U/W=8\) and \(16\) must decrease by factors in \([2.5,5.5]\) after quadratic order and \([5,11]\) after cubic order, or already lie below \(10^{-8}W\) at both values. Cubic order must improve the error at \(16\) and reproduce the centered raw sign contrast there within 10% of its peak magnitude if the contrast is numerically resolved. |
| Co-scale and geometry sensitivity | Co-scaled energies and gaps agree after rescaling to \(10^{-9}W\), and contact weights agree to \(10^{-9}\) at the fixed validation points. Primary mobility contrast is the change in bandwidth of the lowest ranked upper pair band between nominal and bandwidth-matched \(b_2\) reversal at \(U=2W\). Count it as resolved only if both pass isolation and convergence and its magnitude exceeds \(\max(10^{-3}W,5\sigma_{\rm num})\), where \(\sigma_{\rm num}\) sums, over both arms, the observed bandwidth change under momentum refinement plus the absolute relative-refinement energy changes at both sampled extrema. This is a numerical resolution estimate, not a global error bound. Otherwise report a null at this resolution or an unqualified comparison. |

Archive failures, exact input hashes, loop ledgers, grids, pole
vectors, residuals and projector data under a new checksummed local
`data/molecular_pair_dynamics/` archive. Keep the reviewer report
and plots compact. Neither a negative result at low \(U/W\) nor
an unresolved contrast licenses an interaction scan beyond the
registered points.

**Stop after zero field.** A later field protocol must first select
a qualified band or band group and register axial and diagonal
energy drops, initial states and numerical tolerances. It must
include the archived intra-cell positions in scalar and Peierls
gauges, bound-subspace survival, relative separation, center-of-mass
displacement and independent single-electron and separated-packet
controls. \(2\omega_B\) alone is not a binding criterion. No
finite-density calculation, larger-cluster run, disorder, phonons,
pressure prediction, screened-\(U\) estimate or superconductivity
claim is part of this study.

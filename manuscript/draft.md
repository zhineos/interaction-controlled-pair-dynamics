# Interaction-Controlled Directional Motion of Repulsively Bound Electron Pairs on Signed Molecular Networks

*Scientific review draft · 26 November 2026*

## Abstract

We ask how real hopping signs and electronic interactions jointly determine the field-driven motion of a prepared electron pair. On a frozen four-molecule network, reversing one bond orbit at fixed hopping magnitudes and onsite repulsion enhances the longitudinal short-arc excursion along \(a\) by 6.03% and suppresses it along \(c\) and the equal-drop diagonal by 11.87% and 8.86%, respectively, at both tested field drops. Exact isolated-pair dispersions predict these contrasts, which are reproduced by unprojected two-electron dynamics. Uniformly rescaling the sign-reversed hoppings to restore the nominal single-electron bandwidth instead enhances all three excursions. Finally, removing the interaction at field switch-on, without changing the archived initial state within each arm, reverses all three magnitude-preserving excursion contrasts. The quenched response is not absent: retaining the interaction qualitatively reorganizes its directional pattern. These are statements about differences of peak-to-peak excursions for prepared states on a short arc, not reversals of motion, transport coefficients, or a material response.

## I. Introduction

Repulsive lattice interactions can isolate a high-energy bound state above the two-particle scattering band [1–4]. In a field, a prepared pair can exhibit a Bloch response distinct from that of separated constituents. Frequency alone is not conclusive: a single-particle hopping vector can acquire twice the reference field phase in a direction that projects onto two primitive translations. We therefore use branch occupation and localization in the interacting calculations and a directional excursion as the primary observable, not a frequency inferred from a short arc.

Hopping signs provide another control. Local orbital rephasing changes individual signs but not products around closed paths. At strong repulsion the leading real pair transfer squares the electron hopping, so the sign information first enters through longer virtual paths on a graph with triangles. Contact-resolvent and virtual-path expansions [5,6], flux-controlled caging [7], and interacting ladder walks [8] already show why one should expect pair spectra and motion to respond to phases. The question here is more specific: **how do signed paths and retaining interactions during propagation jointly change the directional response to the same force protocol?**

We separate three comparisons. A raw sign toggle leaves microscopic magnitudes unchanged. A bandwidth-matched toggle changes those magnitudes to restore a scalar one-electron band property. A same-state quench leaves the preparation within each arm unchanged and removes the repulsion only during field evolution. Together they distinguish the sign response of a bound preparation, the effect of bandwidth matching, and the effect of retaining \(U\) during the tested arc. The system is two electrons in an otherwise empty lattice, not stoichiometric \(\kappa\)-Cl.

## II. Model and signed virtual paths

We use frozen real, signed one-electron transfer blocks \(h_R\) with four molecular orbitals per conducting \(ac\) cell, zero site diagonals, and reciprocal transposes. They are the ordered 100 K, 10-bohr-overlap model derived from the structural input and Mori procedure [9,10]. No hopping is refit for this study. Let \(h_{ij}\) denote the actual electron matrix element, with \(i,j\) including cell labels. With one up and one down electron, define \(T=h\otimes I+I\otimes h\), \(P=\sum_i|i,i\rangle\langle i,i|\), and \(H_0=T+UP\). The driven cases all use the hypothetical positive onsite value \(U=2.36119564\) eV when interactions are retained. It is not a material estimate of the screened interaction.

The nominal four-band electron width is \(W=1.18059782\) eV on the registered \(512^2\) folded mesh. The raw arm reverses the \(b_2\) orbit and both reciprocal partners without changing any magnitude. Its electron width is 0.91851276 eV. The bandwidth-matched arm multiplies every raw hopping by \(r=W/W_{\rm raw}=1.28533633\); donor positions and \(U\) remain fixed. Nominal and matched have the same \(W\) and \(U\), not the same eigenvectors, local dispersions, or hopping magnitudes. The matched arm is not a second sign-only control.

The commuting one-particle legs give the exact contact moments

\[
(PT^mP)_{ij}=\sum_{\ell=0}^m\binom m\ell
(h^\ell)_{ij}(h^{m-\ell})_{ij}.
\]

The factors are not complex conjugates. At \(h_{ii}=0\), \(PTP=0\), and the expansion of the upper-sector Schur equation about \(E=U\) gives

\[
\begin{aligned}
H_{\mathrm{pair}}&=UI_P+M_2/U+M_3/U^2+O(\|T\|^4/U^3),\\
M_{2,ij}&=2\delta_{ij}(h^2)_{ii}+2h_{ij}^2,\\
M_{3,ij}&=2\delta_{ij}(h^3)_{ii}+6h_{ij}(h^2)_{ij}.
\end{aligned}
\]

The quadratic term contains a backtracking shift and pair translation; both are insensitive to the raw real sign reversal. The cubic term includes a closed triangular shift on a contact and interference between a direct hop and a two-link detour for pair translation. For the latter, the phase relative to the direct path is set by \((h^2)_{ij}h_{ji}\). The \(b_2\)-containing triangles change sign (Fig. 1); the \(b_1\) family does not. This is a weighted-graph specialization of the contact and virtual-path construction, not a claim to the original cubic-loop mechanism. Under bandwidth matching, \(M_2^{\rm matched}=r^2M_2^{\rm nominal}\) and \(M_3^{\rm matched}=r^3M_3^{\rm raw}\), so the quadratic term is itself about 65% larger. The expansion explains a leading source of sign sensitivity but does not assign the observed direction-by-direction dynamics to a single family of paths.

![Signed paths and the quadratic and cubic terms](figures/fig1_signed_loops.png)

**Figure 1. Signed paths.** Schematic direct and two-link paths and the quadratic and cubic off-diagonal contributions in the real contact basis. Cubic onsite loops are included in the equation above. The loop-family table uses the archived signed products; the triangle drawing does not represent crystallographic distances. [Vector figure](figures/fig1_signed_loops.svg)

## III. Benchmarks, exact poles, and directional forecast

In the qualified square test the prepared pair retains at least 99.958% instantaneous bound weight and has a current peak at \(2\omega_B\); the two separated controls peak at \(\omega_B\). In the axial triangular test at \(W=8,\ U=16\), opposite signs at fixed magnitudes give bound-band widths of 1.221 and 0.631 and excursions of \(0.460a\) and \(0.238a\) at the stronger benchmark field. A diagonal geometry can instead produce \(2\omega_B\) for unbound motion. The original low-field seam failures and triangular intermediate-control limitations are retained in the supplement. The benchmarks check the method and expose the limits of a harmonic diagnostic; their periods are not inferred for the molecular short arc.

For the molecular model, the exact two-body pole is determined from the four-contact kernel \(P(E-T)^{-1}P\) at each folded center-of-mass momentum. We locate the zeros of \(I_P-U P(E-T)^{-1}P\) above the free spectrum, reconstruct and normalize the relative-coordinate states, and use independent residual, exchange, orthogonality, mesh, and separation checks. At the common \(U=2W\), all four ranks in all three arms are isolated from the free continuum (Fig. 2). The certified global indirect gap lower bounds for nominal, raw, and matched are 1.017, 1.393, and 1.117 eV, respectively. The sampled lowest-pair bandwidths are 37.885, 33.855, and 56.023 meV. The lower two nominal ranks do not qualify globally at \(U/W=1\). The all-rank centered raw sign contrast also misses the registered cubic approximation gate: at \(U/W=16\) its maximum discrepancy is 10.66% of the exact peak, versus a 10% limit. Neither result is repaired or omitted. The field forecast is based on exact poles, not the cubic expansion.

![Exact spectra for all three arms and the direction cuts](figures/fig2_pair_spectra.png)

**Figure 2. Exact pair spectrum and short-arc energy cuts.** Top: four qualified pole ranks relative to \(U\) on the folded \(\Gamma,X,S,Z,\Gamma\) path. \(g_{\rm free}\) denotes a conservative indirect gap above the entire free continuum, which is below the displayed range. \(W_1\) is the lowest-pole bandwidth on the full registered \(48^2\) mesh, not the width on the plotted path. Bottom: lowest-pole energy change on the three centerlines, distinct from the finite-packet forecast in Fig. 3. [Vector figure](figures/fig2_pair_spectra.svg)

### Preparation, field, and observables

In each Hamiltonian the lowest isolated singlet is prepared near \(\Gamma\) with a real separable amplitude \(\prod_\alpha\cos^2(\pi k_\alpha/2\delta)\) on \(|k_\alpha|\le\delta=1/768\) reciprocal cycles, zero outside. Its phase is fixed by positive overlap with the corresponding \(\Gamma\) state in the physical orbital frame. Near \(\Gamma\) the raw and nominal selected states are mutual best matches across the four bound ranks at all packet nodes. They are both inversion-odd at \(\Gamma\), spatially exchange-even, have squared overlap at least 0.99994277 over both quadratures, and have onsite contact probabilities above 0.99718. Away from \(\Gamma\) inversion connects opposite momenta rather than assigning a parity within one generic momentum fiber.

The field switches on abruptly. The energy drop per nonzero primitive direction is \(F=0.10\) or 0.20 meV with \(d=(1,0),(0,1),(1,1)\) for \(a,c,\) and the equal-drop diagonal. This convention does not impose the same Cartesian field magnitude in all three directions. Let \(\ell=(a,c)\), \(s=Ft/(\pi\hbar)\), and \(K(s)=k_0-sd\) in reciprocal cycles. We stop at \(s=1/8\), corresponding to approximately 2.58 and 1.29 ps. The reduced momentum of each one-electron leg in the scalar characteristic is \(p_\pm-\pi s d\) in radians, where \(p_\pm=\pi k_0\pm q\); it is not shifted by the full two-electron increment.

The forecast for the signed longitudinal displacement is

\[
F\,\Delta X_\parallel^{\rm pred}(s)=
-\frac{\langle E_1(k_0-sd)-E_1(k_0)\rangle_{\rm packet}}
{2\|d/\ell\|}.
\]

We use the two-node Gaussian rule in each axis for the \(\cos^4\) momentum density and check against the three-node rule. All occupied tubes pass the isolation and coupling-based field preflight; the smallest guarded internal gap is 15.139 meV. The coupling criterion selects a short arc and field, not an analytic survival guarantee. The observable \(A=\operatorname{ptp}_s \Delta X_\parallel(s)\) is the nonnegative peak-to-peak excursion. A signed contrast such as \(F(A_{\rm raw}-A_{\rm nom})\) is an ordering of excursions, not the sign of a displacement, velocity, or current.

## IV. Interacting dynamics confirm the forecast

We evolve the full two-electron singlet with all sixteen relative orbital channels and \(UP\); the solver uses exact exchange symmetry only. The physical Peierls phase on \(R:i\rightarrow j\) is \(\exp[-i\pi s\,d\cdot(R+\tau_j-\tau_i)]\), where \(\tau_i\) are donor offsets. The independent scalar characteristic uses cell-only hopping phases and \(F\,d\cdot(\tau_i+\tau_j)\). The gauges are compared after multiplication by the known donor phase, not after fitting any phase. The longitudinal center-of-mass current is the average of the two one-body currents, evaluated using the physical bond vector. Its integral is compared to the independent mechanical-energy relation \(F\Delta X_\parallel=-\Delta\langle H_0\rangle/(2\|d/\ell\|)\), with the mechanical Hamiltonian represented in the propagating gauge and excluding the scalar potential.

We use two-exponential fourth-order commutator-free propagation with Chebyshev exponentials. The first, coarse nominal run failed. A bounded independent DOP853 test on the selected nominal \(a\) case isolated the gauge disagreement to time propagation. In the registered successor batches, both gauges are propagated on \(32^2\) relative cells; \(64^2\) Peierls data supply the reference excursion. We compare time resolution, relative size, and packet quadrature separately. The reference uses 4096 microsteps at 0.20 meV or 8192 at 0.10 meV (about 0.316 fs per step); the original 257 outputs are used for scoring, not for the finest current integration. Acceptance includes lowest-band and full-group survival, relative separation and seam, norm, gauge, displacement trace, and per-arm allowances; all 18 interacting trajectories pass in their separate registrations.

The forecasts reproduce the interacting trajectories at both fields and in all arms (Fig. 3). For the raw sign-only test, the observed scaled excursion changes are approximately \(+0.3335,-2.0992,-1.5574\) meV Å along \(a,c,\) and the equal-drop diagonal, respectively. All six values have the registered sign and pass the 20% contrast tolerance; the maximum relative discrepancy is 0.00719%. The raw model's full lowest-pair bandwidth is narrower, yet its \(a\)-axis excursion grows. The bandwidth-matched model has the same one-electron \(W\) and \(U\) as nominal, but its excursion is larger along all directions: by about 77.20%, 46.63%, and 51.81%, respectively. The two suppressions do not survive bandwidth matching. A single global bandwidth therefore does not determine the directional response.

![Exact-pole forecasts and both interacting field trajectories](figures/fig3_forecast_and_dynamics.png)

**Figure 3. Prediction and interacting trajectories.** Open circles sample the frozen packet forecast for legibility; both field traces are drawn. The upper row shows the signed \(F\Delta X_\parallel\) in meV Å. The lower row shows each independently scored propagated trace minus its own frozen forecast in \(\mu\)eV Å at all 257 times, making the overlapping fields distinguishable. [Vector figure](figures/fig3_forecast_and_dynamics.svg)

## V. Retaining interactions reverses the ordering of excursions

The production quench keeps the exact archived initial vector and weights in each arm and sets \(U=0\) only in its evolution. Initial states are held fixed **within** each Hamiltonian; distinct arms need not have identical wavefunctions. For momentum-block amplitude matrix \(Z_q\), the initial marginals needed for current are \(R_+(q)=Z_qZ_q^\dagger\) and \(R_-(q)=Z_q^T Z_q^*\). Independent one-electron evolution gives \(R_\pm(s)=V_\pm(s)R_\pm(0)V_\pm^\dagger(s)\) exactly for quadratic propagation. Coherences within every orbital block are kept. Canonical-momentum off-diagonals do not contribute to the specified uniform one-body current. The center-of-mass current is the average of the two leg contractions; after the static checks, the implementation uses the exchange relation for the minus leg. This reduction makes no statement about relative localization or survival at \(U=0\).

The finite-time validation compared the reduced scalar-gauge evolution with a direct \(U=0\) two-electron Peierls propagation of the nominal diagonal state at 0.20 meV. The mapped density, current, and integrated displacement agreed within \(1.49\times10^{-12}\), \(3.23\times10^{-12}\) eV Å, and \(8.89\times10^{-16}\) eV Å, respectively. The result includes nonzero driven current. The energy reference is the energy **immediately after** removing \(U\), so the one-time loss of contact energy is not counted as field work. Production checks all 54 archived preparations and compares one-electron propagation with temporal DOP853 at predetermined zero and opposite nonzero relative momenta in every case. The validated pilot is reused only after these added checks. Each production time, momentum grid, and packet-quadrature change is measured; no extra refinement is used.

For \(\alpha\) equal to raw or matched, define

\[
\Delta_\alpha^\nu=F(A_\alpha^\nu-A_{\rm nom}^\nu),\quad
\mathcal I_\alpha=\Delta_\alpha^U-\Delta_\alpha^0,\qquad \nu\in\{U,0\}.
\]

Each excursion is evaluated **before** subtraction. A measured uniform trace allowance \(b\) contributes \(2b\) to an excursion; the interaction diagnostic adds four such contributions. The allowances combine numerical sensitivities, including a declared implementation reserve where no direct comparison was made. They are not confidence intervals or certified uniform error bounds. No sign was prescribed for a quench contrast or for \(\mathcal I\).

**Raw reversal.** All six raw quenched contrasts reverse sign relative to the interacting contrasts (Fig. 4). At 0.20 meV they change from \((+0.333512,-2.099233,-1.557425)\) to \((-0.553926,+0.495474,+0.121286)\) meV Å in the order \(a,c,\text{diagonal}\). The corresponding \(\mathcal I_{\rm raw}\) is \((+0.887438,-2.594707,-1.678711)\) meV Å. The same sign pattern holds at 0.10 meV, with interaction diagnostics \((+0.885542,-2.594694,-1.678494)\) meV Å.

**Bandwidth matching.** At both fields the matched \(a\) enhancement becomes suppression under the quench, while the positive matched \(c\) and diagonal contrasts become smaller. At 0.20 meV the three \(\mathcal I_{\rm matched}\) values are \((+4.566752,+7.226034,+8.413022)\) meV Å. This comparison retains the hopping-scale difference, so it neither substitutes for the sign-only raw comparison nor defines an interaction effect independent of the Hamiltonian.

All 18 quenched trajectories and all 12 directional comparisons qualify. The smallest quenched-contrast magnitude is at least about 19.6 times its numerical allowance, and the smallest ratio for the interaction diagnostic is 82.6. The main numerical sensitivity of the quench is the relative-momentum quadrature, not the time propagator. In the manuscript assembly pass, we checked checksums and independently rescored stored currents, displacements, and contrasts. This does **not** mean another solver repeated all production trajectories: the independent full-space and DOP853 comparisons are the specific checks described above and in the [supplement](supplement.md).

![Interaction-controlled reversal of raw excursion contrasts and the matched comparison](figures/fig4_interaction_control.png)

**Figure 4. Interaction-controlled excursion contrasts.** Left: individually qualified interacting and quenched contrasts for raw and bandwidth-matched arms relative to nominal. Right: the difference of the two contrasts. Both fields and their numerical sensitivity allowances are shown; some allowance bars are smaller than the markers. A sign change of a contrast is a reversal of the ordering of excursions, not a reversal of motion. [Vector figure](figures/fig4_interaction_control.svg)

## VI. Discussion and limitations

The two controls sharpen the interpretation of signed paths. First, magnitude-preserving sign reversal changes directional pair motion even though the leading real contact-pair transfer is unchanged. The exact local pair dispersion accounts quantitatively for the interacting excursions; a global pair width does not. Second, restoring the one-electron bandwidth does not restore the nominal response. Uniform rescaling changes \(U/W\) relative to raw and changes both quadratic and cubic terms, so comparing matched with nominal is not a decomposition into independent sign and magnitude contributions. Third, the same-state quench shows that sign-sensitive motion is still present under free evolution, but retaining the interaction reverses its directional ordering for the measured raw contrasts. This is qualitative reorganization rather than the mere presence or absence of a sign response.

Keeping the launch fixed while varying the interaction has precedent. Khomeriki *et al.* [4] propagated the same two-boson onsite state at a fixed 1D DC tilt, finding different breathing widths, periods, and correlations at \(U=0\) and \(U>0\). Flux-lattice studies show interaction-induced escape from a cage and inversion of a leg-antisymmetric chiral displacement [11,12]; reversal of actual centroid motion can occur under an electric impulse [13]. Those observables and force protocols differ from the paired **peak-to-peak excursion contrasts** here. Our comparison crosses two real sign patterns with a same-state interaction switch at DC onset and resolves the ordering of the excursions separately along each direction. We make no priority claim.

The free current follows from the known exact marginal evolution under quadratic dynamics [14]. A different free preparation with the same spin-resolved one-electron marginals would reproduce the chosen current for the same free Hamiltonian, but matching populations alone need not preserve orbital coherence. This does not establish the behavior of independently prepared free packets with different marginals or their joint relative distributions. Nor does it make the quench a universal separation of kinetic and interaction contributions to motion.

The physical scope is an otherwise empty finite-orbital lattice model with a prepared upper state, two field drops, and one short arc per direction. The calculations qualify a fixed graph; they do not establish physical hopping signs or a pressure-dependent Hamiltonian for the real material. The internal lowest gap closes halfway along the three full paths in static preflight, even though the isolated group survives spectrally; one cannot extend a single-band forecast through that crossing to infer full-cycle evolution. A tiny outside-group weight in the numerical diagnostic did not yield a converged spatial tail. No claim is made about a measured Bloch frequency here, carrier scattering or dissociation rates, material conductivity, pressure effects, finite-density pairing, or superconductivity.

## References and data

1. K. Winkler *et al.*, “Repulsively bound atom pairs in an optical lattice,” *Nature* **441**, 853–856 (2006). [DOI](https://doi.org/10.1038/nature04918).
2. Souza and Claro, *Phys. Rev. B* **82**, 205437 (2010). [DOI](https://doi.org/10.1103/PhysRevB.82.205437).
3. P. M. Preiss *et al.*, “Strongly correlated quantum walks in optical lattices,” *Science* **347**, 1229–1233 (2015). [DOI](https://doi.org/10.1126/science.1260364).
4. R. Khomeriki, D. O. Krimer, M. Haque, and S. Flach, “Interaction-induced fractional Bloch and tunneling oscillations,” *Phys. Rev. A* **81**, 065601 (2010). [DOI](https://doi.org/10.1103/PhysRevA.81.065601).
5. G. Dufour and G. Orso, exact two-particle contact kernel. [Preprint](https://arxiv.org/abs/1206.0121).
6. G. Salerno *et al.*, topological bound states in the Haldane–Hubbard model, Appendix A. [Preprint](https://arxiv.org/abs/1711.01272).
7. C. E. Creffield and G. Platero, interaction- and flux-dependent motion of an electron pair under AC forcing. [Preprint](https://arxiv.org/abs/1006.0188).
8. M. K. Giri *et al.*, two-particle quantum walks in ladders with magnetic flux. [Preprint](https://arxiv.org/abs/2304.09796).
9. Hiramatsu *et al.*, structural reference. [DOI](https://doi.org/10.1039/C4TC01701C).
10. Mori *et al.*, molecular transfer procedure. [DOI](https://doi.org/10.1246/bcsj.57.627).
11. J.-S. Pan, L. Zhou, and W. Yi, interaction-driven transport in flux lattices. [DOI](https://doi.org/10.1103/nrbb-8kd2).
12. L. Pan *et al.*, “Interaction-induced chiral-transport inversion.” [DOI](https://doi.org/10.1103/w8dc-n153).
13. Buarque and Dias, two-particle motion under a Gaussian electric impulse. [Preprint](https://arxiv.org/abs/1702.06933).
14. M. Gluza *et al.*, quadratic evolution identity in Eq. (2). [DOI](https://doi.org/10.1103/PhysRevLett.117.190602).

The [supplement](supplement.md) records the qualification and failed gates. [Reproducibility](REPRODUCIBILITY.md) identifies the local sealed arrays, read-only checks, and compact figure inputs. The [background literature review](../reports/Signed%20loop%20pair%20transport.md) treats the original raw test; the [follow-up review](../reports/Interaction%20control%20of%20pair%20motion.md) compares the completed same-state result with the closest DC, flux, and chiral-motion precedents. Neither search establishes priority.

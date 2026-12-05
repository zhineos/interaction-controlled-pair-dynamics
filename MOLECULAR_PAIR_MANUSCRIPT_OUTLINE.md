# Interaction-Controlled Directional Motion of Repulsively Bound Electron Pairs on Signed Molecular Networks

Local working outline. The study concerns a prepared two-electron
singlet on an otherwise empty lattice. The molecular hoppings define
a frozen model; neither the preparation nor the field response is a
claim about bulk κ-Cl.

[Scientific review draft](manuscript/draft.md) ·
[Supplement](manuscript/supplement.md) ·
[Reproducibility](manuscript/REPRODUCIBILITY.md).
The [raw-only draft](MOLECULAR_PAIR_MANUSCRIPT_RAW_SECTIONS.md)
is kept as an earlier stage.

**Organizing question:** How do signed hopping paths and electronic
interactions jointly determine the field-driven motion of a prepared
electron pair? First hold the magnitudes and \(U\) fixed; then restore
the one-electron bandwidth with the frozen scale; finally remove
\(U\) during evolution without changing the preparation within each
arm. **Principal result:** retaining interactions reverses the
directional ordering of raw excursions at both fields. This does not
reverse the direction of motion or current.

## Results sequence

1. **Weighted-graph mechanism.** Start with the high-energy contact
   sector. The two legs of \(T=h\otimes I+I\otimes h\) commute, so
   projecting its binomial expansion onto the contact states
   \(\lvert i,i\rangle\) gives the exact identity

   $$
   M_{m,ij}=\sum_{\ell=0}^m\binom{m}{\ell}
     (h^\ell)_{ij}(h^{m-\ell})_{ij}.
   $$

   For \(h_{ii}=0\), this gives
   \(M_{2,ij}=2\delta_{ij}(h^2)_{ii}+2h_{ij}^2\) and
   \(M_{3,ij}=2\delta_{ij}(h^3)_{ii}+6h_{ij}(h^2)_{ij}\).
   In the strong-coupling Hamiltonian, \(M_2/U\) is insensitive to
   real hopping signs. \(M_3/U^2\) shifts the contact energies through
   closed triangles and interferes direct and two-link pair hopping
   paths. The relative phase comes from the loop product, not the
   choice of orbital phases. Present these as a weighted-graph
   specialization of published identities and virtual-path sums,
   not as discovery of the cubic mechanism. The moment identities
   are exact; the effective Hamiltonian is truncated.
   [Derivation and checks](MOLECULAR_PAIR_DYNAMICS_PROTOCOL.md#3-strong-coupling-prediction)
2. **Square and signed triangular controls.** Use the square to
   validate the pair pole and axial \(2\omega_B\) versus separated
   \(\omega_B\). Use the triangular model to show the sign dependence
   and the diagonal counterexample: an unbound preparation can also
   give \(2\omega_B\). Keep the failed seam checks and their bounded
   follow-up visible. [Square](TWO_PARTICLE_BLOCH_BENCHMARK.md) ·
   [Triangle](TRIANGULAR_PAIR_DYNAMICS_AUDIT.md)
3. **Four-molecule exact spectra.** Establish isolation before using a
   bound band. At \(U=2W\), report lowest-band widths of
   37.885/33.855/56.023 meV for nominal/raw/bandwidth-matched models.
   The raw arm changes signs at fixed magnitudes and \(U\); matching
   the one-electron bandwidth also changes the hopping magnitudes.
   Keep the all-rank cubic-contrast failure (10.66% versus 10% at
   \(U/W=16\)); use the exact poles, not the cubic approximation, for
   the transport forecasts. [Spectral audit](MOLECULAR_PAIR_DISPERSION_AUDIT.md)
4. **Short-arc prediction.** A smaller full-zone bandwidth need not
   mean less motion in every direction. The frozen packet-averaged
   raw-minus-nominal contrasts in \(F\) times longitudinal
   peak-to-peak excursion are \(+0.33354\), \(-2.09931\), and
   \(-1.55735\) meV Å along \(a\), \(c\), and the equal-drop diagonal.
   These are predictions, not results of reversal dynamics.
   [Static preflight](MOLECULAR_PAIR_FIELD_PREFLIGHT.md) ·
   [Packet registration](MOLECULAR_PAIR_SHORT_ARC_PROTOCOL.md)
5. **Driven calculation.** Present the original nominal failure
   before the time-resolution diagnosis and the passing six-case
   nominal verdict. Use independently propagated gauges, survival, seam
   probability, and case-specific displacement budgets to establish
   which traces qualify. The separately registered raw comparison
   passes all six trajectories and all six contrasts. At both fields,
   the raw sign change increases excursion along \(a\) by 6.03% and
   reduces it along \(c\) and the equal-drop diagonal by 11.87% and
   8.86%. This is a short-arc result, not a frequency measurement.
   The separate bandwidth-matched arm qualifies at both fields and
   replaces both suppressions with enhancement. Equal one-electron
   bandwidth does not imply equal excursion. The matched comparison
   changes the hopping scale at fixed \(U\); it does not isolate
   the effect of interactions during propagation.
   [Original run](MOLECULAR_PAIR_SHORT_ARC_AUDIT.md) ·
   [One-case diagnosis](MOLECULAR_PAIR_PROPAGATION_QUALIFICATION_AUDIT.md) ·
   [Six-case audit](MOLECULAR_PAIR_NOMINAL_QUALIFICATION_AUDIT.md) ·
   [Raw comparison audit](MOLECULAR_PAIR_RAW_REVERSAL_AUDIT.md) ·
   [Matched audit](MOLECULAR_PAIR_MATCHED_REVERSAL_AUDIT.md)
6. **Same-state interaction quench.** Use the archived interacting
   preparation in each arm and remove \(U\) only during propagation.
   All 18 trajectories qualify. The raw contrast changes from
   \((+,-,-)\) to \((-,+,+)\) at both fields; the matched \(a\)
   contrast also reverses and the other matched enhancements shrink.
   Report \(\mathcal I=\Delta^U-\Delta^0\) and its numerical allowance.
   The sign response does not disappear without \(U\); retaining \(U\)
   changes its directional pattern for these particular preparations.
   [Method validation](MOLECULAR_PAIR_INTERACTION_QUENCH_AUDIT.md) ·
   [Production audit](MOLECULAR_PAIR_INTERACTION_QUENCH_PRODUCTION_AUDIT.md)

## Four main figures

| Figure | What it shows | Review file |
|---|---|---|
| 1. Microscopic mechanism | Direct and detour paths; quadratic sign insensitivity, cubic terms, archived loop products. | [Vector](manuscript/figures/fig1_signed_loops.svg) |
| 2. Exact pair spectra | Four isolated pole ranks per arm, certified isolation, lowest-band widths and directional short-arc energy cuts. | [Vector](manuscript/figures/fig2_pair_spectra.svg) |
| 3. Forecast versus dynamics | Frozen packet forecast and every interacting trace at both fields; separate signed trace residuals. | [Vector](manuscript/figures/fig3_forecast_and_dynamics.svg) |
| 4. Interaction-controlled response | Interacting and quenched contrasts relative to nominal, both fields, interaction diagnostics and numerical allowances. | [Vector](manuscript/figures/fig4_interaction_control.svg) |

## Supporting figures and limits

- Candidate benchmark panels: [square spectra](two_particle/figures/square_current_spectra.png) ·
  [signed triangular bands](two_particle/figures/triangular_signed_pair_bands.png) ·
  [harmonic ambiguity](two_particle/figures/triangular_harmonic_ambiguity.png).
- Candidate molecular panels: [exact dispersion](two_particle/figures/molecular_pair_dispersion.png) ·
  [directional forecasts](two_particle/figures/molecular_pair_field_preflight.png).
  Keep static forecasts and qualified trajectories visually distinct.
- The short arc is not a frequency measurement. Full cycles are a
  separate multiband problem. The tiny outside-group weight does not
  establish dissociation; its spatial shape is unresolved. No
  finite-density, pressure-response, or superconductivity inference
  enters the paper.

## Literature review before novelty claims

Use the [earlier signed-loop review](reports/Signed%20loop%20pair%20transport.md)
for established pair motion and cubic loops. The
[final-quench review](reports/Interaction%20control%20of%20pair%20motion.md)
adds the same-state DC breathing precedent, interaction-dependent
caging and chiral inversion, and the known exact free-marginal
identity. Distinguish those observables from the crossed sign and
interaction comparison of excursions. No priority claim is made.

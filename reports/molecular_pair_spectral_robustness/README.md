# Spectral robustness feasibility: \(64^2\), \(c\), 0.20 meV

**Result: both retained-\(U\) signs have positive conditional margins
on a consistent finite grid. This is not a numerical certificate.**
No time propagation was performed. The failed seam gates, the
production archives, and the current manuscript package are unchanged.

The four native packet nodes, weights and 257 scored times match
exactly between the sealed \(64^2\) raw and nominal preparations.
Recomputed normalized squared overlaps give both packet-weighted and
worst-node infidelity \(5.71632562546\times10^{-5}\) to the digits shown.
Native peak scored leakage below the group is \(3.434\times10^{-10}\)
(nominal) and \(2.694\times10^{-10}\) (raw). The corresponding peak
weights in upper ranks 2–4 are \(4.192\times10^{-7}\) and
\(4.804\times10^{-7}\). These are direction- and field-specific
archived measurements, not uniform-in-time or validated bounds.

Recomputing the isolated poles on these exact same grid and packet
nodes gives a reference contrast \(-2.099307946\) meV Å. All four
poles were reconstructed at each scored node and checked against
the physical-gauge Hamiltonian. The largest per-fiber Gram defect
and residual were \(1.66\times10^{-12}\) and \(5.04\times10^{-14}\) eV
(rounded up). These checks are not interval proofs.

| Common preparation | Unsplit global margin | Split global margin | Split finite-slice margin | Samplewise split finite-slice conditional contrast interval |
| --- | ---: | ---: | ---: | ---: |
| Nominal | 0.2551 | 0.4917 | 1.2663 | \([-2.9216,-1.2727]\) |
| Raw | 0.2737 | 0.4950 | 1.2267 | \([-2.9625,-1.2387]\) |

All quantities in the table are meV Å. A margin is the negative of
the upper contrast endpoint under the indicated prescription. None
includes a validated numerical reserve or a finite-to-infinite error.

## Why splitting helps

The instantaneous projections below, at, and above the lowest pair
pole commute with the mechanical Hamiltonian. There are no energy
cross terms, even though the spatial density has interference.
With reference energy \(E_1\), lower/upper spectral widths \(L,R\)
and projected probabilities \(p_-,p_+\),
\[
-L p_-\le E-E_1\le R p_+ .
\]
Apply unitarity and the preparation overlap separately to the two
leakage projectors. Weighted Minkowski yields
\(\bar p_{\pm,\mathrm{cross}}\le
(\sqrt{\bar p_{\pm,\mathrm{nat}}}+\sqrt{\bar\delta})^2\).
No per-fiber interior native occupations are assumed. Global widths
use \(L=U+4B,\ R=2B\); the unsplit comparison charges the full
lowest-band leakage to both sides. Finite slices instead use the
maximum per-fiber widths \(E_1-\min\sigma(T)\) and \(E_4-E_1\) at
each scored time. The former uses \(H\succeq T\) for repulsive \(U\).
The work identity turns energy peak-to-peak into \(FA\) with factor
\(c/2\); subtracting the energy origin has no effect on that range.
If errors are uniformly between \(-L_0\) and \(R_0\), their excursion
effect is at most \(L_0+R_0\), not \(2\max(L_0,R_0)\).
Samplewise envelopes apply maxima and minima separately.

## Files and reproducibility

- `results.json` gives the numerical margins, measured input quality,
  and native source digests. `sampled_64.npz` holds the pole energies
  (time × packet node × rank), per-node overlaps, checked spectral
  residuals and Gram errors, scored **weighted** native populations,
  per-fiber native endpoint occupations, and conditional energy
  envelopes. The archive contains no per-fiber native histories
  between the endpoints; none were fabricated.
- `figure_s2_diagnostics.npz` gives the Fig. S2 traces and radial
  histograms, plus independent endpoint computations. Keys
  `nominal_*` and `raw_*` here name the **source** preparation;
  other arrays identify axes and units. No wavefunctions are included.
- The separate large-box audit verifies all upstream manifests,
  recalculates work and current scores at all 257 scored times, and
  directly computes spatial interference at the initial and final
  frames saved for each crossed run. The five interior snapshots
  have only sealed summary arrays; direct replay was not possible.
  At the two final frames the direct seam interference is
  \(5.38\times10^{-21}\) and \(1.04\times10^{-21}\), negligible
  against the observed total seam masses.
- `bloch_math/lean/PairMotionSpectralRobustness.lean` checks eight
  lemmas: overlap invariance, projected and weighted leakage, spectral
  decomposition and energy bounds, uniform and samplewise excursion
  bounds, and contrast sign transfer. A pinned-cache Lean check
  reports only `propext`, `Classical.choice`, and `Quot.sound`.
  The original 21-theorem manuscript snapshot is not modified.

From the repository root with the local sealed archives:

```sh
python3 -B -m two_particle.check_molecular_pair_spectral_robustness --out <fresh-directory>
python3 -B -m two_particle.audit_molecular_pair_common_preparation_box --extract <fresh-file.npz>
```

For the companion proof file, run `lake env lean
PairMotionSpectralRobustness.lean` in `bloch_math/lean` with the
pinned dependencies available. The [registered next test](../../MOLECULAR_PAIR_SPECTRAL_ROBUSTNESS_PROTOCOL.md)
requires validated finite-grid inputs; its acceptance stage has
not been run. There is no justification here to start a larger box
or interaction scan.

# Molecular-network pair spectrum: zero-field preflight

**The zero-field preflight passed.** The nominal model and both
\(b_2\)-reversal arms have four repulsively bound singlet levels per
total momentum at the registered comparison point \(U=2W\), separated
from the entire free continuum. This follows from a uniform bound,
not from counting high-energy states on a small torus. The
[registered dispersion and mobility comparison](MOLECULAR_PAIR_DYNAMICS_PROTOCOL.md)
has not yet been run.

## Spectrum and isolation

The frozen signed transfers give an all-four-band width
\(W=1.18059782\) eV and model \(U=2.36119564\) eV at this point.
The raw \(b_2\) reversal narrows the single-electron bandwidth to
0.91851276 eV, so the fixed-bandwidth comparison must include a
positive scale factor of 1.28533633. This is why the raw sign
test and the fixed-bandwidth test are separate.

| Model at the same \(U\) | Lower bound on the gap above the entire free continuum |
|---|---:|
| Nominal | 1.01706 eV |
| Raw \(b_2\) reversal | 1.39328 eV |
| Bandwidth-matched \(b_2\) reversal | 1.11710 eV |

The contact trial space gives a lower bound of \(U\) for the fourth
highest level in each singlet momentum sector. Rank four also
bounds the number of levels above the free edge. The global free
edge is no greater than twice the \(512^2\) maximum single-electron
energy plus twice the one-electron interpolation remainder
\((2\pi/512)^2\sum_R(R_a^2+R_c^2)\|h_R\|_2/8\). The entries above
round \(U\) minus this upper bound down. They are gap bounds, not
measured minima of the bound-band dispersion.

For the nominal and raw reversed models on the periodic \(4\times3\)
torus, the full opposite-spin spectra, contact residues, and upper
secular poles agree across the independent real-space and momentum
constructions at all four registered test momenta. Maximum energy,
contact-entry, and secular-residual discrepancies were respectively
\(1.38\times10^{-14}\) eV, \(2.32\times10^{-13}\), and
\(1.05\times10^{-14}\) eV. All reconstructed upper states passed
the spatial exchange and normalization checks.

## Where the sign can enter

There are four \(b_1\)-short-long and four \(b_2\)-short-long
triangles per folded cell. The raw reversal changes only the
products on the latter. The two independent evaluations of the
strong-coupling matrices agree to \(1.39\times10^{-16}\) eV² in
\(M_2\) and \(6.94\times10^{-18}\) eV³ in \(M_3\); the orbital
rephasing and square/triangular checks also pass. The raw reversal
leaves \(M_2\) exactly unchanged while changing \(M_3\) by up to
0.01093 eV³ in a matrix entry at the six test momenta. Thus the
cubic term responds to the loop signs; this alone does not
establish a change in pair bandwidth or effective mass.

**Next:** run the registered folded-zone dispersion and
relative-box comparisons, followed by the strong-coupling
error-versus-\(U\) test. Low-\(U\) isolation, localization,
effective mass and the fixed-bandwidth mobility contrast are
not scored here. No time evolution or finite-density calculation
was run.

To reproduce the preflight from the repository root with a fresh
local preflight directory:

```sh
python3 -B -m two_particle.check_molecular_pair_spectrum
```

Full spectra, residues, vectors, moments and signed loops are in
`data/molecular_pair_dynamics/preflight/`, with a local `SHA256SUMS`.

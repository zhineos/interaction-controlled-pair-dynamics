# Zero-field bound-pair dispersion on the four-molecule network

**Sign-dependent dispersion passes; the all-band cubic prediction
narrowly misses its registered accuracy gate.** At \(U=2W\), reversing
the \(b_2\) signs at unchanged hopping magnitudes narrows the lowest
bound branch from **37.885 to 33.855 meV**. Restoring the original
single-electron bandwidth makes that branch **56.023 meV** wide.
These comparisons answer different questions. The cubic term
captures the leading raw sign contrast, but its maximum error at
\(U/W=16\) is **10.66%** of the peak contrast, above the 10% gate.

## Isolation and localization

Here \(W=1.18059782\) eV is the span of all four single-electron
bands in the nominal model. Widths are sampled on the registered
\(48^2\) folded mesh, ranked from the lowest to highest upper pole.
An em dash means no globally qualified width for that rank.

| Model | \(U/W\) | Globally isolated ranks | Ranked widths (meV) | Smallest sampled direct gap (eV) | Certified gap lower bound (eV) |
|---|---:|---|---|---:|---:|
| Nominal | 1 | 3, 4 | — / — / 90.885 / 130.350 | 0.09682 for ranks 3–4 | 0.02596 for ranks 3–4 |
| Nominal | 2 | 1–4 | 37.885 / 26.257 / 35.091 / 51.688 | 1.02282 | 1.01706 |
| Nominal | 4 | 1–4 | 18.065 / 12.501 / 15.336 / 22.818 | 3.38113 | 3.37826 |
| Nominal | 8 | 1–4 | 8.868 / 6.112 / 7.195 / 10.744 | 8.10211 | 8.10065 |
| Raw \(b_2\) reversal | 2 | 1–4 | 33.855 / 23.129 / 25.243 / 36.912 | 1.39935 | 1.39328 |
| Bandwidth-matched reversal | 2 | 1–4 | 56.023 / 38.127 / 39.832 / 57.221 | 1.12747 | 1.11710 |

For the two reversal arms the ratio in the table uses **nominal**
\(W\); their absolute \(U\) is the same as nominal \(U=2W\).
The certified lower bounds in the table also hold for the indirect
gap above the entire free continuum. At \(U/W=1\), the two upper
branches clear that continuum by at least 25.96 and 50.03 meV,
respectively, using compact trial states and the momentum Lipschitz
bound. The two lower branches are resolved only over parts of the
zone; only two poles clear the guard at \(\Gamma\). The **full
four-band** isolation gate fails. That does not rule out shallower
poles or internal-gap states.

On the fixed path the nominal contact probability ranges from
0.9123 to 0.9975 at \(U/W=2\); mean projected \(ac\) separation is
0.016–0.443 Å and RMS separation is 0.331–1.560 Å. At \(U/W=8\)
the probability is 0.9948–0.99985 and mean separation is
0.0010–0.0240 Å. The lowest nominal width falls from 37.885 to
8.868 meV over the same range: stronger binding does not imply
a wider pair band. Donor-resolved contact probabilities and the
separate four-band spans are in the compact results and archive.

## What the sign change controls

The raw reversal narrows the lowest bandwidth by **4.030 meV
(10.6%)**, with the same \(\lvert t_{ij}\rvert\) and absolute \(U\).
The matched reversal widens it by **18.138 meV (47.9%)** at fixed
one-electron \(W\) and \(U\). Both exceed the registered 1.181 meV
resolution threshold. The raw comparison isolates signed-path
interference from changes in hopping magnitude. The matched arm
also raises its quadratic matrix by a factor of **1.65209**:
\(M_2^{\rm matched}=r^2 M_2^{\rm nominal}\), whereas
\(M_3^{\rm matched}=r^3 M_3^{\rm raw}\), with \(r=1.28533633\).
The widening in that arm cannot be attributed to the cubic term alone.

The lowest-rank principal masses at \(\Gamma\), in units of the
electron mass, are \(16.46,7.66\) (nominal), \(15.48,8.67\) (raw),
and \(9.26,5.21\) (matched) at the common \(U\). The other three
named momenta did not meet the isolated-branch condition; no mass is
assigned there. These are zero-field dispersion and curvature
diagnostics, not field-driven mobility or conductivity measurements.

## How much of the contrast the cubic term explains

On the registered validation set, subtract the raw-minus-nominal
energy difference at \(\Gamma\) for each rank. This removes a rigid
shift and tests the momentum-dependent contrast. Quadratic order
predicts zero in the raw comparison because \(\Delta M_2=0\).

| \(U/W\) | Peak exact centered contrast (meV) | Peak cubic prediction (meV) | Maximum error / exact peak |
|---:|---:|---:|---:|
| 4 | 2.88695 | 1.96069 | 32.08% |
| 8 | 0.60720 | 0.49017 | 19.27% |
| 16 | 0.13716 | 0.12254 | **10.66% — fail** |

The worst discrepancy is the highest rank at \(S\): the exact
centered contrast is +0.13716 meV and the cubic prediction is
+0.12254 meV at \(U/W=16\). For the **lowest** rank alone, the peak is
0.06123 meV and the largest error is 0.000339 meV (0.553% of its
peak). That narrower result does not override the all-rank failure.
Both arms pass the registered strong-coupling scaling test:
from \(U/W=8\) to 16, the maximum quadratic errors drop by factors
3.86 and 3.27 (nominal and raw), while cubic errors drop by 8.00 and
8.05. Cubic order is not uniformly better at moderate \(U\):
at \(U/W=4\) it increases the raw arm's maximum absolute energy
error from 0.732 to 1.369 meV. The evidence supports a leading
cubic loop mechanism, not a 10%-accurate all-band prediction at
the largest registered \(U\).

![Four-molecule zero-field dispersions and raw sign contrast](two_particle/figures/molecular_pair_dispersion.png)

## Numerical qualification and stop

- Every scored total-momentum comparison passes \(24^2\to48^2\);
  the largest ranked-width change is 0.0654 meV. No \(96^2\) run
  was needed.
- Only \(U/W=1\) needed the registered \(128^2\) relative check.
  At reduced \(\mathbf K/(2\pi)=(1/2,0)\) and \((1/2,1/32)\) the
  guarded pole count changed from two to four on \(32^2\to64^2\).
  At \((1/2,1/16)\) the distance check failed; at \((0,1/4)\)
  both contact and distance checks failed. All four pass
  \(64^2\to128^2\) with the original tolerances. The largest
  distance change drops from 0.01647 to 0.000227 Å. These checks
  qualify local results, not a four-band group at \(U/W=1\).
- Co-scaling, donor rephasing, and the antisymmetric free-sector
  check pass. Rescaled energies and gaps agree within
  \(1.2\times10^{-13}\) eV; the curvature and relative probabilities
  are unchanged after applying their expected scaling.

**Stop at zero field.** No new interaction values, sign changes,
time evolution or finite-density calculations were run. The
failed 10% gate remains on record; no higher-\(U\) test or field
study was added to turn it into a pass.

## Method and scope

The [registered protocol](MOLECULAR_PAIR_DYNAMICS_PROTOCOL.md) and
[independent preflight](MOLECULAR_PAIR_SPECTRUM_PREFLIGHT.md) are
unchanged. This is a two-electron calculation in the frozen
100 K four-molecule kinetic model, on an otherwise empty lattice
with a hypothetical onsite repulsion. It is not a finite-density
κ-Cl calculation.

The four-contact secular problem is solved with
\(\mathbf q=\mathbf K/2+\mathbf p\), where \(\mathbf p\) runs over
a uniform periodic relative mesh. That choice pairs \(\mathbf p\)
and \(-\mathbf p\) at every sampled \(\mathbf K\), so exchange is
exact on the grid. Eigenspaces at coincident roots are scored by
normalized projector traces. The first numerical attempt stopped
on a \(1.62\times10^{-10}\) orthogonality error between nearly
coincident reconstructed vectors. The final solver rediagonalizes
the same Hamiltonian in the pole span where needed, without
changing the energy, exchange, or orthogonality tolerances.

## Reproduction and archive

From the project root, with a fresh `zero_field/` output directory:

```sh
python3 -B -m two_particle.run_molecular_pair_spectrum
python3 -B -m two_particle.plot_molecular_pair_spectrum
```

The first command writes the meshes, continuum bounds, Ritz
certificates, pole residuals, checks and signed paths to
`data/molecular_pair_dynamics/zero_field/`. The second verifies the
archive and writes the plot and [compact results](two_particle/molecular_pair_spectrum.json)
without solving again. The [manifest](two_particle/molecular_pair_spectrum.sha256)
pins the report, code, and local archive manifest. The resolved
vectors are stored in reconstructible contact coordinates: if
\(c=C^\dagger\psi\) is the recorded normalized state's contact
amplitude, then on an \(L^2\) relative grid
\[
\psi(\mathbf p)=\frac{U}{L}
  \big[E_{\rm res}-T_{\mathbf K}(\mathbf K/2+\mathbf p)\big]^{-1}C_0c.
\]
Here \(C_0\) embeds the four onsite contacts into the 16 product
orbitals at fixed momentum, and \(E_{\rm res}\) is the archived
reconstruction energy. A direct orbital-space resolvent and an
independent momentum-space evaluation of a compact trial energy
verified this representation at a registered generic momentum.

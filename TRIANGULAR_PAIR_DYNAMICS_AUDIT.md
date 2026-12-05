# Clean triangular-lattice bound-pair dynamics

**Reversing the diagonal hopping at fixed bandwidth changes the
bound-pair bandwidth and axial excursion by a factor of about
1.93 without destroying charge-\(2e\) motion.** In the diagonal
field, separated electrons also show a large \(2\omega_B\)
harmonic. That peak is not a binding diagnostic.

## Protocol fixed before evaluation

Start from the square Hubbard two-electron singlet. Use the bond
steps \(\delta_a=(1,0)\), \(\delta_c=(0,1)\), \(\delta_d=(1,1)\);
the matrix elements on the steps and their reverses are
\(-t_a,-t_c,-t_d\). Before normalization
\((t_a,t_c,t_d)=(1,1,\eta)\). The product around either elementary
triangle is \(-t_at_ct_d\), which is invariant under site rephasing.
Compare opposite signs explicitly, not just \(|\eta|\).

The exact unscaled one-electron bandwidth is 8 for \(|\eta|\le1/2\)
and \(4+4|\eta|+1/|\eta|\) above \(1/2\). Multiply all three hoppings
by the same positive factor to set \(W=8\) at every point. Keep the
square reference units \(t_{\rm sq}=1\), \(a=1\), \(\hbar=1\).
Thus \(U=16\) gives \(U/W=2\), and the field increments
\(F=0.60,0.90\) give \(F/W=0.075,0.1125\). Here \(F\) is the
nonzero per-axis energy drop. Report raw bandwidths and the
unnormalized \(\eta=\pm1\) spectral mobility comparison separately;
do not change \(U\) or \(F\) to match the smaller normalized \(t_a\).
This is kinetic geometry for two electrons, not magnetic frustration
among finite-density spins.

### Spectrum and independent checks

At \(\eta=-1,-1/2,0,1/2,1\), solve the rank-one relative-coordinate
secular equation at \(U=16\) over a folded \(\Gamma\)-\(X\)-\(M\)-\(\Gamma\)
path and a \(48^2\) total-momentum mesh. Track the same-\(\mathbf K\)
scattering edge, the uniform bound \(U-2\varepsilon_{\max}\) on the
gap, contact weight, mean relative separation, and bandwidth.
Also check along the actual field paths. Compare on the path
with \(96^2\) and \(192^2\) relative-momentum meshes: energy and
weight changes below \(10^{-8}\), pole residual below \(10^{-9}\).
Independently compare selected full two-electron momentum blocks
of a \(4\times3\) torus against finite relative-coordinate spectra
and residues to \(10^{-10}\). Check an open scalar/Peierls gauge
pair calculation, including integrated versus direct position, at
the square tolerances \(2\times10^{-10}\) in norm and \(10^{-7}a\).

For strong coupling use \(U=40,80\) in square-reference units.
For \(c_\delta=\cos(\mathbf K\cdot\delta/2)\), compare
\[
 U+\mu_2/U,\qquad
 \mu_2=8\sum_\delta t_\delta^2c_\delta^2,\quad
 \mu_3=-96t_at_ct_d\,c_a c_c c_d .
\]
The quadratic term corresponds to pair hopping \(+2t_\delta^2/U\).
The leading half-difference between opposite-sign dispersions is
\(\mu_3/U^2\) for the positive-\(\eta\) member. Check the analytic
moments by quadrature, second-order dispersion errors decreasing
from 40 to 80, and the sign-odd dispersion agreeing to within 5%
of the peak predicted sign-odd magnitude. Keep sign-resolved and
residual higher-order errors distinct.

### Dynamics

Primary axial field: \(\mathbf F=(F,0)\) at both \(F=0.60,0.90\)
for \(\eta=-1,0,1/2,1\) and normalized \(U=16\). Compare the
prepared bound packet, a separated interacting control, and the
same separated preparation at \(U=0\). Use the square canonical
\(\mathbf K\) labels and weights. In the relative coordinate,
the separated axial control has Gaussian lobes at \((0,\pm36)\),
envelope widths \((4,12)\); remove its initial bound projection.
Use \(48\times288\) relative sites, 192 outputs over each of
eight periods, and four fourth-order composition steps per output.
Check the low-field axial cases at \(\eta=\pm1\) on \(72\times360\)
with eight steps per output. Use the original limits:
norm error below \(3\times10^{-10}\), relative seam probability
below \(2\times10^{-5}\), joint refinement changes below 0.005
in separation, displacement and survival; peak within 0.01 of
its expected ratio, \(A_2/A_1>5\) for the prepared bound state,
and \(A_2/A_1<0.05\) for the controls. Require prepared bound
survival above 0.97 and separated interacting survival below
0.02. Record failures rather than changing the cutoffs.

Separately measure the single-electron axial and diagonal current
at \(\eta=-1,0,1/2,1\), both fields, using velocity-gauge Bloch
states at \((k,k)\), \(k=\pi/6\). Compare the sampled \(2\omega_B\)
component to the analytical bond current. In the diagonal
\((F,F)\) control a single electron can contribute directly at
\(2\omega_B\) via \((1,1)\), so do **not** impose the axial
harmonic classifier in this case. After the single-electron
check, use one illustrative interacting diagonal case
\(\eta=1,F=0.60\), with all three preparations on \(72^2\),
four steps per output, and the square diagonal Gaussian
preparation for the separated controls. Keep norm, seam and
survival gates. Report \(A_1,A_2,A_4\); interpret bound survival,
separation and velocity together, not a peak alone.

Measure axial current, both unwrapped COM components, bound-band
projection at \(\mathbf K-2\mathbf F\tau\), and physical relative
separation in square-axis coordinates. Use the transverse **net
displacement** to distinguish drift from Bloch excursion under
the axial field. Stop before molecular κ-Cl, disorder, phonons,
or finite-density simulations.

## Signed dispersion and isolation

At fixed total momentum the two-particle kinetic dispersion is
\[
\epsilon_{\mathbf K}(\mathbf q)
  =-4\sum_\delta t_\delta \cos(\mathbf K\cdot\delta/2)
                           \cos(\mathbf q\cdot\delta).
\]
The rank-one contact repulsion gives a pole satisfying
\(1=U\langle(E-\epsilon_{\mathbf K})^{-1}\rangle\).
The third moment contains a triangle because
\(\langle\cos q_a\,\cos q_c\,\cos(q_a+q_c)\rangle=1/4\).
It vanishes on the square lattice and changes sign on reversing
\(t_d\); the sign-blind pair hopping at order \(1/U\) cannot
reproduce it. Rephasing the orbitals cannot change the triangle
product, although it can change individual hopping signs.

| \(\eta\) | Signed loop product | Bound-band width, \(W=8\) | Uniform gap lower bound | Smallest sampled gap on axial drive | \(Z(\Gamma)\) |
|---:|---:|---:|---:|---:|---:|
| −1 | +0.70233 | 1.22066 | 5.33333 | 6.94649 | 0.88671 |
| −0.5 | +0.50000 | 1.21523 | 6.00000 | 7.46894 | 0.90167 |
| 0 | 0 | 1.01462 | 8.00000 | 9.11645 | 0.93489 |
| +0.5 | −0.50000 | 0.84216 | 10.00000 | 10.78987 | 0.94782 |
| +1 | −0.70233 | 0.63150 | 10.66667 | 11.10685 | 0.95128 |

Energies are in the square hopping units and loop products are
in their cube. The uniform bound uses \(E_{\rm b}\ge U\), obtained
by using the contact state as a variational test vector for the
upper eigenvalue, while scattering states have kinetic energies
no greater than twice the one-electron maximum. The entire bound
branch is above the global scattering envelope at \(U=16\).
The safe bound is not a measurement of the smallest gap.

The opposite loop signs at \(|\eta|=1\) produce widths in a ratio
of **1.93** despite identical \(W,U\) and hopping magnitudes. The
unnormalized \(W=9\) widths at the same \(U\) are 1.60066 and
0.76473 (negative and positive \(\eta\), respectively). Scaling
to the common bandwidth changes the absolute widths without
removing the sign sensitivity.

For \(|\eta|=1\) at \(U=40\), the measured sign-odd
\(\Gamma\) energy is \(-0.042133\) and the triangle term gives
\(-0.042140\). The largest sign-odd error along the path, divided
by its peak predicted magnitude, is \(1.65\times10^{-4}\) at
40 and \(1.03\times10^{-5}\) at 80. For the individual branches
at 40 the sign-blind approximation errs by as much as 0.0449;
including the triangle term reduces the maximum error to 0.00278.
The sign comparison thus isolates an effect that is already
present in the strong-coupling expansion, not an artifact of
bandwidth normalization.

The \(4\times3\) direct construction reproduces the selected
block spectra to \(4.7\times10^{-14}\) and residues to
\(3.4\times10^{-16}\). The sampled pole energy and contact weight
change by at most \(7.2\times10^{-15}\) and \(9.0\times10^{-16}\)
between relative quadratures. Open scalar/Peierls evolution agrees
to \(9.3\times10^{-13}\) in state norm and \(1.9\times10^{-10}a\)
in integrated versus direct COM displacement.

[Signed bound-band dispersions](two_particle/figures/triangular_signed_pair_bands.png)

## Bounded low-field convergence follow-up

The original \(F=0.60\), \(48\times288\) calculation exceeds the
relative seam limit for the interacting separated packet at all
four axial geometries. At \(\eta=\pm1\), the registered
\(72\times360\) calculation clears the seam limit but changes its
mean separation by \(0.00756a\) and \(0.00506a\), respectively,
above the unchanged \(0.005a\) step/box threshold. The bound packet
and the frequency comparison do not cause those failures.

Before running a follow-up, fix it to **only** these two signed
endpoints at \(F=0.60\): use a \(96\times480\) relative box and
16 steps per output, keep all physical parameters and preparations
unchanged, and compare against the existing \(72\times360\) series
using the same gates. Preserve the original failures in the result.
Do not add a larger-box run at \(\eta=0,1/2\) or iterate this repair
if the endpoint comparison remains unresolved.

The \(96\times480\) comparisons **pass at both signed endpoints**.
The maximum joint changes from \(72\times360\) are
\(0.00312a\) in separation, \(2.04\times10^{-5}a\) in COM
displacement, and \(2.41\times10^{-9}\) in survival. For the
interacting separated controls the refined seam probabilities
are \(1.80\times10^{-6}\) at \(\eta=-1\) and \(5.35\times10^{-7}\)
at \(+1\). Use these endpoint runs at \(F=0.60\) for the
matched-control comparison. Their bound axial excursions are
0.6882 and \(0.3563a\), respectively; both keep the \(2\omega_B\)
peak and at least 0.99973 bound-band survival. The lower-field
separated controls at \(\eta=0,1/2\) remain **unqualified**;
they are not used as evidence from that field. No tolerance was
changed.

## Axial field: sign changes mobility without removing the bound pair

At \(F=0.90\) every registered axial run passes all of its
packet gates. The bound-packet current peaks at \(2\omega_B\);
both separated preparations peak at \(\omega_B\). The most
seam-sensitive qualified high-field packet stays below
\(1.80\times10^{-5}\). Norm drift there is below
\(1.9\times10^{-12}\).

| \(\eta\) | Minimum bound survival | Maximum mean separation / \(a\) | Axial COM excursion / \(a\) | Transverse net COM displacement / \(a\) |
|---:|---:|---:|---:|---:|
| −1 | 0.999421 | 0.1308 | 0.4600 | −12.43 |
| 0 | 0.999826 | 0.0613 | 0.2716 | −11.54 |
| +0.5 | 0.999870 | 0.0511 | 0.2336 | −9.51 |
| +1 | 0.999774 | 0.0567 | 0.2379 | −6.39 |

The entries are for the bound packet over eight electron
periods. The transverse displacement is unwrapped; there is
no transverse force, and net drift of this momentum preparation
is not a transverse Bloch amplitude. The separated interacting
controls at this field retain less than \(2.1\times10^{-8}\)
bound weight. Their axial \(A_2/A_1\) never exceeds
\(2.8\times10^{-5}\); the bound packet exceeds \(1.19\times10^3\).

The negative diagonal sign yields **1.93 times** the axial
excursion of the positive sign at \(|\eta|=1\). This is not due
to different bandwidths or loss of the pair. As a check on the
interpretation, for adiabatic motion in a given bound band,
\[
\Delta X_a(\tau)
 = \frac{\langle E_{\rm b}(K_a,K_c)
               -E_{\rm b}(K_a-2F\tau,K_c)\rangle_{K}}{2F}.
\]
At the high field this predicts excursions \(0.4578a/0.2372a\)
for the negative/positive signs, close to the directly propagated
\(0.4600a/0.2379a\). Its maximum difference from either signed
time trace is \(0.0041a\). The sign-blind second-order dispersion
predicts the **same** \(0.3323a\) excursion for both signs.
Including the third-order triangle term gives \(0.4431a/0.2215a\).
The signed dispersion, not frequency alone, explains the main
mobility difference in this preparation.

[Isolation, mobility and axial frequency versus signed diagonal hopping](two_particle/figures/triangular_pair_mobility.png)

## Diagonal field: the one-electron false positive

For a single Bloch electron at \((\pi/6,\pi/6)\), the axial current
contains the \(a\)-bond term at \(\omega_B\) and the diagonal-bond
term at \(2\omega_B\) when the two Stark increments are equal.
The sampled single-electron \(A_2/A_1\) is \(|\eta|\): for
\(\eta=+1,F=0.60\), \(A_1=A_2=1.77778\) in the charge-current
units. The same model in the axial field has \(A_2\) at
roundoff. This comparison was run before the interacting
diagonal test. The two-electron noninteracting control uses a
different momentum distribution, so its ratio need not be one.

| Diagonal at \(\eta=1,F=0.60\) | \(A_1\) | \(A_2\) | \(A_4\) | Bound-band survival |
|---|---:|---:|---:|---|
| Prepared bound | 0.000051 | 0.26751 | 0.22433 | min. 0.999683 |
| Separated, same \(U=16\) | 3.36939 | 3.10628 | \(2.30\times10^{-6}\) | max. \(4.46\times10^{-9}\) |
| Separated, \(U=0\) | 3.36958 | 3.10630 | \(<10^{-14}\) | no bound pole |

Both separated controls exhibit a large \(2\omega_B\) response,
unrelated to binding. The prepared pair remains compact (maximum
mean separation \(0.057a\)) and also develops a substantial
\(4\omega_B\) harmonic, consistent with doublon motion along
\((1,1)\) acquiring twice the already doubled single-hop phase.
That harmonic is interpreted here together with survival and
displacement, not as a universally unique signature.

[One-electron harmonic control versus the diagonal-field two-electron packets](two_particle/figures/triangular_harmonic_ambiguity.png)

## Decision and reproduction

The qualified axial comparisons show that triangular loop signs
change coherent motion as well as the dispersed branch's isolation;
they do not suppress binding at the tested interaction. This is a
repulsively bound two-electron branch above the scattering continuum,
not a superconducting condensate or a finite-density spin result.
The fixed-bandwidth comparison and the sign-odd expansion establish
a loop-sign effect in this model. They do not establish the same
effect in the four-orbital κ-Cl network.

Reproduce from the repository root with fresh
`data/triangular_pair_dynamics/` directories:

```sh
python3 -B -m two_particle.run_triangular_benchmark preflight
python3 -B -m two_particle.run_triangular_benchmark dynamics --eta=-1
python3 -B -m two_particle.run_triangular_benchmark dynamics --eta=0
python3 -B -m two_particle.run_triangular_benchmark dynamics --eta=.5
python3 -B -m two_particle.run_triangular_benchmark dynamics --eta=1
python3 -B -m two_particle.run_triangular_benchmark extend --eta=-1
python3 -B -m two_particle.run_triangular_benchmark extend --eta=1
python3 -B -m two_particle.run_triangular_benchmark report
```

The [compact JSON](two_particle/triangular_benchmark.json)
keeps both the original failures and the signed-endpoint
qualifications. Full traces stay in the ignored local archive
with per-batch manifests. The square benchmark is unchanged.

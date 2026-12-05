# Two-electron square-lattice bound band and Bloch response

**The clean square model reproduces the repulsive bound band and its
charge-\(2e\) Bloch response.** In the seam-safe runs, the bound packet
oscillates at \(2\omega_B\) and retains at least 99.95% bound-band weight.
Two initially separated controls oscillate at \(\omega_B\).
The original lower-field \(48^2\) box fails the seam gate for those
controls; the predeclared \(72^2\) run passes with unchanged tolerances.

## Protocol fixed before evaluating the benchmark

Use the clean nearest-neighbor square-lattice Hubbard model with
one up and one down electron in the spin-singlet spatial sector.
Set the positive hopping magnitude \(t=1\), hopping matrix element
\(-t\), lattice spacing \(a=1\), and \(\hbar=1\). This reproduces
the model of [Souza and Claro, Phys. Rev. B 82, 205437 (2010)](https://doi.org/10.1103/PhysRevB.82.205437)
[preprint](https://arxiv.org/abs/1005.1857)
with our total momentum \(\mathbf K\) equal to \(2\mathbf k\)
in their relative-coordinate ansatz. The test is of the bound
band and charge-\(2e\) response, not a numerical fit to their
finite open-sample traces or their high-frequency sidebands.
There are no molecular inputs, other hopping geometries, disorder,
phonons, or finite-density approximations in this benchmark.

### Spectrum

For the infinite-lattice dispersion use
\[
\epsilon_{\mathbf K}(\mathbf q)=-4t\sum_{d=x,y}\cos(K_d/2)\cos q_d.
\]
The free scattering continuum at fixed \(\mathbf K\) extends
from \(-B_{\mathbf K}\) to \(B_{\mathbf K}\), with
\(B_{\mathbf K}=4t\sum_d|\cos(K_d/2)|\). For \(U>0\) identify
an isolated repulsive pole by \(1=U\langle(E-\epsilon_{\mathbf
K})^{-1}\rangle_{\mathbf q}\) above the fixed-\(\mathbf K\)
edge, and \(Z=|\phi_{\rm b}(\mathbf r=0)|^2\) from its normalized
wavefunction. Track the gap to both the *same-\(\mathbf K\)*
edge and the overall scattering envelope; they are not the
same stability statement. On the predeclared
\(\Gamma\)-\(X\)-\(M\)-\(\Gamma\) path evaluate \(U/t=6,10,15,40,80\);
use \(U=0\) for the free continuum. Check convergence from \(96^2\)
to \(192^2\) in pole energy and residue to \(10^{-8}\), with
residual below \(10^{-9}t\). Independently construct the real-space
fermionic Hamiltonian on a \(4\times3\) torus and compare selected
total-momentum blocks to the relative-coordinate solver: energies
and pole residues within \(10^{-10}\) and contact spectral weight
sum within \(10^{-12}\). On \(K_y=\pi\) check the one-dimensional
pole formula. For \(U/t=40,80\), test
\(E_{\rm b}=U+8t^2/U+(4t^2/U)(\cos K_x+\cos K_y)+O(t^4/U^3)\):
the pair bandwidth error must be below 2% and fall at \(80t\).

### Field

Use a field along the diagonal with equal per-axis potential
drop \(F=eE_xa=eE_ya\). Set \(F/t=0.60,0.90\) at \(U/t=16\),
so \(\omega_B=F/\hbar\) and the pair target is \(2F/\hbar\)
in either axial current; \(F\) denotes the **component**, not
\(e|\mathbf E|a\). Propagate with the velocity-gauge Peierls
convention \(\mathbf A(\tau)=-F\tau(1,1)\), preserving canonical
total momentum; the kinematic pair momentum is
\(\mathbf K+2\mathbf A\). Independently compare against the
scalar-potential gauge on a small open lattice, including
position and the signed current/displacement relation.

Prepare a narrow-in-momentum center-of-mass packet of normalized
repulsive band states with \(\mathbf K=(k,k)\),
\(k=\pi/6,\pi/3,\pi/2\), and weights \(0.2,0.6,0.2\);
canonical-momentum off-diagonal phases do not enter the spatially
averaged current or relative observables. Compare the separated,
exchange-symmetric relative packet centered near
\(\pm(9,-9)\), orthogonalized to the bound band at \(\tau=0\),
under the **same** interaction, and exactly that initial packet
at \(U=0\). Use real-space envelope width \(2.5a\) for the
separated Gaussian lobes. Resolve eight single-electron periods
on \(48^2\) relative sites, 192 outputs per period, using a
fourth-order composition of exact diagonal kinetic and
contact kicks with eight steps per output. Check \(72^2\)
relative sites and 16 steps per output at \(F=0.60\), without
treating the lattice-size check as finite-density scaling.
The open scalar/velocity gauge check must agree within
\(2\times10^{-10}\) in state norm and \(10^{-7}a\) in
integrated versus directly measured displacement.

Measure both the instantaneous repulsive-band survival (projection
onto the bound pole at the kinematic \(\mathbf K\)) and the
same-site probability; they are different quantities. Measure
mean separation and current, and obtain unwrapped displacement
by integrating the center-of-mass velocity. Use the open gauge
test to check that this velocity is the derivative of the
direct center-of-mass expectation. Require norm drift below
\(3\times10^{-10}\), maximal relative-box seam probability
below \(2\times10^{-5}\), and changes under the joint size/step
check below \(5\times10^{-3}\) in survival, separation (in \(a\))
and displacement (in \(a\)). Require peak frequency within
0.01 in units of \(\omega_B\) for \(2\omega_B\) (bound) and
\(\omega_B\) (both controls). At the predicted harmonic require
bound \(A_2/A_1>5\), controls \(A_2/A_1<0.05\); require surviving
bound-band weight above 0.97 for the prepared pair and below
0.02 for the initially separated interacting packet. These
checks are specific to the clean square benchmark. Defer
triangular and molecular hopping to separately controlled work.

## Bound-band results

The interaction in each total-momentum block is the rank-one
operator \(U|\mathbf r=0\rangle\langle\mathbf r=0|\).
Above the continuum, the normalized eigenvector has momentum amplitudes
proportional to \((E-\epsilon_{\mathbf K}(\mathbf q))^{-1}\).
For the sampled cases the secular equation has one pole above the
continuum at each \(\mathbf K\). The pole minimum is at \(M=(\pi,\pi)\),
where both relative hoppings vanish and the pure on-site state
has energy \(U\). This follows directly from Souza–Claro's
Eq. (4) with \(\mathbf K=2\mathbf k\), rather than from the value
\(\mathbf k=0\) stated in the prose following that equation.

| \(U/t\) | \(E_{\rm b}(\Gamma)/t\) | \(E_{\rm b}(M)/t\) | Pair bandwidth / \(t\) | Smallest sampled gap at fixed \(\mathbf K\) / \(t\) | \(Z(\Gamma)\) |
|---:|---:|---:|---:|---:|---:|
| 6 | 8.824153 | 6 | 2.824153 | 0.824153 | 0.520006 |
| 10 | 11.653233 | 10 | 1.653233 | 3.653233 | 0.826250 |
| 15 | 16.084244 | 15 | 1.084244 | 8.084244 | 0.925562 |
| 40 | 40.400990 | 40 | 0.400990 | 32.400990 | 0.989926 |
| 80 | 80.200125 | 80 | 0.200125 | 72.200125 | 0.997495 |

At \(U=6t\) the pole is isolated from scattering at the **same**
momentum, even though the bottom of the pair band lies inside
the **global** free scattering envelope \([-8t,8t]\). At
\(U=10t,15t\) the whole band lies above that envelope. These
comparisons are for the translation-invariant, clean system.

The leading strong-coupling pair hopping is \(+2t^2/U\) in the
chosen hopping convention, giving bandwidth \(16t^2/U\). Its
relative bandwidth error drops from **0.2475%** at \(U=40t\)
to **0.06234%** at \(80t\). At \(K_y=\pi\) the one-dimensional
pole formula is \(\sqrt{U^2+16t^2\cos^2(K_x/2)}\); it agrees
within \(1.1\times10^{-13}t\). The \(4\times3\) real-space
bitstring construction agrees in energies to \(4.0\times10^{-14}t\)
and in contact weight to \(1.8\times10^{-15}\). Momentum-grid
refinement changes the pole by at most \(1.8\times10^{-13}t\)
and contact weight by \(1.5\times10^{-14}\); the largest
pole residual is \(2.5\times10^{-13}t\).

[Figure: square-lattice continuum, bound bands and contact weights](two_particle/figures/square_bound_band.png)

## How the field observables are defined

In the velocity gauge the relative kinetic energy is diagonal in
\(\mathbf q\); the contact operator is rank one. The code integrates
the time-dependent kinetic phase exactly between contact kicks.
Both components of the center-of-mass velocity are
\(\frac12\langle\partial H/\partial A_d\rangle\) in the chosen
units. The axial charge current is minus twice that velocity
for electrons of charge \(-e\). In the torus calculation the
displacement is unwrapped from the velocity, not extracted
from a position operator discontinuous at the seam. A
separate \(4\times3\) open calculation agrees between the
scalar and Peierls gauges in state norm to \(9.9\times10^{-13}\);
integrated velocity agrees with the directly measured
center-of-mass displacement to \(1.3\times10^{-10}a\).

For each canonical \(\mathbf K\) sector the instantaneous pair
survival is evaluated using the eigenvector at the actual
kinematic \(\mathbf K+2\mathbf A(\tau)\). The integrated
probability of finding the two electrons on one site is
separately measured. For the \(U=0\) control there is no
repulsive bound pole and no survival probability is assigned.

## Field results and the relative-box limit

The table uses the seam-safe simulations at each field. The
ordinary frequencies corresponding to the reported angular
ratios are \(f_B=eE_xa/h\) and \(2f_B\). Excursion is the axial
peak-to-peak displacement over the eight primary periods.

| \(F/t\) per axis | Relative box | Initial packet | Current peak \(\omega/\omega_B\) | Instantaneous bound weight | Axial COM excursion / \(a\) |
|---:|---:|---|---:|---:|---:|
| 0.60 | \(72^2\) | Bound, \(U=16t\) | 1.999999 | min. 0.999829 | 0.401 |
| 0.60 | \(72^2\) | Separated, \(U=16t\) | 1.000012 | max. \(7.45\times10^{-9}\) | 6.318 |
| 0.60 | \(72^2\) | Separated, \(U=0\) | 1.000012 | not defined | 6.318 |
| 0.90 | \(48^2\) | Bound, \(U=16t\) | 1.999999 | min. 0.999584 | 0.268 |
| 0.90 | \(48^2\) | Separated, \(U=16t\) | 1.000012 | max. \(3.80\times10^{-10}\) | 4.212 |
| 0.90 | \(48^2\) | Separated, \(U=0\) | 1.000012 | not defined | 4.212 |

For the prepared pair, the mean separation never exceeds
\(0.069a\); the separated controls remain more than \(12.85a\)
apart in mean distance. The pair's minimum contact probability
is about 0.935, smaller than its near-unit instantaneous
bound-band weight: the state can remain bound without being
exactly on-site. The pair current's \(2\omega_B\)-to-\(\omega_B\)
amplitude ratio exceeds \(5.0\times10^3\) at both fields;
the largest such ratio among the qualified separated controls is
\(1.74\times10^{-6}\). The spectrum figure normalizes each curve
separately so that frequency, not peak height, is compared.

The strict all-run flag is **false**: both separated packets in the
lower-field \(48^2\) box put \(8.68\times10^{-5}\) of their
probability near a relative-coordinate seam, above the
\(2\times10^{-5}\) cutoff. All other registered field gates
pass. The predeclared lower-field \(72^2\) run reduces the
seam weight of those controls to \(2.04\times10^{-14}\) and
passes without a tolerance change. The simultaneous box/step
refinement changes sampled mean separations by at most
\(2.56\times10^{-6}a\), COM displacements by at most
\(2.56\times10^{-7}a\), and bound weight by at most
\(1.07\times10^{-8}\). The largest norm drift over all runs
was \(3.14\times10^{-12}\). Use the larger box for the
lower-field comparison; do not cite the coarse controls as
having passed the seam check.

[Figure: center-of-mass motion, bound survival and separation](two_particle/figures/square_pair_motion.png)  
[Figure: current spectra at both fields](two_particle/figures/square_current_spectra.png)

## Decision and reproduction

Frequency doubling **together with** near-unit bound-band survival,
small separation, and a doubled center-of-mass oscillation supports
charge-\(2e\) motion in this two-electron benchmark. Frequency alone
does not. In a future triangular test, a single electron hopping
along a \((1,1)\) bond in the same diagonal field itself acquires
a \(2F\) phase rate. That makes a same-geometry free control and
bound projection essential before attributing a spectral peak to
a composite. No triangular or molecular simulation was run here.
These results are not evidence of a condensate, magnetic
frustration at finite density, or superconductivity in κ-Cl.

Run `python3 -B -m two_particle.run_square_benchmark` from the
repository root with a fresh `data/two_particle_bloch/` directory.
The [compact results](two_particle/square_benchmark.json) preserve
all gate results including the coarse-box failure. The original
traces and band arrays are kept locally with `SHA256SUMS`.

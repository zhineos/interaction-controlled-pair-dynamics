# Supplementary methods and numerical validation

Supplement to [Interaction-Controlled Directional Motion of
Repulsively Bound Electron Pairs on Signed Molecular Networks](draft.md).
The source and sealed data locations are indexed in
[Reproducibility](REPRODUCIBILITY.md). All numerical values here
refer to the archived registrations, not new propagation.

## S1. Model, gauge, and what is held fixed

The input is the ordered 100 K measured structure's 10-bohr
Mori transfer blocks in `ambient_cooling/mori_comparison.json`
(SHA-256 `5bd62428549dc2c19a173be23060717799922c83e93c4baa0d36bee245896484`).
Use the folded \(ac\) lattice, donor ordering, positions, zero
site diagonals and reciprocal blocks as archived. Define \(W\)
as the span of all four one-electron bands on the \(512^2\)
mesh, with a \(256^2\) check. The raw flip changes the four
directed entries of the \(b_2\) orbit (two unoriented entries
and their transposes). The matched arm uses the same raw signs
and a single positive scale on **every** block. This is not
an adjustment to any one overlap or a fit to the driven data.

In the convention \(h(p)=\sum_R h_R e^{ip\cdot R}\), \(p\) is
in radians. The one-leg scalar characteristic is
\(h_S(p,s)=h(p-\pi s d)+FD_1\) with
\((D_1)_{ii}=d\cdot\tau_i\). Set \(G_1(s)=\exp(i\pi sD_1)\).
Then \(h_P=G_1 h_S G_1^\dagger-FD_1\); its hopping phase
contains \(d\cdot(R+\tau_j-\tau_i)\). In the two-leg problem,
the phases multiply and the contact projector commutes with
this gauge change. The \(-FD_1\) term follows from
\(ds/dt=F/(\pi\hbar)\) and must not be omitted. Only an
explicit gauge transformation, including the known constant
phase from the numerical energy shift where used, is applied
to the states.

The uniform bulk longitudinal current operator is the average
of the two one-body currents. In scaled \(s\)-integration units
the one-leg derivative contains \(i\,d\cdot(R+\tau_j-\tau_i)\)
times the hopping, and the two-leg prefactor is
\(\pi/(2\|d/\ell\|)\). The mechanical energy used for the
work identity excludes the scalar potential. At \(U=0\) it
also excludes the interaction. The quench reference subtracts
the post-switch expectation of the kinetic Hamiltonian, not
the pre-switch interacting expectation.

## S2. Exact spectral checks and retained failures

The contact resolvent is evaluated in the four-dimensional
diagonal-contact block for each center-of-mass momentum. Above
the free spectrum, the pole criterion is an eigenvalue
\(1/U\) of \(P(E-T)^{-1}P\) there. Reconstructed states are
subject to residual, exchange and orthogonality checks; the
upper free edge and relative quadrature remainder are kept
separately. Mesh envelopes and Lipschitz padding yield the
reported lower gap bounds, not measurements of a closing
gap or a lifetime. The registered \(48^2\) momentum mesh
measures widths, with \(24^2\) comparison and relative
quadrature checks on the fixed validation set. The reported
path includes crossings within the bound group; the plot
does not track a single rank through a full-cycle crossing.

The [spectral audit](../MOLECULAR_PAIR_DISPERSION_AUDIT.md)
retains the four low-\(U\) relative-grid flags and their sole
registered refinement. At nominal \(U/W=1\), only ranks 3–4
qualify globally. At \(U/W=16\) the centered raw-minus-nominal
cubic contrast misses the all-rank 10% gate (10.66%, largest
error on rank four at \(S\)). A lower error on rank one
does not rescue that gate. No \(U/W=32\), higher-order fit,
or replacement of the exact poles was used.

The [original static preflight](../MOLECULAR_PAIR_FIELD_PREFLIGHT.md)
also archives the initial incorrect cycle-to-radian integral
(missing \(2\pi\)). Its corrected readout reused the spectra,
operators and link arrays without changing them. The finite
packet preflight used 129 points along each of nine offset
centerlines per arm and direction, checked selected relative
grids, and guarded the smallest internal gap against momentum
sampling error. The weakest guarded gap was 15.139 meV; the
high-field coupling indicator was at most 0.03358 against
0.05. The full-cycle internal lowest gap closes at the
midpoint for all three directions. No single-band full-cycle
forecast or propagation is claimed.

## S3. Benchmarks and the original nominal no-go

- **Square.** Two qualified axial readouts retain the bound
  harmonic and separate the unbound controls. Both separated
  low-field controls failed the initial \(48^2\) relative
  seam check: \(8.68\times10^{-5}\) vs \(2\times10^{-5}\).
  The registered \(72^2\) follow-up passes without loosening
  that threshold. The strict original all-run flag remains
  false. [Square audit](../TWO_PARTICLE_BLOCH_BENCHMARK.md)
- **Triangle.** All original lower-field interacting separated
  calculations on \(48\times288\) fail the seam gate.
  At the two signed endpoints, \(72\times360\) clears the
  seam but fails the separation-change requirement. The
  bounded \(96\times480\) follow-up qualifies those endpoints
  only; the intermediate lower-field controls remain
  unqualified. Diagonal single and separated electron motion
  can show \(2\omega_B\) without binding. [Triangular audit](../TRIANGULAR_PAIR_DYNAMICS_AUDIT.md)
- **Original molecular short arc.** All six nominal forecast
  trace errors were within 0.51%, yet all relative seam gates,
  both propagated gauge comparisons, and three contrast
  budgets failed. Neither reversal was attempted in that
  batch. Its latent late-binding error in the deferred free
  controls never entered a propagated result; the separate
  corrected implementation was statically checked. No free
  control was used to replace the quench. [Original audit](../MOLECULAR_PAIR_SHORT_ARC_AUDIT.md)
- **One-case time-propagation diagnosis.** For nominal \(a\)
  at 0.20 meV the independent two-electron \(8^2\) DOP853
  solve maps the two gauges to a state-norm difference of
  \(3.72\times10^{-12}\); the fixed-\(16^2\) CF4 gauge
  error falls from \(6.95\times10^{-3}\) at 256 steps to
  \(1.69\times10^{-8}\) at 4096 steps. No fitted phase is
  used. Time refinement also removes the above-gate \(16^2\)
  seam weight before increasing the box. The total radial
  histogram gate passes at \(32^2\to64^2\). The outside-group
  weight of order \(7\times10^{-11}\) is reproducible there,
  but the histogram changes by 51.1% of its peak weight
  against a 10% shape criterion. It is not a qualified
  outgoing scattering tail. [Diagnosis audit](../MOLECULAR_PAIR_PROPAGATION_QUALIFICATION_AUDIT.md)

## S4. How the interacting trajectories were qualified

The scalar and Peierls propagations are independent calls,
not one trajectory transformed into a second. Both use the
same CF4 method: two Gaussian times \(1/2\pm\sqrt3/6\) within
the step and two ordered exponentials of linear combinations
with coefficients \((3\pm2\sqrt3)/12\). The Chebyshev
recurrence uses a conservative operator radius and a
tail truncation at \(3\times10^{-16}\). A compiled
exchange-reduced representation is cross-checked against
full-space operations and replayed against the previous
Python CF4. It removes exact redundant singlet momenta,
not bands. Gauge-norm and population comparisons use all 257
scoring times. Current integration uses the microstep grid.

At 0.20 meV compare 2048 and 4096 steps, and at 0.10 meV
4096 and 8192, at fixed \(32^2\) and in both gauges.
Compare \(64^2\) Peierls at reference time resolution with
\(32^2\); compare two-/three-node packet quadrature at
\(32^2\). A single predefined time rescue existed per arm
in the interacting registrations; none was needed in the
successful batches. Survival refers to the actual instantaneous
spectral projectors at \(K(s)\), not the contact probability.
Required at scored times: initial lowest-band population
\(\ge0.9999\), lowest-band survival \(\ge0.99\), group survival
\(\ge0.999\), norm error \(<10^{-9}\), RMS separation \(\le2\)
Å and RMS rise \(\le0.5\) Å, seam \(<10^{-7}\), forecast-trace
error \(<1\%\) of the forecast excursion, and gauge differences
\(<10^{-5}\) in state norm and \(<10^{-6}\) in populations.

| Worst accepted metric over six cases per arm | Nominal | Raw | Matched |
|---|---:|---:|---:|
| Forecast trace error (%) | 0.001330 | 0.001687 | 0.000635 |
| Gauge state norm | \(1.87\times10^{-8}\) | \(1.84\times10^{-8}\) | \(2.43\times10^{-8}\) |
| Gauge population discrepancy | \(5.57\times10^{-12}\) | \(5.56\times10^{-12}\) | \(2.42\times10^{-12}\) |
| Seam probability | \(3.83\times10^{-11}\) | \(4.59\times10^{-11}\) | \(9.55\times10^{-11}\) |
| Norm error | \(4.83\times10^{-12}\) | \(4.84\times10^{-12}\) | \(2.78\times10^{-12}\) |
| Minimum lowest-band survival | 0.9999993724 | 0.9999993865 | 0.9999997527 |
| Minimum full-group survival | 0.99999999963 | 0.99999999966 | 0.99999999926 |
| Maximum RMS separation (Å) | 0.438 | 0.443 | 0.604 |
| Maximum RMS rise (Å) | 0.1073 | 0.0851 | 0.1106 |
| Tightest allowance margin (limit / estimate) | 10,259 | 10,504 | 7,524 |

The per-arm allowance is the sum of time, box, packet,
gauge, displacement–energy, current quadrature and static
forecast terms. Its limit is \(0.05D_F\), where \(D_F\)
is the absolute frozen raw-minus-nominal scaled excursion
contrast in the direction. The raw comparison also requires
correct sign, relative contrast error \(<20\%\), and summed
arm allowances \(<0.10D_F\). All six raw comparisons pass.
The matched numerical allowance also uses \(D_F\) from raw,
not the larger matched contrast. The matched arm is scored
against its own forecast under the original matched-arm
gate; no raw 20% gate was assigned to the matched contrast.
The [nominal](../MOLECULAR_PAIR_NOMINAL_QUALIFICATION_AUDIT.md),
[raw](../MOLECULAR_PAIR_RAW_REVERSAL_AUDIT.md), and
[matched](../MOLECULAR_PAIR_MATCHED_REVERSAL_AUDIT.md) audits
preserve each value.

## S5. Quench verification, sensitivity, and signs

The two reduced orbital densities are formed directly from
each initial \(Z_q\) and checked for Hermiticity, trace,
positivity and exchange, independently of using exchange
in the production kernel. One-electron propagation is in
scalar gauge with one leg's physical acceleration and field
offset. Density factors evolve by left multiplication, and
the two-one-leg contributions are contracted with the physical
bond current. In the pilot, both reduced blocks are compared
after gauge mapping with densities reconstructed from the
unprojected direct two-electron state at all scored times.

| Pilot, nominal diagonal at 0.20 meV | Largest discrepancy | Gate |
|---|---:|---:|
| Mapped density Frobenius norm | \(1.49\times10^{-12}\) | \(10^{-8}\) |
| Scaled physical current (eV Å) | \(3.23\times10^{-12}\) | \(10^{-8}\) |
| Scaled integrated displacement (eV Å) | \(8.89\times10^{-16}\) | \(10^{-9}\) |
| Independent one-leg DOP853 state norm | \(2.01\times10^{-9}\) | \(10^{-7}\) |
| Combined trace allowance (eV Å) | \(1.99\times10^{-6}\) | \(7.79\times10^{-5}\) |

The instantaneous contact-energy jump in the pilot is
2.35537230 eV; both energy integrals start instead at the
post-quench 0.01153654-eV kinetic expectation. The maximum
verified finite-time scaled current is 0.0122323 eV Å. The
independent full-space agreement is a **one-case** benchmark,
not a repeat of all production trajectories by another method.

In production there are 54 static checks that include each
two-node \(64^2\) state and both \(32^2\) quadratures at each
arm, direction and field. They also check the pre/post
kinetic-plus-contact energy relation. All pass within
\(1.38\times10^{-14}\) in their scored units versus \(10^{-11}\).
For each case, the independent one-leg DOP853 spot test
uses the four primary fibers and fixed \(64^2\) relative-index
nodes \((0,0),(16,8),(48,56)\), with \(2\times10^{-12}\)
relative and \(2\times10^{-13}\) absolute integration tolerances.
The maximum mapped state error is \(2.01\times10^{-9}\).
Trace drift \(5.56\times10^{-12}\), compiled-versus-density
current difference \(1.61\times10^{-16}\) eV Å and starting
kinetic reference mismatch \(2.26\times10^{-17}\) eV are
below their respective \(10^{-9}\), \(10^{-10}\) eV Å and
\(10^{-11}\) eV gates. The pilot satisfies these production
checks and is reused without rerunning its trace.

The maximum arm allowance is \(5.15\times10^{-6}\) eV Å,
from raw \(a\) at 0.10 meV, 3.24 times below its limit.
The \(32^2\)-to-\(64^2\) momentum-grid contribution in that
case is \(5.12\times10^{-6}\) eV Å. All measured time,
momentum, packet, energy and current-integration terms are
archived separately. For cases other than the pilot the
\(10^{-9}\) eV Å implementation component is a **reserve**,
not a certified error bound extrapolated from the pilot.
There is no localization or survival gate at \(U=0\).

If two traces differ by at most a uniform allowance \(b\),
their maxima and minima shift by at most \(b\) apiece, hence
their peak-to-peak excursions differ by at most \(2b\).
We use that algebra to propagate estimated sensitivities
for two terms in a contrast and four terms in the interaction
diagnostic. The individual estimates are not rigorous bounds.
The weakest quenched contrast and weakest interaction
diagnostic still exceed their respective numerical allowances
by factors of about 19.6 and 82.6. The complete 12-row table,
including both columns of allowances, is in the
[production audit](../MOLECULAR_PAIR_INTERACTION_QUENCH_PRODUCTION_AUDIT.md#excursion-contrasts-at-both-fields)
and `figure_data.npz`. A sign resolution gate would report
“unresolved” rather than equality if a contrast did not
clear its allowance. The experiment did not require any
particular sign to accept a trajectory.

## S6. Provenance of the independent checks

The independent solver calculations were the selected
two-electron DOP853 diagnosis, the pilot direct-versus-reduced
comparison, and the one-electron DOP853 spot tests. Production
gauge calculations are separate propagations with a shared
CF4 numerical method. The subsequent manuscript audit
recomputed reported quantities from saved arrays and checked
hashes; it did not independently repeat all physical runs.

For nominal and raw the low-field diagonal case resumed from
a preserved \(32^2\) checkpoint following wall-time interruption.
The raw restart additionally rechecked the checkpoint before
reuse; the pre-reuse digest still matches the sealed copy.
Matched and quench production use per-stage checksums.
Quench production's first launch stopped on a Python
list-versus-array type error before scoring a case; the
startup traceback, empty case ledger, DOP853 stage and
coarse stage were archived. A small read-back wrapper
normalized fresh returns to the checksum-verified stored
array schema; it did not change the locked driver, scorer,
solver, data, or gates. The linked manifests preserve
these distinctions and all original failed tests.

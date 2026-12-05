# Molecular short arc: numerical propagation qualification

**The bounded qualification passes for nominal \(a\) at 0.20 meV.**
The old gauge disagreement was due to insufficient time resolution:
an independent full-space solver agrees across gauges and refining
CF4 removes the discrepancy without changing either Hamiltonian.
The numerical displacement and relative-box gates pass for this
one case. The shape of the tiny component outside the bound group
does **not** qualify. No other nominal case or reversal was rerun.

## Scope

This is the single-case investigation in the
[numerical protocol](MOLECULAR_PAIR_PROPAGATION_QUALIFICATION_PROTOCOL.md):
nominal \(a\)-axis, 0.20 meV, the original \(U\), packet, abrupt
switch-on, forecast and scoring grid. The
[first nominal run](MOLECULAR_PAIR_SHORT_ARC_AUDIT.md) and
its failed qualification have not been changed.

The differential test uses the entire Hamiltonian, including the
\(-FD\) term in \(H_{\rm P}=GH_{\rm S}G^\dagger-FD\).
The DOP853 reference builds the two Fourier legs separately from
the signed displacements and augments the ODE with the current
integral. Compared wavefunctions use the same gauge and known
constant energy shift, not a fitted phase. The CF4 study then
compares the old fixed-grid current integral with microstep
current integration on the *same* states. This separates
current quadrature from the propagation comparison.

## A. Gauge equation and independent benchmark — pass

On arbitrary complex vectors at five times, the largest operator
residual is \(1.09\times10^{-16}\) eV and the differentiated
finite-difference residual is \(2.48\times10^{-14}\) eV. The
literal and original Hamiltonian actions agree to
\(8.5\times10^{-17}\) eV.

On \(8^2\), the tighter DOP853 result changes by only
\(5.67\times10^{-8}\) in aggregate state norm and
\(9.56\times10^{-13}\) eV Å in integrated displacement under
the registered tolerance refinement. Independently propagating
its two gauges gives a phase-mapped state discrepancy of
\(3.72\times10^{-12}\) and a population discrepancy of
\(1.89\times10^{-14}\). Its augmented current closes against
the mechanical-energy identity within \(2.63\times10^{-13}\)
eV Å in both gauges.
On the same box, 256-step CF4 has a gauge discrepancy of
\(3.63\times10^{-3}\). Its temporal and scalar states differ
from DOP853 by \(1.58\times10^{-3}\) and \(3.84\times10^{-3}\),
respectively. Fitting an overall phase barely changes those
errors. This identifies a time-propagation error at the old
resolution for this case, not a failure of the gauge equation
or merely an under-resolved readout of the current. On the
same DOP853 states, integrating only the 257 scored currents
instead of using the augmented integral changes displacement by
\(4.32\times10^{-8}\) eV Å, versus a CF4-to-reference discrepancy
of \(2.93\times10^{-5}\) eV Å in the temporal run.
Direct subtraction of the four-band projector in the nine
saved DOP853 snapshots gives non-bound weights
\(3.59\text{–}5.92\times10^{-11}\) after switch-on. That is a
small-box observation, not by itself an outgoing-tail result.

## B. Fixed-box time refinement — pass

On \(16^2\), the 256-step rerun reproduces the original
\(6.95\times10^{-3}\) gauge state error. Keeping the scoring grid
fixed does not force the current integration to use only those
points; both integrals are retained at every refinement.

| CF4 steps on \(16^2\) | Time step (fs) | Gauge state-norm error | Worst fine current/energy discrepancy (eV Å) |
|---:|---:|---:|---:|
| 256 | 5.048 | \(6.95\times10^{-3}\) | \(1.69\times10^{-4}\) |
| 512 | 2.524 | \(3.50\times10^{-3}\) | \(4.93\times10^{-5}\) |
| 1024 | 1.262 | \(9.34\times10^{-4}\) | \(3.41\times10^{-6}\) |
| 2048 | 0.631 | \(3.24\times10^{-7}\) | \(5.38\times10^{-10}\) |
| 4096 | 0.316 | \(1.69\times10^{-8}\) | \(2.20\times10^{-11}\) |

The last two levels pass the original \(10^{-5}\) state and
\(10^{-6}\) population gauge gates. The 4096-step population
discrepancy is \(3.89\times10^{-13}\). On that same trajectory,
using all microstep currents instead of the original 257 currents
changes displacement by \(3.44\times10^{-8}\) eV Å at most. This
is a real readout error but is far too small to explain the old
gauge and current/energy failures. Halving the microstep current
sampling density changes the fine integral by
\(9.19\times10^{-10}\) eV Å. The combined time budget is
\(1.72\times10^{-9}\) eV Å before adding relative-box error.

At fixed \(16^2\), the Peierls seam probability drops from
\(2.39\times10^{-7}\) at 256 steps to \(1.27\times10^{-11}\) at
4096. Enlarging the box was not needed to remove that case's
original, above-limit seam population.

## C. Relative boxes — transport pass, weak-tail shape unresolved

| Relative box at 4096 steps | Maximum seam probability | Peak explicit outside-group weight |
|---|---:|---:|
| \(16^2\) | \(1.27\times10^{-11}\) | \(6.94\times10^{-11}\) |
| \(32^2\) | \(7.39\times10^{-12}\) | \(6.94\times10^{-11}\) |
| \(64^2\) | \(4.68\times10^{-12}\) | \(6.93\times10^{-11}\) |

Both refined boxes pass the original survival, seam,
localization and trace gates. The \(32^2\to64^2\) displacement
change is \(1.42\times10^{-10}\) eV Å. The final combined budget
is \(1.86\times10^{-9}\) eV Å versus the fixed
\(1.67\times10^{-5}\) eV Å allowance. The largest \(64^2\) RMS
separation is 0.3431 Å and the maximum trace error is 0.00103%
of the original excursion forecast.

For the radial histograms, the \(16^2\to32^2\) total bin \(L^1\)
change is \(1.03\times10^{-7}\); the registered comparison
\(32^2\to64^2\) reduces it to \(4.50\times10^{-8}\), passing the
\(10^{-7}\) gate. The corresponding outside-group histogram
change is \(3.54\times10^{-11}\) in absolute probability, but
**51.1%** of its peak weight, failing the 10% shape diagnostic.
For comparison the same histogram changes by only
\(1.71\times10^{-12}\) under \(2048\to4096\) time refinement at
fixed \(16^2\). A tiny non-bound component persists in the
independent integration and on all three boxes, but the shape
has not converged well enough to identify an outgoing physical
tail. The archived radial traces include weights outside 10,
20, 40 and 60 Å. Separate endpoint maps reconstruct the full
relative-cell probabilities, including the outside-group
component, from saved states without propagation.

**Stop at this case.** This supports registering a separate
six-case nominal run with unchanged physics and thresholds,
not skipping directly to either reversal or a full cycle.
It does not test the sign-dependent transport forecast.

## Dormant free-control fix

The late-binding bug is real. The old `free_controls()` would
read the last `static` even when called on an earlier momentum.
That path was never reached in the original short-arc run, so
it cannot explain the nominal failure. The original runner
remains frozen. For future controls, the corrected
[`molecular_pair_free_controls.py`](two_particle/molecular_pair_free_controls.py)
binds each momentum in a fresh function scope and supplies the
replacement control routine. Deferred Hamiltonian and current
calls agree with independent Bloch constructions to
\(6.74\times10^{-17}\) eV, while the first and last momenta
differ by \(2.46\times10^{-4}\) eV in a matrix entry. Only the
static regression was run, not the free-control propagation.

## Reproduction

From the repository root with a fresh
`data/molecular_pair_dynamics/short_arc/propagation_qualification/`:

```sh
python3 -B -m two_particle.run_molecular_pair_propagation_qualification
python3 -B -m two_particle.molecular_pair_free_controls
python3 -B -m two_particle.reconstruct_molecular_pair_tail
```

The first command writes data only for the authorized diagnostic.
It recomputes no forecast and reads the frozen short-arc manifests.
See the [checksums](two_particle/molecular_pair_propagation_qualification.sha256)
for the protocol, runners, report and local archive manifest.

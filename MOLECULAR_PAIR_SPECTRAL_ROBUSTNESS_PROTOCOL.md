# Registered finite-grid observable certificate — not yet executed

## Scope

Certify the **retained-\(U\), raw-minus-nominal sampled excursion
sign** for each common preparation on the *same* \(64^2\) relative
momentum grid at \(c,\ F=0.20\) meV. Fix the four native packet nodes,
weights, 257 sample times, physical gauge, source rule and frozen
Hamiltonians. Use one common source state per comparison, without
projection onto the receiving band. This is an observable-specific
certificate for the exact sampled finite model; it does not score
spatial localization, a continuous-time extremum or infinite volume.
The crossed \(32^2/64^2\) pilot and \(128^2\) follow-up retain their
original failed seam verdicts. No new \(256^2\) run, crossed solve or
interaction scan is registered.

Define exact inputs from the frozen hopping decimals and the registered
node and preparation rules. Enclose the nodes, donor offsets, force,
and phases used by the mathematical model; do not change the
Hamiltonian to fit the tolerances. Treat each normalized lowest
state of its source Hamiltonian as the preparation, and enclose
the exact preparation and projector overlap around the saved
representatives. A floating-point replay is not such an enclosure.

## Predeclared sufficient inputs

Obtain outward enclosures and explicit provenance for each item below:

| Input | Required bound |
| --- | ---: |
| Packet-weighted infidelity of the two exact source preparations | \(\bar\delta\le6.0\times10^{-5}\) |
| Native weight below the lowest pole, both arms, all scored times | \(\epsilon_{-,\mathrm{nat}}\le10^{-7}\) |
| Native weight in the other three upper poles, both arms, all scored times | \(\epsilon_{+,\mathrm{nat}}\le10^{-6}\) |
| Upper endpoint of the exact same-grid lowest-pole contrast interval | \(\Delta_{\rm pole}\le-2.08\ {\rm meV\,\mathring A}\) |
| Absolute row-sum bound on the first-quantized one-electron hopping | \(B\le0.672047\ {\rm eV}\) |

Enclose the free edge below \(U\) and verify that the rank-four
contact argument places the isolated group at or above \(U\). Verify
the sampled lowest-branch intervals are separated from the next
pair pole. Use \(L=U+4B,\ R=2B\) for the lower and upper widths;
no tight per-slice finite-grid edges are needed for this acceptance
test. The thresholds imply \( \epsilon_{-,\mathrm{cross}}<6.501
\times10^{-5}\) and \( \epsilon_{+,\mathrm{cross}}<7.650\times10^{-5}\)
by the weighted overlap estimate. With \(c=8.4161\) Å, the resulting
two-arm excursion error is below \(1.822\ {\rm meV\,\mathring A}\).
The declared pole target thus leaves a margin of at least
\(0.258\ {\rm meV\,\mathring A}\). This is a sufficient test only:
failure to reach a threshold is not evidence that the sign is positive.

## Evidence and stopping rules

1. Enclose the same-grid secular eigenvalues (e.g. outward-rounded
   Hermitian count/bracketing on both sides of each pole) and the
   lowest spectral projector, separately in each occupied fiber.
   Residual tests need proven spectral gaps and rank counts to turn
   small residuals into bounds on projector error. Use the enclosed
   source projectors for \(\bar\delta\). Apply extremum interval arithmetic
   to the exact-pole traces at 257 samples.
2. Bound native leakage with an analytical projector-evolution or
   adiabatic bound, or a validated evolution enclosure on the native
   states alone. For the latter, bound initial-state error and the
   time integral of a continuous approximate Schrödinger residual,
   plus explicit projector error:
   \[
      \|Q\psi\|\le
      \|\widetilde Q\widetilde\psi\|
      +\|\psi-\widetilde\psi\|
      +\|Q-\widetilde Q\|\,\|\widetilde\psi\|.
   \]
   Use the packet-weighted Hilbert norm. A converged trace, sampled
   residual, or mechanical-work closure does not bound state error.
   The archive has no complete native wavefunction history, so a
   residual route may require separately authorized native-only
   reconstruction. Do not infer per-fiber interior occupations
   from weighted traces.
3. Compute an outward upper contrast bound from the enclosed inputs.
   Both comparisons must give a strictly negative upper bound.
   Record any unavailable or failed input separately. No test is
   converted into a pass by adjusting a threshold after computation.
4. Stop after the finite-grid retained sign verdict. For a rigorous
   finite-grid crossover statement also enclose the quenched sign
   and connect to exact unitary parameter continuity. For a claim
   beyond this finite grid, register separate observable-level
   bounds for relative-volume and packet-quadrature errors, and
   the source-state approximation in the intended lattice model.
   None is supplied by this registration.

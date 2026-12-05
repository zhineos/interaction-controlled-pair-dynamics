# Quenched endpoint implementation and synthetic checks

This addendum leaves the frozen [mathematical protocol](../../MOLECULAR_PAIR_QUENCHED_ENDPOINT_PROTOCOL.md)
unchanged. No molecular quenched trajectory was run. The code here
has no physical-run entry point; execution still requires a verified
retained sign and a separately sealed resource/checkpoint registration.

## One propagator table for both legs and sources

For a fixed receiving arm and total momentum, the physical one-leg
matrices satisfy \(h_-(q,s)=h_+(-q,s)\). The dependence on \(q\)
is through \(e^{\pm i q\cdot R}\), not the time-dependent donor
factor. Thus uniqueness with identity launch gives
\(V_-(q,s)=V_+(-q,s)\) without requiring any two Hamiltonians
at different times to commute. Negation modulo 64 is a permutation
of the full relative grid, including its Nyquist fixed points.
This halves the number of distinct one-leg blocks compared with
propagating both lists independently. A receiving propagator table
also serves both source preparations.

In the plus-leg order define \(D(q)=R_+(q)+R_-(-q)\), with
the two marginals of the normalized representative from the parent
protocol. Form one mechanical operator
\(B(q)=A(q)^\dagger h_+(q)A(q)\) at each score and contract it
with both preparation-specific \(D(q)\) tables. Unequal relative
momentum populations are part of \(D(q)\); there is no \(1/4096\)
average. In each fiber the summed trace of each leg marginal is
one. The \(1/4\) weights are only for the four packet fibers.

## Correction to the propagation-error justification

The contracted numerical observable in the parent protocol is
correct, but in general it is **not** the full two-electron
mechanical expectation on \(A_+\otimes A_-\) applied to the same
representative. That latter expression has an extra numerical
Gram factor on the other leg. Exact unitarity cancels it for the
exact propagator, not for the dyadic candidate.

For a positive marginal \(\rho\), exact unitary \(V\) and
\(\|A-V\|\le e\), use
\[
V\rho V^\dagger-A\rho A^\dagger
=(V-A)\rho V^\dagger+A\rho(V-A)^\dagger.
\]
The trace-ideal inequalities, \(\|\rho\|_1=\operatorname{Tr}\rho\)
and \(\|A\|\le1+e\) give
\[
\|V\rho V^\dagger-A\rho A^\dagger\|_1
\le e(2+e)\operatorname{Tr}\rho .
\]
Trace duality bounds the energy error by this quantity times
\(\|h\|\). Summing the two normalized marginal contributions
in a fiber gives the sharper valid radius
\(B_\alpha[e_+(2+e_+)+e_-(2+e_-)]\), using the uniform leg
errors. Since \(e_T=e_++e_-+e_+e_-\ge e_\pm\), the original
registered radius \(2B_\alpha e_T(2+e_T)\) already dominates it.
The implementation **uses the original radius and the original
guards**; it does not require exact numerical unitarity.

The independent \(4B_\alpha d_{\beta,k}\) allowance still
covers the phase-aligned launch uncertainty using the exact unitary
tensor evolution on the two normalized states. The interval
mechanical contraction separately accounts for source normalization,
the Hamiltonian box, and rounding. Scoring before packet averaging
would give a different observable: average the four energies at
each score and only then take the range. The user's \(10^{-5}\) eV
uniform error example gives \(4(500c)10^{-5}=0.168322\) meV Å
for the contrast; it is a feasibility scale, not a relaxation of
the frozen \(6\times10^{-6}\) eV full-width guard.

## What is implemented and what remains

- `two_particle/molecular_pair_quenched_endpoint.py` implements
  grid inversion, full complex aligned marginals, direct launch
  contraction, the physical hopping polynomial and uniform
  derivative tail, and continuous degree-16 propagator-defect and
  jump replay using outward arithmetic.
- `two_particle/verify_molecular_pair_quenched_endpoint.py` reduces
  verified contraction and launch records in exact rational
  arithmetic, reapplies the one-leg and energy-width guards, and
  checks the two strict positive contrast lower endpoints.
- Seven synthetic tests cover nonunitary trial matrices and the
  trace-norm inequality, entangled states with uneven grid weights,
  a perturbed initial state, known analytic commuting evolution
  through an energy-range contrast, time-dependent noncommuting
  donor phases, interior defect, and invalid-input rejection.
  The first tensor-versus-marginal check exposed the nonunitary
  Gram-factor distinction above; the corrected test explicitly
  requires the two approximate contractions to differ in that case.
- `PairMotionEndpointDynamics.lean` checks the entrywise free
  evolution product rule, both exact marginal identities, the
  trace-norm estimate under standard norm/ideal hypotheses, and the
  fixed-preparation Duhamel bound and score continuity inputs.
  The Lean theorem does not formalize the trace-ideal inequalities,
  the interval implementation, or the physical Hamiltonian.

The future executable still needs to bind the retained verdict,
authenticate the preparation archives and launch bounds, assemble
the full frozen grid, verify the committed step/checkpoint chain,
and replay the scores. The kernels alone are not a sealed run.
Archive design should distinguish score/checkpoint endpoints from
all intermediate 4×4 candidate polynomial arrays: storing all
coefficients naively would be large. Benchmark transport and
choose a fixed validated replay/storage policy at execution
registration, not after the first physical result.

```sh
python3 -B -m unittest two_particle.test_molecular_pair_quenched_endpoint
```

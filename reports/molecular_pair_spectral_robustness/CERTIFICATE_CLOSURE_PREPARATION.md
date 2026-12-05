# Endpoint-certificate closure preparation

Nothing here changes the frozen retained-\(U\) runner or serves as
its verdict. No live production checkpoint was needed to prepare
these checks. No \(U=0\) run has been started.

## Read-only retained reduction

`two_particle/verify_molecular_pair_retained_sign.py` has two modes.
`--static-only` reads only sealed static material and recomputes
the row-sum bound, gap, weighted launch infidelity reduction,
pole brackets and excursion ranges, and rational sign-transfer
constants. It does not recompute the contour inertias or the
outside-group operator enclosures. The conditional upper contrast
endpoint using the registered \(1.822\) meV Å allowance is
approximately \(-0.2769713\) meV Å. This is **not** a sign verdict
before the occupation gate passes.

After a completed batch publishes `packet.json`, the verifier
requires the frozen runner's read-only semantic replay of the
interval generator, scoring projectors, and continuous defects.
It then independently checks the checksums and time grids,
recomputes endpoint jumps and normalized trial-complement scores
from the dyadic vectors using exact rationals, verifies launch and
accumulated allowances (without trusting the packet summary), and
reconstructs all 514 packet bounds. Each bound uses four squared
fiber amplitude bounds and the exact weight \(1/4\).

Only a pass in both arms enables the group-error transfer and
sign arithmetic for **both** fixed common preparations. A complete
packet gate failure stays inconclusive, and a failed or missing
batch cannot produce a sign verdict. The standalone reduction
does not independently solve the contour actions or repeat the
interval runtime's polynomial-defect arithmetic; the earlier
enclosures and frozen semantic replay supply those inputs.

From the project root, before completion use only:

```sh
python3 -B -m unittest two_particle.test_molecular_pair_retained_sign
python3 -B -m two_particle.verify_molecular_pair_retained_sign --static-only
```

After a complete batch, use a fresh path for the reduction:

```sh
python3 -B -m two_particle.verify_molecular_pair_retained_sign --out <new-retained-sign.json>
```

If the run stops early, preserve the immutable prefix, budgets,
logs, terminal or interruption records and manifests. Audit that
prefix for diagnosis separately; do not fill absent scores with
heuristics or invoke the final reducer as a sign test.

## Lean composition and quenched endpoint

`PairMotionCertificateComposition.lean` composes the local error
inequalities, proves exact checkpoint-prefix/suffix accumulation,
transfers the sufficient reduced probability to the native cap,
and uses the conditional retained sign theorem. It also proves
continuity of the sampled excursion given continuous scores and
the open-interval crossover implication given the exact endpoint
signs. It does not prove the numerical interval instances, the
filesystem semantics, or continuity of the physical model from
first principles. All six new lemmas check without `sorryAx`.

The separately checksummed
[quenched-endpoint protocol](../../MOLECULAR_PAIR_QUENCHED_ENDPOINT_PROTOCOL.md)
freezes the finite-grid comparison and validated one-leg method.
It is not an execution registration. After an independently
verified negative retained sign for both sources, the quenched
executable, input data and resource caps still need to be sealed
before launching. No intermediate-\(U\) propagation is needed to
prove crossover existence once the two endpoint signs pass.

## Inventory for a future consolidated local bundle

Include the frozen model and packet specification, production and
endpoint protocols, manifest chain, sealed static and pilot
enclosures, completed or terminal production records, compact
reduced-state polynomial checkpoints and exact packet tables,
independent reducers and test fixtures, and pinned Lean/Mathlib
sources. Label direct interval results, exact re-reductions,
mathematical/Lean implications and floating-point corroboration
separately. Record source archive hashes and required local paths
for large parent inputs; explicitly mark any omitted transitive
dependency so the bundle is not mistaken for a standalone replay.
Do not include private full native-space wavefunctions, the private
notebook or `FOLLOW_UP.md`, and do not distribute anything.

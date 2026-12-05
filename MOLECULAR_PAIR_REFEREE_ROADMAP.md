# Referee revision and follow-up gates

## Current paper

Keep the sealed three-arm interaction/quench comparison as the primary
result. Resolve excursion **ordering**, not direction of motion.
The revised LaTeX is the maintained submission draft; the previously
hashed Markdown and four original figures are unchanged.

- The exact Schur operator and its asymptotic truncation, off-mesh gap
  estimate and floating-point status, reciprocal metric, 257-point
  score, and separation of group and branch isolation are explicit.
- The supplement adds the quenched traces, absolute excursions,
  full signed transfer file, triangular loops, and directional
  curvature stencils. Treat cubic curvature signs as a local spectral
  result, not an explanation for the full driven reversal. Keep the
  all-rank cubic failure and every earlier failed gate visible.
- For Bąk (2007), the publisher abstract establishes comparisons of
  opposite-sign triangular-pair dispersions and mobilities in an
  extended Hubbard model. Publisher full text was not accessible.
  Do not infer the precise mobility definition or claim a detailed
  nonoverlap without the text. The triangular case in this manuscript
  serves as a benchmark, not a claim of priority.
- The separate common-preparation \(c\), 0.20 meV pilot **did not qualify**:
  both quenched contrasts passed, but both retained-interaction crossed
  arms failed the seam gate. Report the numerical signs as provisional
  for the retained arms; do not generalize the pilot to the other
  directions, field, or models.
- Lean foundations are checked in the existing `bloch_math/lean`
  project, not presented as a proof of a computed trajectory.

## Follow-up study: interaction dependence

**Blocked on a qualified interacting common-preparation endpoint.**
The registered \(128^2\) step completed and **both seam gates still
failed**. At the diagnostic times the excess is carried by the broad
outside-group component, despite near-unity bound weight. The estimate
of its free ballistic travel scale exceeds the half box in both cases;
do not infer a passing dimension from two box sizes. Beyond the
completed cap, evaluate a justified boundary treatment or a validated
finite-box contrast bound before registering another numerical batch.
After qualification, register a one-direction feasibility scan with one
preparation used in both arms and held fixed as the propagation
interaction changes. Choose the \(c\)-axis at 0.20 meV and the nominal
source by default if its crossed endpoints qualify. The initial simple
grid is \(U_{\rm evo}/U_{\rm prep}=0,1/4,1/2,3/4,1\); reuse exact matching
endpoint records. Intermediate states can lose pair occupation. Check
gauge, energy, norm, seam, time, box and quadrature instead of requiring
survival; predeclare a bounded expansion rule if broadening fails the
box controls. Freeze a sign-interval refinement rule and a run ceiling
before opening intermediate outputs. A numerically unqualified interval
is not a measured crossover. A resolved sign bracket gives neither
uniqueness nor a direction-independent threshold.

Analytic motivation: for each arm and a fixed initial vector, Duhamel's
formula and unitarity bound the state difference by
\(Ut|\lambda-\mu|/\hbar\) on the finite model. A bounded current expectation
is continuous in that state uniformly on the finite time interval, as
is its integral. The finite sampled maximum minus minimum preserves
continuity; opposite **exact** endpoint signs imply an interior zero.
Current numerical allowances are not rigorous endpoint enclosures.

Then, in order:

1. Connect changes in contact probability, spreading, band occupations,
   bond currents and orbital coherences to the interaction response.
   Evaluate the interaction-current commutator as a dynamical term, not
   an additive allocation of the excursion contrast. Start with stored
   wavefunctions/diagnostics; where only one-leg marginals survive,
   do not infer two-body contact or separation from them.
2. If needed, target the quenched raw \(a\) lower-field and raw diagonal
   higher-field margins for a finer relative grid. Refinement changes
   the finite-vector representation, not the preparation rule.
3. Test a gauge-equivalent square negative control and then an
   anisotropic triangle using the same crossed controls.
4. Attempt a posteriori residual enclosures first on a small benchmark.
   No material, pressure, full-cycle, or finite-density extension is
   implied by this roadmap.

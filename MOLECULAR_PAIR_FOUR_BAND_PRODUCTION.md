# Frozen production registration: finite-grid four-band evolution

The independent audit approved the sealed four-interval pilot. This
run evaluates the remaining native higher-rank input for the
[parent finite-grid protocol](MOLECULAR_PAIR_SPECTRAL_ROBUSTNESS_PROTOCOL.md).
It is not a crossed evolution, full native-space reconstruction,
larger-box calculation, quench certificate, interaction scan, or
manuscript change. Both historical seam failures remain unchanged.

## Scope and budget

- Frozen nominal and raw \(64^2\) Hamiltonians, four equal-weight
  packet fibers per arm, \(c\), \(F=0.20\) meV. Propagate in the smooth
  physical contact frame with \(\eta=F/\pi\). Subtract \(U I_4\) as
  a scalar dynamical phase. Score exactly \(s_j=j/2048\) for
  \(j=0,\ldots,256\).
- Eight jobs in nominal-then-raw, ascending fiber order. For each
  job, 64 slabs of four scoring intervals, 11 equispaced rational
  nodes per slab, 96 contour evaluations at each unique interpolation
  point. The stored endpoint is reused by its successor. This fixes
  641 points per job and 492,288 contour evaluations for a complete
  uninterrupted run.
- Three spawned worker processes **total** for one job at a time,
  one numerical-library thread per process; no further job
  concurrency. Freeze the existing binary64 outward arithmetic,
  rational phases, analytic disk \(1/128\), 1,000 scalar product-bound
  cells, Python 3.13.11, NumPy 2.3.1 and threadpoolctl 3.6.0.
- An eight-hour wall deadline per job from its first start and a
  64-hour wall deadline from batch start (including any interruptions
  and the final audit). The immutable deadlines do not reset on
  restart. Each record is at most 512 KiB (about a 256 MiB checkpoint
  budget over 512 slabs). No resource, slab, contour, precision or
  polynomial-degree escalation, or scientific retry. On a clean
  external interruption keep the completed prefix; resume may
  recompute only the unsealed in-flight slab and stays inside the
  original deadlines. Stop on a numerical guard, software failure,
  checksum defect or exhausted budget and retain the prefix and
  failure verdict.

## Generator, initial state, continuous defect and scoring

Use the sealed wide-slab method and its guards: uniform error
\(<5\times10^{-9}\) eV for the shifted generator, \(<2\times10^{-6}\)
for the connection, score mechanical matrix error
\(<5.2\times10^{-9}\) eV and score projector error \(<3\times10^{-7}\).
The pointwise Gram, adjoint and physical-gauge guards are unchanged.
Obtain each trial rank-one projector from \(V^\dagger H V\), not
from the evolution generator. Use the static inertia bracket and
original mechanical residual to validate it.

At launch, use the stored trial vector \(w\) from the corresponding
native mechanical matrix. The exact reduced initial state is the
unit lowest eigenvector because \(V(0)\) is an isometric
parametrization of the exact upper-group space. Align its physically
irrelevant phase with \(w/\|w\|\). If \(e_P\) is the projector
error, the launch error to \(w\) is at most
\(\lvert\|w\|-1\rvert+1.415\,e_P\), since the aligned distance
between two unit vectors is at most \(\sqrt{2}\) times the sine of
their principal angle.

Use 16 equal microsteps per slab, each of width \(1/8192\), and
degree-16 Taylor candidate state polynomials. Score the starting
point and every fourth microstep. On each microstep, restrict the
exact nodal polynomial of the shifted generator to the unit local
variable \(y\); rational cardinal coefficients and interval
arithmetic enclose all its coefficients. If the local state
polynomial is \(\widetilde a(y)=\sum a_i y^i\), enclose every
coefficient \(d_i\) of
\[
\widetilde a_y'+i(\Delta s/\eta)\,H_{\mathrm{poly}}\,\widetilde a.
\]
The integrated amplitude error is bounded by
\[
\sum_i\frac{\|d_i\|}{i+1}
+\frac{\Delta s}{\eta}\,e_H\sum_i\frac{\|a_i\|}{i+1},
\]
where \(e_H\) bounds the exact-generator error. Norms and the
individual terms are rounded outward. Unitarity of the exact
Hermitian-generator propagator transports all earlier errors with
no growth factor. Add the validated difference between each exact
polynomial endpoint and the next stored dyadic state, including
the one used at a scored endpoint. No sampled time residual is
used as a stand-in for this integral.

At each score record the norm of the trial higher-rank projection
of the approximate state, plus separate launch, evolution, jump,
and projector allowances. The projector term includes the norm
of the scored approximate state. Form the upper bound on packet
probability by squaring the four resulting fiber amplitude bounds
and averaging with exact weights \(1/4\). It must be
\(\le8.95\times10^{-7}\) at **every** score in **both** arms.
No per-fiber occupation criterion is imposed. If insufficient,
report inconclusive and do not revise any threshold. Parent
preparation, outside-group, native higher-rank and pole gates
remain unchanged. A reduced occupation pass awaits the separate
parent sign reduction; it does not itself state a driven sign.

## Checkpoints and replay

All output remains local in
`reports/molecular_pair_spectral_robustness/four_band_production/`.
Each completed slab is published as a single atomic checksummed
record and is never replaced. The record includes model and
registration hashes, its arm/fiber and rational endpoints, the job
budget and predecessor hashes, continuous generator data,
enclosed mechanical matrices and scoring vectors, dyadic state
polynomials and endpoint states, per-step defects and jumps,
and cumulative allowances. IEEE binary64 centers serialize with
round-trip decimal representations; all allowance sums serialize
as exact rational strings. Only the first slab owns score zero;
every slab owns its four subsequent scores. The shared endpoint
does not produce a duplicate score or a second launch.

On resume, recheck every existing checksum and dependency, verify
the contiguous prefix and exact time grid, recompute the generator
and projector reductions from the stored contour-node reduction,
and replay every continuous defect, jump and score from the stored
polynomial coefficients. Start from the last saved state **and
all cumulative allowances**, not a regenerated launch. Interval
contour actions are not replayed during this audit. Complete jobs
are not rerun. A read-only final replay reconstructs the 514 packet
score bounds independently of the saved packet summary.

From the project root:

```sh
python3 -B -m unittest two_particle.test_molecular_pair_four_band_defect two_particle.test_molecular_pair_four_band_production
python3 -B -m two_particle.run_molecular_pair_four_band_production --run-all
python3 -B -m two_particle.run_molecular_pair_four_band_production --verify
```

Before the batch verdict, `--job nominal/0` (or another registered
arm/fiber) addresses one job under the same shared budget and
exclusive writer lock. `--run-all` also resumes a previously
interrupted batch under its original budget.

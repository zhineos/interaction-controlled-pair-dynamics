# Registration: four-scoring-interval generator pilot

The user's independent audit of the sealed one-slab pilot found no
defect. This separate optimization pilot tests a longer continuous
enclosure and scoring from the mechanical matrix. It does not alter
the original pilot or any finite-grid acceptance threshold.

Fix the nominal arm, packet fiber 3 (zero-based), the \(64^2\) grid,
direction \(c\), \(F=0.20\) meV, and the single full slab
\([128/2048,132/2048]\). Use degree ten and eleven equispaced rational
interpolation points with 96 contour nodes per point, for 1,056
contour nodes total. Reuse the sealed pilot's binary64 outward point
validation, exact rational phase bounds and disk radius \(1/128\).
Use at most three worker processes, one numerical library thread per
worker, and 30 minutes wall clock. No retries, precision escalation,
contour refinement, or generator slab subdivision. Keep any
inconclusive outcome; do not run propagation here.

On the normalized slab coordinate, enclose the product of the eleven
node distances by multiplying the endpoint-wise maximum distance
to each node on each of 1,000 fixed equal cells, in exact integer
arithmetic (reflection symmetry may be used). The product bound
must be at most \(4.32\times10^{-6}\). These are only cells in a
scalar bound, not more time frames. Keep the original rational
Lagrange amplification bound and the original strict uniform
limits \(5\times10^{-9}\) eV for the shifted generator and
\(2\times10^{-6}\) for the connection. Retain the original
pointwise gauge, adjoint and Gram derivative checks.

Explicitly store an enclosure of \(V^\dagger H V\) at **all five**
original scored times in the wide slab, including the two interior
times that are not interpolation nodes. Compose it using
\(M_{\rm red}=U I_4+(H_{\rm red}-U I_4)+i\eta V^\dagger V'\), with
exact score-specific interpolation factors and outward rounding.
Require a Hermitian center and a mechanical error below
\(5.2\times10^{-9}\) eV at each scored time. For the rank-one
scoring projector, use a trial vector from this mechanical center,
the two static thresholds bracketing the lowest pole, and the
third threshold below all three higher poles. Validate the
candidate with an original mechanical-matrix residual and the
static separation, not the eigensolver's reported error.
Require an operator-norm projector error below \(3\times10^{-7}\)
at each of these five times. These local numerical guards are
not per-fiber occupation requirements.

No launch or evolution error is computed in this pilot. In a
separately registered production run the higher-rank acceptance
criterion must remain the packet-weighted \(8.95\times10^{-7}\)
at each of 257 scored times, in both arms. There is no larger box,
native reconstruction, or interaction scan in this pilot.

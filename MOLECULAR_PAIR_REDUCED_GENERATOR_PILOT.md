# Registered continuous four-band generator pilot

No wavefunction is propagated. Fixed case: raw hopping, packet node
0, \(64^2\), the full scored slab \([128/2048,129/2048]\) in \(s\).
Use eleven equally spaced rational nodes (degree ten Lagrange
interpolant), 96 circular quadrature nodes at each, and binary64
outward arithmetic with rational phase enclosures. No contour,
time-node, precision or slab refinement in this pilot; use at most
three workers and a 30-minute wall-clock cap. Stop on inconclusive
checks without changing a cap. This is 1,056 contour nodes and no
reduced or full-space time integrations.

Validate both contour inverse actions (\(RJ\) and \(RH'RJ\)) by
explicit residuals against the exact finite model, include separately
bounded contour truncation for \(P\) and \(P'\), and check \(G\)'s
lower bound and the four-dimensional normalized-frame operations.
Use the physical donor derivative in the cell representation and
conjugate the small generator back to the physical contact frame.
Check independently that the mapped derivative is the cell derivative
plus the donor commutator, that \(C+C^\dagger\) agrees with \(G'\),
and that the candidate connection and Hamiltonian have the prescribed
adjoint symmetries within the enclosures.

On the entire slab enclose \(H_{\rm red}-UI_4\) and the geometric
connection by their degree-ten polynomials. Use Cauchy bounds on
complex time disks of radius \(1/128\) centered at real slab points,
and a rational bound on the Lagrange basis sum, not comparison
between real samples. Require uniform operator-norm errors below
\(5\times10^{-9}\) eV for the generator and \(2\times10^{-6}\)
for the connection in arc coordinates. Candidate adjoint defects and
the \(C+C^\dagger\) residual must be below \(10^{-8}\) before
symmetrizing. Neither these pilot tolerances nor the unchanged
\(8.95\times10^{-7}\) reduced probability target are evolution
certificates. Register a separate run before any evolution.

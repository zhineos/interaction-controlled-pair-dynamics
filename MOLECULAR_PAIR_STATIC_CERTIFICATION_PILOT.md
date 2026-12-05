# Registered static interval pilot

This is a bounded **static** first stage of
`MOLECULAR_PAIR_SPECTRAL_ROBUSTNESS_PROTOCOL.md`. The parent thresholds
are unchanged. No time evolution, box enlargement or scan is allowed.

- \(64^2\), \(c\), \(F=0.20\) meV, both hopping arms. Fix the frames
  before computing enclosures: all four packet nodes at scored index
  0; nodes 0 and 1 at scored indices 128 and 256. This is 16 frames,
  not the full 2,056-frame pole test.
- Use exact frozen hopping decimals and exact quadrature formulas,
  including the two-node coordinate
  \(\sqrt{1/3-5/(2\pi^2)}/768\) with both signs. Use the cell-only
  Bloch representation; the donor phases are a unitary conjugation
  for static spectra and equal the identity at launch.
- Use independent arithmetic enclosures for the contact resolvent.
  A numerical solve is only a candidate \(X\); enclose the inverse
  action error from \((E-T)X-J\) and the exact row-sum spectral bound.
  Prove the inertia using a verified invertible congruence and disjoint
  positive/negative Gershgorin regions. Above the free edge the
  contact negative count equals the number of interacting levels
  above the test energy. Justify the sign by the two Schur complements
  of the same block matrix, not by matching numerical rank order.
- For each frame, test the lowest pole at the archived center
  \(\pm 2\times 10^{-8}\) eV, and a separation probe at the center
  \(+0.020\) eV. Require counts \(4,3,3\), respectively.
  At launch, enclose the residue of each saved source vector against
  the exact finite Hamiltonian. Use separation from every other
  eigenvalue to control its distance (up to phase) to the normalized
  exact lowest eigenstate. Then enclose the packet-weighted infidelity
  of the two exact source states and test \(6.0\times10^{-5}\).
- If any interval is inconclusive, record it and stop; do not add
  frames or widen the target bracket in this pilot. Completion does
  not qualify the full-grid pole contrast, native leakage, or the
  retained-interaction contrast sign.

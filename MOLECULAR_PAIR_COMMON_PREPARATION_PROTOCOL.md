# Registered crossed-preparation pilot: \(c\), 0.20 meV

Measure the raw-minus-nominal **sampled excursion** contrast twice, once
with the nominal archived preparation used in both hopping arms and once
with the raw archived preparation used in both. For each comparison use
both \(U=2.36119564\) eV and \(U=0\) during evolution. Reuse the four
native combinations from the sealed archives. The four crossed combinations
are new, with the original time, gauge, box and packet checks as specified
below. Do not project, select phases, renormalize, or recompute source
states. At each numerical level use the corresponding native archived
arrays in the same physical orbital frame; different numerical levels
are representations, not literally identical vectors.

* Use the registered CF4 kernel: \(32^2\), two packet nodes per axis,
  2048 and 4096 steps in both gauges; \(64^2\), two nodes and \(32^2\),
  three nodes at 4096 steps in Peierls gauge. For \(U=0\), use the validated
  one-leg kernel at the sealed production levels (2048 and 4096 on
  \(64^2\), and 4096 on both \(32^2\) quadratures). The sealed receiving-arm
  DOP853 check tests the same preparation-independent one-leg propagator.
* Score on the existing 257-point grid; integrate current on the
  microstep grid. Use the **receiving** mechanical energy expectation
  at \(s=0\) as work origin in both cases. Record initial/minimum
  instantaneous lowest and full group weights for \(U>0\), RMS
  separation and seam. These populations are diagnostics, not gates:
  no projection, contrast sign, band forecast agreement or survival
  is imposed (nor is there a survival gate at \(U=0\)).
* Retain the original direct-current agreement \(10^{-10}\) eV Å,
  norm \(10^{-9}\), interacting seam \(10^{-7}\), mapped gauge state
  \(10^{-5}\) and population \(10^{-6}\) gates. For \(U=0\) use the
  production trace/energy-origin gates and \(10^{-9}\) eV Å
  implementation reserve. Sum maximum per-level step, box, packet,
  gauge (interacting only), work and current integration sensitivities.
  This is a numerical allowance, not a certified error bound.
  Require it to be below 5% of the sealed absolute **forecast** raw
  contrast for this direction, without a static forecast term (no
  forecast used for crossed trajectories).
* Each contrast gets twice each participating trace allowance. Use the
  native budgets unchanged. Call a contrast resolved only if its
  magnitude exceeds the resulting allowance. The positive claim at
  this direction and field requires *both* common preparations to
  have resolved negative retained and positive quenched contrasts.
  Report different or unresolved signs as observed. No rescue, new
  directions, intermediate \(U\), or scan follows automatically.

Input records and code are pinned before execution. Output is isolated
under `data/molecular_pair_dynamics/short_arc/common_preparation_c/`.

# Molecular-network short arc: six-case nominal qualification

**Registered 25 November 2026 before evaluation.** Qualify only the
nominal signed model for \(a\), \(c\), and equal-drop diagonal on
both original fields. Freeze the [short-arc physics and forecasts](MOLECULAR_PAIR_SHORT_ARC_PROTOCOL.md)
and the [original failed calculation](MOLECULAR_PAIR_SHORT_ARC_AUDIT.md).
Keep \(U=2.36119564\) eV, the initial lowest-band singlet packet and
its two- and three-node quadratures, sudden switch-on, intra-cell
donor coordinates, \(F=0.10,0.20\) meV, and \(0\le s\le1/8\).
Retain the 257 scoring outputs and the unmodified transport,
survival, relative seam and contrast-based acceptance thresholds.

## Numerical settings and execution order

| \(F\) (meV) | Coarse steps | Reference steps | Sole allowed time rescue |
|---:|---:|---:|---:|
| 0.10 | 4096 | 8192 | 16384 |
| 0.20 | 2048 | 4096 | 8192 |

The coarse and reference steps are respectively 0.631 and
0.316 fs at both fields. For each case:

1. At fixed \(32^2\) relative box, run both gauges at coarse
   and reference resolution with the two-node packet quadrature.
   Compare directly after the prescribed phase mapping, with no
   fitted phase. At the accepted reference require the original
   \(10^{-5}\) state-norm and \(10^{-6}\) population gates. Record
   the coarse results and the largest same-gauge displacement
   change. Use the fine microstep-grid current integral for scoring,
   comparing against the independent mechanical-energy identity and
   half-density integration of the same current samples.
2. Advance to space/quadrature tests only when the reference
   numerical/physical time checks pass apart from the seam
   (scored with the space test). If they fail or the time-only
   allowance exceeds the original per-arm limit, replace the
   reference with the one listed rescue, keeping the original
   reference for the comparison. Preserve the failures. If
   still unqualified, stop that case without a larger box. A
   failed relative seam, box comparison or final budget is
   not a license for additional settings.
3. At accepted time resolution compare \(32^2\) and \(64^2\)
   with the Peierls solver, and recheck the two- versus
   three-node packet quadrature on \(32^2\). Score every
   \(32^2\) reference gauge and both refined Peierls runs
   against the full original criteria; use the three-node
   static trace for the three-node check. Record box and
   quadrature changes in survival, RMS and seam as well as
   displacement. No radial or outside-group-tail study.

The numerical allowance for each case is the sum of the
maximum same-gauge coarse/reference difference, space and
momentum-quadrature displacement differences, the reference
gauge displacement difference, the largest reference
current/energy and half-to-full current quadrature errors
over the runs entering the final score, and the frozen
static forecast uncertainty. Compare with **\(0.05D_F\)**
using the original raw-minus-nominal static contrast for that
direction. The diagnostic's previously measured budget is
not reused for any case. Retain the original nominal-first
decision: all six cases must pass before a separately
registered raw comparison.

## Implementation and independence

Keep the two-Gauss-node, two-Chebyshev-exponential CF4 method
from the [one-case investigation](MOLECULAR_PAIR_PROPAGATION_QUALIFICATION_AUDIT.md).
The accelerated kernel is double precision and uses the
redundancy \(\psi_{ij}(-q)=\psi_{ji}(q)\) of the exact singlet
sector in the symmetric relative-momentum convention. It
reconstructs all 16 orbital channels for the archived
scores and retains the full unprojected interaction and
kinetic action. Check the actual phase-mapped state on the
archived \(8^2/256\) test in both gauges at the 257 scored
times, comparing against the original Python CF4 replay
to \(10^{-9}\) in aggregate state norm and \(10^{-10}\) eV Å
in scaled displacement. The replay is a software test, not
another candidate setting. Re-check the new reference against
available original \(a\), 0.20 meV archived Peierls results
on the same boxes to the same displacement tolerance.
Propagate the scalar equation independently rather than
generating it by applying the phase map to the temporal states.
No bound-band projection in propagation.

Archive the actual traces, gauge and budget checks, and
metadata in a new checksummed local archive. Stop after the
six nominal cases: no raw or matched propagation, free
controls, full cycle, tail-shape investigation or new physical
inference in this batch.

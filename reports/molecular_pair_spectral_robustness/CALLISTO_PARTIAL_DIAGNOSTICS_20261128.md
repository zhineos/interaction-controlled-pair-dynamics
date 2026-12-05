# Callisto sealed-prefix diagnostics, 28 November

**No packet or sign verdict is available.** At 09:54:17 CET the
snapshot had 83 sealed slabs: nominal fibers 0/1/2 had 39/22/22,
and the other five fibers had no sealed score. The three existing
prefixes had also passed the full residual-aware semantic replay
before the operational handoff. The [slim JSON](callisto_partial_20261128.json)
records only checksummed score terms, enclosure bounds, checkpoint
links and seal times; it contains no state polynomials or private
wavefunctions. The extract checks predecessor and clock digests,
score ownership, and re-reduces amplitude sums and partial packets
as exact rationals. It does not run any propagation.

| Figure | What it shows |
| --- | --- |
| [A — Upper occupation](callisto_monitor_20261128/A_occupation.pdf) | Each available fiber's squared amplitude upper bound. Curves stop at their last sealed score. |
| [B — Error decomposition](callisto_monitor_20261128/B_amplitude_terms.pdf) | Candidate scored amplitude, launch, continuous evolution, endpoint jumps and projector terms on log axes. Exact zeros are omitted from log plots. |
| [C — Partial packet budget](callisto_monitor_20261128/C_partial_packet_budget.pdf) | Available-fiber sum divided by the **unchanged** packet gate, with the number of fibers shown separately. Missing fibers are not reported as certified zero. |
| [D — Accuracy and timing](callisto_monitor_20261128/D_accuracy_and_timing.pdf) | Four slab enclosure metrics, original guards and time between adjacent Callisto seals in the same scheduling phase. Seal intervals are not instrumented pure CPU times. |
| [E — Static pole brackets](callisto_monitor_20261128/E_static_pole_brackets.pdf) | Packet-averaged static midpoint energies relative to their own launch, with interval bands from all 2,056 sealed frames; no propagated energies. |

The largest observed partial budget is **29.0913%** at nominal
score 3, from three of four fibers. It is an early feasibility
number, not a pass. At larger \(s\), the visible decrease in the
sums must be read alongside the decrease in available fibers.
The candidate scored amplitudes exhibit resolved oscillations in
the prefix rather than a monotone growth. The maximum scored
amplitude in this snapshot is about \(6.06\times10^{-4}\);
the largest continuous evolution allowance is \(4.83\times10^{-7}\)
and the largest projector allowance is \(1.38\times10^{-9}\).
These maxima need not occur at the same score and cannot be
extrapolated to missing fibers or late times.

The four prefix maxima for the generator, connection, mechanical
matrix and projector are bounded by \(4.642\times10^{-10}\) eV,
\(2.078\times10^{-7}\), \(2.743\times10^{-11}\) eV and
\(1.372\times10^{-9}\), respectively. The static pole
excursions are about **17.689** and **15.589** meV Å; neither
is the driven-state contrast.

The [budget-only extension](../../MOLECULAR_PAIR_CALLISTO_48H_EXTENSION.md)
preserved all 83 sealed slabs and the original batch deadline.
It is not part of the scientific error reduction.

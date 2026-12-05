# Callisto 48-hour per-fiber time extension

This is a budget-only continuation, authorized after the first
Callisto checkpoint audit and throughput assessment. It does not
convert an incomplete packet into a pass. Preserve the original
laptop and Callisto registrations, clocks, interruption records,
all completed slabs and their predecessor hashes. Stop the active
parallel supervisor gracefully, seal the cutover snapshot and
continue the same packet calculation from its saved prefixes.

The new per-fiber deadline is **48 hours from the earliest
recorded start of that fiber**: for nominal fiber 0 this is
the laptop job's original timestamp; for the other started fibers
it is their first Callisto start. Store the extension next to
the old clocks, not in their place. A resume cannot change these
starts. Retain the **existing Callisto batch deadline** (3 December
2026, 07:04 Paris time), including the independent replay at the
end of the batch. At the observed approximately 28-minute slab
rate the batch has time for the remaining scheduled work and
verification, subject to actual throughput.

Keep exactly three concurrent fiber slots, five worker processes
per active fiber and one numerical-library thread per worker.
Keep every original solver, input, continuous residual bound,
phase convention, polynomial degree, score, guard, failure rule
and final packet-weighted threshold. The clock-extension ledger
binds the prior parallel handoff, interruption, original budget
records and cutover checkpoint heads. New slabs additionally
record the new job-clock digest while keeping their old-schema
ancestry and old Callisto clock links. Replay the full numerical
prefix for each restarted fiber and the whole batch before
publishing any final packet. No new \(U=0\), DFT or other compute
job is authorized on Callisto by this note.

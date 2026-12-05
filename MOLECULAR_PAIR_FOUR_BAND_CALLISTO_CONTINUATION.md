# Registered Callisto continuation of the interrupted four-band run

The original laptop run was interrupted at the user's request. Keep its
batch and first-job budgets, interruption record and all 17 sealed
nominal/fiber-0 checkpoints byte-for-byte. This continuation resumes
at slab index 17 (the eighteenth slab) only after a Linux semantic
replay reproduces the original prefix, including all accumulated
launch, continuous defect, and jump allowances. The expired original
first-job clock is preserved as provenance, not reset in place.

Use the frozen [production method](MOLECULAR_PAIR_FOUR_BAND_PRODUCTION.md),
its generator and scoring code, original job order and exact model,
all scoring times and original acceptance thresholds. This registration
changes **only** machine, active deadlines, and worker count. On Callisto
use Linux x86-64, CPython 3.13.11, NumPy 2.3.1, SciPy 1.16.3 and
threadpoolctl 3.6.0. Use six worker processes total, one fiber job at a
time and one numerical library thread per process. The immutable
Callisto deadline is 16 hours per job and 128 hours for the batch,
including interruptions and final replay. Starting again cannot reset
these deadlines. The original checkpoint coverage and byte cap are
unchanged. There is no scientific retry or escalation.

Store the Callisto clocks separately from the original clock scheme.
New slabs refer both to the old-schema ancestry and to their Callisto
job budget. Code, necessary static and reproducibility inputs and
the read-only local origin receipt are checksummed before transfer.
The production prerequisites were verified against the full original
manifests locally; private parent wavefunctions and unused archival
dependencies remain external to Callisto. Copy no private notebook
or `FOLLOW_UP.md`. The Callisto preflight verifies every transferred
file and replays the saved prefix with the unmodified numerical code.
After completion, the original full upstream replay and independent
final sign reduction can be run locally against the checkpointed
results. No quenched, larger-box or interaction-scan run is authorized.

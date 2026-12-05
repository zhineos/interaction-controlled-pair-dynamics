# Callisto scheduling-only continuation registration

After a graceful stop of the six-worker serial supervisor, retain all
sealed records and resume the same Callisto run with at most three
independent fiber jobs active and exactly five contour workers per
active job (one numerical library thread each). The original numerical
runner, slab order within a fiber, input model, endpoints and acceptance
gates are unchanged. The scheduler dispatches the original nominal-then-raw
queue to the first free fiber slot; each supervisor is a separate process
and owns only its arm/fiber output directory. An exclusive batch lock
prevents overlapping serial or parallel writers.

Use the existing Callisto batch deadline and any already-started job
deadlines. They do not reset. Unstarted jobs receive the same registered
16-hour per-job limit when first dispatched. The handoff binds the serial
interruption and all pre-existing job budgets and sealed checkpoint heads;
each resumed job replays its complete prefix before continuing. Only
unsealed active slabs can be recomputed after an external stop.

If any job encounters a scientific guard, software failure or wall
deadline, keep its failed record and all completed prefixes, stop other
active jobs gracefully, and mark the overall run inconclusive. The batch
may publish a packet verdict only after all eight jobs and the original
full checkpoint replay complete. Retain the handoff and parallel
completion link alongside the existing Callisto records. There is no
new physics run, resource escalation beyond this registration, or change
to the manuscript.

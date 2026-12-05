# Executable registration: common-preparation quenched endpoint, U = 0

**Status, 5 December 2026: final registration.** The independent executable review approved the
executable and the budgets ([approval](docs/reviewer/ENDPOINT_EXECUTABLE_APPROVAL_20261205.md): archive
`1fd2dfb29edacde678df50efe1f127647675bd08aeae8408fd02d3acad467937`, runner
`9bd450dda64dc125608eb8775daac6c00c64f6135a247cfd8c4a673a013ecf84`, closure manifest
`5c19a6fbef0a99d7d12330cc706e58036e62c91f9d2d14954c050c2bfd829f05`). This document, the executable
closure, every bound input and the owner authorization `two_particle/molecular_pair_quenched_endpoint_execution.json`
are sealed by `two_particle/molecular_pair_quenched_endpoint_registration.sha256`, which is committed
before any physical propagation. The runner fails closed without them. The review does not certify the
endpoint signs or establish a crossover. The development history is in
`MOLECULAR_PAIR_QUENCHED_ENDPOINT_REGISTRATION_DRAFT.md`.
It changes nothing in the frozen mathematical protocol, whose gates are restated here only to
bind them to an executable.

**Qualification blocker (3 December):** all four synthetic Callisto slabs were written, but
read-only replay failed its digest guard. Independent read methods showed intermittent byte
disagreement under concurrent access. See the [failure record](reports/molecular_pair_spectral_robustness/QUENCHED_ENDPOINT_CALLISTO_QUALIFICATION_FAILURE_20261203.md).
The attempt does not authorize a seal, a retry of physical inputs, or a change to any scientific gate.

**Proposed host change (4 December, pending independent review):** the same concurrent-read diagnostic
still failed on Callisto after the owner's memory test (14/144 bad reads; `callisto_volatile_file_diagnostic_20261203b.json`),
so Callisto is withdrawn as host. The author's Mac (Apple M3, macOS arm64) passed that diagnostic
(0 mismatches in 576 concurrent reads over four runs of 144: three screening runs on 3 Dec, 19:37 CET, with Homebrew CPython 3.13.11 and NumPy 2.3.1, receipts `mac_volatile_file_diagnostic_20261203_run{1,2,3}.json`; one run on 4 Dec in the pinned environment, `mac_volatile_file_diagnostic_20261204.json`. Three earlier invocations on 3 Dec were mis-launched by a shell-quoting error, passing the four expected digests as one argument, so they compared a single worker against an invalid reference; they tested nothing and were not retained) and the four-worker synthetic qualification.

**Candidate generation made platform-independent (4 December).** A Mac-produced synthetic slab did not
replay on Linux (arm64 or x86_64). Cause, demonstrated directly: the *untrusted* Taylor candidates used
numpy `@` on stacked complex matrices, i.e. the platform BLAS (Accelerate, OpenBLAS), whose results differ
in the last bits between machines; an explicit fixed-order elementwise product is bit-identical on all three
platforms. `molecular_pair_quenched_jobs.portable_candidate_piece` now forms the same candidates term for
term without BLAS (agreement with `@` to about 4e-15). The sealed validation kernels, the sealed four-band
`defect.candidate` used by the reproduced DYN-03 certificate, all allowances and all gates are unchanged;
candidates carry no trust and every piece is still validated by the interval replay.
Qualification with this code (`quenched_endpoint_mac_synthetic_20261204b.json`, inventory
`…_20261204b.sha256`; only `molecular_pair_quenched_jobs.py` differs from the Callisto inventory):
production 385 s, read-only replay 406 s, all four replay digests equal to production. The first Mac
qualification with BLAS candidates (`…_20261204.json`) is kept as a record.

## 1. What this registration binds

| Item | File | SHA-256 |
|---|---|---|
| Frozen mathematical protocol | `MOLECULAR_PAIR_QUENCHED_ENDPOINT_PROTOCOL.md` | `d3611a73303969771e9107b606064cfad075898dc70a8d8bfb06ba0d2c816961` |
| Protocol seal | `two_particle/molecular_pair_quenched_endpoint_protocol.sha256` | `b9448877fbfb286b0be0055c19f3b550b478a74b4a99e49e1c81a57adb405ae5` |
| Implementation seal (kernels, reducer, tests, Lean) | `two_particle/molecular_pair_quenched_endpoint_implementation.sha256` | `d7184238b6cad1b128be338f9fb6d1447956c9daa3eba26d054d676a85e68638` |
| Retained-sign verdict (prerequisite) | `reports/molecular_pair_spectral_robustness/retained_sign_reduction_20261201.json` | `740bf443004de943ed177164031dd9e78c3a04578a74651b3fb5d99d716eebd5` |
| Production packet it reduces | `reports/molecular_pair_spectral_robustness/four_band_production/packet.json` | `b40528e1eaf47e51bfedf746eeb74177b7f05b3ed519d29eea479b318126b12c`; packet digest `c96496a66932a527023c50c8bad00db93efa6dcadac7f33cd6059b1068bfaf67` |
| Frozen model | `manuscript/latex/frozen_model.json` | `48c51a63045b6992b5335617a3a7782cb0a35c675f3ed8f6afbf0fefba2f0b45` |
| Static launch certificates | `two_particle/molecular_pair_static_certification_pilot.sha256`, `two_particle/molecular_pair_static_certification_extension.sha256` | `888cc5ef61a5c96d8836a169e71785300a025bfb828707a12db52a7ca7e1c167`, `3dbd7a15fbf8bc23bb86b3ac3bd0acbd5777ed231da627855caf49b2fbcc12b5` |
| Source preparation, nominal | `data/molecular_pair_dynamics/short_arc/nominal_qualification/nominal_c_0.20_n64.npz` | `7faf04ad1aad7267f81cf5ee3e2d783813a4b14ff8284712be637ef393e9a4eb` |
| Source preparation, raw | `data/molecular_pair_dynamics/short_arc/raw_reversal/raw_c_0.20_n64.npz` | `b3b0b5fd62930ad8f39bf3d9d172aa25a4b25daaa90f9ccd3edfb44f077f374b` |
| Synthetic benchmark (this draft) | `two_particle/benchmark_molecular_pair_quenched_endpoint.py`, `reports/molecular_pair_spectral_robustness/quenched_endpoint_benchmark_20261202.json` | `9ad95c8f8772209f7c852b204d98bd8816ef6d933f70f689564f775cc3f9cf71`, `88d112cf5c33a717a42baf7eaabc0d01a075565bf0b1dd1b76277d4a3499a5e2` |
| Lean composition and endpoint lemmas | `bloch_math/lean/PairMotionCertificateComposition.lean`, `bloch_math/lean/PairMotionEndpointDynamics.lean` | `1a223ab53f890ad1b867d835e3a6fd047ec839b176fda1ad4bcaebbcf11b5ebf`, `05b5fb558a00f30f4f8d4f301d6270fbc5300f738d66f2597e6054ccd32aad20` |
| Launch preflight and its exact-input receipt | `two_particle/check_quenched_endpoint_launch.py`, `reports/molecular_pair_spectral_robustness/quenched_endpoint_launch_preflight_20261202.json` | `5f2d67f974407dbed607b9deb3d14b189f9bda696326e482add361c4bc6d348f`, `8759423c9ba012b7293ab9718f20898f332960edfe4a4c9c6a22a53f9a9f70b0` |
| Nonzero-field gauge/derivative cross-check | `two_particle/check_quenched_endpoint_field.py` | *candidate executable manifest* |
| Runner, checkpoint engine and complete local import closure | `two_particle/run_molecular_pair_quenched_endpoint.py`, `two_particle/molecular_pair_quenched_jobs.py`, `two_particle/molecular_pair_quenched_checkpoint.py`, and code listed by `two_particle/molecular_pair_quenched_dependencies.py` | *candidate executable manifest* |
| Pinned packages and binary environment | `two_particle/molecular_pair_quenched_requirements.txt`, `reports/molecular_pair_spectral_robustness/quenched_endpoint_mac_environment_20261204.json` (Callisto's record is retained for history) | *candidate executable manifest* |
| Four-worker synthetic qualification | `two_particle/qualify_molecular_pair_quenched_endpoint.py`, `reports/molecular_pair_spectral_robustness/quenched_endpoint_mac_synthetic_20261204b.json` and its code inventory `quenched_endpoint_mac_synthetic_20261204b.sha256` | *passed on the Mac, 4 Dec 2026, with BLAS-free candidates; synthetic only* |

The two source files are those the sealed static certificate names under
`source_preparations`; the runner must recompute both hashes and refuse any other file.

## 2. Activation (all required, in this order)

1. **Independent production-certificate replay and retained-sign reduction passed:** 514/514 scores
   and byte-identical verdict. [The accepted component-wise disposition](docs/reviewer/ENDPOINT_REVIEW_20261202.md)
   separates independently replayed production/retained sign from author-side historical archive
   verification. The reviewer did not repeat the historical manifest closure.
2. **Launch radius resolved; require authenticated arrays at execution.** The \(5.716\times10^{-5}\)
   upper bound is the infidelity *between the nominal and raw exact preparations*, not either
   representative's numerical error. Each of the eight phase-aligned radii \(d_{\beta,k}\) uses
   its own residual, norm and excluded-spectrum distance; all give \(4B_\alpha d_{\beta,k}<
   4.915\times10^{-12}\) eV. Read the actual archived `initial` arrays after hashing the original
   NPZs. No regenerated eigenvectors or new FFT. Use the unshifted
   `np.indices((64,64)).reshape(2,-1).T` order. At activation, compare all eight kinetic matrices
   entry by entry with the static 16-channel construction at \(s=0\) and check all 16 launch
   contractions. The runner compares the reproduced metadata to the bound preflight JSON and
   uses the same authenticated buffers for scoring. At \(j=73,193\), compare the nonzero-field
   \(h(s_j)\) and its rescaled derivative entrywise with a separate cell-gauge construction
   followed by \(D^\dagger h_{\rm cell}D\) and its product rule. Dropping donor phases is a
   required negative control. These checks do not evolve a physical state.
3. **Runner and qualification:** test synthetic grid/gauge identities, atomic publication,
   resume including cumulative allowances, rejection of byte and rehashed semantic tampering,
   and full packet reduction against a synthetic rotating-frame oracle. Qualify four concurrent
   full-\(64^2\) synthetic 64-microstep slabs on the registered host and measure production, checkpoint
   writing, structural recovery and read-only semantic replay separately. **Done on the Mac, 4 Dec 2026**
   (Callisto failed, 2-3 Dec). **Portability confirmed:** the reviewer independently replayed the
   Mac-produced synthetic slab on real Linux x86_64 hardware (AMD EPYC, 456.9 s, 4 Dec 2026) and reproduced
   its digest `0281e6ce…` bit for bit.
4. **Independent review** of this registration, the runner and synthetic receipts, followed by
   separately approved authenticated-input access, a final executable seal and explicit owner
   authorization. No source arrays are in the compact executable review packet.

## 3. Frozen target and gates (restated from the protocol, unchanged)

- Finite \(64^2\) relative grid; four packet fibers, weight \(1/4\) each; direction \(c\);
  \(F=0.20\) meV; scores \(s_j=j/2048\), \(0\le j\le256\).
- For each source \(\beta\in\{\)nominal, raw\(\}\) and fiber \(k\): the normalized exact lowest
  upper-group eigenstate at \(s=0\), \(U_0=2.36119564\) eV, used unchanged in **both** receiving
  arms; only \(U\to0\) in the generator.
- One-leg evolution only: \(V_-(q,s)=V_+(-q,s)\); one plus-leg table per receiving arm and fiber
  serves both legs and both sources.
- Exactly 1,024 microsteps of width \(1/8192\), four per score; binary64 outward interval
  arithmetic; hop expansion degree 8 with remainder \((|\omega|h)^9/9!\); state candidates degree 16;
  continuous-defect replay; no step or precision ladder.
- **Gates:** worst relative-node one-leg error at most \(2\times10^{-7}\) at every scored time for every
  receiving fiber; full width of each packet energy enclosure at most \(6\times10^{-6}\) eV;
  allowances \(4B_\alpha d_{\beta,k}\) and \(2B_\alpha e(2+e)\) kept separate (original radius,
   which dominates the one-leg observable error by the
   [marginal trace-norm argument](reports/molecular_pair_spectral_robustness/QUENCHED_ENDPOINT_IMPLEMENTATION.md#correction-to-the-propagation-error-justification),
   without assuming numerical unitarity).
- **Acceptance:** for each source, raw-minus-nominal quenched excursion contrast by outward interval
  subtraction; pass only if **both** lower endpoints are strictly positive. A failed guard or a
  non-positive lower endpoint is **inconclusive**: retain everything, do not refine, do not rerun with
  other parameters, do not change a gate.

## 4. Platform, environment and compilation

- **Platform (proposed, 4 Dec 2026):** the author's Mac, Apple M3 (4 performance + 4 efficiency
  cores, 24 GB), macOS arm64, standalone CPython 3.13.11 (`cpython-3.13.11-macos-aarch64-none`,
  ABI `cpython-313-darwin`), NumPy 2.3.1, SciPy 1.16.3, threadpoolctl 3.6.0, and all transitive
  package pins in `two_particle/molecular_pair_quenched_requirements.txt`. Check the interpreter
  executable, ABI, installed distribution set, `RECORD` files and the payload hashes in those records
  (`quenched_endpoint_mac_environment_20261204.json`; there is no glibc on macOS). Callisto (Linux
  x86_64) is withdrawn after failing the integrity diagnostic twice.
- **Portability:** the interval type uses no BLAS or platform math library (explicit loops, fixed
  balanced reductions, per-operation outward rounding, rational \(\pi\) and phases), so results are
  expected to be bit-identical across IEEE-754 platforms once the untrusted candidates are also
  BLAS-free (see the status block). **Tested 4 Dec 2026:** the Mac-produced synthetic worker-0 slab of
  `…_20261204b.json` (64 full-grid microsteps, digest `0281e6ce2d90038d66bdd8c353c714d29fac5eaf037c996020530b6a561f0839`)
  replayed bit for bit on Linux arm64 (Docker, native, 299 s) and Linux x86_64 (Docker under Rosetta
  emulation, 405 s), and in the reviewer's independent replay on real Linux x86_64 hardware (AMD EPYC,
  456.9 s, 4 Dec 2026).
- **Run conditions:** on mains power, with `caffeinate -dimsu`, no other heavy work.
  Bind the complete first-party Python import closure and endpoint protocol/implementation
  manifests. Use `OMP_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1`, `MKL_NUM_THREADS=1` and
  Python without `-O`.
- **No compiled code.** The validated path is the pure-Python interval kernels sealed by the
  implementation manifest. `two_particle/molecular_quench_one_leg.cpp` (the earlier floating-point
  CF4 validation) is **not** used and gives no allowance.
- The runner refuses to start on any other interpreter, package version or platform, exactly as the
  four-band runner does.

## 5. Work units, budgets and checkpoints

- **Units:** eight jobs, (receiving arm) × (fiber) = 2 × 4; each runs 1,024
  microsteps and scores both sources at step zero and every fourth right endpoint thereafter.
  Use two fixed waves of four concurrent jobs (nominal, then raw).
- **Four-worker qualification (synthetic, 4 Dec 2026, Apple M3, pinned environment, BLAS-free
  candidates):** 6.0 s per microstep per worker in production and 6.3 s in read-only replay, with four
  workers overlapping (385 s and 406 s for 64 microsteps). Projected physical run: about 1.7 h per
  production job and 1.8 h per replay job, i.e. about 3.4 h for the production batch and 3.6 h for the
  replay batch in two waves. **Approved budgets** (5 Dec 2026, about 2.3x the projection):
  production job 4 h, production batch 8 h; replay job 4 h, replay batch 9 h; minimum initial free
  storage 9 GiB; 4 concurrent workers; 8 physical jobs of 1,024 microsteps; 257 scoring times.
- **Benchmark (synthetic, 2 Dec 2026, Apple M3, same interpreter versions except SciPy):**
  3.44 s per microstep (generator 0.22 s, candidate 0.04 s, continuous replay 3.19 s), contraction
  0.07 s per score; about 1.0 h per job, 7.9 h serial. Per-microstep synthetic allowances about
  \(10^{-14}\) (polynomial defect), \(4\times10^{-35}\) (Hamiltonian remainder), \(6\times10^{-15}\)
  (jump), about \(2\times10^{-11}\) cumulative over 1,024 microsteps against the \(2\times10^{-7}\)
  cap. These are feasibility indicators on a synthetic table, not evidence about the physical run,
  and no gate is tuned to them.
- **Separate clocks to seal:** production batch/job and read-only replay batch/job. The production
  clocks bind original starts and cannot be reset by a restart. Replay has a separately started
  clock after authentication and may not alter production receipts. A budget overrun is terminal
  for that attempt (inconclusive); it does not license a budget extension.
- **Storage:** each right endpoint is exactly 1 MiB (`<c16`, \(4096\times4\times4\)), hence
  **8 GiB** of point-form endpoints for the batch before headers and checksums. Storing all 17
  degree-16 coefficients per microstep would take **136 GiB in point form** or **272 GiB in
  interval form**; neither is stored. The proposed free-space floor is 9 GiB, including headroom
  for four simultaneous atomic writes, bounded metadata and replay.
- **Slab format:** 64 microsteps per slab, 16 slabs per job; five-byte magic `MPQE\x01`,
  little-endian unsigned 64-bit JSON header length, canonical ASCII JSON header (at most
  1 MiB), fixed-shape little-endian complex128 point payload, and a 32-byte SHA-256 trailer
  over all preceding bytes. The header includes binding, predecessor, step range, separate exact
  rational allowances, cumulative allowance and both source score rows. Write/fsync a
  temporary file in the same directory, publish with a no-replace hard link, then fsync the
  directory. Retain crash-left `.partial` files but never score them. Replay regenerates the
  coefficients from the exact left dyadic state with the BLAS-free candidate generator and must
  reproduce every endpoint bitwise, on any IEEE-754 platform with the pinned packages.
- **Interruption:** an interrupted job keeps its immutable prefix and may resume only from its last
  sealed slab, under the same budget clock; any mismatch on resume is terminal. Partial output is
  never reduced to a sign.

## 6. Replay rules

- A read-only `--verify --report NEW.json` (report outside the production tree) re-authenticates
  every input hash, recomputes generators and candidates,
  re-validates every piece, reproduces every endpoint and allowance bitwise, recomputes the 257-point
  contractions, and re-reduces the extrema with `verify_molecular_pair_quenched_endpoint.py`.
  Only after all eight production jobs and semantic replays pass may it publish a reduction,
  including all raw contraction intervals, radii, row norms and one-leg allowances for independent
  rational replay. Production itself publishes only completion receipts.
- The batch verdict is final only after (a) the registered `--verify` on the registered host and
  (b) an independent replay of the reduction, mirroring DYN-03.
- **Execution records.** The primary production and the primary replay are launched with their full
  standard output and error and their exit status written to
  `reports/molecular_pair_spectral_robustness/quenched_endpoint_primary_production_20261205.log` and
  `…_primary_replay_20261205.log`, outside the production tree. These logs are committed whatever the
  outcome, including after an interruption that prevents a JSON receipt from being published.
- **Primary receipt (enforced by the runner).** The first `--verify` must write
  `reports/molecular_pair_spectral_robustness/quenched_endpoint_replay_primary.json`, and its result is
  the verdict: pass, `inconclusive`, or a recorded failure. It is committed as soon as it exists,
  whatever it says. Once it exists the runner refuses to overwrite it and accepts only replays whose
  report name contains `secondary`; each report records its role. A secondary replay never replaces
  the primary verdict. Unsuccessful production attempts, terminal records and inconclusive
  receipts are retained. A failure is not grounds for a new batch under this registration.

## 7. What a pass would and would not establish

A pass gives, for each fixed preparation, a strictly positive raw-minus-nominal sampled excursion
contrast at \(U=0\) on the registered finite grid. Continuity of the sampled contrast in the
propagation interaction \(U\) for a fixed preparation is an **analytical** argument (the unitary Duhamel
bound of the frozen protocol). The conditional implication, from opposite exact endpoint signs plus
continuity to an interior zero, is checked in Lean (`PairMotionCertificateComposition.lean`). Lean does not
construct or verify the physical evolution. With the certified negative retained contrast at \(U_0\),
this implies for **each** preparation some \(U_{c}\in(0,U_0)\) with zero contrast. It does **not** establish uniqueness,
monotonicity, a common crossover for the two preparations, an exact critical interaction, a reversal
of motion, a thermodynamic transition, or any infinite-volume statement. No intermediate-\(U\) scan,
other direction or field, or manuscript change is authorized by this registration.

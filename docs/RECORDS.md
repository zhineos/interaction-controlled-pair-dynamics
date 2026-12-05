# Registered records

The `.md` files at the repository root are the study's frozen records: protocols registered before each
run, run locks, preflights and audits written after it. They stay at the root because the sealed manifests
(`two_particle/*.sha256`) and the runners list them by root-relative path; moving or editing one would break
its seal. Superseded drafts and failed attempts are kept. Titles below are the files' own headings, which
sometimes use earlier working names.

The order follows the study. Each claim's protocol was registered before its outputs were opened.

## Benchmarks

| Record | Contents |
|---|---|
| [`TWO_PARTICLE_BLOCH_BENCHMARK.md`](../TWO_PARTICLE_BLOCH_BENCHMARK.md) | Two-electron square-lattice bound band and Bloch response |
| [`TRIANGULAR_PAIR_DYNAMICS_AUDIT.md`](../TRIANGULAR_PAIR_DYNAMICS_AUDIT.md) | Signed triangular-lattice bound-pair dynamics and the bounded low-field follow-up |

## Model, spectra and field preflight

| Record | Contents |
|---|---|
| [`MOLECULAR_PAIR_DYNAMICS_PROTOCOL.md`](../MOLECULAR_PAIR_DYNAMICS_PROTOCOL.md) | Zero-field protocol for the four-molecule network |
| [`MOLECULAR_PAIR_SPECTRUM_PREFLIGHT.md`](../MOLECULAR_PAIR_SPECTRUM_PREFLIGHT.md) | Zero-field pair spectrum preflight |
| [`MOLECULAR_PAIR_DISPERSION_AUDIT.md`](../MOLECULAR_PAIR_DISPERSION_AUDIT.md) | Zero-field bound-pair dispersion |
| [`MOLECULAR_PAIR_FIELD_PROTOCOL.md`](../MOLECULAR_PAIR_FIELD_PROTOCOL.md) | Bound pairs in an electric field: registered protocol |
| [`MOLECULAR_PAIR_FIELD_PREFLIGHT.md`](../MOLECULAR_PAIR_FIELD_PREFLIGHT.md) | Trajectory and coupling preflight, including the original and corrected units |

## Short-arc propagation and qualification

| Record | Contents |
|---|---|
| [`MOLECULAR_PAIR_SHORT_ARC_PROTOCOL.md`](../MOLECULAR_PAIR_SHORT_ARC_PROTOCOL.md) | Short-arc run registration and finite-packet preparation |
| [`MOLECULAR_PAIR_SHORT_ARC_RUN_LOCK.md`](../MOLECULAR_PAIR_SHORT_ARC_RUN_LOCK.md) | Propagation lock |
| [`MOLECULAR_PAIR_SHORT_ARC_AUDIT.md`](../MOLECULAR_PAIR_SHORT_ARC_AUDIT.md) | First short arc: the original nominal evolution, which failed its gates |
| [`MOLECULAR_PAIR_PROPAGATION_QUALIFICATION_PROTOCOL.md`](../MOLECULAR_PAIR_PROPAGATION_QUALIFICATION_PROTOCOL.md) · [audit](../MOLECULAR_PAIR_PROPAGATION_QUALIFICATION_AUDIT.md) | Bounded diagnosis of time step and spatial tail |
| [`MOLECULAR_PAIR_NOMINAL_QUALIFICATION_PROTOCOL.md`](../MOLECULAR_PAIR_NOMINAL_QUALIFICATION_PROTOCOL.md) · [audit](../MOLECULAR_PAIR_NOMINAL_QUALIFICATION_AUDIT.md) | Six-case qualification of the nominal arm |

## DYN-01: signed-hopping response

| Record | Contents |
|---|---|
| [`MOLECULAR_PAIR_RAW_REVERSAL_PROTOCOL.md`](../MOLECULAR_PAIR_RAW_REVERSAL_PROTOCOL.md) · [audit](../MOLECULAR_PAIR_RAW_REVERSAL_AUDIT.md) | Raw $b_2$ reversal at fixed magnitudes and $U_0$ |
| [`MOLECULAR_PAIR_MATCHED_REVERSAL_PROTOCOL.md`](../MOLECULAR_PAIR_MATCHED_REVERSAL_PROTOCOL.md) · [audit](../MOLECULAR_PAIR_MATCHED_REVERSAL_AUDIT.md) | Bandwidth-matched reversal (a separate arm) |

## DYN-02: within-arm interaction quench

| Record | Contents |
|---|---|
| [`MOLECULAR_PAIR_INTERACTION_QUENCH_PROTOCOL.md`](../MOLECULAR_PAIR_INTERACTION_QUENCH_PROTOCOL.md) · [audit](../MOLECULAR_PAIR_INTERACTION_QUENCH_AUDIT.md) | One-case method validation |
| [`MOLECULAR_PAIR_INTERACTION_QUENCH_PRODUCTION_PROTOCOL.md`](../MOLECULAR_PAIR_INTERACTION_QUENCH_PRODUCTION_PROTOCOL.md) · [audit](../MOLECULAR_PAIR_INTERACTION_QUENCH_PRODUCTION_AUDIT.md) | Production quench; [independent verifier](../two_particle/verify_molecular_pair_quench_production.py) |

## Crossed preparations: numerical attempts (not qualified)

These attempts to compare the arms from one common preparation by direct numerical propagation failed
their seam gates. They led to the certified route of DYN-03 and DYN-04 and remain on record.

| Record | Contents |
|---|---|
| [`MOLECULAR_PAIR_COMMON_PREPARATION_PROTOCOL.md`](../MOLECULAR_PAIR_COMMON_PREPARATION_PROTOCOL.md) · [audit](../MOLECULAR_PAIR_COMMON_PREPARATION_AUDIT.md) | Crossed-preparation pilot along $c$ at 0.20 meV: not qualified |
| [`MOLECULAR_PAIR_COMMON_PREPARATION_BOX_PROTOCOL.md`](../MOLECULAR_PAIR_COMMON_PREPARATION_BOX_PROTOCOL.md) · [audit](../MOLECULAR_PAIR_COMMON_PREPARATION_BOX_AUDIT.md) | Larger $128^2$ box: both seam gates still fail |

## DYN-03: certified common-preparation contrast at $U_0$

| Record | Contents |
|---|---|
| [`MOLECULAR_PAIR_SPECTRAL_ROBUSTNESS_PROTOCOL.md`](../MOLECULAR_PAIR_SPECTRAL_ROBUSTNESS_PROTOCOL.md) | Registered finite-grid observable certificate (frozen at registration, before execution) |
| [`MOLECULAR_PAIR_STATIC_CERTIFICATION_PILOT.md`](../MOLECULAR_PAIR_STATIC_CERTIFICATION_PILOT.md) · [extension](../MOLECULAR_PAIR_STATIC_CERTIFICATION_EXTENSION.md) | Static interval enclosures (no propagation) |
| [`MOLECULAR_PAIR_REDUCED_GENERATOR_PILOT.md`](../MOLECULAR_PAIR_REDUCED_GENERATOR_PILOT.md) · [`MOLECULAR_PAIR_WIDE_GENERATOR_PILOT.md`](../MOLECULAR_PAIR_WIDE_GENERATOR_PILOT.md) | Continuous four-band generator pilots |
| [`MOLECULAR_PAIR_FOUR_BAND_CERTIFICATION_DESIGN.md`](../MOLECULAR_PAIR_FOUR_BAND_CERTIFICATION_DESIGN.md) | Design of the validated four-band calculation |
| [`MOLECULAR_PAIR_FOUR_BAND_PRODUCTION.md`](../MOLECULAR_PAIR_FOUR_BAND_PRODUCTION.md) | Frozen production registration |
| [`MOLECULAR_PAIR_FOUR_BAND_CALLISTO_CONTINUATION.md`](../MOLECULAR_PAIR_FOUR_BAND_CALLISTO_CONTINUATION.md) · [`…_PARALLEL.md`](../MOLECULAR_PAIR_FOUR_BAND_CALLISTO_PARALLEL.md) · [`MOLECULAR_PAIR_CALLISTO_48H_EXTENSION.md`](../MOLECULAR_PAIR_CALLISTO_48H_EXTENSION.md) | Registered continuation of the interrupted run, scheduling-only parallel continuation and a per-fiber time extension (see [execution hosts](../README.md#execution-hosts)) |

Results: [retained-sign reduction](../reports/molecular_pair_spectral_robustness/retained_sign_reduction_20261201.json) and the [sign reducer](../two_particle/verify_molecular_pair_retained_sign.py).

## DYN-04: certified common-preparation contrast at $U=0$

| Record | Contents |
|---|---|
| [`MOLECULAR_PAIR_QUENCHED_ENDPOINT_PROTOCOL.md`](../MOLECULAR_PAIR_QUENCHED_ENDPOINT_PROTOCOL.md) | Registered mathematical protocol |
| [`MOLECULAR_PAIR_QUENCHED_ENDPOINT_REGISTRATION_DRAFT.md`](../MOLECULAR_PAIR_QUENCHED_ENDPOINT_REGISTRATION_DRAFT.md) | Unsealed draft, superseded |
| [`MOLECULAR_PAIR_QUENCHED_ENDPOINT_REGISTRATION.md`](../MOLECULAR_PAIR_QUENCHED_ENDPOINT_REGISTRATION.md) | Final executable registration, sealed by [`molecular_pair_quenched_endpoint_registration.sha256`](../two_particle/molecular_pair_quenched_endpoint_registration.sha256) before launch |

Results: [primary receipt](../reports/molecular_pair_spectral_robustness/quenched_endpoint_replay_primary.json), its [production](../reports/molecular_pair_spectral_robustness/quenched_endpoint_primary_production_20261205.log) and [replay](../reports/molecular_pair_spectral_robustness/quenched_endpoint_primary_replay_20261205.log) logs, and the [checkpoint manifest](../reports/molecular_pair_spectral_robustness/quenched_endpoint_production_20261205.sha256).

## Planning

| Record | Contents |
|---|---|
| [`MOLECULAR_PAIR_MANUSCRIPT_OUTLINE.md`](../MOLECULAR_PAIR_MANUSCRIPT_OUTLINE.md) | Early manuscript outline, under an earlier working title |
| [`MOLECULAR_PAIR_REFEREE_ROADMAP.md`](../MOLECULAR_PAIR_REFEREE_ROADMAP.md) | Revision and follow-up gates set during review |

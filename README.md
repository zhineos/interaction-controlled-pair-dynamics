# interaction-controlled-pair-dynamics

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/figures/overview-banner-dark.svg">
    <img src="docs/figures/overview-banner.svg" width="100%"
         alt="Four two-lobed molecules on a rhombus of hopping bonds. A blue-shaded triangle of the b1 family, and a vermillion-shaded triangle through the reversed b2 hopping, drawn dashed as minus h, whose loop product changes sign. A green pair sits on one molecule with a short excursion arrow, and a grey arrow marks the field along c. Beside it: Signed-hopping response, reversing one hopping orbit at fixed magnitudes and U reorders the pair's directional excursion; Interaction-controlled crossover, with the same initial state and only U changed, the certified contrast is at most minus 0.2769 at the molecular U0 and at least plus 0.463 at U equal to 0, so for each preparation some U star between 0 and U0 gives zero contrast.">
  </picture>
</p>

Registered protocols, solvers, verifiers, certificate receipts and a Lean 4 formalization for the paper *Interaction-Controlled Pair Dynamics in a Molecular Hubbard Model* (D. Souza). Part of the research programme *Geometry, Spectral Selection and Dynamics in Correlated Fermion Systems*, with [hubbard-spectral-moments](https://github.com/zhineos/hubbard-spectral-moments) and [hubbard-graph-theorems](https://github.com/zhineos/hubbard-graph-theorems).

Release v1.0.0 is archived on Zenodo as [doi:10.5281/zenodo.24863709](https://doi.org/10.5281/zenodo.24863709), with the numerical archives and the DYN-04 checkpoints that are too large for git.

## Results

Two electrons on a four-molecule Hubbard network, with a static field along $c$. The *nominal* arm has the computed hopping signs. In the *raw* arm the $b_2$ hopping orbit is reversed at fixed magnitudes and fixed repulsion $U_0$, so the triangle family through it changes sign while the $b_1$ family does not. The observable is the field-weighted, sampled peak-to-peak excursion of the pair over a short arc. It is neither the direction of motion nor a transport coefficient.

| Claim | Result | Status |
|---|---|---|
| **DYN-01** Signed-hopping response | Reversing one hopping orbit, at fixed magnitudes and $U_0$, increases the excursion along $a$ and decreases it along $c$ and the equal-drop diagonal, at both tested fields. Rescaling the reversed hoppings to restore the nominal bandwidth instead increases all three. | Verified: [protocol](MOLECULAR_PAIR_RAW_REVERSAL_PROTOCOL.md), [audit](MOLECULAR_PAIR_RAW_REVERSAL_AUDIT.md), [matched-bandwidth audit](MOLECULAR_PAIR_MATCHED_REVERSAL_AUDIT.md) |
| **DYN-02** Within-arm quench | Setting $U=0$ at field switch-on, each arm keeping its own interacting launch, reverses the raw-minus-nominal ordering in every direction at both fields. | Verified: [protocol](MOLECULAR_PAIR_INTERACTION_QUENCH_PRODUCTION_PROTOCOL.md), [audit](MOLECULAR_PAIR_INTERACTION_QUENCH_PRODUCTION_AUDIT.md), [verifier](two_particle/verify_molecular_pair_quench_production.py) |
| **DYN-03** Common preparation, $U=U_0$ | Both arms start from the *same* exact state. For each of the two common preparations, the raw-minus-nominal contrast along $c$ is at most $-77960490693667643/281474976710656000\approx-0.2769713$ meV Å. | Certified on the registered finite grid; production certificate independently replayed (512/512 slabs, 514/514 scores) and exact rational reduction reproduced, 2 Dec 2026: [protocol](MOLECULAR_PAIR_SPECTRAL_ROBUSTNESS_PROTOCOL.md), [sign reduction](reports/molecular_pair_spectral_robustness/retained_sign_reduction_20261201.json) |
| **DYN-04** Common preparation, $U=0$ | The same states propagated with $U=0$ give a certified positive contrast: $[0.463207, 0.463219]$ meV Å (nominal source) and $[0.520017, 0.520029]$ meV Å (raw source). | Certified on the registered finite grid, 5 Dec 2026; exact rational reduction independently replayed: [registration](MOLECULAR_PAIR_QUENCHED_ENDPOINT_REGISTRATION.md), [seal](two_particle/molecular_pair_quenched_endpoint_registration.sha256), [primary receipt](reports/molecular_pair_spectral_robustness/quenched_endpoint_replay_primary.json) |

**Crossover.** Each contrast is continuous in $U$, by a unitary Duhamel bound, so DYN-03 and DYN-04 give, for each preparation, at least one $U^*\in(0,U_0)$ at which the contrast vanishes. The propagation interaction alone reverses the ordering. The continuity argument is analytical. The implication from opposite signs and continuity to an interior zero is checked in Lean, which does not construct the physical evolution. Nothing is claimed about the location or uniqueness of the root, monotonicity in $U$, a common root for both preparations, a phase transition or infinite volume.

DYN-04 gates, all passed with wide margins: one-leg propagation error at most $2.32\times10^{-10}$ (gate $2\times10^{-7}$); widest packet-energy enclosure $2.50\times10^{-9}$ eV (gate $6\times10^{-6}$ eV); preparation allowance at most $4.91\times10^{-12}$ eV. The primary execution ran production and a read-only semantic replay on a qualified Apple M3 host, both exiting 0 within the approved budgets; the reduction to exact rationals reproduces the verdict.

## Layout

| Path | Contents |
|---|---|
| `manuscript/next_revision/` | The paper and its technical supplement (`paper2_common_preparation*.tex` and PDFs), the certificate methods, figures, the figure renderer, build and evidence scripts, and the Lean axiom record |
| `manuscript/latex/` | The frozen earlier review manuscript (within-arm launches only) and `frozen_model.json`: every signed hopping, orbital position and loop product of the three arms |
| `manuscript/` | Compact figure extract `figure_data.npz` with its schema, [`REPRODUCIBILITY.md`](manuscript/REPRODUCIBILITY.md) and `manuscript.sha256` |
| `MOLECULAR_PAIR_*.md`, `TRIANGULAR_*.md`, `TWO_PARTICLE_*.md` | Registered protocols, run locks, preflights, audits and final registrations, indexed by claim in [`docs/RECORDS.md`](docs/RECORDS.md). They stay at the root because the sealed manifests and runners list them by root-relative path |
| `two_particle/` | Model builders, solvers, interval kernels, runners, verifiers, exact-rational reducers, unit tests and the sealed manifests (`*.sha256`) |
| `reports/molecular_pair_spectral_robustness/` | Static and four-band certificates, qualification and execution records, logs, and the DYN-04 primary receipt and production manifest |
| `reports/` | Literature reviews cited by the manuscript's records |
| `bloch_math/lean/` | Lean 4 package: the analytical lemmas behind the manuscript ([theorem map](bloch_math/lean/PAIR_MOTION_VERIFICATION.md)) |
| `data/` (tracked part) | Crystal-structure inputs of the frozen model: `structures_manifest.csv` with each source's SHA-256, five structures of Hiramatsu et al. ([doi:10.1039/C4TC01701C](https://doi.org/10.1039/C4TC01701C)) from the Crystallography Open Database (`hiramatsu_2015_cod/`), and a lattice table of Schultz et al. ([doi:10.1016/0921-4534(93)90199-Z](https://doi.org/10.1016/0921-4534(93)90199-Z)). The rest of `data/` is on Zenodo |
| `tools/` | [`build_zenodo_package.py`](tools/build_zenodo_package.py): builds the authenticated archives of the Zenodo record |
| `ambient_cooling/`, `audit_geometry.py`, `validate_structures.py` | Structure and model provenance imported by the frozen model builders |
| `docs/` | [`RECORDS.md`](docs/RECORDS.md), the index of registered records; `figures/` holds this README's banner and its TikZ source |

## Reproduce and verify

The registered runs used CPython 3.13.11 with the 13 packages pinned in [`two_particle/molecular_pair_quenched_requirements.txt`](two_particle/molecular_pair_quenched_requirements.txt), for example:

```sh
uv venv --python 3.13.11 .venv
uv pip install --python .venv -r two_particle/molecular_pair_quenched_requirements.txt
source .venv/bin/activate
```

Run everything from the repository root. None of these commands propagates a physical state. Each was checked on a clean copy of this repository on 5 December 2026 (macOS arm64):

```sh
python -B -m two_particle.recheck_quenched_endpoint_scores reports/molecular_pair_spectral_robustness/quenched_endpoint_replay_primary.json
python -B -m unittest two_particle.test_quenched_endpoint_runner two_particle.test_molecular_pair_quenched_endpoint two_particle.test_molecular_pair_retained_sign two_particle.test_molecular_pair_four_band_defect two_particle.test_molecular_pair_four_band_production two_particle.test_molecular_pair_callisto_parallel
python -B manuscript/next_revision/render_paper2_figures.py
python -B manuscript/next_revision/build_paper2.py
shasum -a 256 -c --ignore-missing two_particle/*.sha256 manuscript/manuscript.sha256 manuscript/latex/latex.sha256 manuscript/next_revision/*.sha256
```

| Command | Expected |
|---|---|
| Exact-rational recheck of the DYN-04 receipt | `Rational re-reduction reproduced: certified-positive-quenched-contrasts`, in about 5 s |
| Unit and synthetic integration tests | 26 tests, OK |
| Figure renderer | All seven figures byte-identical to the tracked PDFs |
| Paper build (pdfLaTeX, three passes) | Both PDFs byte-identical to the tracked ones, with no overfull boxes or undefined references |
| Sealed manifests | 632 entries OK; entries for withheld files are skipped |

Lean: Lean 4.35.0 and the Mathlib commit pinned in `bloch_math/lean/lake-manifest.json`. Run `lake build` in `bloch_math/lean`, or audit every declaration against an existing pinned dependency cache:

```sh
python -B manuscript/next_revision/audit_paper2_lean.py /path/to/.lake/packages --out /tmp/lean_audit.json
```

The audit checks 67 declarations in 10 modules. Each depends only on `propext`, `Classical.choice` and `Quot.sound`, and the module records match [`paper2_lean_axioms_author_20261203.json`](manuscript/next_revision/paper2_lean_axioms_author_20261203.json).

## Data on Zenodo

The numerical archives (`data/`, 456 files, about 700 MB) and the 147 DYN-04 production checkpoints (8.0 GB) are too large for git. They are archived with a snapshot of this repository and the paper PDFs in the Zenodo record [doi:10.5281/zenodo.24863709](https://doi.org/10.5281/zenodo.24863709). Unpack both archives at the repository root; they restore the paths the code expects:

```sh
tar -xzf interaction-controlled-pair-dynamics-data-v1.0.0.tar.gz
tar -xzf interaction-controlled-pair-dynamics-dyn04-checkpoints-v1.0.0.tar.gz
```

Every unpacked file is listed with its SHA-256 in the sealed manifests (`two_particle/*.sha256`, `data/**/SHA256SUMS` and [`quenched_endpoint_production_20261205.sha256`](reports/molecular_pair_spectral_robustness/quenched_endpoint_production_20261205.sha256)); [`tools/build_zenodo_package.py`](tools/build_zenodo_package.py) authenticated them against those manifests before packing and checked every member after.

With the data archive unpacked, the read-only verifiers of DYN-02 and DYN-03 also run. Checked on a clean copy on 5 December 2026:

```sh
python -B -m two_particle.verify_molecular_pair_quench_validation
python -B -m two_particle.verify_molecular_pair_quench_production
python -B -m two_particle.verify_molecular_pair_retained_sign
```

| Verifier | Expected |
|---|---|
| DYN-02 one-case validation | `Verified one-case verdict: True`, in a few seconds |
| DYN-02 production | `Verified 18 passing cases out of 18`, in a few seconds |
| DYN-03 retained sign | `All checkpoint residuals and 514 packet scores reproduced`, and a contrast upper bound of $-77960490693667643/281474976710656000$ meV Å for both sources, in about 4.5 min |

With both archives unpacked, every entry of every sealed manifest checks except the six private files listed below, and the two superseded synthetic records described under [Provenance](#superseded-records).

## Not published

Review correspondence and research notes stay private. The DYN-04 registration seal lists three dated review receipts under `docs/reviewer/`, and `manuscript/manuscript.sha256` lists three research notes; their hashes stay in the manifests. The DYN-04 runner refuses to start without the bound receipts, so a public copy cannot repeat the registered execution. It can recheck the receipt exactly.

## Provenance and frozen records

On 5 December 2026 these files were copied byte for byte from the author's private working repository. That repository also holds unrelated working material. Apart from the material withheld above, the file set is closed under Python imports, sealed manifests and the manuscript's references.

Frozen records (sealed files, logs, receipts and dated reports) are kept unchanged, including failed gates, interruptions and superseded attempts. Amendments go in new, dated files. Some of these records therefore use earlier working names or record absolute paths on the machines that produced them; *Paper II* is this paper.

### Execution hosts

Many records, and some file names, mention **Callisto**: the author's Linux x86_64 workstation, which ran the DYN-03 four-band production (registered continuation, parallel scheduling and time-extension records are in [`docs/RECORDS.md`](docs/RECORDS.md#dyn-03-certified-common-preparation-contrast-at-u_0)). That certificate does not rest on the host: an independent reviewer replayed the production certificate in their own pinned Linux environment (512/512 slabs, 514/514 scores) and reproduced the exact rational sign reduction.

On 3 December 2026, during qualification for DYN-04, Callisto failed a concurrent-read integrity test: intermittent byte disagreement under concurrent access, which persisted after a memory test (14 of 144 reads bad). It was withdrawn as a host ([failure record](reports/molecular_pair_spectral_robustness/QUENCHED_ENDPOINT_CALLISTO_QUALIFICATION_FAILURE_20261203.md)). DYN-04 ran instead on the author's Mac (Apple M3, macOS arm64), which passed the same diagnostic (0 of 576 reads bad). To make replay portable, candidate generation was rewritten without BLAS. The Mac qualification and a cross-platform replay on Linux x86_64 by the independent reviewer then matched digest for digest. The [final registration](MOLECULAR_PAIR_QUENCHED_ENDPOINT_REGISTRATION.md) records the change of host. No scientific gate changed.

### Superseded records

- The synthetic qualification manifests `quenched_endpoint_callisto_synthetic_20261202.sha256` and `quenched_endpoint_mac_synthetic_20261204.sha256` predate the change to BLAS-free candidate generation, so their entry for `two_particle/molecular_pair_quenched_jobs.py` no longer matches. The qualification that DYN-04 used, `quenched_endpoint_mac_synthetic_20261204b`, matches.

The reviews cited here are independent AI-assisted reviews and computational replays, not human peer review; see the paper's Acknowledgments.

## Citation and license

Author: D. Souza (ORCID [0000-0003-2671-9227](https://orcid.org/0000-0003-2671-9227)). Cite the paper and this repository: release v1.0.0, [doi:10.5281/zenodo.24863709](https://doi.org/10.5281/zenodo.24863709); see [`CITATION.cff`](CITATION.cff). Licensed under Apache-2.0 (see [`LICENSE`](LICENSE)), as for the other repositories of the programme.

# Reproducibility package for scientific review

## Included in this local package

- [Manuscript draft](draft.md) and [supplement](supplement.md).
- Four vector figures (`figures/*.svg`) and 600-dpi previews
  (`figures/*.png`).
- `figure_data.npz` and [its schema and source digests](figure_data.json).
  The compact extract stores the plotted spectra, sampled upper
  free caps and certified gaps, short direction cuts, all 257
  forecast and interacting/quenched outputs, excursions, contrasts,
  and allowances. Original data in the extract keep eV and eV Å;
  the plotting script converts to the units shown on the axes.
- [Read-only figure builder](../two_particle/plot_molecular_pair_manuscript.py),
  [read-only production scorer](../two_particle/verify_molecular_pair_quench_production.py),
  and [package checksums](manuscript.sha256).

The full numerical archives remain local under `data/` and
are intentionally not duplicated in this compact package.
Their paths and checked manifests are recorded in
`figure_data.json`. The compact extract is sufficient to draw
the four figures, but not to repeat solver-level checks, certify
initial-state properties, or recover full relative states.
No private notes or correspondence are included. Nothing
has been uploaded or submitted.

## Verify without new simulations

From the `structure-to-hamiltonian-validation/` root:

```sh
shasum -a 256 -c manuscript/manuscript.sha256
python3 -B -m two_particle.verify_molecular_pair_quench_validation
python3 -B -m two_particle.verify_molecular_pair_quench_production
```

Omit the production verifier's `--seal` option for a read-only
review. The above verifiers load saved data; they do not run
an evolution. The production verifier independently checks
initial reductions, current integration, energy references,
spot-state discrepancies and numerical allowances, and
reconstructs all 12 comparisons. The assembly pass also
independently rescored all nominal, raw and matched archive
traces from saved stage arrays. Figure extraction verifies
the underlying manifests before loading arrays, reintegrates
all 36 reference currents on their microstep grids, and
checks the extrema, contrast and allowance calculations
against the sealed quench ledger. This is not independent
physical repetition of every simulation.

To regenerate the figures directly from the verified local archives,
choose a fresh output directory:

```sh
python3 -B -m two_particle.plot_molecular_pair_manuscript \
  --outdir /path/to/new/review-figures
```

To reproduce the four figures from the compact extract alone
within this repository (the full raw numerical archives are
not needed in this mode):

```sh
python3 -B -m two_particle.plot_molecular_pair_manuscript \
  --from-extract manuscript \
  --outdir /path/to/new/review-figures
```

The extraction uses the archived high-resolution \(\Gamma
\rightarrow X\rightarrow S\rightarrow Z\rightarrow\Gamma\)
path data for Fig. 2, not a new eigenvalue calculation. Field
lines in Fig. 3 are the qualified \(64^2\) Peierls
current integrals, and Fig. 4 uses the common-grid comparison
with the exact pilot reference linked for nominal diagonal
0.20 meV. Figure rendering uses Matplotlib's noninteractive
Agg backend and no network services. The review build used
Python 3.13.11, NumPy 2.3.1, SciPy 1.18.0, Matplotlib
3.10.5 and threadpoolctl 3.6.0 on macOS arm64; the production
records also pin the original compiler flags and source hashes.
Rendering under a different font or Matplotlib version may
change the image bytes without changing panel values. On
this build all eight vector and preview files regenerated
byte-for-byte from the compact extract.

## Full reproducibility inputs retained locally

| Stage | Full archive relative to project root | Pinned entry point |
|---|---|---|
| Square benchmark | `data/two_particle_bloch/` | [`square_benchmark.sha256`](../two_particle/square_benchmark.sha256) |
| Signed triangular benchmark and bounded low-field follow-up | `data/triangular_pair_dynamics/` | [`triangular_benchmark.sha256`](../two_particle/triangular_benchmark.sha256) |
| Molecular signs and spectra | `data/molecular_pair_dynamics/preflight/` · `data/molecular_pair_dynamics/zero_field/` | [`molecular_pair_spectrum.sha256`](../two_particle/molecular_pair_spectrum.sha256) |
| Original and corrected field preflight | `data/molecular_pair_dynamics/field_preflight_initial_units/` · `data/molecular_pair_dynamics/field_preflight/` | [`molecular_pair_field_preflight.sha256`](../two_particle/molecular_pair_field_preflight.sha256) |
| Finite-packet registration and failed original nominal evolution | `data/molecular_pair_dynamics/short_arc/packet_registration/` · `data/molecular_pair_dynamics/short_arc/evolution/` | [`molecular_pair_short_arc.sha256`](../two_particle/molecular_pair_short_arc.sha256) |
| Bounded time diagnosis and spatial tail | `data/molecular_pair_dynamics/short_arc/propagation_qualification/` | [`molecular_pair_propagation_qualification.sha256`](../two_particle/molecular_pair_propagation_qualification.sha256) |
| Qualified nominal | `data/molecular_pair_dynamics/short_arc/nominal_qualification/` | [`molecular_pair_nominal_qualification.sha256`](../two_particle/molecular_pair_nominal_qualification.sha256) |
| Raw | `data/molecular_pair_dynamics/short_arc/raw_reversal/` | [`molecular_pair_raw_reversal.sha256`](../two_particle/molecular_pair_raw_reversal.sha256) |
| Bandwidth-matched | `data/molecular_pair_dynamics/short_arc/matched_reversal/` | [`molecular_pair_matched_reversal.sha256`](../two_particle/molecular_pair_matched_reversal.sha256) |
| One-case quench validation | `data/molecular_pair_dynamics/short_arc/quench_validation/` | [`molecular_pair_quench_validation.sha256`](../two_particle/molecular_pair_quench_validation.sha256) |
| Production quench and startup interruption | `data/molecular_pair_dynamics/short_arc/quench_production/` · `data/molecular_pair_dynamics/short_arc/quench_production_startup_interruption/` | [`molecular_pair_quench_production.sha256`](../two_particle/molecular_pair_quench_production.sha256) |

These entry points pin the original protocols, audit reports,
source, local data checksums and recovery records. The
original failed numerical gates and operational interruptions
are not substituted by later successful records. Do not use
this reproduction guide as an instruction to rerun physical
simulations or to share the full local archive.

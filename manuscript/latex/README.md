# Journal-neutral LaTeX review package

- `interaction_controlled_pair_motion.tex`: two-column manuscript,
  with four numbered vector figures and numbered equations.
- `interaction_controlled_pair_motion_supplement.tex`: separate
  technical supplement with numbered tables and equations.
- `references.tex`: numbered references with DOI links, including the
  earlier triangular-lattice studies and solver citations.
- `authors.tex`: editable byline, **D. Souza**, matching the companion
  Hubbard spectral moments manuscript. No affiliation is listed there.
- `figures/`: four main vector figures, the supplement's quenched traces,
  and diagnostic plots for the crossed-preparation seam.
- `frozen_model.json`: complete signed hopping entries, orbital
  positions and loop inventory for the nominal, raw and matched models.
- `directional_curvature.json`: archived pole and truncated pair-model
  curvature stencils; the generated `.tex` fragments typeset the static
  comparison and the absolute excursions.
- `sampled_observables.json`: archived scored traces, microstep sampling
  comparison, and exact-pole versus truncated packet forecasts.
- `lean/` in the source ZIP: theorem statements, verification guide,
  and pinned Lean/Lake files. Not needed to compile the PDFs.

## Compile

Extract the entire source bundle, including the `figures/` directory.
With Python 3 and a standard TeX Live or MacTeX `pdflatex` on `PATH`, run
from the extracted folder:

```sh
python3 build.py
```

This produces `interaction_controlled_pair_motion.pdf` and
`interaction_controlled_pair_motion_supplement.pdf`. The script uses
three passes, checks for undefined citations or references and
overfull boxes, and keeps LaTeX intermediates in a temporary directory.
No BibTeX, publisher class, shell escape, or network is required.
On the same TeX installation, the original and freshly extracted source
bundle produce byte-identical PDFs.
Alternatively, run `pdflatex -halt-on-error` on each `.tex` file
at least twice from this folder.

## Numerical provenance

This package is a revision of the scientific review draft. The four main
figures were rendered from the checksum-verified
compact extract, using the same plotting functions as the earlier
SVG and PNG figures. In the full repository, regenerate the vector
assets from the project root with:

```sh
python3 -B -m manuscript.latex.prepare_figure_pdfs
python3 -B -m two_particle.prepare_molecular_pair_revision
python3 -B -m two_particle.plot_molecular_pair_common_preparation_box
```

See `manuscript/REPRODUCIBILITY.md` in that repository for the archived
inputs, original checksums, and read-only scientific scorers. The
source bundle does not contain or require the private production archives
to compile. The original numerical production data were not changed.
The separately registered crossed-preparation pilot and \(128^2\)
follow-up do not qualify under the retained-interaction seam gate.

In the full repository, `python3 manuscript/latex/package_sources.py`
rebuilds the ZIP from an explicit file inventory.

# Paper II — manuscript

[Manuscript](paper2_common_preparation.pdf) · [Technical supplement](paper2_common_preparation_supplement.pdf) · [LaTeX source](paper2_common_preparation.tex) · [Supplement source](paper2_common_preparation_supplement.tex)

This is one coherent paper. It integrates directional dynamics, the within-arm quench, the certified negative retained-interaction contrast for two common preparations, and the certified positive common-preparation \(U=0\) endpoint (DYN-04, 5 December 2026; independently replayed by exact rational reduction). Together they give the common-preparation crossover theorem: for each source, at least one \(U^*\in(0,U_0)\) with zero sampled contrast, with no uniqueness, location, monotonicity or common-root claim. See the [result review](../../docs/reviewer/DYN04_RESULT_REVIEW_20261205.md).

The [3 December status archive](../../docs/reviewer/paper2_status_20261203.tar.gz), the [exact sign report](../../reports/molecular_pair_spectral_robustness/retained_sign_reduction_20261201.json), and the [frozen manuscript](../latex/README.md) remain unchanged. The reviewer verified that archive and inspected its PDF; their environment lacked `pdflatex.fmt` for a rebuild. The new manuscript and supplement have been compiled locally, not independently rebuilt.

## Read and rebuild

From the repository root, build both PDFs with:

```sh
python3 -B manuscript/next_revision/build_paper2.py
```

This requires a working pdfLaTeX installation (e.g. TeX Live or MacTeX with the pdfLaTeX format, Latin Modern, and the packages in the preamble). The revision uses the frozen byline, bibliography and tables under `manuscript/latex/`. All seven figures are embedded vector PDFs; no numerical archives or plotting packages are required to typeset the paper.

To regenerate all seven figures, use `python3 -B -m manuscript.next_revision.render_paper2_figures` before building. The plotter needs Python 3.11+, NumPy, Matplotlib, and pdfLaTeX with Libertinus and `libertinust1math`. It authenticates the compact figure and [seam](seam_figure_data_128.json.sha256) extracts and exact sign report. It does not evolve any state or open a full-space archive. The figures follow the Zhineos companion papers' Libertinus, Okabe–Ito palette and inward-tick axes. The forecast residual panels show min–max spans over the original scores, not confidence intervals. The quench panels compare two discrete propagation settings, and Fig. 5 (`figures/fig5_common_preparation_endpoints.pdf`) shows the one-sided retained-interaction bound and the certified \(U=0\) intervals for both common sources, with nothing interpolated between them.

See the [minor-revision evidence guide](../../docs/reviewer/PAPER2_MINOR_REVISION_EVIDENCE_20261203.md) for reproduction commands and the distinction between independent replay and author-side verification.

## Release decision

- **Decided (5 December 2026):** the preferred integrated release, including the common-preparation crossover. Both fixed sources passed the independently replayed \(U=0\) certificate under the sealed registration ([registration](../../MOLECULAR_PAIR_QUENCHED_ENDPOINT_REGISTRATION.md)). The retained-only fallback is no longer needed.
- **No intermediate-\(U\) scan.** Locating the crossover is a separate research question.
- **Next:** the final manuscript review, then a public `molecular-pair-dynamics` repository with a reproducibility package, then arXiv and PRB.

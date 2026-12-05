# Molecular-pair supplement: unpopulated revision

[LaTeX template](molecular_pair_certificate_supplement.tex) · [PDF proof](molecular_pair_certificate_supplement.pdf). This is result-independent preparation, not a replacement for the [frozen manuscript](../latex/README.md), and contains no finite-density, materials, or many-body follow-up.

The table macros `\Pending` and `\Gated` are intentional:

1. After Callisto reaches a terminal state, retain the complete ancestry and immutable hashes. A partial or failed batch keeps the retained verdict unfilled or explicitly inconclusive; do not infer a sign from static enclosures alone.
2. Populate the retained table only from the complete frozen semantic replay and independently verified rational reduction (512 slabs and 514 scores, both arms and both common sources). Static enclosures are prerequisites, not experimental results.
3. Populate the \(U=0\) table only after **both** retained signs independently pass, a separate execution registration is sealed, and the endpoint independently passes. The earlier *fixed-within-arm* quench is not an entry in this table.
4. Include the crossover conclusion only for a source with independently enclosed opposite signs. Neither uniqueness nor the same root for both sources follows. Keep the historical seam failures and recovery records unchanged in all outcomes.

The [closure guide](../../reports/molecular_pair_spectral_robustness/CERTIFICATE_CLOSURE_PREPARATION.md), [active registration index](../../docs/ACTIVE_REGISTRATIONS.md), and [evidence index](../../docs/CLAIMS_AND_EVIDENCE.md#two-electron-dynamics) identify the evidence to bind. Build with `pdflatex -interaction=nonstopmode -halt-on-error -output-directory=/path/to/build molecular_pair_certificate_supplement.tex` (two passes if needed).

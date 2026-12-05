# Pair-motion formal verification

Lean `v4.35.0`, Mathlib commit `56a005855ea17e0b0958f73ec801ae140b0a1679`;
the Lake manifest pins transitive dependencies. Run `lake build` in
this directory. A clean project build against the pinned cached dependencies
passed. The modules print the transitive axiom dependencies of
the thirteen foundation theorems and eight additional analytical
theorems. Only `propext`, `Classical.choice` and `Quot.sound` were reported;
no `sorryAx` or project axioms.

| Manuscript statement | Lean theorem |
| --- | --- |
| Contact projector is Hermitian and idempotent | `contactProjector_selfAdjoint`, `contactProjector_idempotent` |
| Product-basis binomial contact moments | `contact_binomial` |
| Quadratic and cubic contact elements | `contact_two`, `contact_three` |
| Real sign-only changes preserve the full quadratic moment for symmetric hopping | `contact_two_real_magnitudes` |
| Rephasing by site signs preserves every closed path product | `cycle_rephase` |
| Evolution of both marginals for a coefficient matrix acted on by product unitaries | `marginal_plus`, `marginal_minus` |
| Uniform error doubled when converting traces to sampled excursions | `excursion_lipschitz` |
| Sampled excursions of continuous sample functions are continuous | `excursion_continuous` |
| Opposite exact signs of a continuous sampled contrast force an interior zero | `sampled_crossover` |
| Duhamel norm estimate from the integral identity and pointwise integrand bound | `duhamel_bound` |

| Additional check | Lean theorem |
| --- | --- |
| Product rule maps a Schrödinger solution to the transformed equation when the frame operator identity holds | `gauge_propagation` |
| Scalar-to-Peierls donor phase and the sign of the bond derivative | `peierls_phase_factorization`, `peierls_bond_deriv` |
| The commutator term in the energy derivative cancels by cyclicity; integrating the explicit energy derivative gives work for the stated current normalization | `mechanical_energy_deriv`, `mechanical_work` |
| Integrating the product of a forward and inverse propagator gives the interaction-frame Duhamel identity | `duhamel_interaction_frame` |
| One-axis interpolation with the second-derivative pad and two-axis composition | `mesh_linear_upper`, `mesh_bilinear_upper` |

The gauge result maps an already differentiable solution; it does not
prove existence of the flow. The work result assumes the density-matrix
commutator equation and the stated bond-current normalization. The mesh
lemmas certify the interpolation algebra from specified derivative bounds,
not the numerical derivative bounds, the rank-four min--max argument,
or interval enclosures for the quoted gaps.

These are mathematical checks, not numerical certificates. For
`sampled_crossover`, continuity of each exact sample as a function of
the propagation interaction and strict endpoint signs are hypotheses.
The interaction-frame identity starts from the two differential
equations but does not construct their solutions or establish the
pointwise unitary integrand bound for the registered Hamiltonian.
The formalization does not resolve any endpoint sign with validated
numerics, or infer uniqueness.
Likewise, `cycle_rephase` proves invariance under rephasing, not the
converse classification of sign assignments by cycle products.

Next formal work: derive parameter continuity for the finite-dimensional
unitary evolution (with a fixed preparation), prove the Schur/contact
reduction, and connect refined Schrödinger residual enclosures to
contrast error budgets first on a small benchmark.

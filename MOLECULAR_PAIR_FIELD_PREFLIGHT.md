# Molecular pair transport: trajectory and coupling preflight

**The short-arc forecast is direction dependent.** At common \(U\)
and field drop \(F\), the raw \(b_2\) sign reversal increases the
predicted \(a\)-axis excursion by **6.0%**, but decreases it by
**11.9%** along \(c\) and **8.9%** along the equal-drop diagonal.
The small full-zone bandwidth of the raw model does not imply
smaller motion in every direction.

## Qualified short arcs

These are exact-dispersion, adiabatic forecasts for the lowest
bound singlet starting at \(\Gamma\), over \(0\le s\le1/8\).
The entries are \(F\) times the longitudinal peak-to-peak
excursion, in **meV Å**. Divide by the later choice of \(F\) in
meV to obtain Angstroms. The signed endpoint displacement is
opposite the field in every arm on this arc.

| Direction | Nominal | Raw \(b_2\) reversal | Bandwidth-matched reversal |
|---|---:|---:|---:|
| \(a\) | 5.529 | 5.863 | 9.797 |
| \(c\) | 17.689 | 15.589 | 25.936 |
| Equal-drop diagonal | 17.584 | 16.027 | 26.694 |

All nine short centerlines passed. The guarded gap from rank 1
to rank 2 is **17.81–38.75 meV** after the sampling allowance.
At the diagonal endpoint the signed transverse *dispersion*
contributions, on the same scale, are \(-5.156,-3.720,-6.150\)
meV Å for nominal/raw/matched, respectively. The axial transverse
dispersion is zero to numerical precision. The diagonal values
are not predictions of total transverse motion when Berry terms
or interband transfer contribute.

## Full cycles require a multiband forecast

The lowest two levels coincide to numerical precision halfway
through every full path, at \(X\), \(Z\), or \(S\) depending on
direction. The four-band group remains isolated from the continuum.
Its overlap and reciprocal sewing checks pass, but **none of the
full cycles qualifies for a single-band forecast**. No population
transfer or dissociation was simulated. The full-cycle ranked
energy ranges are spectral data only. For example, nominal ranges
along \(a\), \(c\) and the diagonal are 13.055, 37.369 and
37.885 meV, respectively.

The smallest short-arc field-planning scale is about **0.413 meV**
per nonzero primitive-axis drop. It comes from the raw diagonal
internal coupling and guarded gap at the protocol's diagnostic
ratio of 0.05. It is not a selected field or an adiabatic
probability bound. The corresponding whole-group diagnostic
scales are much larger; suppressing dissociation and remaining
in one bound band are different requirements.

## Checks and stopping point

- Refining the relative grid changes the energies by at most
  \(1.0\times10^{-13}\) eV and the projected operator or
  out-of-group norms by at most \(7.3\times10^{-12}\) eV.
  The minimum fine-path squared principal overlap is 0.99999755;
  the largest reciprocal sewing error is \(2.8\times10^{-13}\).
  An independent physical Bloch finite difference matches the
  covariant derivative to \(8.2\times10^{-11}\) eV. A static open
  \(2\times2\) check of a dimensionless diagonal phase of 0.173
  matches the two-electron Peierls matrix to site-unitary
  conjugation within \(4.9\times10^{-16}\) eV.
- The **first velocity-integral check failed**: using a cycle
  fraction as a radian phase understated the integral by
  \(2\pi\), with maximum discrepancy 0.02245 eV Å. The correction
  uses \(ds/dt=F/(\pi\hbar)\). Replaying the unchanged numerical
  archive reduces the maximum discrepancy to
  \(3.51\times10^{-9}\) eV Å. Every saved spectrum, coupling and
  link array is identical before and after the replay; the
  original protocol and failed checks remain archived.

**Stop after preflight.** A later run must register the two common
field drops and finite-width preparation, verify the occupied
momentum tube, and freeze its packet-averaged forecast before
propagation. Numerical displacement errors for the raw \(a\)-axis
test must be small compared with the 0.334 meV Å scaled contrast.
Any full-cycle prediction should retain the four-band dynamics,
with bound-group survival reported separately from redistribution
within the group.

![Short-arc longitudinal forecasts and full-cycle internal gaps](two_particle/figures/molecular_pair_field_preflight.png)

## Scope and reproduction

This is the static A–B preflight in the
[field protocol](MOLECULAR_PAIR_FIELD_PROTOCOL.md). It uses exact
secular poles at the frozen common \(U=2.36119564\) eV. The
[zero-field audit](MOLECULAR_PAIR_DISPERSION_AUDIT.md), including
the failed all-band cubic gate, is unchanged. No field strength is
registered here and no state was evolved in time.

The derivative matrix includes unwrapped intra-cell donor positions.
Its projected matrix elements were compared across relative boxes
after aligning the four-state subspaces. Along the momentum path,
neighbor links connect the physical orbital frames. Reciprocal
closure was checked with both the half-reciprocal relabeling of
the relative basis and the donor phases, not by comparing raw
eigensolver columns.

From the project root with a fresh `field_preflight/` directory:

```sh
python3 -B -m two_particle.check_molecular_pair_field
python3 -B -m two_particle.plot_molecular_pair_field
```

The [manifest](two_particle/molecular_pair_field_preflight.sha256)
pins the protocol, report, runners, plot and archive manifest.
The archive `data/molecular_pair_dynamics/field_preflight/`
retains the exact energies, contact vectors, internal and
out-of-group matrix diagnostics, and the full overlap and polar
links, on both relative grids. The link matrices transform
with the chosen local bound-state frames and can be used
without assigning branches through a degeneracy.
With a fresh output directory, `--replay-units` regenerates
the corrected forecasts without diagonalization from
`data/molecular_pair_dynamics/field_preflight_initial_units/`.

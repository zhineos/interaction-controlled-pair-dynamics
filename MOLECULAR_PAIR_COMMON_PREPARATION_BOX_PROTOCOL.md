# Larger-box follow-up: crossed preparations, \(c\) at 0.20 meV

Only the two failed retained-\(U\) crossed arms are eligible. Start and
stop this registration at \(128^2\) (two packet nodes per axis, 4096 CF4
steps, physical Peierls gauge, original 257 scoring times). No automatic
rescue beyond \(128^2\); a further size needs a new registration based on
the measured tail and computational cost. Do not repeat the native or
quenched solves and do not scan \(U\). Preserve all original failed gates.

Reconstruct the **source** Hamiltonian's native lowest singlet on the
requested grid, using the original packet and phase rule. First replay
the \(64^2\) source initialization and require agreement with its sealed
array to \(10^{-11}\) in max absolute entry, and exact node and weight
identity. A different momentum grid is a different representation of
the same preparation rule. Never project, phase-adjust, or renormalize
the source state using the **receiving** Hamiltonian. The receiving
spectral projector is diagnostic only and is applied to copies.

Retain peak **total** relative seam \(<10^{-7}\), maximum norm drift
\(<10^{-9}\), and direct-current discrepancy \(<10^{-10}\) eV Å.
Use the receiving mechanical energy at \(s=0\). For the displacement
allowance keep the original time, packet and gauge sensitivities; replace
the old box term by the measured \(64^2\)-to-\(128^2\) difference and
take the larger work and current-integration differences. Use the
unchanged 5% of the frozen raw forecast contrast as the trace allowance
limit. Combine native and crossed trace allowances as in the original
protocol. The earlier lower-grid failures are not turned into passes.
Even if a crossed arm qualifies, comparison to the archived native arm
would be a **cross-resolution** test of a common preparation rule, not
two literal evolutions of the same \(128^2\) vector. If a strict
same-grid confirmation is needed, register the native controls separately.

At every scored time report total seam and RMS, energy and current.
At scored indices \(0,16,32,64,128,192,256\) separately reconstruct
the receiving upper group and its orthogonal complement on \(128^2\).
Compute radial distributions and seam masses using the same physical
metric as the total state, and likewise from the archived \(64^2\)
source and receiver-final states **if available** (the crossed pilot
did not save final wavefunctions, so its initial reconstruction and
total seam and RMS traces are the comparison). Radial distributions
are unnormalized component probabilities; use component conditional
RMS and quantiles only when component mass is nonzero. Total
probability is not the pointwise sum of component probabilities:
retain their real interference term. Estimate relative \(c\)-axis
travel scales from sampled derivatives of the free bands and a
uniform kinetic derivative bound times the arc duration, not as
a rigorous localization bound on the interacting tail.

RMS and both band occupations are **diagnostics only**. The original
native-pair RMS threshold does not apply to crossed preparations.
If either case fails, report the qualified and unqualified rows
separately; do not start the interaction scan. No sign is an
acceptance gate. Run to a fresh `common_preparation_c_box128/` archive.

import PairMotionAdiabaticGroup
import PairMotionCertificateComposition
import Mathlib.Analysis.InnerProductSpace.Continuous
import Mathlib.LinearAlgebra.Matrix.Kronecker

/-! The algebra of the factorized free endpoint, and parameter
continuity inputs for a fixed preparation. Uniqueness of the
finite-dimensional propagators and the physical-gauge model are
not reconstructed here. -/

set_option autoImplicit false
open scoped Kronecker Matrix InnerProductSpace
open Matrix Set MeasureTheory

namespace PairMotion.EndpointDynamics

section Free
variable {n m : Type*} [Fintype n] [Fintype m] [DecidableEq n] [DecidableEq m]

theorem tensor_kronecker_sum (h L : Matrix n n ℂ) (g R : Matrix m m ℂ) :
    (h ⊗ₖ (1 : Matrix m m ℂ) + (1 : Matrix n n ℂ) ⊗ₖ g) * (L ⊗ₖ R) =
      (h*L) ⊗ₖ R + L ⊗ₖ (g*R) := by
  rw [add_mul, ← mul_kronecker_mul, ← mul_kronecker_mul, Matrix.one_mul, Matrix.one_mul]

/-- Matrix-entry product rule for two independent time-dependent
legs. No assumption about commutation at different times. -/
theorem tensor_has_deriv (L : ℝ → Matrix n n ℂ) (R : ℝ → Matrix m m ℂ)
    (h : Matrix n n ℂ) (g : Matrix m m ℂ) (c : ℂ) (t : ℝ)
    (left : ∀ i j, HasDerivAt (fun s => L s i j) ((c • (h*L t)) i j) t)
    (right : ∀ i j, HasDerivAt (fun s => R s i j) ((c • (g*R t)) i j) t)
    (i j : n × m) :
    HasDerivAt (fun s => (L s ⊗ₖ R s) i j)
      ((c • ((h ⊗ₖ (1 : Matrix m m ℂ) + (1 : Matrix n n ℂ) ⊗ₖ g) *
        (L t ⊗ₖ R t))) i j) t := by
  rcases i with ⟨i₁,i₂⟩
  rcases j with ⟨j₁,j₂⟩
  rw [tensor_kronecker_sum, smul_add, ← smul_kronecker, ← kronecker_smul]
  change HasDerivAt ((fun s => L s i₁ j₁) * (fun s => R s i₂ j₂)) _ t
  simpa only [Matrix.add_apply, kronecker_apply] using (left i₁ j₁).mul (right i₂ j₂)

omit [DecidableEq n] in
/-- The other leg cancels exactly for a unitary factor. The corresponding
claim is not assumed for a numerical approximate unitary. -/
theorem left_marginal (Z : Matrix n m ℂ) (L : Matrix n n ℂ) (R : Matrix m m ℂ)
    (hu : R*Rᴴ=1) :
    (L*Z*R)*(L*Z*R)ᴴ = L*(Z*Zᴴ)*Lᴴ := calc
  _ = L*Z*(R*Rᴴ)*Zᴴ*Lᴴ := by simp [conjTranspose_mul, Matrix.mul_assoc]
  _ = _ := by simp [hu, Matrix.mul_assoc]

omit [DecidableEq m] in
theorem right_marginal (Z : Matrix n m ℂ) (L : Matrix n n ℂ) (R : Matrix m m ℂ)
    (hu : Lᵀ * (Lᵀ)ᴴ=1) :
    (L*Z*R)ᵀ*((L*Z*R)ᵀ)ᴴ = Rᵀ*(Zᵀ*(Zᵀ)ᴴ)*(Rᵀ)ᴴ := by
  rw [Matrix.transpose_mul, Matrix.transpose_mul, ← Matrix.mul_assoc]
  exact left_marginal Zᵀ Rᵀ Lᵀ hu

end Free

section TraceNorm
variable {n : Type*} [Fintype n]
local notation "Mat" => Matrix n n ℂ

/-- Trace-norm transfer with the standard two-sided trace-ideal bounds
and adjoint invariance as hypotheses. `mass` is `Tr ρ` when `ρ ≥ 0`.
The approximate propagator need not be exactly unitary. -/
theorem trace_norm_propagator_error (traceN opN : Mat → ℝ) (U V ρ : Mat)
    (ε mass : ℝ) (hε : 0 ≤ ε) (hm : 0 ≤ mass)
    (triT : ∀ X Y, traceN (X+Y) ≤ traceN X+traceN Y)
    (triO : ∀ X Y, opN (X+Y) ≤ opN X+opN Y)
    (nonneg : ∀ X, 0 ≤ opN X)
    (left : ∀ X Y, traceN (X*Y) ≤ opN X*traceN Y)
    (right : ∀ X Y, traceN (X*Y) ≤ traceN X*opN Y)
    (adj : ∀ X, opN Xᴴ=opN X) (neg : ∀ X, opN (-X)=opN X)
    (one : opN U=1) (err : opN (U-V)≤ε) (positive : traceN ρ=mass) :
    traceN (U*ρ*Uᴴ-V*ρ*Vᴴ) ≤ (2+ε)*ε*mass := by
  have hv : opN V ≤ 1+ε := by
    have vv : V = U + -(U-V) := by abel
    calc
      opN V = opN (U + -(U-V)) := congrArg opN vv
      _ ≤ opN U + opN (-(U-V)) := triO _ _
      _ ≤ 1+ε := by rw [one,neg]; linarith
  have split : U*ρ*Uᴴ-V*ρ*Vᴴ = (U-V)*ρ*Uᴴ + V*ρ*(U-V)ᴴ := by
    simp only [sub_mul, mul_sub, conjTranspose_sub]
    abel
  have e₁ : traceN ((U-V)*ρ*Uᴴ) ≤ ε*mass := by
    refine (right _ _).trans ?_
    rw [adj,one,mul_one]
    exact (left _ _).trans (by rw [positive]; exact mul_le_mul_of_nonneg_right err hm)
  have e₂ : traceN (V*ρ*(U-V)ᴴ) ≤ (1+ε)*mass*ε := by
    have hN : traceN (ρ*(U-V)ᴴ) ≤ mass*ε := by
      refine (right _ _).trans ?_
      rw [positive,adj]
      exact mul_le_mul_of_nonneg_left err hm
    rw [Matrix.mul_assoc]
    calc
      _ ≤ opN V * traceN (ρ*(U-V)ᴴ) := left _ _
      _ ≤ opN V * (mass*ε) := mul_le_mul_of_nonneg_left hN (nonneg _)
      _ ≤ (1+ε)*(mass*ε) := mul_le_mul_of_nonneg_right hv (mul_nonneg hm hε)
      _ = _ := by ring
  rw [split]
  exact (triT _ _).trans ((add_le_add e₁ e₂).trans_eq (by ring))
end TraceNorm

section Continuity
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] [CompleteSpace E]
local notation "Op" => E →L[ℝ] E

/-- Duhamel transport for a fixed preparation. `T` accounts for the
isometric imaginary factor in the realification of Schrödinger
evolution, and `P` is contractive (here the contact projector). -/
theorem interaction_parameter_bound (d ψ : ℝ → E) (R A : ℝ → Op) (P : Op)
    (T : E →ₗᵢ[ℝ] E) (u v s η : ℝ) (hs : 0 ≤ s) (hη : 0 < η)
    (init : d 0 = 0) (contract : ∀ x, ‖P x‖ ≤ ‖x‖)
    (unitState : ∀ t ∈ uIcc 0 s, ‖ψ t‖ = 1)
    (hD : ∀ t ∈ uIcc 0 s, HasDerivAt d
      (A t (d t) + ((u-v)/η) • T (P (ψ t))) t)
    (hR : ∀ t ∈ uIcc 0 s, HasDerivAt R (-(R t).comp (A t)) t)
    (unitary : ∀ t ∈ uIcc 0 s, ∀ x, ‖R t x‖ = ‖x‖)
    (integrable : IntervalIntegrable
      (fun t => R t (((u-v)/η) • T (P (ψ t)))) volume 0 s) :
    ‖d s‖ ≤ (s/η)*|u-v| := by
  rw [div_eq_mul_inv]
  apply PairMotion.AdiabaticGroup.projected_uniform_error d
    (fun t => ((u-v)/η) • T (P (ψ t))) R A s η⁻¹ |u-v| hs init hD hR unitary integrable
  intro t ht
  rw [norm_smul, Real.norm_eq_abs, T.norm_map, abs_div, abs_of_pos hη]
  have hp : ‖P (ψ t)‖ ≤ 1 := (contract _).trans_eq (unitState t ht)
  calc
    |u-v| / η * ‖P (ψ t)‖ ≤ |u-v| / η :=
      mul_le_of_le_one_right (div_nonneg (abs_nonneg _) hη.le) hp
    _ = _ := by rw [div_eq_mul_inv,mul_comm]

omit [CompleteSpace E] [NormedSpace ℝ E] in
theorem parameter_bound_implies_continuity (ψ : ℝ → E) (κ : NNReal)
    (bound : ∀ u v, ‖ψ u-ψ v‖ ≤ (κ : ℝ)*|u-v|) :
    Continuous ψ := by
  apply (LipschitzWith.of_dist_le_mul (K := κ) ?_).continuous
  intro u v
  rw [dist_eq_norm, Real.dist_eq]
  exact bound u v
end Continuity

section Energy
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℂ E]

/-- State continuity implies continuity of the actual affine-interaction
energy score, rather than assuming continuity of the score directly. -/
theorem affine_energy_continuous (ψ : ℝ → E) (H P : E →L[ℂ] E) (S : Set ℝ)
    (hψ : ContinuousOn ψ S) :
    ContinuousOn (fun u => (⟪ψ u, H (ψ u) + (u : ℂ) • P (ψ u)⟫_ℂ).re) S := by
  have hH : ContinuousOn (fun u => H (ψ u)) S := H.continuous.comp_continuousOn hψ
  have hP : ContinuousOn (fun u => P (ψ u)) S := P.continuous.comp_continuousOn hψ
  exact Complex.continuous_re.comp_continuousOn
    (hψ.inner (hH.add (Complex.continuous_ofReal.continuousOn.smul hP)))

theorem affine_sampled_excursion_continuous {ι : Type*} {scores : Finset ι}
    (nonempty : scores.Nonempty) (ψ : ι → ℝ → E) (H : ι → E →L[ℂ] E)
    (P : E →L[ℂ] E) (S : Set ℝ) (hψ : ∀ j ∈ scores, ContinuousOn (ψ j) S) :
    ContinuousOn (fun u => PairMotion.SpectralRobustness.excursion nonempty
      (fun j => (⟪ψ j u, H j (ψ j u)+(u : ℂ) • P (ψ j u)⟫_ℂ).re)) S := by
  apply PairMotion.CertificateComposition.sampled_excursion_continuous
  intro j hj
  exact affine_energy_continuous (ψ j) (H j) P S (hψ j hj)
end Energy

#print axioms tensor_kronecker_sum
#print axioms tensor_has_deriv
#print axioms left_marginal
#print axioms right_marginal
#print axioms trace_norm_propagator_error
#print axioms interaction_parameter_bound
#print axioms parameter_bound_implies_continuity
#print axioms affine_energy_continuous
#print axioms affine_sampled_excursion_continuous

end PairMotion.EndpointDynamics

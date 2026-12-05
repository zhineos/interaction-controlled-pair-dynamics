import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum

/-! Projected Duhamel bounds in a fixed group frame. The differentiable
frame, group propagator and leakage enclosures are explicit hypotheses. -/

set_option autoImplicit false
open MeasureTheory

namespace PairMotion.AdiabaticGroup

variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]
local notation "Op" => E →L[ℝ] E

/-- After projection, the exact group component minus its homogeneous
approximation is driven only by the complement. The hypotheses express
the block-diagonal generator and the off-diagonal frame coupling. -/
theorem projected_difference_deriv (P A K : Op) (z a : ℝ → E) (t : ℝ)
    (comm : ∀ x, P (A x) = A (P x))
    (off : ∀ x, P (K (P x)) = 0)
    (hz : HasDerivAt z (A (z t) - K (z t)) t)
    (ha : HasDerivAt a (A (a t)) t) :
    HasDerivAt (fun s => P (z s) - a s)
      (A (P (z t) - a t) - P (K (z t - P (z t)))) t := by
  have hd := (P.hasFDerivAt.comp_hasDerivAt t hz).sub ha
  change HasDerivAt ((⇑P ∘ z) - a) _ t
  have move : A (P (z t) - a t) - P (K (z t - P (z t))) =
      P (A (z t)-K (z t))-A (a t) := by
    simp only [map_sub, comm, off, sub_zero]
    abel
  rw [move]
  exact hd

variable [CompleteSpace E]

/-- The inverse homogeneous evolution removes the block generator.
No coupling to the complement is included in the homogeneous solution. -/
theorem projected_duhamel (d source : ℝ → E) (R A : ℝ → Op) (s : ℝ) (hs : 0 ≤ s)
    (init : d 0 = 0)
    (hD : ∀ t ∈ Set.uIcc 0 s, HasDerivAt d (A t (d t) + source t) t)
    (hR : ∀ t ∈ Set.uIcc 0 s, HasDerivAt R (-(R t).comp (A t)) t)
    (unitary : ∀ t ∈ Set.uIcc 0 s, ∀ x, ‖R t x‖ = ‖x‖)
    (integrable : IntervalIntegrable (fun t => R t (source t)) volume 0 s) :
    ‖d s‖ ≤ ∫ t in (0 : ℝ)..s, ‖R t (source t)‖ := by
  have deriv (t : ℝ) (ht : t ∈ Set.uIcc 0 s) :
      HasDerivAt (fun v => R v (d v)) (R t (source t)) t := by
    have h := (hR t ht).clm_apply (hD t ht)
    simpa only [neg_apply, ContinuousLinearMap.comp_apply, map_add,
      neg_add_cancel_left] using h
  have integ := intervalIntegral.integral_eq_sub_of_hasDerivAt deriv integrable
  rw [init, map_zero, sub_zero] at integ
  have hmem : s ∈ Set.uIcc (0 : ℝ) s := Set.right_mem_uIcc
  rw [← unitary s hmem (d s), ← integ]
  exact intervalIntegral.norm_integral_le_integral_norm hs

/-- Bounded outside amplitude implies the uniform `s κ ε` group error.
Use `ε = √(outside probability)` and `κ = D/γ` in the model. -/
theorem projected_uniform_error (d source : ℝ → E) (R A : ℝ → Op)
    (s κ ε : ℝ) (hs : 0 ≤ s)
    (init : d 0 = 0)
    (hD : ∀ t ∈ Set.uIcc 0 s, HasDerivAt d (A t (d t) + source t) t)
    (hR : ∀ t ∈ Set.uIcc 0 s, HasDerivAt R (-(R t).comp (A t)) t)
    (unitary : ∀ t ∈ Set.uIcc 0 s, ∀ x, ‖R t x‖ = ‖x‖)
    (integrable : IntervalIntegrable (fun t => R t (source t)) volume 0 s)
    (source_le : ∀ t ∈ Set.uIcc 0 s, ‖source t‖ ≤ κ*ε) :
    ‖d s‖ ≤ s*κ*ε := by
  have hnorm : ∀ t ∈ Set.uIoc (0 : ℝ) s, ‖R t (source t)‖ ≤ κ*ε := by
    intro t ht
    have ht' : t ∈ Set.uIcc (0 : ℝ) s := Set.uIoc_subset_uIcc ht
    rw [unitary t ht']
    exact source_le t ht'
  have hb := intervalIntegral.norm_integral_le_of_norm_le_const hnorm
  have deriv (t : ℝ) (ht : t ∈ Set.uIcc 0 s) :
      HasDerivAt (fun v => R v (d v)) (R t (source t)) t := by
    have h := (hR t ht).clm_apply (hD t ht)
    simpa only [neg_apply,ContinuousLinearMap.comp_apply,map_add,
      neg_add_cancel_left] using h
  have eq := intervalIntegral.integral_eq_sub_of_hasDerivAt deriv integrable
  rw [init,map_zero,sub_zero] at eq
  rw [← unitary s Set.right_mem_uIcc (d s),← eq]
  simpa only [sub_zero,abs_of_nonneg hs,mul_comm,mul_left_comm,mul_assoc] using hb

omit [CompleteSpace E] in
/-- Pass from the four-band higher-rank amplitude to the full state's
amplitude, using the contraction of the higher-rank projector. -/
theorem higher_rank_from_group_error (J : Op) (p a : E) (b : ℝ)
    (contraction : ∀ x, ‖J x‖ ≤ ‖x‖) (error : ‖p-a‖ ≤ b) :
    ‖J p‖ ≤ ‖J a‖+b := calc
  ‖J p‖ = ‖J a + J (p-a)‖ := by rw [← map_add,add_sub_cancel]
  _ ≤ ‖J a‖ + ‖J (p-a)‖ := norm_add_le _ _
  _ ≤ ‖J a‖ + b := add_le_add_right ((contraction _).trans error) _

/-- From the contact Rayleigh quotient and the two spectral caps, every
unit contact vector has a uniform amount of weight in the upper group.
This is the scalar input to invertibility of the contact-frame Gram matrix. -/
theorem contact_frame_weight_lower (u B w : ℝ) (hu : 0 < u)
    (rayleigh : u ≤ w*(u+2*B)+(1-w)*(2*B)) :
    1-2*B/u ≤ w := by
  rw [sub_le_comm, le_div_iff₀ hu]
  nlinarith

/-- The registered sufficient reduced probability and the conservative
group-amplitude error indeed imply the unchanged full probability target. -/
theorem reduced_threshold_sufficient (r e : ℝ) (hr : 0 ≤ r) (he : 0 ≤ e)
    (hr_sq : r^2 ≤ 895/1000000000) (he_cap : e ≤ 5364/100000000) :
    (r+e)^2 < 1/1000000 := by
  have cap : r ≤ 94605/100000000 := by
    by_contra! h
    have z := mul_pos (sub_pos.mpr h)
      (show 0 < r+94605/100000000 by linarith)
    nlinarith
  have ub : r+e ≤ 99969/100000000 := by linarith
  have z := mul_nonneg (sub_nonneg.mpr ub)
    (show 0 ≤ 99969/100000000+r+e by linarith)
  nlinarith

#print axioms projected_difference_deriv
#print axioms projected_duhamel
#print axioms projected_uniform_error
#print axioms higher_rank_from_group_error
#print axioms contact_frame_weight_lower
#print axioms reduced_threshold_sufficient

end PairMotion.AdiabaticGroup

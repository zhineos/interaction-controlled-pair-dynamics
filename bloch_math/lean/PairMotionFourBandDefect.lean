import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Algebra.Order.BigOperators.GroupWithZero.Finset
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity

/-! Continuous defect transport and occupation arithmetic. Real-linear maps
also cover the realification of the four-dimensional complex equation.
The analytic/numerical defect, unitary propagator and coercivity are
explicit hypotheses here. -/

set_option autoImplicit false
open MeasureTheory
open scoped BigOperators

namespace PairMotion.FourBandDefect

section Transport
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] [CompleteSpace E]
local notation "Op" => E →L[ℝ] E

/-- Error transport on one continuous solution piece, allowing a
nonzero launch error. `T` turns the Schrödinger defect into the
first-order source term; its norm scale is `η⁻¹`. -/
theorem piece_defect (d ρ : ℝ → E) (R A : ℝ → Op) (T : Op)
    (l r η : ℝ) (hlr : l ≤ r)
    (hT : ∀ x, ‖T x‖ = η⁻¹ * ‖x‖)
    (hD : ∀ t ∈ Set.uIcc l r, HasDerivAt d (A t (d t) + T (ρ t)) t)
    (hR : ∀ t ∈ Set.uIcc l r, HasDerivAt R (-(R t).comp (A t)) t)
    (unitary : ∀ t ∈ Set.uIcc l r, ∀ x, ‖R t x‖ = ‖x‖)
    (integrable : IntervalIntegrable (fun t => R t (T (ρ t))) volume l r) :
    ‖d r‖ ≤ ‖d l‖ + η⁻¹ * (∫ t in l..r, ‖ρ t‖) := by
  have deriv (t : ℝ) (ht : t ∈ Set.uIcc l r) :
      HasDerivAt (fun v => R v (d v)) (R t (T (ρ t))) t := by
    have h := (hR t ht).clm_apply (hD t ht)
    simpa only [neg_apply, ContinuousLinearMap.comp_apply, map_add,
      neg_add_cancel_left] using h
  have eq := sub_eq_iff_eq_add.mp
    (intervalIntegral.integral_eq_sub_of_hasDerivAt deriv integrable).symm
  have hn := intervalIntegral.norm_integral_le_integral_norm
    (f := fun t => R t (T (ρ t))) (μ := volume) hlr
  have scalar :
      (∫ t in l..r, ‖R t (T (ρ t))‖) = η⁻¹ * ∫ t in l..r, ‖ρ t‖ := by
    rw [← intervalIntegral.integral_const_mul]
    apply intervalIntegral.integral_congr
    intro t ht
    change ‖R t (T (ρ t))‖ = η⁻¹ * ‖ρ t‖
    rw [unitary t ht,hT]
  rw [scalar] at hn
  calc
    ‖d r‖ = ‖R r (d r)‖ := (unitary r Set.right_mem_uIcc _).symm
    _ ≤ ‖R l (d l)‖ + η⁻¹ * (∫ t in l..r, ‖ρ t‖) := by
      rw [eq]
      exact (norm_add_le _ _).trans (by
        rw [add_comm]
        exact add_le_add_right hn _)
    _ = _ := by rw [unitary l Set.left_mem_uIcc]
end Transport

section Scoring
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]
local notation "Op" => E →L[ℝ] E

omit [NormedSpace ℝ E] in
theorem jump_error (exactState left right : E) (e j : ℝ)
    (he : ‖exactState-left‖ ≤ e) (hj : ‖left-right‖ ≤ j) :
    ‖exactState-right‖ ≤ e+j := by
  simpa only [sub_add_sub_cancel] using
    (norm_add_le (exactState-left) (left-right)).trans (add_le_add he hj)

/-- Coercivity on the complement is supplied by the mechanical
spectral gap and commutation with the mechanical Hamiltonian. -/
theorem mechanical_residual (Q M : Op) (w : E) (g ε : ℝ) (hg : 0 < g)
    (comm : Q (M w) = M (Q w)) (contraction : ∀ x, ‖Q x‖ ≤ ‖x‖)
    (gap : g * ‖Q w‖ ≤ ‖M (Q w)‖) (residual : ‖M w‖ ≤ ε) :
    ‖Q w‖ ≤ ε/g :=
  (le_div_iff₀ hg).2 <| (mul_comm _ _).le.trans <|
    gap.trans <| calc
      ‖M (Q w)‖ = ‖Q (M w)‖ := by rw [comm]
      _ ≤ ‖M w‖ := contraction _
      _ ≤ ε := residual

theorem occupation_amplitude (Q Qtrial : Op) (a approx : E)
    (score launch evolution jumps projector : ℝ)
    (contraction : ∀ x, ‖Q x‖ ≤ ‖x‖)
    (hs : ‖Qtrial approx‖ ≤ score)
    (he : ‖a-approx‖ ≤ launch+evolution+jumps)
    (hp : ‖(Q-Qtrial) approx‖ ≤ projector) :
    ‖Q a‖ ≤ score+launch+evolution+jumps+projector := by
  have split : Q a = Qtrial approx + (Q (a-approx) + (Q-Qtrial) approx) := by
    simp only [sub_apply,map_sub]
    abel
  rw [split]
  have h := (norm_add_le _ _).trans
    (add_le_add hs ((norm_add_le _ _).trans
      (add_le_add ((contraction _).trans he) hp)))
  linarith

/-- Fiber bounds are squared and weighted before comparison with a
single packet threshold, not tested against a per-fiber threshold. -/
theorem packet_occupation {ι : Type*} (s : Finset ι) (weight amp cap : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ weight i)
    (ha : ∀ i ∈ s, 0 ≤ amp i)
    (hb : ∀ i ∈ s, amp i ≤ cap i) :
    ∑ i ∈ s, weight i * (amp i)^2 ≤ ∑ i ∈ s, weight i * (cap i)^2 := by
  refine Finset.sum_le_sum fun i hi => mul_le_mul_of_nonneg_left ?_ (hw i hi)
  exact pow_le_pow_left₀ (ha i hi) (hb i hi) _
end Scoring

/-- The scalar cell bound used for the product of distances to
interpolation nodes. The rational grid and the Cauchy/divided-difference
estimate are separate from this inequality. -/
theorem interpolation_cell_product {ι : Type*} (s : Finset ι) (node : ι → ℝ)
    (a x b : ℝ) (ha : a ≤ x) (hb : x ≤ b) :
    ∏ i ∈ s, |x - node i| ≤ ∏ i ∈ s, max |a - node i| |b - node i| := by
  refine Finset.prod_le_prod₀ (fun _ _ => abs_nonneg _) fun i _ => ?_
  apply abs_le.mpr
  constructor
  · have h := neg_le_neg (le_max_left |a-node i| |b-node i|)
    linarith [neg_abs_le (a-node i)]
  · have h := le_max_right |a-node i| |b-node i|
    linarith [le_abs_self (b-node i)]

#print axioms piece_defect
#print axioms jump_error
#print axioms mechanical_residual
#print axioms occupation_amplitude
#print axioms packet_occupation
#print axioms interpolation_cell_product

end PairMotion.FourBandDefect

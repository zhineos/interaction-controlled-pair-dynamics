import Mathlib.Analysis.InnerProductSpace.LinearMap
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Data.Finset.Lattice.Fold
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Excursion robustness from projected probabilities and separated energy
intervals. No computed occupations, gaps or signs are assumed as axioms. -/

set_option autoImplicit false
open scoped BigOperators InnerProductSpace

namespace PairMotion.SpectralRobustness

section Hilbert
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℂ E]

theorem unitary_overlap_invariant (V : E →ₗᵢ[ℂ] E) (φ ψ : E) :
    ⟪V φ, V ψ⟫_ℂ = ⟪φ, ψ⟫_ℂ :=
  V.inner_map_map φ ψ

/-- Applies to any orthogonal leakage projector, by contractivity.
The inputs can be the evolved states: a shared isometry preserves `δ`. -/
theorem projected_leakage_from_overlap (Q : E →ₗ[ℂ] E)
    (contractive : ∀ v, ‖Q v‖ ≤ ‖v‖) (φ ψ : E) (hφ : ‖φ‖ = 1) (hψ : ‖ψ‖ = 1) :
    ‖Q ψ‖ ^ 2 ≤ (‖Q φ‖ + Real.sqrt (1 - ‖⟪φ, ψ⟫_ℂ‖ ^ 2)) ^ 2 := by
  let α := ⟪φ, ψ⟫_ℂ
  let r := ψ - α • φ
  have ortho : ⟪φ, r⟫_ℂ = 0 := by
    simp only [r, inner_sub_right, inner_smul_right, inner_self_eq_norm_sq_to_K, hφ]
    simp [α]
  have decomp : α • φ + r = ψ := by simp [r]
  have hr0 : ⟪α • φ, r⟫_ℂ = 0 := by simp [inner_smul_left, ortho]
  have pyth := norm_add_sq_eq_norm_sq_add_norm_sq_of_inner_eq_zero _ _ hr0
  simp only [decomp, norm_smul, hφ, hψ, mul_one] at pyth
  have hr : Real.sqrt (1 - ‖α‖ ^ 2) = ‖r‖ := by
    rw [show 1-‖α‖^2 = ‖r‖^2 by linarith, Real.sqrt_sq (norm_nonneg _)]
  have hα : ‖α‖ ≤ 1 := by simpa [α,hφ,hψ] using norm_inner_le_norm φ ψ
  have h : ‖Q ψ‖ ≤ ‖Q φ‖ + ‖r‖ := calc
    ‖Q ψ‖ = ‖α • Q φ + Q r‖ := by rw [← decomp, map_add, map_smul]
    _ ≤ ‖α • Q φ‖ + ‖Q r‖ := norm_add_le _ _
    _ ≤ ‖Q φ‖ + ‖r‖ := by
      rw [norm_smul]
      exact add_le_add (mul_le_of_le_one_left (norm_nonneg _) hα) (contractive _)
  change ‖Q ψ‖ ^ 2 ≤ (‖Q φ‖ + Real.sqrt (1 - ‖α‖ ^ 2)) ^ 2
  rw [hr]
  nlinarith [norm_nonneg (Q ψ), norm_nonneg (Q φ), norm_nonneg r,
    mul_nonneg (sub_nonneg.mpr h) (show 0 ≤ ‖Q φ‖ + ‖r‖ + ‖Q ψ‖ by positivity)]

/-- Commutation with an orthogonal projector removes both energy
cross terms. This result is not a statement about spatial density. -/
theorem spectral_energy_decomposition (H P : E →ₗ[ℂ] E) (ψ : E)
    (sym : ∀ x y, ⟪P x, y⟫_ℂ = ⟪x, P y⟫_ℂ)
    (idem : ∀ x, P (P x) = P x) (comm : ∀ x, P (H x) = H (P x)) :
    ⟪ψ, H ψ⟫_ℂ = ⟪P ψ, H (P ψ)⟫_ℂ + ⟪ψ - P ψ, H (ψ - P ψ)⟫_ℂ := by
  let r := ψ - P ψ
  have z : P r = 0 := by simp [r, idem]
  have h₁ : ⟪P ψ, H r⟫_ℂ = 0 := by rw [sym, comm, z, map_zero, inner_zero_right]
  have h₂ : ⟪r, H (P ψ)⟫_ℂ = 0 := by rw [← comm, ← sym, z, inner_zero_left]
  have hd : P ψ + r = ψ := by simp [r]
  conv_lhs => rw [← hd, map_add, inner_add_left, inner_add_right, inner_add_right, h₁, h₂,
    add_zero, zero_add]
end Hilbert

/-- The lower and upper spectral complement weights enter independently.
Rayleigh bounds on both components are explicit hypotheses. -/
theorem spectral_energy_error_bounds (energy e₁ lower upper p₁ pBelow pAbove eBelow eAbove : ℝ)
    (mass : p₁ + pBelow + pAbove = 1)
    (decomp : energy = e₁*p₁ + eBelow + eAbove)
    (l_ : (e₁-lower)*pBelow ≤ eBelow) (l0 : eBelow ≤ e₁*pBelow)
    (u0 : e₁*pAbove ≤ eAbove) (u_ : eAbove ≤ (e₁+upper)*pAbove) :
    -lower*pBelow ≤ energy-e₁ ∧ energy-e₁ ≤ upper*pAbove := by
  have h := congrArg (fun x : ℝ => e₁*x) mass
  simp only [mul_add, mul_one] at h
  constructor <;> nlinarith

section Packet
open Finset
variable {ι : Type*}

/-- Weighted Minkowski inequality for nonnegative sample norms. The
pointwise premise is the unsquared projected-leakage inequality. -/
theorem weighted_leakage (s : Finset ι) (p a b c : ι → ℝ)
    (hp : ∀ i, 0 ≤ p i) (ha : ∀ i, 0 ≤ a i) (hb : ∀ i, 0 ≤ b i)
    (hc : ∀ i, 0 ≤ c i) (h : ∀ i, c i ≤ a i+b i) :
    ∑ i ∈ s, p i * c i ^ 2 ≤
      (Real.sqrt (∑ i ∈ s, p i*a i^2) + Real.sqrt (∑ i ∈ s, p i*b i^2))^2 := by
  have sm := Real.sum_mul_le_sqrt_mul_sqrt s (fun i => Real.sqrt (p i)*a i)
    (fun i => Real.sqrt (p i)*b i)
  simp only [mul_pow, Real.sq_sqrt (hp _)] at sm
  have hpab (i : ι) : Real.sqrt (p i)*a i*(Real.sqrt (p i)*b i) = p i*a i*b i := by
    rw [show Real.sqrt (p i)*a i*(Real.sqrt (p i)*b i) = (Real.sqrt (p i))^2*a i*b i by ring,
      Real.sq_sqrt (hp i)]
  simp_rw [hpab] at sm
  have hs (v : ι → ℝ) : 0 ≤ ∑ i ∈ s, p i*v i^2 :=
    sum_nonneg (fun i _ => mul_nonneg (hp i) (sq_nonneg _))
  calc
    _ ≤ ∑ i ∈ s, p i*(a i+b i)^2 := by
      apply sum_le_sum
      intro i _
      exact mul_le_mul_of_nonneg_left (by
        nlinarith [mul_nonneg (sub_nonneg.mpr (h i)) (add_nonneg (add_nonneg (ha i) (hb i)) (hc i))]) (hp i)
    _ = (∑ i ∈ s, p i*a i^2)+(∑ i ∈ s, p i*b i^2)+2*(∑ i ∈ s, p i*a i*b i) := by
      rw [mul_sum, ← sum_add_distrib, ← sum_add_distrib]
      exact sum_congr rfl (fun _ _ => by ring)
    _ ≤ _ := by
      nlinarith [Real.sq_sqrt (hs a), Real.sq_sqrt (hs b)]
end Packet

section Excursion
open Finset
variable {ι : Type*} {s : Finset ι} (hs : s.Nonempty)

def excursion (x : ι → ℝ) : ℝ := s.sup' hs x + s.sup' hs (fun i => -x i)

private theorem max_shift (x y : ι → ℝ) (b : ℝ) (h : ∀ i ∈ s, x i ≤ y i+b) :
    s.sup' hs x ≤ s.sup' hs y+b := by
  apply Finset.sup'_le hs
  intro i hi
  linarith [Finset.le_sup' y hi,h i hi]

/-- Note `lower + upper`, not `2 * max lower upper`. -/
theorem excursion_asymmetric_bound (x y : ι → ℝ) (lower upper : ℝ)
    (h : ∀ i ∈ s, -lower ≤ x i-y i ∧ x i-y i ≤ upper) :
    |excursion hs x-excursion hs y| ≤ lower+upper := by
  have hx := max_shift hs x y upper (fun i hi => by linarith [(h i hi).2])
  have hy := max_shift hs y x lower (fun i hi => by linarith [(h i hi).1])
  have hnx := max_shift hs (fun i => -x i) (fun i => -y i) lower (fun i hi => by linarith [(h i hi).1])
  have hny := max_shift hs (fun i => -y i) (fun i => -x i) upper (fun i hi => by linarith [(h i hi).2])
  unfold excursion
  exact abs_le.mpr ⟨by linarith,by linarith⟩

/-- Direct sample-dependent enclosure without using uniform radii. -/
theorem excursion_samplewise_interval (x lo hi : ι → ℝ)
    (h : ∀ i ∈ s, lo i ≤ x i ∧ x i ≤ hi i) :
    s.sup' hs lo+s.sup' hs (fun i => -hi i) ≤ excursion hs x ∧
      excursion hs x ≤ s.sup' hs hi+s.sup' hs (fun i => -lo i) := by
  have mono (a b : ι → ℝ) (hab : ∀ i ∈ s, a i ≤ b i) :
      s.sup' hs a ≤ s.sup' hs b := Finset.sup'_le hs _ (fun i hi => (hab i hi).trans (Finset.le_sup' b hi))
  exact ⟨add_le_add (mono lo x fun i hi => (h i hi).1)
      (mono _ _ fun i hi => neg_le_neg (h i hi).2),
    add_le_add (mono x hi fun i hi => (h i hi).2)
      (mono _ _ fun i hi => neg_le_neg (h i hi).1)⟩
end Excursion

theorem contrast_sign_certificate (raw nominal rawRef nominalRef bRaw bNom : ℝ)
    (rawOK : |raw-rawRef| ≤ bRaw) (nomOK : |nominal-nominalRef| ≤ bNom)
    (margin : rawRef-nominalRef+bRaw+bNom < 0) : raw-nominal < 0 := by
  linarith [(abs_le.mp rawOK).2,(abs_le.mp nomOK).1]

#print axioms unitary_overlap_invariant
#print axioms projected_leakage_from_overlap
#print axioms spectral_energy_decomposition
#print axioms spectral_energy_error_bounds
#print axioms weighted_leakage
#print axioms excursion_asymmetric_bound
#print axioms excursion_samplewise_interval
#print axioms contrast_sign_certificate

end PairMotion.SpectralRobustness

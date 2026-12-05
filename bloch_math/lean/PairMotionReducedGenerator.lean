import Mathlib.LinearAlgebra.Matrix.ConjTranspose
import Mathlib.Basic.Complex.Basic
import Mathlib.Algebra.Ring.GeomSum
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum

/-! Algebraic checks for the contact-frame generator and the final
registered observable threshold. Numerical bounds are hypotheses. -/

set_option autoImplicit false
open scoped Matrix BigOperators
open Matrix

namespace PairMotion.ReducedGenerator

section Frame
variable {n m : Type*} [Fintype n] [Fintype m] [DecidableEq m]

theorem contact_frame_orthonormal (A : Matrix n m ℂ) (S L : Matrix m m ℂ)
    (hs : Aᴴ*A=S*S) (hl : Lᴴ=L) (inv₁ : L*S=1) (inv₂ : S*L=1) :
    (A*L)ᴴ*(A*L)=1 := by
  calc
    _ = L*(Aᴴ*A)*L := by simp [conjTranspose_mul,hl,Matrix.mul_assoc]
    _ = (L*S)*(S*L) := by simp [hs,Matrix.mul_assoc]
    _ = 1 := by rw [inv₁,inv₂,Matrix.one_mul]

/-- The derivative compatibility is the part that makes the connection
skew-Hermitian. `C` itself need not be Hermitian. -/
theorem connection_skew (C S L D : Matrix m m ℂ)
    (hl : Lᴴ=L) (hd : Dᴴ=D) (inv₁ : L*S=1) (inv₂ : S*L=1)
    (compat : Cᴴ+C=S*D+D*S) :
    (L*C*L-D*L)ᴴ= -(L*C*L-D*L) := by
  have id : L*(Cᴴ+C)*L=D*L+L*D := by
    rw [compat, mul_add, add_mul, ← Matrix.mul_assoc L S,inv₁,Matrix.one_mul]
    rw [Matrix.mul_assoc L (D*S), Matrix.mul_assoc D S,inv₂,Matrix.mul_one]
  apply eq_neg_of_add_eq_zero_left
  have h : L*Cᴴ*L+L*C*L=D*L+L*D := by
    simpa only [mul_add,add_mul] using id
  calc
    _ = (L*Cᴴ*L+L*C*L)-(D*L+L*D) := by
      simp only [conjTranspose_sub,conjTranspose_mul,hl,hd,← Matrix.mul_assoc]
      abel
    _ = 0 := by rw [h,sub_self]

omit [Fintype m] [DecidableEq m] in
/-- Multiplying a skew connection by an imaginary scalar preserves
Hermiticity of the reduced Hamiltonian. -/
theorem generator_hermitian (H K : Matrix m m ℂ) (c : ℂ)
    (hH : Hᴴ=H) (hK : Kᴴ= -K) (hc : star c= -c) :
    (H+c•K)ᴴ=H+c•K := by
  simp [conjTranspose_add,conjTranspose_smul,hH,hK,hc]
end Frame

/-- Finite geometric identity underlying the circular filter.
`mom` is the roots-of-unity moment cancellation; the denominator
contains the common `n`th power of the scaled nodes. -/
theorem contour_filter {n : ℕ} (x : Fin n → ℂ) (y : ℂ)
    (hn : (n : ℂ) ≠ 0) (hy : 1-y ≠ 0)
    (pow_eq : ∀ i, (x i)^n=y)
    (mom : ∀ k ∈ Finset.range n, k ≠ 0 → (∑ i : Fin n, (x i)^k)=0) :
    ((∑ i : Fin n, (1-x i)⁻¹)/(n : ℂ))=(1-y)⁻¹ := by
  have node (i : Fin n) : (1-x i)⁻¹ = (∑ k ∈ Finset.range n, (x i)^k)*(1-y)⁻¹ := by
    have h := geom_sum_mul_neg (x i) n
    rw [pow_eq i] at h
    have hx : 1-x i≠0 := by
      intro hz
      rw [hz,mul_zero] at h
      exact hy h.symm
    apply (eq_mul_inv_iff_mul_eq₀ hy).2
    rw [← h, mul_left_comm, inv_mul_cancel₀ hx,mul_one]
  have hn' : n ≠ 0 := by
    intro h
    simp [h] at hn
  simp_rw [node, ← Finset.sum_mul]
  rw [Finset.sum_comm]
  rw [Finset.sum_eq_single 0]
  · simp only [pow_zero,Finset.sum_const,Finset.card_univ,Fintype.card_fin,nsmul_eq_mul,mul_one]
    exact mul_div_cancel_left₀ _ hn
  · exact fun k hk h => mom k hk h
  · simp [hn']

/-- Arithmetic transfer for the preregistered common-preparation
contrast. `b` and `a` are the total below/above weights already
enclosed by overlap plus native leakage, as in the other modules. -/
theorem registered_retained_sign (raw nominal rawPole nominalPole b a : ℝ)
    (down : b ≤ 6511/100000000) (above : a ≤ 775/10000000)
    (err : |(raw-nominal)-(rawPole-nominalPole)| ≤
       (420805/100)*( (504938364/100000000)*b + (1344094/1000000)*a ))
    (pole : rawPole-nominalPole ≤ -208/100) :
    raw-nominal < 0 := by
  have hh := (abs_le.mp err).2
  linarith

/-- The registered preparation and native leakage bounds imply the
total two-arm leakage caps. The crossed inequalities are supplied by
the overlap and weighted Minkowski theorems. -/
theorem registered_leakage_caps (δ q h Qcross Hcross : ℝ)
    (hd : δ ≤ 6/100000)
    (hq : q ≤ 1/10000000) (hh : h ≤ 1/1000000)
    (crossQ : Qcross ≤ (Real.sqrt q+Real.sqrt δ)^2)
    (crossH : Hcross ≤ (Real.sqrt h+Real.sqrt δ)^2) :
    q+Qcross ≤ 6511/100000000 ∧ h+Hcross ≤ 775/10000000 := by
  have sd : Real.sqrt δ ≤ 7746/1000000 :=
    Real.sqrt_le_iff.mpr ⟨by norm_num, by linarith [hd]⟩
  have sq : Real.sqrt q ≤ 31623/100000000 :=
    Real.sqrt_le_iff.mpr ⟨by norm_num, by linarith [hq]⟩
  have sh : Real.sqrt h ≤ 1/1000 :=
    Real.sqrt_le_iff.mpr ⟨by norm_num, by linarith [hh]⟩
  have stepQ := mul_nonneg (show 0 ≤ 806223/100000000-(Real.sqrt q+Real.sqrt δ) by linarith)
    (show 0 ≤ 806223/100000000+(Real.sqrt q+Real.sqrt δ) by positivity)
  have stepH := mul_nonneg (show 0 ≤ 8746/1000000-(Real.sqrt h+Real.sqrt δ) by linarith)
    (show 0 ≤ 8746/1000000+(Real.sqrt h+Real.sqrt δ) by positivity)
  constructor <;> nlinarith

/-- End-to-end implication given the analytical excursion error and
the numerical enclosures. It does not manufacture the missing
validated higher-rank leakage input. -/
theorem conditional_common_preparation_sign (raw nominal rawPole nominalPole δ q h Qcross Hcross : ℝ)
    (hd : δ ≤ 6/100000) (hq : q ≤ 1/10000000) (hh : h ≤ 1/1000000)
    (crossQ : Qcross ≤ (Real.sqrt q+Real.sqrt δ)^2)
    (crossH : Hcross ≤ (Real.sqrt h+Real.sqrt δ)^2)
    (err : |(raw-nominal)-(rawPole-nominalPole)| ≤
       (420805/100)*((504938364/100000000)*(q+Qcross)+(1344094/1000000)*(h+Hcross)))
    (pole : rawPole-nominalPole ≤ -208/100) : raw-nominal < 0 := by
  obtain ⟨b,a⟩ := registered_leakage_caps δ q h Qcross Hcross hd hq hh crossQ crossH
  exact registered_retained_sign raw nominal rawPole nominalPole _ _ b a err pole

#print axioms contact_frame_orthonormal
#print axioms connection_skew
#print axioms generator_hermitian
#print axioms contour_filter
#print axioms registered_retained_sign
#print axioms registered_leakage_caps
#print axioms conditional_common_preparation_sign

end PairMotion.ReducedGenerator

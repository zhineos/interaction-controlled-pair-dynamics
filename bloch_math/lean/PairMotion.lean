import Mathlib.LinearAlgebra.Matrix.Kronecker
import Mathlib.LinearAlgebra.Matrix.Symmetric
import Mathlib.Basic.Complex.Basic
import Mathlib.Data.Nat.Choose.Sum
import Mathlib.MeasureTheory.Integral.IntervalIntegral.Basic
import Mathlib.Topology.Instances.Real.Lemmas
import Mathlib.Topology.Order.IntermediateValue
import Mathlib.Topology.Order.Lattice
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Algebra and sampled excursion results for the two-electron manuscript.
No statement here assumes or certifies a computed trajectory. -/

set_option autoImplicit false

open scoped Matrix Kronecker
open Matrix Finset

namespace PairMotion

section Projector
variable {ι : Type*} [Fintype ι] [DecidableEq ι]

def contactProjector : Matrix (ι × ι) (ι × ι) ℂ :=
  Matrix.diagonal fun i => if i.1 = i.2 then 1 else 0

theorem contactProjector_idempotent :
    (contactProjector : Matrix (ι × ι) (ι × ι) ℂ) * contactProjector = contactProjector := by
  rw [contactProjector, Matrix.diagonal_mul_diagonal]
  congr 1
  ext i
  by_cases h : i.1 = i.2 <;> simp [h]

omit [Fintype ι] in
theorem contactProjector_selfAdjoint :
    (contactProjector : Matrix (ι × ι) (ι × ι) ℂ)ᴴ = contactProjector := by
  ext i j
  by_cases h : j = i
  · subst j
    by_cases hi : i.1 = i.2 <;> simp [contactProjector, hi]
  · simp [contactProjector, Matrix.diagonal_apply_ne _ h, Matrix.diagonal_apply_ne _ (Ne.symm h)]
end Projector

section Contact
variable {ι R : Type*} [Fintype ι] [DecidableEq ι] [CommRing R]

def contact (h : Matrix ι ι R) (n : ℕ) (i j : ι) : R :=
  let t : Matrix (ι × ι) (ι × ι) R :=
    (h ⊗ₖ (1 : Matrix ι ι R)) + ((1 : Matrix ι ι R) ⊗ₖ h)
  (t ^ n) (i,i) (j,j)

private theorem pow_kron (a b : Matrix ι ι R) (n : ℕ) :
    (a ⊗ₖ b) ^ n = (a^n) ⊗ₖ (b^n) := by
  induction n with
  | zero => simp
  | succ n ih => simp only [pow_succ, ih, mul_kronecker_mul]

theorem contact_binomial (h : Matrix ι ι R) (n : ℕ) (i j : ι) :
    contact h n i j = ∑ l ∈ range (n+1),
      (n.choose l : R) * (h^l) i j * (h^(n-l)) i j := by
  have hc : Commute (h ⊗ₖ (1 : Matrix ι ι R)) ((1 : Matrix ι ι R) ⊗ₖ h) := by
    unfold Commute SemiconjBy
    simp only [← mul_kronecker_mul, mul_one, one_mul]
  unfold contact
  dsimp only
  rw [hc.add_pow', Nat.sum_antidiagonal_eq_sum_range_succ
    (fun m p ↦ n.choose m • ((h ⊗ₖ (1 : Matrix ι ι R)) ^ m *
      ((1 : Matrix ι ι R) ⊗ₖ h) ^ p))]
  simp only [Matrix.sum_apply, pow_kron, one_pow, ← mul_kronecker_mul, mul_one, one_mul]
  apply Finset.sum_congr rfl
  intro c _
  change (n.choose c • ((h^c) ⊗ₖ (h^(n-c)))) (i,i) (j,j) = _
  rw [Matrix.smul_apply, kronecker_apply, nsmul_eq_mul, mul_assoc]

theorem contact_two (h : Matrix ι ι R) (i j : ι) :
    contact h 2 i j = 2 * (1 : Matrix ι ι R) i j * (h^2) i j + 2 * (h i j)^2 := by
  rw [contact_binomial]
  simp [Finset.sum_range_succ]
  ring

theorem contact_three (h : Matrix ι ι R) (i j : ι) :
    contact h 3 i j = 2 * (1 : Matrix ι ι R) i j * (h^3) i j + 6 * h i j * (h^2) i j := by
  rw [contact_binomial]
  simp [Finset.sum_range_succ]
  ring

theorem contact_two_real_magnitudes (h g : Matrix ι ι ℝ)
    (hs : h.IsSymm) (gs : g.IsSymm) (hh : ∀ i j, |h i j| = |g i j|) (i j : ι) :
    contact h 2 i j = contact g 2 i j := by
  have sq (a b : ι) : h a b ^ 2 = g a b ^ 2 := by
    have eq : |h a b| ^ 2 = |g a b| ^ 2 := congrArg (fun x : ℝ => x^2) (hh a b)
    rwa [sq_abs, sq_abs] at eq
  rw [contact_two, contact_two, sq]
  by_cases he : i = j
  · subst j
    have hd : (h^2) i i = (g^2) i i := by
      simp only [pow_two, Matrix.mul_apply]
      apply Finset.sum_congr rfl
      intro a _
      rw [← hs.apply i a, ← gs.apply i a]
      simpa only [pow_two] using sq a i
    rw [hd]
  · simp [Matrix.one_apply_ne he]
end Contact

section Gauge
variable {ι : Type*}

def pathProduct (h : ι → ι → ℝ) (i : ι) : List ι → ℝ
  | [] => 1
  | j::js => h i j * pathProduct h j js

def rephase (g : ι → ℝ) (h : ι → ι → ℝ) (i j : ι) : ℝ :=
  g i * h i j * g j

theorem path_rephase (g : ι → ℝ) (h : ι → ι → ℝ)
    (hg : ∀ i, g i * g i = 1) (p : List ι) (i : ι) :
    pathProduct (rephase g h) i p = g i * pathProduct h i p * g (p.getLastD i) := by
  induction p generalizing i with
  | nil => simpa [pathProduct] using (hg i).symm
  | cons j js ih =>
    simp only [pathProduct, rephase, ih j, List.getLastD_cons]
    rw [show g i * h i j * g j * (g j * pathProduct h j js * g (js.getLastD j))
        = (g j * g j) * (g i * (h i j * pathProduct h j js) * g (js.getLastD j)) by ring, hg, one_mul]

theorem cycle_rephase (g : ι → ℝ) (h : ι → ι → ℝ)
    (hg : ∀ i, g i * g i = 1) (p : List ι) (i : ι)
    (closed : p.getLastD i = i) :
    pathProduct (rephase g h) i p = pathProduct h i p := by
  rw [path_rephase g h hg, closed, mul_rotate, mul_assoc, hg, mul_one]
end Gauge

section Marginals
variable {ι κ : Type*} [Fintype ι] [Fintype κ] [DecidableEq ι] [DecidableEq κ]

omit [DecidableEq ι] in
theorem marginal_plus (Z : Matrix ι κ ℂ) (A : Matrix ι ι ℂ) (B : Matrix κ κ ℂ)
    (hB : Bᴴ * B = 1) :
    (A * Z * Bᵀ) * (A * Z * Bᵀ)ᴴ = A * (Z * Zᴴ) * Aᴴ := by
  have h : Bᵀ * (Bᵀ)ᴴ = 1 := by
    simpa only [Matrix.transpose_mul, Matrix.transpose_one, Matrix.transpose_conjTranspose,
      Matrix.conjTranspose_transpose] using congrArg Matrix.transpose hB
  simp only [Matrix.conjTranspose_mul, Matrix.mul_assoc]
  rw [← Matrix.mul_assoc Bᵀ, h]
  simp only [Matrix.one_mul]

omit [DecidableEq κ] in
theorem marginal_minus (Z : Matrix ι κ ℂ) (A : Matrix ι ι ℂ) (B : Matrix κ κ ℂ)
    (hA : Aᴴ * A = 1) :
    (A * Z * Bᵀ)ᵀ * ((A * Z * Bᵀ)ᵀ)ᴴ = B * (Zᵀ * (Zᵀ)ᴴ) * Bᴴ := by
  simpa only [Matrix.transpose_mul, Matrix.transpose_transpose, ← Matrix.mul_assoc]
    using marginal_plus Zᵀ B A hA
end Marginals

section Excursion
variable {ι : Type*} {s : Finset ι} (hs : s.Nonempty)

/-- Maximum minus minimum, computed as the sum of the maxima of `x` and `-x`. -/
def excursion (x : ι → ℝ) : ℝ := s.sup' hs x + s.sup' hs (fun i => -x i)

private theorem max_shift (x y : ι → ℝ) (b : ℝ)
    (h : ∀ i ∈ s, x i - y i ≤ b) : s.sup' hs x ≤ s.sup' hs y + b := by
  apply Finset.sup'_le hs
  intro i hi
  have hy := Finset.le_sup' y hi
  linarith [h i hi]

theorem excursion_lipschitz (x y : ι → ℝ) (b : ℝ)
    (h : ∀ i ∈ s, |x i - y i| ≤ b) : |excursion hs x - excursion hs y| ≤ 2*b := by
  have upper i hi := (abs_le.mp (h i hi)).2
  have lower i hi := (abs_le.mp (h i hi)).1
  have hx := max_shift hs x y b upper
  have hy := max_shift hs y x b (fun i hi => by linarith [lower i hi])
  have hnx := max_shift hs (fun i => -x i) (fun i => -y i) b
    (fun i hi => by linarith [lower i hi])
  have hny := max_shift hs (fun i => -y i) (fun i => -x i) b
    (fun i hi => by linarith [upper i hi])
  unfold excursion
  exact abs_le.mpr ⟨by linarith, by linarith⟩

theorem excursion_continuous (x : ι → ℝ → ℝ)
    (hx : ∀ i ∈ s, Continuous (x i)) : Continuous (fun a => excursion hs (fun i => x i a)) := by
  exact (Continuous.finset_sup'_apply hs hx).add
    (Continuous.finset_sup'_apply hs (fun i hi => (hx i hi).neg))

/-- Conditional IVT for sampled contrast: evolution continuity and true signs are inputs. -/
theorem sampled_crossover (x y : ι → ℝ → ℝ)
    (hx : ∀ i ∈ s, Continuous (x i)) (hy : ∀ i ∈ s, Continuous (y i))
    (F : ℝ) (D : ℝ → ℝ)
    (hD : D = fun a => F * (excursion hs (fun i => x i a) - excursion hs (fun i => y i a)))
    (ends : (D 0 < 0 ∧ 0 < D 1) ∨ (D 1 < 0 ∧ 0 < D 0)) :
    ∃ a ∈ Set.Ioo (0 : ℝ) 1, D a = 0 := by
  have hc : Continuous D := by
    rw [hD]
    exact continuous_const.mul ((excursion_continuous hs x hx).sub (excursion_continuous hs y hy))
  have h := intermediate_value_uIcc (a := (0 : ℝ)) (b := 1) hc.continuousOn
  have z : 0 ∈ Set.uIcc (D 0) (D 1) := by
    rcases ends with ⟨a,b⟩ | ⟨a,b⟩
    · rw [Set.uIcc_of_le (a.le.trans b.le)]
      exact ⟨a.le,b.le⟩
    · rw [Set.uIcc_comm, Set.uIcc_of_le (a.le.trans b.le)]
      exact ⟨a.le,b.le⟩
  obtain ⟨a,ha,hzero⟩ := h z
  rw [Set.uIcc_of_le zero_le_one] at ha
  have ne (b : ℝ) (hb : b = 0 ∨ b = 1) : b ≠ a := by
    intro e
    rw [e] at hb
    rcases ends with ⟨h0,h1⟩ | ⟨h1,h0⟩ <;> rcases hb with rfl | rfl <;> linarith
  exact ⟨a, ⟨lt_of_le_of_ne ha.1 (ne 0 (Or.inl rfl)),
    lt_of_le_of_ne ha.2 (ne 1 (Or.inr rfl)).symm⟩, hzero⟩
end Excursion

section Duhamel
open MeasureTheory

/-- Given a Duhamel representation and its pointwise integrand bound, obtain
the parameter bound at one time. The flow identity is a hypothesis. -/
theorem duhamel_bound {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]
    (p q : E) (f : ℝ → E) (t c a b : ℝ) (ht : 0 ≤ t)
    (eq : p - q = ∫ s in (0 : ℝ)..t, f s)
    (hf : ∀ s ∈ Set.uIoc (0 : ℝ) t, ‖f s‖ ≤ c * |a - b|) :
    ‖p - q‖ ≤ c*t*|a - b| := by
  rw [eq]
  simpa only [sub_zero, abs_of_nonneg ht, mul_right_comm] using
    (intervalIntegral.norm_integral_le_of_norm_le_const hf)
end Duhamel

#print axioms contactProjector_idempotent
#print axioms contactProjector_selfAdjoint
#print axioms contact_binomial
#print axioms contact_two
#print axioms contact_three
#print axioms contact_two_real_magnitudes
#print axioms cycle_rephase
#print axioms marginal_plus
#print axioms marginal_minus
#print axioms excursion_lipschitz
#print axioms excursion_continuous
#print axioms sampled_crossover
#print axioms duhamel_bound

end PairMotion

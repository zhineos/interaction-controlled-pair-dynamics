import Mathlib.Analysis.Fourier.FiniteAbelian.PontryaginDuality
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.LinearAlgebra.Matrix.ConjTranspose
import Mathlib.LinearAlgebra.Matrix.Hermitian
import Mathlib.LinearAlgebra.Matrix.Charpoly.Basic

/-! Finite Bloch transforms and closed walks, independent of crystal structure.
Each coefficient is already defined on the finite displacement group. -/

open scoped BigOperators Matrix

namespace BlochMath

variable {G ι : Type*} [Fintype G] [AddCommGroup G]
  [Fintype ι] [DecidableEq ι]

abbrev Hop (ι : Type*) := Matrix ι ι ℂ

/-- The Bloch transform with the positive character convention. -/
def bloch (T : G → Hop ι) (χ : AddChar G ℂ) : Hop ι :=
  ∑ x, χ x • T x

/-- Coefficient at `x` of the ordered product for walks of length `p`.
Appending displacement `y` uses the coefficient at `x - y` of the shorter
walk and multiplies its matrix on the right by `T y`. -/
def walks [DecidableEq G] (T : G → Hop ι) : ℕ → G → Hop ι
  | 0, x => if x = 0 then 1 else 0
  | p + 1, x => ∑ y, walks T p (x - y) * T y

/-- Ordered matrix product along a word of displacements. -/
def wordProduct (T : G → Hop ι) : {p : ℕ} → (Fin p → G) → Hop ι
  | 0, _ => 1
  | p + 1, r => wordProduct T (fun i => r i.castSucc) * T (r (Fin.last p))

theorem walks_words [DecidableEq G] (T : G → Hop ι) (p : ℕ) (x : G) :
    walks T p x =
      ∑ r : Fin p → G, if (∑ i, r i) = x then wordProduct T r else 0 := by
  induction p generalizing x with
  | zero => simp [walks, wordProduct, eq_comm]
  | succ p ih =>
    change (∑ y, walks T p (x-y) * T y) = _
    rw [← Equiv.sum_comp (Fin.snocEquiv (fun _ : Fin (p+1) => G)), Fintype.sum_prod_type]
    simp only [ih, Finset.sum_mul, ite_mul, zero_mul, Fin.snocEquiv, Equiv.coe_fn_mk,
      Fin.sum_univ_castSucc, Fin.snoc_last, Fin.snoc_castSucc, wordProduct, eq_sub_iff_add_eq]

theorem bloch_walks [DecidableEq G] (T : G → Hop ι) (p : ℕ) (χ : AddChar G ℂ) :
    bloch (walks T p) χ = bloch T χ ^ p := by
  induction p with
  | zero => simp [bloch, walks, smul_ite]
  | succ p ih =>
    rw [pow_succ, ← ih]
    simp only [bloch, walks, Finset.smul_sum, Finset.sum_mul, Finset.mul_sum]
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun y _ => ?_
    calc
      _ = ∑ z, χ (z + y) • (walks T p z * T y) := by
        simpa only [Equiv.coe_addRight, add_sub_cancel_right] using
          (Equiv.sum_comp (Equiv.addRight y)
            (fun x => χ x • (walks T p (x - y) * T y))).symm
      _ = _ := by
        simp only [AddChar.map_add_eq_mul, smul_mul_assoc, mul_smul_comm, smul_smul, mul_comm]

/-- Exact normalized trace moment. This holds for every `p`, with no
Hermiticity assumption. `walks T p 0` returns to the origin on the torus. -/
theorem trace_moment [DecidableEq G] (T : G → Hop ι) (p : ℕ) :
    (∑ χ : AddChar G ℂ, (bloch T χ ^ p).trace) / (Fintype.card G : ℂ) =
      (walks T p 0).trace := by
  have hcard : (Fintype.card G : ℂ) ≠ 0 := Nat.cast_ne_zero.2 Fintype.card_ne_zero
  apply (div_eq_iff hcard).2
  simp_rw [← bloch_walks]
  simp only [bloch, Matrix.trace_sum, Matrix.trace_smul, smul_eq_mul]
  rw [Finset.sum_comm]
  simp_rw [← Finset.sum_mul, AddChar.sum_apply_eq_ite, ite_mul, zero_mul]
  simp [mul_comm]

theorem trace_closed_words [DecidableEq G] (T : G → Hop ι) (p : ℕ) :
    (∑ χ : AddChar G ℂ, (bloch T χ ^ p).trace) / (Fintype.card G : ℂ) =
      ∑ r : Fin p → G, if (∑ i, r i) = 0 then (wordProduct T r).trace else 0 := by
  rw [trace_moment, walks_words, Matrix.trace_sum]
  simp only [apply_ite, Matrix.trace_zero]

omit [Fintype ι] [DecidableEq ι] in
theorem bloch_hermitian (T : G → Hop ι) (h : ∀ x, T (-x) = (T x)ᴴ)
    (χ : AddChar G ℂ) : (bloch T χ).IsHermitian := by
  change (bloch T χ)ᴴ = bloch T χ
  simp only [bloch, Matrix.conjTranspose_sum, Matrix.conjTranspose_smul, ← h]
  have hc (x : G) : star (χ x) = χ (-x) := (χ.map_neg_eq_conj x).symm
  simp_rw [hc]
  exact Equiv.sum_comp (Equiv.neg G) (fun x => χ x • T x)

/-- The `p=2` check in entrywise form, the complex Frobenius norm squared. -/
theorem trace_moment_two [DecidableEq G] (T : G → Hop ι)
    (h : ∀ x, T (-x) = (T x)ᴴ) :
    (∑ χ : AddChar G ℂ, (bloch T χ ^ 2).trace) / (Fintype.card G : ℂ) =
      ∑ x, ∑ i : ι, ∑ j : ι, star (T x j i) * T x j i := by
  rw [trace_moment]
  have hone (x : G) : walks T 1 x = T x := by
    simp only [walks, ite_mul, one_mul, zero_mul, sub_eq_zero]
    simp
  rw [show walks T 2 0 = ∑ x, (T x)ᴴ * T x by
    change (∑ x, walks T 1 (0 - x) * T x) = _
    simp only [zero_sub, hone, h]]
  rw [Matrix.trace_sum]
  simp only [Matrix.trace, Matrix.diag, Matrix.mul_apply, Matrix.conjTranspose_apply]

/-- Conjugation by an invertible orbital basis preserves all trace moments.
For a unitary gauge use `V = Uᴴ`. The theorem applies at each momentum. -/
theorem trace_gauge (H U V : Hop ι) (hVU : V * U = 1) (p : ℕ) :
    ((U * H * V) ^ (p+1)).trace = (H ^ (p+1)).trace := by
  have hp (m : ℕ) : (U * H * V) ^ (m+1) = U * H ^ (m+1) * V := by
    induction m with
    | zero => simp
    | succ m hm =>
      calc
        _ = (U * H ^ (m+1) * V) * (U * H * V) := by rw [pow_succ, hm]
        _ = U * (H ^ (m+1) * (V * U) * H) * V := by simp only [Matrix.mul_assoc]
        _ = _ := by rw [hVU, mul_one, ← pow_succ]
  rw [hp, Matrix.trace_mul_cycle, hVU, one_mul]

theorem charpoly_gauge (H U V : Hop ι) (hVU : V * U = 1) :
    (U * H * V).charpoly = H.charpoly := by
  rw [Matrix.charpoly_mul_comm (U * H) V, ← Matrix.mul_assoc, hVU, one_mul]

/-- A positive scale and scalar shift map the eigenpair equation bijectively.
This scalar-algebra step only requires a nonzero scale. -/
theorem eigenpair_scaling (H : Hop ι) (v : ι → ℂ) (s a e : ℂ) (hs : s ≠ 0) :
    (s • H + a • (1 : Hop ι)).mulVec v = (s*e+a) • v ↔ H.mulVec v = e • v := by
  simp only [Matrix.add_mulVec, Matrix.smul_mulVec, Matrix.one_mulVec, add_smul, mul_smul]
  rw [add_left_inj]
  constructor
  · intro h
    have hz : s • (H.mulVec v - e • v) = 0 := by simp [smul_sub, h]
    exact sub_eq_zero.mp ((smul_eq_zero.mp hz).resolve_left hs)
  · intro h
    rw [h]

theorem occupation_scaling (E μ s a : ℝ) (hs : 0 < s) :
    s * E + a < s * μ + a ↔ E < μ := by
  rw [add_lt_add_iff_right, mul_lt_mul_iff_right₀ hs]

theorem contour_scaling (E μ s a : ℝ) (hs : 0 < s) :
    s * E + a = s * μ + a ↔ E = μ := by
  rw [add_left_inj, mul_right_inj' (ne_of_gt hs)]

end BlochMath

import Mathlib.Data.Matrix.Block
import Mathlib.LinearAlgebra.Matrix.ConjTranspose
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus
import Mathlib.Tactic.Linarith

/-! Algebraic building blocks for the static contact and dynamical residual
enclosures. No interval numerics are imported as Lean assertions. -/

set_option autoImplicit false
open scoped Matrix BigOperators
open MeasureTheory

namespace PairMotion.Certification

section Schur
open Matrix
variable {m n : Type*} [Fintype m] [Fintype n] [DecidableEq m] [DecidableEq n]

/-- First congruence for the contact count, with `A = E - T` and
`B = √U J`. `Ainv` is the Hermitian inverse of `A`. -/
theorem contact_schur_left (A Ainv : Matrix m m ℂ) (B : Matrix m n ℂ)
    (hA : A * Ainv = 1) (hA' : Ainv * A = 1) (hInv : Ainvᴴ = Ainv) :
    let L := fromBlocks (1 : Matrix m m ℂ) (-(Ainv*B)) 0 (1 : Matrix n n ℂ)
    Lᴴ * (fromBlocks A B Bᴴ 1 * L) = fromBlocks A 0 0 (1-Bᴴ*Ainv*B) := by
  have hAB : A * (Ainv * B) = B := by rw [← Matrix.mul_assoc,hA,Matrix.one_mul]
  simp [fromBlocks_conjTranspose,fromBlocks_multiply,hInv,hAB,hA',Matrix.mul_assoc,sub_eq_add_neg,add_comm]

/-- Second congruence on the same block matrix. The algebra does not
state Sylvester's law or prove the numerical inertia values. -/
theorem contact_schur_right (A : Matrix m m ℂ) (B : Matrix m n ℂ) :
    let L := fromBlocks (1 : Matrix m m ℂ) 0 (-Bᴴ) (1 : Matrix n n ℂ)
    Lᴴ * (fromBlocks A B Bᴴ 1 * L) = fromBlocks (A-B*Bᴴ) 0 0 1 := by
  simp [fromBlocks_conjTranspose,fromBlocks_multiply,sub_eq_add_neg]
end Schur

/-- In an orthonormal eigenbasis, the residual norm square is the
weighted squared eigenvalue displacement. This inequality bounds
the total excluded weight once a distance to its spectrum is known. -/
theorem spectral_residual_weight {ι : Type*} (s : Finset ι) (p e : ι → ℝ)
    (E gap : ℝ) (hg : 0 ≤ gap) (hp : ∀ i ∈ s, 0 ≤ p i)
    (separated : ∀ i ∈ s, gap ≤ |e i-E|) :
    gap^2*(∑ i ∈ s,p i) ≤ ∑ i ∈ s,(e i-E)^2*p i := by
  rw [Finset.mul_sum]
  refine Finset.sum_le_sum fun i hi => mul_le_mul_of_nonneg_right ?_ (hp i hi)
  have h := separated i hi
  have z := mul_nonneg (sub_nonneg.mpr h) (add_nonneg (abs_nonneg (e i-E)) hg)
  nlinarith [sq_abs (e i-E)]

/-- A posteriori error accumulation in a unitary interaction frame.
The derivative is the rotated, appropriately scaled residual;
the frame identity and integrability must be supplied by the solver. -/
theorem residual_integral_error {V : Type*} [NormedAddCommGroup V] [NormedSpace ℝ V]
    [CompleteSpace V] (error r : ℝ → V) (s : ℝ) (hs : 0 ≤ s)
    (hr : IntervalIntegrable r volume 0 s)
    (he : ∀ t ∈ Set.uIcc 0 s, HasDerivAt error (r t) t) :
    ‖error s‖ ≤ ‖error 0‖ + ∫ t in (0 : ℝ)..s, ‖r t‖ := by
  have id := intervalIntegral.integral_eq_sub_of_hasDerivAt he hr
  calc
    ‖error s‖ = ‖error 0 + ∫ t in (0 : ℝ)..s, r t‖ := by rw [id,add_comm,sub_add_cancel]
    _ ≤ ‖error 0‖ + ‖∫ t in (0 : ℝ)..s, r t‖ := norm_add_le _ _
    _ ≤ _ := add_le_add_right (intervalIntegral.norm_integral_le_integral_norm hs) _

#print axioms contact_schur_left
#print axioms contact_schur_right
#print axioms spectral_residual_weight
#print axioms residual_integral_error

end PairMotion.Certification

import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Complex.RealDeriv
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus
import Mathlib.Tactic.Ring

/-! Differential and integrated gauge/work identities for finite matrices.
The Hamiltonian transformation and physical current normalization appear
explicitly as hypotheses; no numerical trajectories enter these theorems. -/

set_option autoImplicit false
open MeasureTheory

namespace PairMotion

/-- Donor phases turn the cell-only hopping phase into the physical
phase with bond displacement `R + τj - τi`. -/
theorem peierls_phase_factorization (s R τi τj : ℝ) :
    Complex.exp ((Real.pi : ℂ)*Complex.I*s*τi) *
      Complex.exp (-(Real.pi : ℂ)*Complex.I*s*R) *
      Complex.exp (-(Real.pi : ℂ)*Complex.I*s*τj) =
    Complex.exp (-(Real.pi : ℂ)*Complex.I*s*(R+τj-τi)) := by
  rw [← Complex.exp_add, ← Complex.exp_add]
  congr 1
  ring

/-- Derivative of a physical Peierls bond in arc coordinate `s`.
The factor multiplying `-π` is exactly the bond current factor. -/
theorem peierls_bond_deriv (h : ℂ) (r s : ℝ) :
    HasDerivAt (fun x : ℝ => h * Complex.exp (-(Real.pi : ℂ)*Complex.I*r*x))
      (-(Real.pi : ℂ)*(Complex.I*r*(h*Complex.exp (-(Real.pi : ℂ)*Complex.I*r*s)))) s := by
  let a : ℂ := -(Real.pi : ℂ)*Complex.I*r
  have hn := ((hasDerivAt_id (s : ℂ)).const_mul a)
  have hd := (((Complex.hasDerivAt_exp (a*s)).comp (s : ℂ) hn).const_mul h).comp_ofReal
  convert hd using 1
  · simp [a]
  · simp [a, mul_assoc, mul_left_comm, mul_comm]

variable {M : Type*} [NormedRing M] [NormedAlgebra ℝ M]

/-- Exact transformation of a propagator solution under a differentiable
time-dependent frame. Take `η = i ħ · I` in the Schrödinger equation. -/
theorem gauge_propagation (G S : ℝ → M) (G' S' Hp Hs η : M) (t : ℝ)
    (hg : HasDerivAt G G' t) (hs : HasDerivAt S S' t)
    (cent : η * G t = G t * η)
    (heq : η * S' = Hs * S t)
    (frame : Hp * G t = G t * Hs + η * G') :
    HasDerivAt (fun x => G x * S x) (G' * S t + G t * S') t ∧
      η * (G' * S t + G t * S') = Hp * (G t * S t) := by
  refine ⟨?_, ?_⟩
  · change HasDerivAt (G * S) _ t
    exact hg.mul hs
  · calc
      _ = (η * G') * S t + (η * G t) * S' := by simp [mul_add, mul_assoc]
      _ = (η * G') * S t + (G t * Hs) * S t := by rw [cent, mul_assoc (G t) η, heq, ← mul_assoc]
      _ = Hp * (G t * S t) := by rw [← add_mul, add_comm, ← frame, mul_assoc]

/-- The Schrödinger commutator contributes zero to the change of the
mechanical energy. The derivative that remains is the explicit drive. -/
theorem mechanical_energy_deriv (tr : M →L[ℝ] ℝ)
    (cyclic : ∀ A B : M, tr (A * B) = tr (B * A))
    (ρ H : ℝ → M) (H' B : M) (t : ℝ)
    (hr : HasDerivAt ρ (H t * B - B * H t) t)
    (hh : HasDerivAt H H' t) :
    HasDerivAt (fun x => tr (ρ x * H x)) (tr (ρ t * H')) t := by
  have hprod := hr.mul hh
  have hd := tr.hasFDerivAt.comp_hasDerivAt t hprod
  have hz : tr ((H t * B - B * H t) * H t) = 0 := by
    rw [sub_mul, map_sub, mul_assoc, cyclic (H t) (B * H t), sub_self]
  change HasDerivAt (tr ∘ (ρ * H)) _ t
  rw [map_add, hz, zero_add] at hd
  exact hd

/-- If explicit energy differentiation is minus the physical prefactor
times the displacement current, integration gives the work identity.
In the manuscript the constant is `2 F ‖g‖`. -/
theorem mechanical_work (tr : M →L[ℝ] ℝ)
    (cyclic : ∀ A B : M, tr (A * B) = tr (B * A))
    (ρ H H' B : ℝ → M) (j : ℝ → ℝ) (c a b : ℝ)
    (hr : ∀ t ∈ Set.uIcc a b, HasDerivAt ρ (H t * B t - B t * H t) t)
    (hh : ∀ t ∈ Set.uIcc a b, HasDerivAt H (H' t) t)
    (normalization : ∀ t ∈ Set.uIcc a b, tr (ρ t * H' t) = -(c * j t))
    (hj : IntervalIntegrable j volume a b) :
    tr (ρ b * H b) - tr (ρ a * H a) = -(c * ∫ t in a..b, j t) := by
  have he t ht := mechanical_energy_deriv tr cyclic ρ H (H' t) (B t) t (hr t ht) (hh t ht)
  have hd (t : ℝ) (ht : t ∈ Set.uIcc a b) :
      HasDerivAt (fun x => tr (ρ x * H x)) (-(c * j t)) t :=
    normalization t ht ▸ he t ht
  have hf := intervalIntegral.integral_eq_sub_of_hasDerivAt hd (hj.const_mul c).neg
  simpa only [intervalIntegral.integral_neg, intervalIntegral.integral_const_mul] using hf.symm

/-- Duhamel identity in an interaction frame. `L` is the forward
propagator and `R` is the inverse propagator for the comparison generator.
Their differential equations and integrability are explicit hypotheses. -/
theorem duhamel_interaction_frame [CompleteSpace M] (L R A B : ℝ → M) (a b : ℝ)
    (hL : ∀ t ∈ Set.uIcc a b, HasDerivAt L (A t * L t) t)
    (hR : ∀ t ∈ Set.uIcc a b, HasDerivAt R (-(R t * B t)) t)
    (hint : IntervalIntegrable (fun t => R t * (A t - B t) * L t) volume a b) :
    R b * L b - R a * L a = ∫ t in a..b, R t * (A t - B t) * L t := by
  have hd (t : ℝ) (ht : t ∈ Set.uIcc a b) :
      HasDerivAt (R * L) (R t * (A t - B t) * L t) t := by
    have h := (hR t ht).mul (hL t ht)
    convert h using 1
    simp only [sub_eq_add_neg, add_mul, mul_add, mul_neg, neg_mul, mul_assoc, add_comm]
  exact (intervalIntegral.integral_eq_sub_of_hasDerivAt hd hint).symm

#print axioms gauge_propagation
#print axioms peierls_phase_factorization
#print axioms peierls_bond_deriv
#print axioms mechanical_energy_deriv
#print axioms mechanical_work
#print axioms duhamel_interaction_frame

end PairMotion

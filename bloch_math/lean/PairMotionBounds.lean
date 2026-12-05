import Mathlib.Analysis.Convex.Deriv
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! The interpolation pad for the free-edge mesh. Derivative bounds
are mathematical hypotheses; the numerical matrix norms are not certified. -/

set_option autoImplicit false

namespace PairMotion

/-- One-sided linear interpolant error. A lower bound on the second
derivative suffices for an upper bound on the function. -/
theorem mesh_linear_upper (f f' f'' : ℝ → ℝ) (a b M t : ℝ)
    (hab : a ≤ b) (ht : 0 ≤ t) (ht' : t ≤ 1) (hM : 0 ≤ M)
    (hf : ∀ x ∈ Set.Icc a b, HasDerivAt f (f' x) x)
    (hf' : ∀ x ∈ Set.Icc a b, HasDerivAt f' (f'' x) x)
    (bound : ∀ x ∈ Set.Icc a b, -M ≤ f'' x) :
    f ((1-t)*a+t*b) ≤ (1-t)*f a+t*f b+M*(b-a)^2/8 := by
  let g : ℝ → ℝ := fun x => f x+M/2*x^2
  let g' : ℝ → ℝ := fun x => f' x+M*x
  have d₁ (x : ℝ) (hx : x ∈ Set.Icc a b) : HasDerivAt g (g' x) x := by
    have hd := (hf x hx).add ((hasDerivAt_pow 2 x).const_mul (M/2))
    change HasDerivAt (f + fun y => M/2*y^2) _ x
    convert hd using 1
    dsimp [g']
    ring
  have d₂ (x : ℝ) (hx : x ∈ Set.Icc a b) : HasDerivAt g' (f'' x+M) x := by
    change HasDerivAt (f' + fun y => M*y) _ x
    have hd := (hf' x hx).add ((hasDerivAt_id x).const_mul M)
    rw [mul_one] at hd
    exact hd
  have cv : ConvexOn ℝ (Set.Icc a b) g := by
    refine convexOn_of_hasDerivWithinAt2_nonneg (f' := g') (f'' := fun x => f'' x+M) (convex_Icc a b)
      (fun x hx => (d₁ x hx).continuousAt.continuousWithinAt) ?_ ?_ ?_
    · exact fun x hx => (d₁ x (interior_subset hx)).hasDerivWithinAt
    · exact fun x hx => (d₂ x (interior_subset hx)).hasDerivWithinAt
    · exact fun x hx => by linarith [bound x (interior_subset hx)]
  have hg := cv.2 (Set.left_mem_Icc.mpr hab) (Set.right_mem_Icc.mpr hab)
      (sub_nonneg.mpr ht') ht (sub_add_cancel 1 t)
  change f ((1-t)*a+t*b)+M/2*((1-t)*a+t*b)^2 ≤
    (1-t)*(f a+M/2*a^2)+t*(f b+M/2*b^2) at hg
  have htmax : t*(1-t) ≤ 1/4 := by nlinarith [sq_nonneg (t-1/2)]
  have hpad := mul_le_mul_of_nonneg_left htmax
    (mul_nonneg (show 0 ≤ M/2 by positivity) (sq_nonneg (b-a)))
  calc
    f ((1-t)*a+t*b) ≤ (1-t)*(f a+M/2*a^2)+t*(f b+M/2*b^2)
        - M/2*((1-t)*a+t*b)^2 := by linarith
    _ = (1-t)*f a+t*f b+(M/2*(b-a)^2)*(t*(1-t)) := by ring
    _ ≤ (1-t)*f a+t*f b+M*(b-a)^2/8 := by linarith

/-- Compose the two one-axis bounds with nonnegative convex weights. In
the mesh application `px` and `py` are `M Δk²/8` for the two axes. -/
theorem mesh_bilinear_upper (f : ℝ → ℝ → ℝ) (a b c d x y t u px py top : ℝ)
    (ht : 0 ≤ t) (ht' : t ≤ 1) (hu : 0 ≤ u) (hu' : u ≤ 1)
    (hx : f x y ≤ (1-t)*f a y+t*f b y+px)
    (hy₁ : f a y ≤ (1-u)*f a c+u*f a d+py)
    (hy₂ : f b y ≤ (1-u)*f b c+u*f b d+py)
    (h₁ : f a c ≤ top) (h₂ : f a d ≤ top)
    (h₃ : f b c ≤ top) (h₄ : f b d ≤ top) :
    f x y ≤ top+px+py := by
  have lean_y (v w : ℝ) (hv : v ≤ top) (hw : w ≤ top) :
      (1-u)*v+u*w ≤ top := by
    have hv' := mul_le_mul_of_nonneg_left hv (sub_nonneg.mpr hu')
    have hw' := mul_le_mul_of_nonneg_left hw hu
    linarith
  have hya := mul_le_mul_of_nonneg_left (hy₁.trans
    (add_le_add_left (lean_y _ _ h₁ h₂) py)) (sub_nonneg.mpr ht')
  have hyb := mul_le_mul_of_nonneg_left (hy₂.trans
    (add_le_add_left (lean_y _ _ h₃ h₄) py)) ht
  linarith

#print axioms mesh_linear_upper
#print axioms mesh_bilinear_upper

end PairMotion

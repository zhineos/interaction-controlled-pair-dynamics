import PairMotionAdiabaticGroup
import PairMotionReducedGenerator
import PairMotionSpectralRobustness
import Mathlib.Topology.Order.IntermediateValue
import Mathlib.Topology.Order.Lattice

/-! Composition for a finite sequence of certified microsteps and endpoint
signs. The local defect enclosures, rank projection and the continuity of
sample energies are hypotheses; no physical trajectory is computed here. -/

set_option autoImplicit false
open scoped BigOperators
open Set

namespace PairMotion.CertificateComposition

/-- Iterate the local continuous-defect inequality and the endpoint jump
inequality; both are incurred before the next stored state is scored. -/
theorem step_prefix (error defect jump : ℕ → ℝ) (launch : ℝ) (n : ℕ)
    (initial : error 0 ≤ launch)
    (step : ∀ i < n, error (i+1) ≤ error i+defect i+jump i) :
    error n ≤ launch+(∑ i ∈ Finset.range n, defect i)+(∑ i ∈ Finset.range n, jump i) := by
  induction n with
  | zero => simpa using initial
  | succ n ih =>
      have hn := ih (fun i hi => step i (Nat.lt_trans hi (Nat.lt_succ_self n)))
      have h := step n (Nat.lt_succ_self n)
      rw [Finset.sum_range_succ,Finset.sum_range_succ]
      linarith

/-- Exact allowance accumulation is the same whether or not a checkpoint
splits it. The checkpoint must preserve the prefix allowance and state;
this theorem is not a proof of the filesystem implementation. -/
theorem checkpoint_split (d j : ℕ → ℝ) (launch : ℝ) (n m : ℕ) :
    launch + (∑ i ∈ Finset.range (n+m), d i) + (∑ i ∈ Finset.range (n+m), j i) =
      (launch + (∑ i ∈ Finset.range n, d i) + (∑ i ∈ Finset.range n, j i)) +
        (∑ i ∈ Finset.range m, d (n+i)) + (∑ i ∈ Finset.range m, j (n+i)) := by
  rw [Finset.sum_range_add,Finset.sum_range_add]
  abel

/-- The sufficient reduced packet cap is transferred in amplitude, not by
adding the out-of-group probability to a reduced probability. -/
theorem packet_to_native_gate (r e nativeAmp : ℝ)
    (hr : 0 ≤ r) (he : 0 ≤ e) (hn : 0 ≤ nativeAmp)
    (reduced : r^2 ≤ 895/1000000000) (groupError : e ≤ 5364/100000000)
    (transport : nativeAmp ≤ r+e) : nativeAmp^2 ≤ 1/1000000 := by
  exact (pow_le_pow_left₀ hn transport 2).trans
    (PairMotion.AdiabaticGroup.reduced_threshold_sufficient r e hr he reduced groupError).le

/-- Compose the reduced-packet test with the conditional retained sign
transfer for one fixed comparison; use it separately for each source. -/
theorem retained_sign_from_reduced_gate
    (raw nominal rawPole nominalPole δ q nativeAmp Qcross Hcross r e : ℝ)
    (hr : 0 ≤ r) (he : 0 ≤ e) (hn : 0 ≤ nativeAmp)
    (reduced : r^2 ≤ 895/1000000000) (groupError : e ≤ 5364/100000000)
    (transport : nativeAmp ≤ r+e)
    (hd : δ ≤ 6/100000) (hq : q ≤ 1/10000000)
    (crossQ : Qcross ≤ (Real.sqrt q+Real.sqrt δ)^2)
    (crossH : Hcross ≤ (Real.sqrt (nativeAmp^2)+Real.sqrt δ)^2)
    (err : |(raw-nominal)-(rawPole-nominalPole)| ≤
       (420805/100)*((504938364/100000000)*(q+Qcross)+(1344094/1000000)*(nativeAmp^2+Hcross)))
    (pole : rawPole-nominalPole ≤ -208/100) : raw-nominal < 0 := by
  have h := packet_to_native_gate r e nativeAmp hr he hn reduced groupError transport
  exact PairMotion.ReducedGenerator.conditional_common_preparation_sign
    raw nominal rawPole nominalPole δ q (nativeAmp^2) Qcross Hcross hd hq h crossQ crossH err pole

theorem sampled_excursion_continuous {ι : Type*} {s : Finset ι} (hs : s.Nonempty)
    (x : ι → ℝ → ℝ) (t : Set ℝ) (hx : ∀ j ∈ s, ContinuousOn (x j) t) :
    ContinuousOn (fun u => PairMotion.SpectralRobustness.excursion hs (fun j => x j u)) t := by
  unfold PairMotion.SpectralRobustness.excursion
  exact (ContinuousOn.finset_sup'_apply hs hx).add
    (ContinuousOn.finset_sup'_apply hs (fun j hj => (hx j hj).neg))

/-- A sampled contrast has an interior zero when the two exact endpoint
signs are opposite. Continuity of each score is enough; uniqueness,
monotonicity and equality across the two sources are not conclusions. -/
theorem sampled_contrast_crossover {ι : Type*} {s : Finset ι} (hs : s.Nonempty)
    (u₀ : ℝ) (hu : 0 < u₀) (raw nominal : ι → ℝ → ℝ)
    (hraw : ∀ j ∈ s, ContinuousOn (raw j) (Icc 0 u₀))
    (hnom : ∀ j ∈ s, ContinuousOn (nominal j) (Icc 0 u₀))
    (positive : 0 < PairMotion.SpectralRobustness.excursion hs (fun j => raw j 0)
      - PairMotion.SpectralRobustness.excursion hs (fun j => nominal j 0))
    (negative : PairMotion.SpectralRobustness.excursion hs (fun j => raw j u₀)
      - PairMotion.SpectralRobustness.excursion hs (fun j => nominal j u₀) < 0) :
    ∃ u ∈ Ioo 0 u₀, PairMotion.SpectralRobustness.excursion hs (fun j => raw j u)
      - PairMotion.SpectralRobustness.excursion hs (fun j => nominal j u) = 0 := by
  let f (u : ℝ) := PairMotion.SpectralRobustness.excursion hs (fun j => raw j u)
      - PairMotion.SpectralRobustness.excursion hs (fun j => nominal j u)
  have hf : ContinuousOn f (Icc 0 u₀) :=
    (sampled_excursion_continuous hs raw _ hraw).sub (sampled_excursion_continuous hs nominal _ hnom)
  have hz : 0 ∈ Icc (f u₀) (f 0) := ⟨negative.le,positive.le⟩
  obtain ⟨u,hu',hzero⟩ := intermediate_value_Icc' hu.le hf hz
  have left : 0 < u := lt_of_le_of_ne hu'.1 (by
    intro h
    rw [← h] at hzero
    exact (ne_of_gt positive) hzero)
  have right : u < u₀ := lt_of_le_of_ne hu'.2 (by
    intro h
    rw [h] at hzero
    exact (ne_of_lt negative) hzero)
  exact ⟨u,⟨left,right⟩,hzero⟩

#print axioms step_prefix
#print axioms checkpoint_split
#print axioms packet_to_native_gate
#print axioms retained_sign_from_reduced_gate
#print axioms sampled_excursion_continuous
#print axioms sampled_contrast_crossover

end PairMotion.CertificateComposition

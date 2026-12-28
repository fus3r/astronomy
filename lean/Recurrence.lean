import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-!
Earlier and later columns occupy disjoint observations in the application.
All vectors are in coordinates divided by the nominal per-strip noise scale.
The inequalities do not require independent or Gaussian errors.
-/
noncomputable section
namespace Recurrence
open Finset
variable {ι J : Type*} [Fintype ι] [Fintype J]

/-- Every earlier coefficient is at least r times the later coefficient.
The earlier response has nonpositive score, so additional earlier light
cannot raise the joint score. -/
theorem mixture (u v c d : J → ℝ) (r : ℝ)
    (pos : ∀ j, 0 ≤ c j) (repeatBound : ∀ j, r*c j ≤ d j)
    (old : ∀ j, v j ≤ 0) (joint : ∀ j, u j + r*v j ≤ 0) :
    ∑ j, (c j*u j + d j*v j) ≤ 0 := by
  apply sum_nonpos
  intro j _
  have s := mul_nonpos_of_nonneg_of_nonpos (pos j) (joint j)
  have t := mul_nonpos_of_nonneg_of_nonpos (sub_nonneg.mpr (repeatBound j)) (old j)
  calc
    _ = c j * (u j + r * v j) + (d j - r*c j) * v j := by ring
    _ ≤ 0 := add_nonpos s t

/-- A positive measured contrast is a lower bound on the error projection
for every repeated mixture. Cauchy-Schwarz converts it to a norm floor. -/
theorem separation (w y e : ι → ℝ) (a b : J → ι → ℝ) (c d : J → ℝ)
    (r L : ℝ) (pos : ∀ j, 0 ≤ c j) (repeatBound : ∀ j, r*c j ≤ d j)
    (model : ∀ i, y i = (∑ j, (c j*a j i + d j*b j i)) + e i)
    (old : ∀ j, ∑ i, w i * b j i ≤ 0)
    (joint : ∀ j, (∑ i, w i * a j i) + r * (∑ i, w i * b j i) ≤ 0)
    (observed : 0 < ∑ i, w i * y i)
    (floorBound : (∑ i, w i ^ 2) * L ^ 2 < (∑ i, w i * y i) ^ 2) :
    L ^ 2 < ∑ i, e i ^ 2 := by
  have bound := mixture (fun j => ∑ i, w i * a j i) (fun j => ∑ i, w i * b j i)
    c d r pos repeatBound old joint
  have proj : (∑ i, w i * y i) ≤ ∑ i, w i * e i := by
    have eq : (∑ i, w i * y i) =
        (∑ j, (c j * (∑ i, w i * a j i) + d j * (∑ i, w i * b j i))) +
        ∑ i, w i * e i := by
      simp_rw [model, mul_add, Finset.mul_sum, mul_add, Finset.sum_add_distrib]
      congr 1
      congr 1
      · rw [sum_comm]
        apply sum_congr rfl
        intro j _
        apply sum_congr rfl
        intro i _
        ring
      · rw [sum_comm]
        apply sum_congr rfl
        intro j _
        apply sum_congr rfl
        intro i _
        ring
    rw [eq]
    exact add_le_of_nonpos_left bound
  have cs := Finset.sum_mul_sq_le_sq_mul_sq univ w e
  have h := (floorBound.trans_le (pow_le_pow_left₀ observed.le proj 2)).trans_le cs
  by_contra! hle
  exact h.not_ge (mul_le_mul_of_nonneg_left hle (sum_nonneg fun _ _ => sq_nonneg _))

/-- With column leakage proportional to the integration weight, subtract at
most lambda times the total earlier brightness index. -/
theorem leakage (u v c d h : J → ℝ) (r lam : ℝ)
    (pos : ∀ j, 0 ≤ c j) (repeatBound : ∀ j, r*c j ≤ d j)
    (old : ∀ j, v j ≤ lam*h j)
    (joint : ∀ j, u j + r*v j ≤ r*(lam*h j)) :
    ∑ j, (c j*u j + d j*v j) ≤ lam * ∑ j, d j*h j := by
  have bound := mixture u (fun j => v j - lam*h j) c d r pos repeatBound
    (fun j => sub_nonpos.mpr (old j))
    (fun j => by
      rw [mul_sub]
      linarith only [joint j])
  rw [← sub_nonpos, Finset.mul_sum, ← Finset.sum_sub_distrib]
  calc
    _ = ∑ j, (c j*u j + d j*(v j - lam*h j)) := by
      apply sum_congr rfl
      intro j _
      ring
    _ ≤ 0 := bound

end Recurrence

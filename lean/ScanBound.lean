import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity

noncomputable section
namespace ScanBound
open Finset
variable {ι : Type*} [Fintype ι]

/-- A sector in the sky including both senses of an axis. -/
def sector (lo hi east north : ℝ) : ℝ :=
  (north - lo * east) * (hi * east - north)

lemma onAxis {lo hi east north slope : ℝ} (direction : north = slope * east)
    (lower : lo ≤ slope) (upper : slope ≤ hi) :
    0 ≤ sector lo hi east north := by
  have hh : 0 ≤ (slope-lo) * (hi-slope) * east^2 :=
    mul_nonneg (mul_nonneg (sub_nonneg.mpr lower) (sub_nonneg.mpr upper))
      (sq_nonneg _)
  rw [sector, direction]
  linarith only [hh]

lemma light {p : ℝ} (lo : 1/5 ≤ p) (hi : p ≤ 4/5) :
    4/25 ≤ p * (1-p) := by
  linarith only [mul_nonneg (sub_nonneg.mpr lo) (sub_nonneg.mpr hi)]

def readout (w y : ι → ℝ) : ℝ := ∑ i, w i * y i
def adverse (w t : ι → ℝ) (low high : ℝ) : ℝ :=
  ∑ i, min (w i * low) (w i * high) * (t i)^2

lemma signed {w l h a : ℝ} (lo : l ≤ a) (hi : a ≤ h) :
    min (w*l) (w*h) ≤ w*a := by
  rcases le_total 0 w with hw|hw
  · exact (min_le_left _ _).trans (mul_le_mul_of_nonneg_left lo hw)
  · exact (min_le_right _ _).trans (mul_le_mul_of_nonpos_left hi hw)

lemma cancel (w flag : ι → ℝ) (a b : ℝ)
    (hw : ∑ i, w i = 0) (hf : ∑ i, w i * flag i = 0) :
    readout w (fun i => a + b * flag i) = 0 := by
  unfold readout
  calc
    _ = a * (∑ i, w i) + b * (∑ i, w i * flag i) := by
      rw [mul_sum, mul_sum, ← sum_add_distrib]
      exact sum_congr rfl fun _ _ => by ring
    _ = 0 := by rw [hw,hf,mul_zero,mul_zero,add_zero]

/-- A positive quadratic certificate gives a bound for every allowed
    response. The scan projections t may include motion terms. -/
theorem envelope (w y t gain base err : ι → ℝ)
    (q low high L H east north c d : ℝ)
    (model : ∀ i, y i = base i + q * gain i * (t i)^2 + err i)
    (response : ∀ i, low ≤ gain i ∧ gain i ≤ high)
    (remove : readout w base = 0)
    (mass : 4/25 ≤ q) (size : d^2 ≤ east^2 + north^2)
    (cone : 0 ≤ sector L H east north) (cm : 0 ≤ c)
    (certificate : east^2 + north^2 + c * sector L H east north ≤
      adverse w t low high) :
    4/25 * d^2 - readout w y ≤ -(readout w err) := by
  have step : q * adverse w t low high ≤
      readout w y - readout w base - readout w err := by
    unfold readout adverse
    rw [mul_sum, ← sum_sub_distrib, ← sum_sub_distrib]
    apply sum_le_sum
    intro i _
    rw [model i]
    have hq : 0 ≤ q := by linarith only [mass]
    have h := mul_le_mul_of_nonneg_left
      (mul_le_mul_of_nonneg_right
        (signed (w := w i) (response i).1 (response i).2) (sq_nonneg (t i))) hq
    linarith only [h]
  have lowbound : d^2 ≤ adverse w t low high := by
    linarith only [size, certificate, mul_nonneg cm cone]
  have hz : (4:ℝ)/25 * d^2 ≤ q * adverse w t low high :=
    mul_le_mul mass lowbound (sq_nonneg d) (by linarith only [mass])
  linarith only [hz, step, remove]

lemma energy (w err : ι → ℝ) (gap : ℝ)
    (pos : 0 ≤ gap) (needed : gap ≤ -(readout w err)) :
    gap^2 ≤ (∑ i, w i ^ 2) * (∑ i, err i ^ 2) := by
  have t := mul_self_le_mul_self pos needed
  have v := sum_mul_sq_le_sq_mul_sq univ w err
  unfold readout at t
  linarith only [t, v]

#print axioms onAxis
#print axioms light
#print axioms signed
#print axioms cancel
#print axioms envelope
#print axioms energy
end ScanBound

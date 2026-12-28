import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-!
The three aperture means are weighted independently. Compare the radial
profile to the chord across the middle aperture in squared radius.
-/
noncomputable section
namespace Cloud

/-- If the profile lies above the extended chord in the outer two bands
and below it in the middle one, the balanced contrast is nonnegative. -/
theorem balanced (t₀ t₁ t₂ u₀ u₁ u₂ w a b : ℝ)
    (lo : 0 ≤ w) (hi : w ≤ 1) (mom : w*t₀+(1-w)*t₂ = t₁)
    (inner : a+b*t₀ ≤ u₀) (mid : u₁ ≤ a+b*t₁) (outer : a+b*t₂ ≤ u₂) :
    0 ≤ w*u₀-u₁+(1-w)*u₂ := by
  have zero : w*(a+b*t₀)-(a+b*t₁)+(1-w)*(a+b*t₂) = 0 := by
    rw [← mom]
    ring
  linarith only [zero, mul_le_mul_of_nonneg_left inner lo, mid,
                 mul_le_mul_of_nonneg_left outer (sub_nonneg.mpr hi)]

/-- A kernel mixture can contain an arbitrarily broad component whose
response is only known to be nonnegative. Any missing light is charged
to the allowance E in the signed contrast. -/
theorem budget (A r h core broad other error E obs : ℝ)
    (positive : 0 ≤ A) (fraction : 0 ≤ r) (cap : r ≤ 1)
    (response : h ≤ core) (tail : 0 ≤ broad) (nuisance : 0 ≤ other)
    (allowed : -E ≤ error)
    (model : obs = A*(r*core+(1-r)*broad)+other+error) :
    A*r*h ≤ obs+E := by
  have s : r*h ≤ r*core+(1-r)*broad :=
    le_add_of_le_of_nonneg (mul_le_mul_of_nonneg_left response fraction)
      (mul_nonneg (sub_nonneg.mpr cap) tail)
  rw [model, mul_assoc]
  linarith only [mul_le_mul_of_nonneg_left s positive, nuisance, allowed]

end Cloud

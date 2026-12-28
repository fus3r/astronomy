import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
# A small wobble leaves two answers

Two stars have mass ratio `q` and light ratio `l`. In units of their separation the centre of light
circles the centre of mass at a distance `wobble q l`. A narrow image of the pair, scanned along
the line that joins the stars, is wider by `gain l` times what two equal stars would add.

The one physical assumption is that the companion gives at most the square of its mass ratio in
light, `l ≤ q ^ 2`. This bound is a modeling assumption. A dark companion has `l = 0`.
-/

namespace TwoAnswers

/-- Distance of the centre of light from the centre of mass, over the separation. -/
noncomputable def wobble (q l : ℝ) : ℝ := q / (1 + q) - l / (1 + l)

/-- Extra width over that of an equal pair, `4 β (1 - β)` for the light fraction `β = l / (1 + l)`. -/
noncomputable def gain (l : ℝ) : ℝ := 4 * (l / (1 + l)) * (1 - l / (1 + l))

lemma share_mono {a b : ℝ} (ha : 0 ≤ a) (h : a ≤ b) : a / (1 + a) ≤ b / (1 + b) := by
  rw [div_le_div_iff₀ (by linarith) (by linarith)]
  nlinarith

/-- The wobble is at least the value for a companion on the square relation. -/
lemma least {q l : ℝ} (hq : 0 ≤ q) (hl : 0 ≤ l) (dim : l ≤ q ^ 2) :
    q * (1 - q) / ((1 + q) * (1 + q ^ 2)) ≤ wobble q l := by
  have h := share_mono hl dim
  have c : 0 < 1 + q ^ 2 := by positivity
  have s : 0 < 1 + q := by linarith
  have e : q * (1 - q) / ((1 + q) * (1 + q ^ 2)) = q / (1 + q) - q ^ 2 / (1 + q ^ 2) := by
    field_simp
    ring
  unfold wobble
  linarith

/-- A dim companion adds almost no width. -/
lemma faint {l e : ℝ} (hl : 0 ≤ l) (h : l ≤ e) : gain l ≤ 4 * e := by
  have p : 0 < 1 + l := by linarith
  have b : l / (1 + l) ≤ l := by
    rw [div_le_iff₀ p]
    nlinarith
  have z : 0 ≤ l / (1 + l) := by positivity
  unfold gain
  nlinarith

/-- The gain from the light fraction, written around one half. -/
lemma around (l : ℝ) : gain l = 1 - (1 - 2 * (l / (1 + l))) ^ 2 := by
  unfold gain
  ring

/-- A bright companion adds nearly the width of an equal pair. -/
lemma bright {l b : ℝ} (hl : 0 ≤ l) (one : l ≤ 1) (h : b ≤ l / (1 + l)) :
    1 - (1 - 2 * b) ^ 2 ≤ gain l := by
  have t : l / (1 + l) ≤ 1 / 2 := by
    rw [div_le_div_iff₀ (by linarith) (by norm_num)]
    linarith
  rw [around]
  nlinarith

/-- A wobble of at most a twentieth of the separation leaves a gain below 0.015 or above 0.95. -/
theorem twentieth {q l : ℝ} (hq : 0 ≤ q) (q1 : q ≤ 1) (hl : 0 ≤ l) (dim : l ≤ q ^ 2)
    (small : wobble q l ≤ 1 / 20) : gain l ≤ 3 / 200 ∨ 19 / 20 ≤ gain l := by
  have c : 0 < (1 + q) * (1 + q ^ 2) := by positivity
  have w := (least hq hl dim).trans small
  rw [div_le_iff₀ c] at w
  rcases le_or_gt q (3 / 50) with low | high
  · left
    have d : l ≤ (3 / 50) ^ 2 := dim.trans (pow_le_pow_left₀ hq low 2)
    have := faint hl d
    norm_num at this ⊢
    linarith
  · right
    have up : 4 / 5 ≤ q := by
      by_contra k
      push Not at k
      have m := mul_pos (sub_pos.mpr high) (sub_pos.mpr k)
      nlinarith [mul_pos m (by linarith : (0 : ℝ) < q)]
    have one : l ≤ 1 := dim.trans (pow_le_one₀ hq q1)
    have s := share_mono (by norm_num : (0 : ℝ) ≤ 4 / 5) up
    have b : 71 / 180 ≤ l / (1 + l) := by
      unfold wobble at small
      norm_num at s
      linarith
    have := bright hl one b
    norm_num at this ⊢
    linarith

/-- A wobble of at most a tenth leaves a gain below 0.08 or above 0.79. -/
theorem tenth {q l : ℝ} (hq : 0 ≤ q) (q1 : q ≤ 1) (hl : 0 ≤ l) (dim : l ≤ q ^ 2)
    (small : wobble q l ≤ 1 / 10) : gain l ≤ 2 / 25 ∨ 79 / 100 ≤ gain l := by
  have c : 0 < (1 + q) * (1 + q ^ 2) := by positivity
  have w := (least hq hl dim).trans small
  rw [div_le_iff₀ c] at w
  rcases le_or_gt q (7 / 50) with low | high
  · left
    have d : l ≤ (7 / 50) ^ 2 := dim.trans (pow_le_pow_left₀ hq low 2)
    have := faint hl d
    norm_num at this ⊢
    linarith
  · right
    have up : 3 / 5 ≤ q := by
      by_contra k
      push Not at k
      have m := mul_pos (sub_pos.mpr high) (sub_pos.mpr k)
      nlinarith [mul_pos m (by linarith : (0 : ℝ) < q)]
    have one : l ≤ 1 := dim.trans (pow_le_one₀ hq q1)
    have s := share_mono (by norm_num : (0 : ℝ) ≤ 3 / 5) up
    have b : 11 / 40 ≤ l / (1 + l) := by
      unfold wobble at small
      norm_num at s
      linarith
    have := bright hl one b
    norm_num at this ⊢
    linarith

end TwoAnswers

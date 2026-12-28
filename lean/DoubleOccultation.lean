import Mathlib.Algebra.Group.Basic
import Mathlib.Tactic.Abel
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Linarith

noncomputable section
namespace DoubleOccultation

section Shadows

variable {E : Type*} [AddCommGroup E]

/-- At fixed range, the observer's shadow coordinate is the position of
the body less the projected position of the star. All coordinates in km. -/
def shadow (body star : E) := body - star

theorem stellar_shift (b s₁ s₂ : E) :
    shadow b s₂ - shadow b s₁ = -(s₂ - s₁) := by
  unfold shadow
  abel

theorem object_shift (b₁ b₂ s : E) :
    shadow b₂ s - shadow b₁ s = b₂ - b₁ := by
  unfold shadow
  abel

theorem fourth_corner (b₁ b₂ s₁ s₂ : E) :
    shadow b₂ s₂ = shadow b₂ s₁ + shadow b₁ s₂ - shadow b₁ s₁ := by
  unfold shadow
  abel

/-- With the first shadow as origin, u is the body displacement and v is
the displacement of shadows of the two stars. The maximum implements the
union of two opaque silhouettes in front of one star. -/
def decrement (A B : E → ℝ) (p : ℝ) (u v x : E) : ℝ :=
  p * max (A x) (B (x - u)) +
    (1 - p) * max (A (x - v)) (B (x - v - u))

def apart (A B : E → ℝ) (u : E) : Prop :=
  ∀ x, A x = 0 ∨ B (x - u) = 0

lemma combine {A B : E → ℝ} (hA : ∀ x, 0 ≤ A x) (hB : ∀ x, 0 ≤ B x)
    {u : E} (hu : apart A B u) (x : E) :
    max (A x) (B (x - u)) = A x + B (x - u) := by
  rcases hu x with hx | hx
  · rw [hx, zero_add, max_eq_right (hB _)]
  · rw [hx, add_zero, max_eq_left (hA _)]

/-- The diagonal corners cancel even for unequal components. The two
remaining corners measure the same contrast at two shifted arguments. -/
theorem difference {A B : E → ℝ} (hA : ∀ x, 0 ≤ A x) (hB : ∀ x, 0 ≤ B x)
    {u v : E} (hu : apart A B u) (hv : apart A B v) (p : ℝ) (x : E) :
    decrement A B p u v x - decrement A B p v u x =
      (p * B (x - u) - (1 - p) * A (x - u)) -
      (p * B (x - v) - (1 - p) * A (x - v)) := by
  unfold decrement
  rw [combine hA hB hu x, combine hA hB hu (x-v),
      combine hA hB hv x, combine hA hB hv (x-u), sub_right_comm x u v]
  ring

/-- Symmetry for identical opaque silhouettes and two equally bright stars.
The paths need not be straight. Any common readout of the time series
preserves the equality, in particular every finite exposure or cadence. -/
theorem interchange {T Y : Type*} {A : E → ℝ} (hA : ∀ x, 0 ≤ A x)
    {u v : E} (hu : apart A A u) (hv : apart A A v)
    (track : T → E) (record : (T → ℝ) → Y) :
    record (fun t => 1 - decrement A A (1/2) u v (track t)) =
      record (fun t => 1 - decrement A A (1/2) v u (track t)) := by
  apply congrArg record
  funext t
  linarith only [difference hA hA hu hv (1/2) (track t)]


/-- The contrast that can break the exchange symmetry. -/
def contrast (A B : E → ℝ) (p : ℝ) (x : E) := p * B x - (1 - p) * A x

/-- If the entire decrement field changes by at most ε under exchange,
the contrast at a point is bounded by ε times the number of translations
needed to leave both silhouettes. No division by a noisy or vanishing flux. -/
theorem contrast_bound {A B : E → ℝ} (hA : ∀ x, 0 ≤ A x) (hB : ∀ x, 0 ≤ B x)
    {u v : E} (hu : apart A B u) (hv : apart A B v) {p ε : ℝ}
    (h : ∀ x, |decrement A B p u v x - decrement A B p v u x| ≤ ε)
    (x : E) (m : ℕ) (ha : A (x + m • (u - v)) = 0)
    (hb : B (x + m • (u - v)) = 0) : |contrast A B p x| ≤ m * ε := by
  induction m generalizing x with
  | zero =>
    simp only [zero_smul, add_zero] at ha hb
    simp [contrast, ha, hb]
  | succ n ih =>
    have step := h (x + u)
    rw [difference hA hB hu hv, add_sub_cancel_right,
        show x + u - v = x + (u - v) by abel] at step
    change |contrast A B p x - contrast A B p (x + (u - v))| ≤ ε at step
    have move : x + (u - v) + n • (u - v) = x + (n + 1) • (u - v) := by
      rw [succ_nsmul]
      abel
    have tail := ih (x + (u - v)) (by rw [move]; exact ha) (by rw [move]; exact hb)
    calc
      _ = |(contrast A B p x - contrast A B p (x + (u - v))) +
            contrast A B p (x + (u - v))| := by rw [sub_add_cancel]
      _ ≤ _ := abs_add_le _ _
      _ ≤ ε + n * ε := add_le_add step tail
      _ = _ := by push_cast; ring

/-- A common bounded extent along any coordinate that increases under
translation suffices for escape, including for all bounded planar images
with u ≠ v by a suitable choice of coordinate and sign. -/
theorem escape {A B : E → ℝ} {u v : E} (z : E →+ ℝ)
    (pos : 0 < z (u - v)) (R : ℝ) (endpoints : ∀ x, R < z x → A x = 0 ∧ B x = 0)
    (x : E) : ∃ n : ℕ, A (x + n • (u - v)) = 0 ∧ B (x + n • (u - v)) = 0 := by
  obtain ⟨n, hn⟩ := exists_nat_gt ((R - z x) / z (u - v))
  refine ⟨n, endpoints _ ?_⟩
  rw [map_add, map_nsmul, nsmul_eq_mul]
  linarith only [(div_lt_iff₀ pos).mp hn]

/-- Converse for fixed opaque silhouettes and light fractions. The hypothesis
is equality everywhere, stronger than equality on a finite set of chords. -/
theorem exact_exchange {A B : E → ℝ} (ha : ∀ x, A x = 0 ∨ A x = 1)
    (hb : ∀ x, B x = 0 ∨ B x = 1) (nonempty : ∃ x, A x = 1)
    {u v : E} (hu : apart A B u) (hv : apart A B v)
    (z : E →+ ℝ) (pos : 0 < z (u - v)) (R : ℝ)
    (endpoints : ∀ x, R < z x → A x = 0 ∧ B x = 0)
    {p : ℝ} (dim : p < 1) :
    (∀ x, decrement A B p u v x = decrement A B p v u x) ↔
      p = 1/2 ∧ A = B := by
  have hA : ∀ x, 0 ≤ A x := by intro x; rcases ha x with h|h <;> simp [h]
  have hB : ∀ x, 0 ≤ B x := by intro x; rcases hb x with h|h <;> simp [h]
  constructor
  · intro eq
    have h : ∀ x, contrast A B p x = 0 := by
      intro x
      obtain ⟨n, a, b⟩ := escape z pos R endpoints x
      have l := contrast_bound hA hB hu hv (p := p) (ε := 0)
                  (by intro y; simp [eq y]) x n a b
      simpa using l
    obtain ⟨x, hx⟩ := nonempty
    have half : p = 1/2 := by
      have g := h x
      rw [contrast, hx] at g
      rcases hb x with hy|hy <;> rw [hy] at g <;> linarith
    refine ⟨half, ?_⟩
    funext y
    have g := h y
    rw [contrast, half] at g
    linarith
  · rintro ⟨rfl, rfl⟩ x
    linarith only [difference hA hA hu hv (1/2) x]

end Shadows

section Scans

/-- Excess second central moment of two shifted copies with centroids a, b.
No information about the common intrinsic width is required for this difference. -/
theorem variance (p a b : ℝ) :
    let m := p * a + (1 - p) * b
    p * (a - m)^2 + (1 - p) * (b - m)^2 = p * (1 - p) * (a - b)^2 := by
  dsimp
  ring

/-- Projection onto a scan with sine s and cosine c. The cosine and sine of
twice the scan angle enter through c²−s² and 2sc respectively. -/
theorem harmonic (e n s c : ℝ) (h : s^2 + c^2 = 1) :
    (e*s + n*c)^2 =
       (e^2 + n^2)/2 + (n^2-e^2)/2*(c^2-s^2) + e*n*(2*s*c) := by
  linear_combination (e^2 + n^2)/2 * h

/-- Squared Fourier modulus of the double relative to one response.
The phase is spatial frequency times projected separation. -/
theorem attenuation (p x : ℝ) :
    (p + (1-p)*Real.cos x)^2 + ((1-p)*Real.sin x)^2 =
      1 - 4*p*(1-p)*Real.sin (x/2)^2 := by
  have hc : Real.cos x = 1 - 2*Real.sin (x/2)^2 := by
    have d := Real.cos_two_mul (x/2)
    rw [mul_div_cancel₀ _ (by norm_num : (2:ℝ) ≠ 0)] at d
    linarith only [d, Real.sin_sq_add_cos_sq (x/2)]
  linear_combination (1-p)^2 * Real.sin_sq_add_cos_sq x + 2*p*(1-p)*hc

end Scans

#print axioms stellar_shift
#print axioms object_shift
#print axioms fourth_corner
#print axioms difference
#print axioms interchange
#print axioms contrast_bound
#print axioms escape
#print axioms exact_exchange
#print axioms variance
#print axioms harmonic
#print axioms attenuation

end DoubleOccultation

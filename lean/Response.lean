import Trail

noncomputable section
namespace Trail.Optics

variable {ι κ : Type*} [Fintype ι] [Fintype κ]

/-- Every component must exceed a common measured lower bound.
This part uses only the linearity of the measurement. -/
theorem lower (w D : ι → ℝ) (hw : ∀ i, 0 ≤ w i) (hs : ∑ i, w i = 1)
    {t : ℝ} (hd : ∀ i, t ≤ D i) : t ≤ ∑ i, w i * D i := by
  calc
    t = ∑ i, w i * t := by rw [← Finset.sum_mul, hs, one_mul]
    _ ≤ _ := Finset.sum_le_sum (fun i _ => mul_le_mul_of_nonneg_left (hd i) (hw i))

/-- The diagonal and symmetrized cross responses suffice for any common
mixture. The order of the two indices matters before symmetrization. -/
theorem paired (w : ι → ℝ) (hw : ∀ i, 0 ≤ w i) (hs : ∑ i, w i = 1)
    (r : ι → ι → ℝ) {t : ℝ} (hr : ∀ i j, r i j + r j i ≤ 2 * t) :
    (∑ i, ∑ j, w i * w j * r i j) ≤ t := by
  have swap : (∑ i, ∑ j, w i * w j * r j i) =
      (∑ i, ∑ j, w i * w j * r i j) := by
    rw [Finset.sum_comm]
    exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => by rw [mul_comm (w j)]
  have total : (∑ i, ∑ j, w i * w j * (2*t)) = 2*t := by
    simp [← Finset.sum_mul, ← Finset.mul_sum, hs]
  have h : (∑ i, ∑ j, w i * w j * r i j) + (∑ i, ∑ j, w i * w j * r j i) ≤ 2*t := by
    rw [← total, ← Finset.sum_add_distrib]
    apply Finset.sum_le_sum
    intro i _
    rw [← Finset.sum_add_distrib]
    exact Finset.sum_le_sum fun j _ => by
      rw [← mul_add]
      exact mul_le_mul_of_nonneg_left (hr i j) (mul_nonneg (hw i) (hw j))
  linarith only [h,swap]

def applyTo (b y : κ → ℝ) : ℝ := ∑ p, b p * y p

def blend (w : ι → ℝ) (f : ι → κ → ℝ) (p : κ) : ℝ :=
  ∑ i, w i * f i p

lemma linear (w : ι → ℝ) (f : ι → κ → ℝ) (y : κ → ℝ) :
    applyTo (blend w f) y = ∑ i, w i * applyTo (f i) y := by
  unfold applyTo blend
  simp_rw [Finset.sum_mul, Finset.mul_sum, mul_assoc]
  rw [Finset.sum_comm]

lemma symmetric (x y : κ → ℝ) : applyTo x y = applyTo y x :=
  Finset.sum_congr rfl (fun _ _ => mul_comm _ _)

/-- At any source location, including a possible displaced location, a filter
exists for the unknown common telescope response. No mixture is estimated. -/
theorem detector (w : ι → ℝ) (hw : ∀ i, 0 ≤ w i) (hs : ∑ i, w i = 1)
    (b k : ι → κ → ℝ) (image : κ → ℝ) {t d : ℝ}
    (hr : ∀ i j, applyTo (b i) (k j) + applyTo (b j) (k i) ≤ 2 * t)
    (hd : ∀ i, d ≤ applyTo (b i) image) :
    applyTo (blend w b) (blend w k) ≤ t ∧ d ≤ applyTo (blend w b) image := by
  constructor
  · rw [linear]
    have h := paired w hw hs (fun i j => applyTo (b i) (k j)) hr
    convert h using 1
    apply Finset.sum_congr rfl
    intro i _
    rw [symmetric, linear, Finset.mul_sum]
    exact Finset.sum_congr rfl fun j _ => by rw [symmetric (k j), mul_assoc]
  · rw [linear]
    exact lower w _ hw hs hd

#print axioms detector
end Trail.Optics

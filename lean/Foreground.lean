import Grid

noncomputable section
namespace Trail.Foreground

def sky (a b c d e f x y : ℝ) := a + b*x + c*y + d*x*x + e*x*y + f*y*y

def p₁ (x y : ℝ) := sky 42 (-34) 41 4 (-15) 4 x y / 96
def p₂ (x y : ℝ) := sky 42 (-20) (-3) 2 1 0 x y / 36
def p₃ (x y : ℝ) := sky (-462) 262 (-3) (-28) (-11) 4 x y / 160
def p₄ (x y : ℝ) := sky 30 (-22) 3 4 (-1) 0 x y / 72
def p₅ (x y : ℝ) := sky 126 (-46) (-1) 4 3 (-2) x y / 30
def p₆ (x y : ℝ) := sky (-21) 10 (-3) (-1) 1 0 x y / 9

/-- Reconstruct any quadratic from the six values inside the field. -/
theorem reconstruction (a b c d e f x y : ℝ) :
    let q := sky a b c d e f
    q x y = p₁ x y*q 3 6 + p₂ x y*q 1 (-6) + p₃ x y*q 3 (-2) +
      p₄ x y*q 7 0 + p₅ x y*q 3 3 + p₆ x y*q 4 6 := by
  dsimp only [p₁,p₂,p₃,p₄,p₅,p₆,sky]
  ring

variable {ι : Type*} [Fintype ι]

def readout (w x y : ι → ℝ) (q : ℝ → ℝ → ℝ) := ∑ i, w i * q (x i) (y i)

/-- The weights may have either sign. foreground.py verifies the six
cardinal readouts separately for the mask and times in each exposure. -/
theorem frame (w x y : ι → ℝ) (a b c d e f : ℝ)
    (h₁ : readout w x y p₁ ≤ 0) (h₂ : readout w x y p₂ ≤ 0)
    (h₃ : readout w x y p₃ ≤ 0) (h₄ : readout w x y p₄ ≤ 0)
    (h₅ : readout w x y p₅ ≤ 0) (h₆ : readout w x y p₆ ≤ 0) :
    let q := sky a b c d e f
    0 ≤ q 3 6 → 0 ≤ q 1 (-6) → 0 ≤ q 3 (-2) →
    0 ≤ q 7 0 → 0 ≤ q 3 3 → 0 ≤ q 4 6 → readout w x y q ≤ 0 := by
  intro q z₁ z₂ z₃ z₄ z₅ z₆
  have eq : readout w x y q =
      readout w x y p₁ * q 3 6 + readout w x y p₂ * q 1 (-6) +
      readout w x y p₃ * q 3 (-2) + readout w x y p₄ * q 7 0 +
      readout w x y p₅ * q 3 3 + readout w x y p₆ * q 4 6 := by
    simp only [readout, Finset.sum_mul, ← Finset.sum_add_distrib]
    apply Finset.sum_congr rfl
    intro i _
    have t : q (x i) (y i) = _ := reconstruction a b c d e f (x i) (y i)
    rw [t]
    simp only [mul_add, mul_assoc]
    rfl
  rw [eq]
  exact add_nonpos (add_nonpos (add_nonpos (add_nonpos
    (add_nonpos (mul_nonpos_of_nonpos_of_nonneg h₁ z₁)
                (mul_nonpos_of_nonpos_of_nonneg h₂ z₂))
      (mul_nonpos_of_nonpos_of_nonneg h₃ z₃))
      (mul_nonpos_of_nonpos_of_nonneg h₄ z₄))
      (mul_nonpos_of_nonpos_of_nonneg h₅ z₅))
      (mul_nonpos_of_nonpos_of_nonneg h₆ z₆)

#print axioms reconstruction
#print axioms frame
end Trail.Foreground

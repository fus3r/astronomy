import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-!
For a fixed direction of the coefficients, let the old prediction be A • v
and the perturbed prediction B • u. Both u and v have norm one.
The old design has least singular value at least σ.
The observation vector y is normalized in the weighted data space.
-/
open scoped InnerProductSpace
noncomputable section
namespace Spin
variable {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℝ H]

theorem transfer (y v u : H) (A B σ E ρ : ℝ)
    (hy : ‖y‖ = 1) (hv : ‖v‖ = 1) (hu : ‖u‖ = 1)
    (hσ : 0 < σ) (hA : σ ≤ A)
    (hd : ‖A • v - B • u‖ ≤ E)
    (hg : |⟪v, y⟫_ℝ| ≤ ρ) :
    |⟪u, y⟫_ℝ| ≤ ρ + E / σ := by
  let c := ⟪u, v⟫_ℝ
  have hc : |c| ≤ 1 := by
    simpa [c, hu, hv] using abs_real_inner_le_norm u v
  have id : ‖A • v - B • u‖ ^ 2 =
      (A * ‖u - c • v‖) ^ 2 + (A * c - B) ^ 2 := by
    rw [norm_sub_sq_real, mul_pow, norm_sub_sq_real, real_inner_smul_left,
        real_inner_smul_right, real_inner_smul_right]
    simp only [norm_smul, hv, hu, Real.norm_eq_abs, mul_one, sq_abs]
    dsimp [c]
    rw [real_inner_comm v u]
    ring
  have bound : ‖u - c • v‖ ≤ E / σ := by
    apply (le_div_iff₀ hσ).mpr
    calc
      _ ≤ ‖u - c • v‖ * A := mul_le_mul_of_nonneg_left hA (norm_nonneg _)
      _ = A * ‖u - c • v‖ := mul_comm _ _
      _ ≤ ‖A • v - B • u‖ := by
        nlinarith only [id, sq_nonneg (A*c-B), norm_nonneg (A • v - B • u)]
      _ ≤ E := hd
  calc
    _ = |c * ⟪v, y⟫_ℝ + ⟪u - c • v, y⟫_ℝ| := by
      rw [inner_sub_left, real_inner_smul_left, add_sub_cancel]
    _ ≤ |c * ⟪v, y⟫_ℝ| + |⟪u - c • v, y⟫_ℝ| := abs_add_le _ _
    _ ≤ ρ + E / σ := by
      apply add_le_add
      · rw [abs_mul]
        exact (mul_le_of_le_one_left (abs_nonneg _) hc).trans hg
      · simpa [hy] using (abs_real_inner_le_norm (u - c • v) y).trans
          (mul_le_mul_of_nonneg_right bound (norm_nonneg y))

end Spin

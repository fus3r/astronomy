import Paired
import Mathlib.Tactic.Linarith

open Set
noncomputable section
namespace Trail.Sector

/-- Two algebraic alternatives for the numerically enclosed projected ellipses. -/
structure Narrow (k : Shape) : Prop where
  center : -0.010 ≤ k.d
  shear : k.p ∈ Icc (-0.0004 : ℝ) 0.0001
  axis : k.q ∈ Icc (0.999 : ℝ) 1.003
  low : 0.10*k.d - 0.015 ≤ k.q*k.b
  high₁ : k.q*k.b ≤ 0.30*k.d + 1.26
  high₂ : k.q*k.b ≤ 0.50*k.d + 0.36

structure Broad (k : Shape) : Prop where
  axis : k.q ∈ Icc (0.995 : ℝ) 1.615
  low : 0.030*k.d - 0.045 ≤ k.q*k.b
  high : k.q*k.b ≤ 0.130*k.d + 0.055

structure Band where
  low : ℝ
  high : ℝ
  c : ℝ
  d : ℝ


def first : Band := ⟨0.10,0.30,-0.015,1.26⟩
def second : Band := ⟨0.10,0.50,-0.015,0.36⟩
def third : Band := ⟨0.030,0.130,-0.045,0.055⟩

def narrowBox (k : Shape) :=
  k.p ∈ Icc (-0.0004 : ℝ) 0.0001 ∧ k.q ∈ Icc (0.999 : ℝ) 1.003

def allowed (k : Shape) (v : ℝ) (r : Band) : Prop :=
  (r = first ∧ narrowBox k ∧ v ∈ Icc (0 : ℝ) 0.122) ∨
  (r = second ∧ narrowBox k ∧ v ∈ Icc (0.122 : ℝ) 0.269) ∨
  (r = third ∧ k.p ∈ Icc (-0.020 : ℝ) 0.001 ∧ k.q ∈ Icc (0.995 : ℝ) 1.615 ∧
    v ∈ Icc (0 : ℝ) 0.310)

def slope (r : Band) (x a q v s : ℝ) :=
  let lo := r.c - 4.263*r.low
  let hi := r.d - 3.737*r.high
  (r.low + (r.high-r.low)*s + v*(lo+(hi-lo)*s+q*(0.5*a-0.25+0.5*s))) /
    (1+(x-4)*v)

variable {k : Shape} {x y dx dy : ℝ}

lemma bandOf (f : Family k) (cond : Narrow k ∨ Broad k) {U : ℝ}
    (hu : x + k.d - 0.263 ≤ U) :
    let v := 1/(U+4-x)
    ∃ r : Band, allowed k v r ∧ 0 ≤ r.low ∧ 0 ≤ r.high ∧
      r.low*k.d+r.c ≤ k.q*k.b ∧ k.q*k.b ≤ r.high*k.d+r.d := by
  let v := 1/(U+4-x)
  have he : 0 < U+4-x := by linarith only [hu,f.dmin]
  have hv : 0 ≤ v := (one_div_pos.mpr he).le
  rcases cond with a|a
  · have nv : v ≤ 0.269 := (div_le_iff₀ he).mpr (by linarith only [hu,a.center])
    rcases le_total v 0.122 with r|r
    · exact ⟨first, Or.inl ⟨rfl,⟨a.shear,a.axis⟩,hv,r⟩, by norm_num [first],
        by norm_num [first],by simpa [first, sub_eq_add_neg] using a.low,a.high₁⟩
    · exact ⟨second, Or.inr (Or.inl ⟨rfl,⟨a.shear,a.axis⟩,r,nv⟩), by norm_num [second],
        by norm_num [second],by simpa [second, sub_eq_add_neg] using a.low,a.high₂⟩
  · have bv : v ≤ 0.310 := (div_le_iff₀ he).mpr (by linarith only [hu,f.dmin])
    exact ⟨third, Or.inr (Or.inr ⟨rfl,⟨f.shearLo,f.shearHi⟩,a.axis,hv,bv⟩),
      by norm_num [third],by norm_num [third],by simpa [third, sub_eq_add_neg] using a.low,a.high⟩

/-- Both sides of a transfer use a single point in the same parameter box. -/
theorem coordinates (f : Family k) (cond : Narrow k ∨ Broad k)
    (hx : |dx| ≤ 0.25) (ht : |dy| ≤ 0.25) (hy : y ∈ rows) (hi : x ∈ Icc (2.4 : ℝ) 8.6) :
    let U := (k.displaced dx dy).u x y
    0 < U ∧ ∃ (r : Band) (v s : ℝ), allowed k v r ∧ s ∈ Icc (0 : ℝ) 1 ∧
      0 < 1+(x-4)*v ∧ v/(1+(x-4)*v) = 1/U ∧
      ∀ a : ℝ, slope r x a k.q v s = (k.q*(k.b-dy)+k.q*a/2)/U := by
  let U := (k.displaced dx dy).u x y
  have hp : |k.p*(y-dy)| ≤ 0.020*0.61 := by
    rw [abs_mul]
    exact mul_le_mul (abs_le.mpr ⟨f.shearLo, by linarith only [f.shearHi]⟩)
      (abs_le.mpr (by constructor <;> linarith only [hy.1,hy.2,(abs_le.mp ht).1,(abs_le.mp ht).2]))
      (abs_nonneg _) (by norm_num)
  have hu : x + k.d - 0.263 ≤ U ∧ U ≤ x + k.d + 0.263 := by
    unfold U Shape.u Shape.shift
    dsimp [Shape.displaced]
    constructor <;> linarith only [(abs_le.mp hx).1,(abs_le.mp hx).2,(abs_le.mp hp).1,(abs_le.mp hp).2]
  have hU : 0 < U := by linarith only [hu.1,hi.1,f.dmin]
  have he : 0 < U+4-x := by linarith only [hu.1,f.dmin]
  obtain ⟨r,hr,l,h,low,high⟩ := bandOf f cond hu.1
  have h₁ : r.low*(U-x-0.263)+r.c-0.25*k.q ≤ k.q*(k.b-dy) := by
    have a := mul_le_mul_of_nonneg_left (show U-x-0.263 ≤ k.d by linarith only [hu.2]) l
    have b := mul_le_mul_of_nonneg_left (abs_le.mp ht).2 f.nonneg
    linarith only [a,b,low]
  have h₂ : k.q*(k.b-dy) ≤ r.high*(U-x+0.263)+r.d+0.25*k.q := by
    have a := mul_le_mul_of_nonneg_left (show k.d ≤ U-x+0.263 by linarith only [hu.1]) h
    have b := mul_le_mul_of_nonneg_left (abs_le.mp ht).1 f.nonneg
    linarith only [a,b,high]
  obtain ⟨s,hs,eq⟩ := Weighted.segment h₁ h₂
  let v := 1/(U+4-x)
  have ratio : 1+(x-4)*v = U/(U+4-x) := by
    unfold v
    field_simp
    ring
  refine ⟨hU,r,v,s,hr,hs,ratio.symm ▸ div_pos hU he,?_,?_⟩
  · change v/(1+(x-4)*v) = 1/U
    rw [ratio]
    unfold v
    field_simp
  · intro a
    change slope r x a k.q v s = (k.q*(k.b-dy)+k.q*a/2)/U
    unfold slope
    dsimp only
    rw [ratio,eq]
    unfold v
    field_simp
    ring

/-- First localize using the coarse bound, then use the smaller curvature
only on the relevant segment. Distances are in au and the error in arcsec. -/
theorem localization {h error scale : ℝ} (hh : 0 ≤ h) (bh : h ≤ 0.060)
    (localBound : 0.75*h ≤ 0.000042 + error) (curve : error ≤ 2.25*h^2)
    (lower : 110370 ≤ scale) (upper : scale ≤ 111000)
    (localFine : 0.798*h ≤ 4.60/scale + error)
    (sharp : h ≤ 0.000057 → error ≤ 0.82*h^2) :
    scale * error < 0.00025 := by
  have ball : h^2 ≤ 0.060*h := by
    rw [sq]
    exact mul_le_mul_of_nonneg_right bh hh
  have mid : h ≤ 0.000069 := by linarith only [ball, localBound, curve]
  have mid2 := (sq_le_sq₀ hh (show 0 ≤ (0.000069 : ℝ) by norm_num)).mpr mid
  have fine : h ≤ 0.000057 := by linarith only [mid2, localBound, curve]
  have fine2 := (sq_le_sq₀ hh (show 0 ≤ (0.000057 : ℝ) by norm_num)).mpr fine
  have floor := div_le_div_of_nonneg_left (show 0 ≤ (4.60 : ℝ) by norm_num)
    (show (0 : ℝ) < 110370 by norm_num) lower
  have best : h ≤ 0.0000523 := by linarith only [localFine, floor, fine2, curve]
  have square := (sq_le_sq₀ hh (show 0 ≤ (0.0000523 : ℝ) by norm_num)).mpr best
  have final : error ≤ 0.82*0.0000523^2 := by linarith only [sharp fine,square]
  calc
    _ ≤ 111000 * (0.82*0.0000523^2) :=
      le_trans (mul_le_mul_of_nonneg_left final (by linarith only [lower]))
        (mul_le_mul_of_nonneg_right upper (by norm_num))
    _ < _ := by norm_num

theorem no_sky {C X C₀ L₀ : ℝ} (model : C₀ ≤ L₀)
    (lowerBound : 53353351630787 / 3840000271200000 ≤ C₀ - L₀ + X)
    (upperBound : C ≤ 4030307532509303 / 16000001130000000)
    (positive : 0 < C) : 0.05515 ≤ X / C := by
  have h := perturbed_fraction (D := 53353351630787 / 3840000271200000)
    (U := 4030307532509303 / 16000001130000000) (eD := 0) (eU := 0)
    model (by simpa using lowerBound) (by simpa using upperBound) positive (by norm_num)
  exact le_trans (by norm_num) h

theorem sky_tenth {C X C₀ L₀ : ℝ} (model : C₀ ≤ L₀)
    (lowerBound : 83467867290787 / 3840000271200000 ≤ C₀ - L₀ + X)
    (upperBound : C ≤ 6767708994427909 / 48000003390000000)
    (positive : 0 < C) : 0.15416 ≤ X / C := by
  have h := perturbed_fraction (D := 83467867290787 / 3840000271200000)
    (U := 6767708994427909 / 48000003390000000) (eD := 0) (eU := 0)
    model (by simpa using lowerBound) (by simpa using upperBound) positive (by norm_num)
  exact le_trans (by norm_num) h


theorem wide_no_sky {C X C₀ L₀ : ℝ} (model : C₀ ≤ L₀)
    (lowerBound : 2989001710400351 / 384000027120000000 ≤ C₀ - L₀ + X)
    (upperBound : C ≤ 487707803458111 / 1920000135600000)
    (positive : 0 < C) : 0.03064 ≤ X / C := by
  have h := perturbed_fraction (D := 2989001710400351 / 384000027120000000)
    (U := 487707803458111 / 1920000135600000) (eD := 0) (eU := 0)
    model (by simpa using lowerBound) (by simpa using upperBound) positive (by norm_num)
  exact le_trans (by norm_num) h

theorem wide_sky_tenth {C X C₀ L₀ : ℝ} (model : C₀ ≤ L₀)
    (lowerBound : 2305663149700117 / 128000009040000000 ≤ C₀ - L₀ + X)
    (upperBound : C ≤ 272987532869611 / 1920000135600000)
    (positive : 0 < C) : 0.12669 ≤ X / C := by
  have h := perturbed_fraction (D := 2305663149700117 / 128000009040000000)
    (U := 272987532869611 / 1920000135600000) (eD := 0) (eU := 0)
    model (by simpa using lowerBound) (by simpa using upperBound) positive (by norm_num)
  exact le_trans (by norm_num) h


#print axioms wide_no_sky
#print axioms wide_sky_tenth
#print axioms no_sky
#print axioms sky_tenth
#print axioms coordinates
#print axioms localization
end Trail.Sector

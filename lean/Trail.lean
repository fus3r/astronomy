import Mathlib.MeasureTheory.Function.JacobianOneDim
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.NormNum

open MeasureTheory Set
open scoped ENNReal
noncomputable section

namespace Trail

/-- Quadratic sky isophotes. A point spread or pointing displacement enters d and b. -/
structure Shape where
  d : ℝ
  b : ℝ
  p : ℝ
  q : ℝ

/-- Limits on a pair of rows. These may vary with y. -/
structure Pair where
  lo : ℝ
  hi : ℝ
  step : ℝ
  pad : ℝ
  tail : ℝ

variable (S : Pair) (K : Shape)

def Shape.shift (k : Shape) (y : ℝ) := k.d + k.p * y
def Shape.u (k : Shape) (x y : ℝ) := x + k.shift y
def Shape.radius (k : Shape) (x y : ℝ) := k.u x y ^ 2 + k.q * (y + k.b) ^ 2
def Pair.main (s : Pair) := Icc s.lo s.hi
def Pair.side (s : Pair) := Icc (s.lo - s.pad) (s.hi + s.tail)
def delta (y : ℝ) := K.q * S.step * (S.step + 2 * (y + K.b))
def extra (_y : ℝ) := S.pad - K.p * S.step
def lower (y : ℝ) := K.u S.lo y - extra S K y
def rad (x y : ℝ) := K.u x y ^ 2 - delta S K y
def gap (y : ℝ) := rad S K S.lo y - lower S K y ^ 2
def root (x y : ℝ) := Real.sqrt (rad S K x y)
def transfer (y x : ℝ) := root S K x y - K.shift (y + S.step)
def stretch (y x : ℝ) := K.u x y / root S K x y


/-- Sufficient inequalities for a single pair of rows and a single shape. -/
structure Fits (y : ℝ) : Prop where
  width : S.lo ≤ S.hi
  right : -K.p * S.step ≤ S.tail
  delta_nonneg : 0 ≤ delta S K y
  extra_nonneg : 0 ≤ extra S K y
  lower_pos : 0 < lower S K y
  gap_nonneg : 0 ≤ gap S K y

variable {S K} {x y : ℝ}

theorem Fits.u_pos (h : Fits S K y) (hx : x ∈ S.main) :
    0 < K.u x y := by
  have h₁ := h.lower_pos
  have h₂ := h.extra_nonneg
  unfold lower Shape.u at h₁
  unfold Shape.u
  linarith only [h₁, h₂, hx.1]

theorem Fits.bound (h : Fits S K y) (hx : x ∈ S.main) :
    lower S K y ^ 2 ≤ rad S K x y := by
  have hl : S.lo ∈ S.main := ⟨le_rfl, h.width⟩
  have h₁ := h.gap_nonneg
  have hu : K.u S.lo y ≤ K.u x y := add_le_add_left hx.1 _
  have h₂ := (sq_le_sq₀ (h.u_pos hl).le (h.u_pos hx).le).mpr hu
  unfold gap rad at h₁
  unfold rad
  linarith only [h₁, h₂]

theorem Fits.rad_pos (h : Fits S K y) (hx : x ∈ S.main) :
    0 < rad S K x y := lt_of_lt_of_le (pow_pos (h.lower_pos) 2) (h.bound hx)

theorem Fits.root_le (h : Fits S K y) (hx : x ∈ S.main) :
    root S K x y ≤ K.u x y :=
  Real.sqrt_le_iff.mpr ⟨(h.u_pos hx).le, sub_le_self _ (h.delta_nonneg)⟩

theorem Fits.preserved (h : Fits S K y) (hx : x ∈ S.main) :
    K.radius (transfer S K y x) (y + S.step) = K.radius x y := by
  have e : K.u (transfer S K y x) (y + S.step) = root S K x y :=
    sub_add_cancel _ _
  unfold Shape.radius
  rw [e, root, Real.sq_sqrt (h.rad_pos hx).le]
  unfold rad delta
  ring

theorem Fits.inside (h : Fits S K y) :
    transfer S K y '' S.main ⊆ S.side := by
  rintro _ ⟨x, hx, rfl⟩
  have h₁ : lower S K y ≤ root S K x y := Real.le_sqrt_of_sq_le (h.bound hx)
  have h₂ := h.root_le hx
  unfold lower extra Shape.u Shape.shift at h₁
  unfold Shape.u Shape.shift at h₂
  constructor <;> unfold transfer Shape.shift
  · linarith only [h₁]
  · linarith only [h₂, hx.2, h.right]

theorem Fits.increasing (h : Fits S K y) :
    MonotoneOn (transfer S K y) S.main := by
  intro x hx z hz hxz
  apply sub_le_sub _ le_rfl
  apply Real.sqrt_le_sqrt
  apply sub_le_sub _ le_rfl
  apply (sq_le_sq₀ (h.u_pos hx).le (h.u_pos hz).le).mpr
  exact add_le_add_left hxz _

theorem Fits.derivative (h : Fits S K y) (hx : x ∈ S.main) :
    HasDerivWithinAt (transfer S K y) (stretch S K y x) S.main x := by
  have hd : HasDerivAt (fun z => K.u z y) 1 x := (hasDerivAt_id' x).add_const _
  have ht := ((((hd.pow 2).sub_const (delta S K y)).sqrt
    (h.rad_pos hx).ne').sub_const (K.shift (y + S.step))).hasDerivWithinAt (s := S.main)
  unfold stretch root rad
  convert ht using 1
  · rfl
  · norm_num
    ring

/-- Row-wise certificate. No monotonicity or smoothness of the profile is required. -/
theorem Fits.row (h : Fits S K y) (f : ℝ → ℝ≥0∞) :
    (∫⁻ x in S.main, f (K.radius x y)) ≤
      ∫⁻ x in S.side, f (K.radius x (y + S.step)) := by
  apply le_trans _ (lintegral_mono_set (h.inside))
  rw [lintegral_image_eq_lintegral_deriv_mul_of_monotoneOn
        (show MeasurableSet S.main from measurableSet_Icc) (fun x hx => h.derivative hx) (h.increasing)]
  apply setLIntegral_mono' measurableSet_Icc
  intro x hx
  have hp : 0 < root S K x y := Real.sqrt_pos.mpr (h.rad_pos hx)
  have he : 1 ≤ ENNReal.ofReal (stretch S K y x) :=
    ENNReal.one_le_ofReal.mpr ((one_le_div hp).mpr (h.root_le hx))
  rw [h.preserved hx]
  simpa only [one_mul] using mul_le_mul_left he (f (K.radius x y))


/-- HST, in arcseconds in the projected velocity frame. -/
def rows : Set ℝ := Icc (-0.36) 0.24
def distance (y : ℝ) := 0.83 - 2 * y
def mirror (y : ℝ) : Pair :=
  ⟨3.8, 8.5, distance y, 0.42 * distance y, 0.020 * distance y⟩

/-- Sufficient inequalities for a component before the displacement. -/
structure Family (k : Shape) : Prop where
  dmin : -0.5 ≤ k.d
  bmin : -0.05 ≤ k.b
  shearLo : -0.020 ≤ k.p
  shearHi : k.p ≤ 0.001
  nonneg : 0 ≤ k.q
  bend : k.q * (k.b + 0.665) ≤ 1.30 + 0.410 * k.d

def Shape.displaced (k : Shape) (dx dy : ℝ) : Shape :=
  ⟨k.d - dx - k.p * dy, k.b - dy, k.p, k.q⟩

theorem displaced_radius (k : Shape) (dx dy x y : ℝ) :
    (k.displaced dx dy).radius x y = k.radius (x - dx) (y - dy) := by
  unfold Shape.radius Shape.u Shape.shift
  dsimp [Shape.displaced]
  ring

theorem Family.fits (h : Family K) {dx dy : ℝ} (hx : |dx| ≤ 0.25) (ht : |dy| ≤ 0.25)
    (hy : y ∈ rows) : Fits (mirror y) (K.displaced dx dy) y := by
  have ha : -0.36 ≤ y := hy.1
  have hc : y ≤ 0.24 := hy.2
  obtain ⟨_, hx₁⟩ := abs_le.mp hx
  obtain ⟨ht₀, ht₁⟩ := abs_le.mp ht
  have hd : 0 ≤ distance y := by unfold distance; linarith only [hc]
  have hD : distance y ≤ 1.55 := by unfold distance; linarith only [ha]
  have hp : |K.p| ≤ 0.020 := abs_le.mpr ⟨h.shearLo, by linarith only [h.shearHi]⟩
  have hpy : |K.p * (y - dy)| ≤ 0.020 * 0.61 := by
    rw [abs_mul]
    exact mul_le_mul hp (abs_le.mpr (by constructor <;> linarith only [ha, hc, ht₀, ht₁]))
      (abs_nonneg _) (by norm_num)
  have hu : 3.535 + K.d ≤ (K.displaced dx dy).u (mirror y).lo y := by
    unfold Shape.u Shape.shift
    dsimp [Shape.displaced, mirror]
    linarith only [hx₁, (abs_le.mp hpy).1]
  have hh : 0.419 ≤ 0.42 - K.p := by linarith only [h.shearHi]
  have hb : 0.42 - K.p ≤ 0.44 := by linarith only [h.shearLo]
  have he : extra (mirror y) (K.displaced dx dy) y = (0.42 - K.p) * distance y := by
    unfold extra
    dsimp [mirror, Shape.displaced]
    ring
  have hm : extra (mirror y) (K.displaced dx dy) y ≤ 0.682 := by
    rw [he]
    exact (mul_le_mul hb hD hd (by norm_num)).trans (by norm_num)
  have hz : delta (mirror y) (K.displaced dx dy) y =
      distance y * (2 * (K.q * (K.b - dy + 0.415))) := by
    unfold delta
    dsimp [mirror, Shape.displaced, distance]
    ring
  constructor
  · norm_num [mirror]
  · exact mul_le_mul_of_nonneg_right (by linarith only [h.shearLo] : -K.p ≤ 0.020) hd
  · rw [hz]
    exact mul_nonneg hd (mul_nonneg (by norm_num)
      (mul_nonneg h.nonneg (by linarith only [h.bmin, ht₁])))
  · rw [he]
    exact mul_nonneg (by linarith only [hh]) hd
  · unfold lower
    linarith only [hu, hm, h.dmin]
  · have hq := mul_nonneg h.nonneg (sub_nonneg.mpr ht₀)
    let u := (K.displaced dx dy).u (mirror y).lo y
    let e := extra (mirror y) (K.displaced dx dy) y
    have hu₂ : 0 ≤ 2*u-e := by
      unfold u e
      linarith only [hu, hm, h.dmin]
    have hdiff : 0 ≤ (0.42-K.p) * (2*u-e) - 2 * (K.q*(K.b-dy+0.415)) := by
      have hm₂ := mul_nonneg (sub_nonneg.mpr hh) hu₂
      unfold u e at *
      linarith only [hm₂, hu, hm, h.dmin, hq, h.bend]
    have hprod := mul_nonneg hd hdiff
    unfold u e at hprod
    rw [he] at hprod
    unfold gap rad lower
    rw [hz, he]
    linarith only [hprod]

def center (k : Shape) (f : ℝ → ℝ≥0∞) :=
  ∫⁻ y in rows, ∫⁻ x in (mirror y).main, f (k.radius x y)

def side (k : Shape) (f : ℝ → ℝ≥0∞) :=
  ∫⁻ y in rows, ∫⁻ x in (mirror y).side, f (k.radius x (0.83 - y))

theorem Family.strip (h : Family K) {dx dy : ℝ} (hx : |dx| ≤ 0.25) (ht : |dy| ≤ 0.25)
    (f : ℝ → ℝ≥0∞) :
    center (K.displaced dx dy) f ≤ side (K.displaced dx dy) f := by
  apply setLIntegral_mono' (show MeasurableSet rows from measurableSet_Icc)
  intro y hy
  have hrow := (h.fits hx ht hy).row f
  rw [show y + (mirror y).step = 0.83 - y by dsimp [mirror, distance]; ring] at hrow
  exact hrow

/-- Any positive superposition. The index may include blur offsets as well as shapes. -/
theorem blurred_mixture {ι : Type*} [MeasurableSpace ι] (μ : Measure ι) (shape : ι → Shape)
    (profile : ι → ℝ → ℝ≥0∞) (dx dy : ι → ℝ)
    (h : ∀ᵐ i ∂μ, Family (shape i) ∧ |dx i| ≤ 0.25 ∧ |dy i| ≤ 0.25) :
    (∫⁻ i, center ((shape i).displaced (dx i) (dy i)) (profile i) ∂μ) ≤
      ∫⁻ i, side ((shape i).displaced (dx i) (dy i)) (profile i) ∂μ :=
  lintegral_mono_ae (h.mono (fun i hi => hi.1.strip hi.2.1 hi.2.2 (profile i)))

#print axioms blurred_mixture

section Detector

variable {α β : Type*} [Fintype β]

/-- Passing from a finite detector to a positive source measure. An envelope
verified on the response functions controls the expected signed measurement. -/
theorem through_detector [MeasurableSpace α] (μ : Measure α) (weight : β → ℝ)
    (pixel : β → α → ℝ) (goal : α → ℝ)
    (hp : ∀ i, Integrable (pixel i) μ) (hg : Integrable goal μ)
    (check : ∀ᵐ z ∂μ, ∑ i, weight i * pixel i z ≤ goal z) :
    (∑ i, weight i * ∫ z, pixel i z ∂μ) ≤ ∫ z, goal z ∂μ := by
  have hw : ∀ i ∈ (Finset.univ : Finset β),
      Integrable (fun z => weight i * pixel i z) μ :=
    fun i _ => (hp i).const_mul _
  have bound := integral_mono_ae (integrable_finsetSum Finset.univ hw) hg check
  rw [integral_finsetSum Finset.univ hw] at bound
  simp only [integral_const_mul] at bound
  exact bound

/-- Node checks persist under positive interpolation, also allowing a mixture
of the calibrated responses. Coefficients need not be strictly positive. -/
theorem interpolate [Fintype α] (weight : β → ℝ) (pixel : β → α → ℝ)
    (goal coeff : α → ℝ) (hc : ∀ j, 0 ≤ coeff j)
    (check : ∀ j, ∑ i, weight i * pixel i j ≤ goal j) :
    (∑ i, weight i * (∑ j, coeff j * pixel i j)) ≤ ∑ j, coeff j * goal j := by
  simp only [Finset.mul_sum]
  rw [Finset.sum_comm]
  apply Finset.sum_le_sum
  intro j _
  apply le_trans _ (mul_le_mul_of_nonneg_left (check j) (hc j))
  rw [Finset.mul_sum]
  apply le_of_eq
  exact Finset.sum_congr rfl fun i _ => by ring

end Detector

/-- A lower bound on the share of the central light outside the proposed
family. D and U may be noisy measurements. The two one-sided allowances must
include all errors needed to justify the two inequalities. -/
theorem fraction {C L C₀ L₀ D U eD eU : ℝ} (model : C₀ ≤ L₀)
    (otherSide : L₀ ≤ L) (lowerBound : D - eD ≤ C - L) (upperBound : C ≤ U + eU)
    (positive : 0 < C) (signal : 0 ≤ D - eD) :
    (D - eD) / (U + eU) ≤ (C - C₀) / C := by
  calc
    _ ≤ (D - eD) / C := div_le_div_of_nonneg_left signal positive upperBound
    _ ≤ _ := div_le_div_of_nonneg_right (by linarith only [model, otherSide, lowerBound]) positive.le

/-- The modeled contribution may include an arbitrary mixture of the shapes
and offsets above. The numerator and denominator refer to the central aperture
after the compact smoothing. -/
theorem mixture_fraction {ι : Type*} [MeasurableSpace ι] (μ : Measure ι) (shape : ι → Shape)
    (profile : ι → ℝ → ℝ≥0∞) (dx dy : ι → ℝ)
    (h : ∀ᵐ i ∂μ, Family (shape i) ∧ |dx i| ≤ 0.25 ∧ |dy i| ≤ 0.25)
    {C L D U eD eU : ℝ} {C₀ L₀ : ℝ≥0∞}
    (modelC : C₀ = ∫⁻ i, center ((shape i).displaced (dx i) (dy i)) (profile i) ∂μ)
    (modelL : L₀ = ∫⁻ i, side ((shape i).displaced (dx i) (dy i)) (profile i) ∂μ)
    (finite : L₀ ≠ ∞) (otherSide : L₀.toReal ≤ L)
    (lowerBound : D - eD ≤ C - L) (upperBound : C ≤ U + eU)
    (positive : 0 < C) (signal : 0 ≤ D - eD) :
    (D - eD) / (U + eU) ≤ (C - C₀.toReal) / C := by
  have hm : C₀ ≤ L₀ := by
    rw [modelC, modelL]
    exact blurred_mixture μ shape profile dx dy h
  exact fraction (ENNReal.toReal_mono finite hm) otherSide lowerBound upperBound positive signal

/-- A coupling may compare a displaced component with an ideal component.
The measured upper bound refers to the actual sky. The two ideal model
integrals need only bound the contrast of the modeled component. -/
theorem perturbed_fraction {C X C₀ L₀ D U eD eU : ℝ} (model : C₀ ≤ L₀)
    (lowerBound : D - eD ≤ C₀ - L₀ + X) (upperBound : C ≤ U + eU)
    (positive : 0 < C) (signal : 0 ≤ D - eD) :
    (D - eD) / (U + eU) ≤ X / C :=
  (div_le_div_of_nonneg_left signal positive upperBound).trans
    (div_le_div_of_nonneg_right (by linarith only [model, lowerBound]) positive.le)

/-- Conditional arithmetic for the archived values, at foreground 0.10.
This theorem does not assert that observation errors or exterior light vanish. -/
theorem nominal {C L C₀ L₀ : ℝ} (model : C₀ ≤ L₀) (otherSide : L₀ ≤ L)
    (lowerBound : 1390625907843683 / 112800000000000000 ≤ C - L)
    (upperBound : C ≤ 21477432310665953 / 150400000000000000)
    (positive : 0 < C) :
    0.08633 ≤ (C - C₀) / C := by
  have h := fraction (D := 1390625907843683 / 112800000000000000)
    (U := 21477432310665953 / 150400000000000000) (eD := 0) (eU := 0)
    model otherSide (by simpa using lowerBound) (by simpa using upperBound)
    positive (by norm_num)
  exact le_trans (by norm_num) h

/-- The more conservative measurement allows 1 mas displacement of each
grain. This numerical specialization still assumes the displayed bounds. -/
theorem drift_nominal {C X C₀ L₀ : ℝ} (model : C₀ ≤ L₀)
    (lowerBound : 319252996054999 / 28200000000000000 ≤ C₀ - L₀ + X)
    (upperBound : C ≤ 21477432310665953 / 150400000000000000)
    (positive : 0 < C) : 0.07927 ≤ X / C := by
  have h := perturbed_fraction (D := 319252996054999 / 28200000000000000)
    (U := 21477432310665953 / 150400000000000000) (eD := 0) (eU := 0)
    model (by simpa using lowerBound) (by simpa using upperBound) positive (by norm_num)
  exact le_trans (by norm_num) h

#print axioms drift_nominal
#print axioms through_detector
#print axioms interpolate
#print axioms mixture_fraction
#print axioms perturbed_fraction
#print axioms nominal

/-- Patch calculation for the two-body approximation. Units of h, k, error
and the distance to the chosen center are au. h is the magnitude of the
transverse perturbation in velocity multiplied by age. k is the corresponding
longitudinal magnitude. The bounds on the map and its derivatives are inputs. -/
theorem patch_error {h k error scale : ℝ} (hh : 0 ≤ h) (bh : h ≤ 0.060)
    (hk : 0 ≤ k) (bk : k ≤ 0.000037)
    (localization : 0.68*h ≤ 0.000032 + error)
    (taylor : error ≤ 2.25*(h^2+k^2))
    (hs : 0 ≤ scale) (bs : scale ≤ 111000) :
    scale * error < 0.001 := by
  have kk := (sq_le_sq₀ hk (show (0 : ℝ) ≤ 0.000037 by norm_num)).mpr bk
  have ball : h^2 ≤ 0.060*h := by
    rw [sq]
    exact mul_le_mul_of_nonneg_right bh hh
  have mid : h ≤ 0.000059 := by linarith only [kk, ball, localization, taylor]
  have mid2 := (sq_le_sq₀ hh (show (0 : ℝ) ≤ 0.000059 by norm_num)).mpr mid
  have fine : h ≤ 0.000048 := by linarith only [kk, mid2, localization, taylor]
  have fine2 := (sq_le_sq₀ hh (show (0 : ℝ) ≤ 0.000048 by norm_num)).mpr fine
  have final : error ≤ 0.0000000083 := by linarith only [kk, fine2, taylor]
  calc
    _ ≤ 111000 * (0.0000000083 : ℝ) :=
      (mul_le_mul_of_nonneg_left final hs).trans (mul_le_mul_of_nonneg_right bs (by norm_num))
    _ < _ := by norm_num

#print axioms patch_error

end Trail

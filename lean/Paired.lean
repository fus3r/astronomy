import Trail
open MeasureTheory Set
open scoped ENNReal
noncomputable section

namespace Trail.Weighted

variable (S : Pair) (K : Shape) (y : ℝ)

/-- The positive branch only. A negative radical contributes nothing. -/
def active : Set ℝ := {x | 0 < K.u x y ∧ 0 < rad S K x y}

lemma active_measurable : MeasurableSet (active S K y) := by
  have hu : Measurable (fun x => K.u x y) := by unfold Shape.u; fun_prop
  have hr : Measurable (fun x => rad S K x y) := by unfold rad Shape.u; fun_prop
  exact (measurableSet_lt (measurable_const : Measurable (fun _ : ℝ => (0 : ℝ))) hu).inter
    (measurableSet_lt (measurable_const : Measurable (fun _ : ℝ => (0 : ℝ))) hr)

lemma derivative {x : ℝ} (hx : x ∈ active S K y) :
    HasDerivWithinAt (transfer S K y) (stretch S K y x) (active S K y) x := by
  have hd : HasDerivAt (fun z => K.u z y) 1 x := (hasDerivAt_id' x).add_const _
  have hn : ((fun z => K.u z y) ^ 2) x - delta S K y ≠ 0 := by
    simpa only [Pi.pow_apply, rad] using (show 0 < rad S K x y from hx.2).ne'
  have ht := ((((hd.pow 2).sub_const (delta S K y)).sqrt
    hn).sub_const (K.shift (y + S.step))).hasDerivWithinAt
    (s := active S K y)
  unfold stretch root rad
  convert ht using 1
  · rfl
  · norm_num
    ring

lemma monotone : MonotoneOn (transfer S K y) (active S K y) := by
  intro x hx z hz hxz
  apply sub_le_sub _ le_rfl
  apply Real.sqrt_le_sqrt
  apply sub_le_sub _ le_rfl
  have a : 0 < K.u x y := hx.1
  have b : 0 < K.u z y := hz.1
  rw [sq_le_sq₀ a.le b.le]
  exact add_le_add_left hxz _

lemma same_radius {x : ℝ} (hx : x ∈ active S K y) :
    K.radius (transfer S K y x) (y + S.step) = K.radius x y := by
  have h : 0 < rad S K x y := hx.2
  have e : K.u (transfer S K y x) (y + S.step) = root S K x y := by
    simp only [Shape.u, transfer, sub_add_cancel]
  unfold Shape.radius
  rw [e, root, Real.sq_sqrt h.le]
  unfold rad delta
  ring

def pay (g : ℝ → ℝ≥0∞) : ℝ → ℝ≥0∞ :=
  (active S K y).indicator
    (fun x => ENNReal.ofReal (stretch S K y x) * g (transfer S K y x))

def weighted (g f : ℝ → ℝ≥0∞) (x : ℝ) := g x * f (K.radius x y)

lemma pay_measurable {g : ℝ → ℝ≥0∞} (hg : Measurable g) :
    Measurable (pay S K y g) := by
  apply Measurable.indicator _ (active_measurable S K y)
  unfold transfer stretch root rad Shape.u
  fun_prop

/-- A nonnegative side weight evaluated at the transferred point, multiplied
by the Jacobian, contributes at most the integral over the full side row. -/
theorem one_side (g f : ℝ → ℝ≥0∞) :
    (∫⁻ x, weighted K y (pay S K y g) f x) ≤
      ∫⁻ x, weighted K (y + S.step) g f x := by
  let t := fun x => ENNReal.ofReal (stretch S K y x) *
    weighted K (y + S.step) g f (transfer S K y x)
  have he : weighted K y (pay S K y g) f = (active S K y).indicator t := by
    funext x
    by_cases h : x ∈ active S K y
    · simp only [weighted, pay, indicator_of_mem h, t, same_radius S K y h, mul_assoc]
    · simp only [weighted, pay, indicator_of_notMem h, zero_mul]
  rw [he, lintegral_indicator (active_measurable S K y)]
  apply le_trans _ (setLIntegral_le_lintegral (transfer S K y '' active S K y) _)
  rw [lintegral_image_eq_lintegral_deriv_mul_of_monotoneOn (active_measurable S K y)
    (fun _ hx => derivative S K y hx) (monotone S K y)]

/-- The measured strip can be paid for by a sum of two different rows.
There is no sign condition on either step. -/
theorem row (T : Pair) (c g h f : ℝ → ℝ≥0∞)
    (hg : Measurable g) (hf : Measurable f)
    (cover : ∀ x ∈ Icc (2.4 : ℝ) 8.6,
      c x ≤ pay S K y g x + pay T K y h x) :
    (∫⁻ x in Icc (2.4 : ℝ) 8.6, weighted K y c f x) ≤
      (∫⁻ x, weighted K (y + S.step) g f x) +
      (∫⁻ x, weighted K (y + T.step) h f x) := by
  have hm : Measurable (weighted K y (pay S K y g) f) := by
    have hu := pay_measurable S K y hg
    unfold weighted Shape.radius Shape.u
    fun_prop
  apply le_trans _ (add_le_add (one_side S K y g f) (one_side T K y h f))
  rw [← lintegral_add_left hm]
  apply le_trans _ (setLIntegral_le_lintegral (Icc (2.4 : ℝ) 8.6) _)
  apply setLIntegral_mono' measurableSet_Icc
  intro x hx
  unfold weighted
  rw [← add_mul]
  exact mul_le_mul_left (cover x hx) _


def opposite (a y : ℝ) : Pair := ⟨2.4,8.6,a-2*y,0,0⟩

def mainValue (k : Shape) (c : ℝ → ℝ → ℝ≥0∞) (f : ℝ → ℝ≥0∞) :=
  ∫⁻ y in rows, ∫⁻ x in Icc (2.4 : ℝ) 8.6, weighted k y (c y) f x

def twoSides (k : Shape) (g h : ℝ → ℝ → ℝ≥0∞) (f : ℝ → ℝ≥0∞) :=
  ∫⁻ y in rows, (∫⁻ x, weighted k (1.13-y) (g y) f x) +
    (∫⁻ x, weighted k (-1.12-y) (h y) f x)

def Covers (k : Shape) (c g h : ℝ → ℝ → ℝ≥0∞) : Prop :=
  ∀ y ∈ rows, ∀ x ∈ Icc (2.4 : ℝ) 8.6, c y x ≤
    pay (opposite 1.13 y) k y (g y) x + pay (opposite (-1.12) y) k y (h y) x

theorem strip {c g h : ℝ → ℝ → ℝ≥0∞} {f : ℝ → ℝ≥0∞}
    (hg : ∀ y ∈ rows, Measurable (g y)) (hf : Measurable f)
    (cover : Covers K c g h) :
    mainValue K c f ≤ twoSides K g h f := by
  apply setLIntegral_mono' (show MeasurableSet rows from measurableSet_Icc)
  intro r hr
  have he (a : ℝ) : r + (opposite a r).step = a-r := by simp only [opposite]; ring
  simpa only [he] using
    row (opposite 1.13 r) K r (opposite (-1.12) r) (c r) (g r) (h r) f
      (hg r hr) hf (cover r hr)

/-- Arbitrary nonnegative mixtures of components and displacements. -/
theorem mixture {ι : Type*} [MeasurableSpace ι] (μ : Measure ι) (shape : ι → Shape)
    (profile : ι → ℝ → ℝ≥0∞) {c g h : ℝ → ℝ → ℝ≥0∞}
    (hg : ∀ y ∈ rows, Measurable (g y))
    (ok : ∀ᵐ i ∂μ, Measurable (profile i) ∧ Covers (shape i) c g h) :
    (∫⁻ i, mainValue (shape i) c (profile i) ∂μ) ≤
      ∫⁻ i, twoSides (shape i) g h (profile i) ∂μ :=
  lintegral_mono_ae (ok.mono (fun i hi => strip (shape i) hg hi.1 hi.2))

/-- The enlarged patch is checked at a reference for each longitudinal
velocity, so there is no longitudinal linearization error. -/
theorem localization {h error scale : ℝ} (hh : 0 ≤ h) (bh : h ≤ 0.060)
    (localBound : 0.75*h ≤ 0.000042 + error) (curve : error ≤ 2.25*h^2)
    (hs : 0 ≤ scale) (bs : scale ≤ 111000) :
    scale * error < 0.001 := by
  have ball : h^2 ≤ 0.060*h := by
    rw [sq]
    exact mul_le_mul_of_nonneg_right bh hh
  have mid : h ≤ 0.000069 := by linarith only [ball, localBound, curve]
  have mid2 := (sq_le_sq₀ hh (show 0 ≤ (0.000069 : ℝ) by norm_num)).mpr mid
  have fine : h ≤ 0.000057 := by linarith only [mid2, localBound, curve]
  have fine2 := (sq_le_sq₀ hh (show 0 ≤ (0.000057 : ℝ) by norm_num)).mpr fine
  have final : error ≤ 0.0000000074 := by linarith only [fine2, curve]
  calc
    _ ≤ 111000 * (0.0000000074 : ℝ) :=
      (mul_le_mul_of_nonneg_left final hs).trans (mul_le_mul_of_nonneg_right bs (by norm_num))
    _ < _ := by norm_num

theorem no_sky {C X C₀ L₀ : ℝ} (model : C₀ ≤ L₀)
    (lowerBound : 2993904609970739 / 471468040800000000 ≤ C₀ - L₀ + X)
    (upperBound : C ≤ 121184893994365433 / 471468040800000000)
    (positive : 0 < C) : 0.02470 ≤ X / C := by
  have h := perturbed_fraction (D := 2993904609970739 / 471468040800000000)
    (U := 121184893994365433 / 471468040800000000) (eD := 0) (eU := 0)
    model (by simpa using lowerBound) (by simpa using upperBound) positive (by norm_num)
  exact le_trans (by norm_num) h

theorem sky_tenth {C X C₀ L₀ : ℝ} (model : C₀ ≤ L₀)
    (lowerBound : 8841346379470739 / 471468040800000000 ≤ C₀ - L₀ + X)
    (upperBound : C ≤ 68363492438065433 / 471468040800000000)
    (positive : 0 < C) : 0.12932 ≤ X / C := by
  have h := perturbed_fraction (D := 8841346379470739 / 471468040800000000)
    (U := 68363492438065433 / 471468040800000000) (eD := 0) (eU := 0)
    model (by simpa using lowerBound) (by simpa using upperBound) positive (by norm_num)
  exact le_trans (by norm_num) h


/-- The transformation used in the interval calculation. The variables v and s
belong to a unit square. This square includes fictitious combinations too. -/
def slope (x a q v s : ℝ) :=
  0.41*s*(1-v) + v/(x-0.763)*(q*(0.5*a-0.30-0.115*s)+1.095*s)

lemma segment {lo hi z : ℝ} (h₁ : lo ≤ z) (h₂ : z ≤ hi) :
    ∃ s ∈ Icc (0 : ℝ) 1, z = (1-s)*lo + s*hi := by
  by_cases h : lo = hi
  · exact ⟨0, ⟨by norm_num, by norm_num⟩, by linarith⟩
  have hp : 0 < hi-lo := sub_pos.mpr (lt_of_le_of_ne (h₁.trans h₂) h)
  refine ⟨(z-lo)/(hi-lo), ⟨div_nonneg (sub_nonneg.mpr h₁) hp.le, ?_⟩, ?_⟩
  · rw [div_le_one hp]
    linarith only [h₂]
  · field_simp
    ring

theorem coordinates {dx dy x y : ℝ} (h : Family K) (hx : |dx| ≤ 0.25)
    (ht : |dy| ≤ 0.25) (hy : y ∈ rows) (hi : x ∈ Icc (2.4 : ℝ) 8.6) :
    let U := (K.displaced dx dy).u x y
    0 < U ∧ ∃ v ∈ Icc (0 : ℝ) 1, ∃ s ∈ Icc (0 : ℝ) 1,
      v/(x-0.763) = 1/U ∧
      ∀ a : ℝ, slope x a K.q v s = (K.q*(K.b-dy) + K.q*a/2)/U := by
  let U := (K.displaced dx dy).u x y
  have hy₀ : -0.36 ≤ y := hy.1
  have hy₁ : y ≤ 0.24 := hy.2
  obtain ⟨ht₀, ht₁⟩ := abs_le.mp ht
  have hm : |K.p*(y-dy)| ≤ 0.020*0.61 := by
    rw [abs_mul]
    exact mul_le_mul (abs_le.mpr ⟨h.shearLo, by linarith only [h.shearHi]⟩)
      (abs_le.mpr (by constructor <;> linarith only [hy₀,hy₁,ht₀,ht₁]))
      (abs_nonneg _) (by norm_num)
  have hu : x + K.d - 0.263 ≤ U := by
    unfold U Shape.u Shape.shift
    dsimp [Shape.displaced]
    linarith only [(abs_le.mp hx).2,(abs_le.mp hm).1]
  have hbase : 0 < x-0.763 := by linarith only [hi.1]
  have hv : x-0.763 ≤ U := by linarith only [hu,h.dmin]
  have hU := lt_of_lt_of_le hbase hv
  have low : -0.3*K.q ≤ K.q*(K.b-dy) := by
    have := mul_nonneg h.nonneg (show 0 ≤ K.b-dy+0.3 by linarith only [h.bmin,ht₁])
    linarith only [this]
  have high : K.q*(K.b-dy) ≤ 1.30 + 0.410*(U-x+0.263) - 0.415*K.q := by
    have := mul_nonneg h.nonneg (show 0 ≤ dy+0.25 by linarith only [ht₀])
    linarith only [h.bend, hu, this]
  obtain ⟨s,hs,hsum⟩ := segment low high
  refine ⟨hU,(x-0.763)/U,
    ⟨div_nonneg hbase.le hU.le, (div_le_one hU).mpr hv⟩,s,hs,?_,?_⟩
  · change (x-0.763)/U/(x-0.763) = 1/U
    field_simp
  · intro a
    change slope x a K.q ((x-0.763)/U) s = (K.q*(K.b-dy)+K.q*a/2)/U
    unfold slope
    rw [hsum]
    field_simp
    ring

#print axioms coordinates


/-- The numerically stable displacements give the same map as the
change-of-variables lemma. -/
theorem normalized {x a : ℝ} (hu : 0 < K.u x y) :
    let U := K.u x y
    let Δ := a - 2*y
    let E := Δ * ((K.q*K.b + K.q*a/2) / U)
    let L := 1 - 2*(1/U)*E
    let S := opposite a y
    rad S K x y = U^2 * L ∧
    (0 < L → stretch S K y x = 1 / Real.sqrt L ∧
      transfer S K y x = x - K.p * Δ - 2*E/(1+Real.sqrt L)) := by
  let U := K.u x y
  let Δ := a - 2*y
  let E := Δ * ((K.q*K.b + K.q*a/2)/U)
  let L := 1 - 2*(1/U)*E
  let S := opposite a y
  have hp : 0 < U := hu
  have hr : rad S K x y = U^2 * L := by
    change U^2 - K.q * Δ * (Δ + 2 * (y+K.b)) = U^2 * (1-2*(1/U)*E)
    unfold E Δ
    field_simp
    ring
  refine ⟨hr, ?_⟩
  intro hl
  have hL : 0 < L := hl
  have hs : root S K x y = U*Real.sqrt L := by
    unfold root
    rw [hr, Real.sqrt_mul (sq_nonneg U),Real.sqrt_sq hp.le]
  have hw : 0 < 1+Real.sqrt L := by positivity
  have hdiff : 2*E/(1+Real.sqrt L) = U*(1-Real.sqrt L) := by
    apply (div_eq_iff hw.ne').mpr
    calc
      2*E = U*(1-L) := by unfold L; field_simp; ring
      _ = U*(1-Real.sqrt L)*(1+Real.sqrt L) := by
        rw [mul_assoc, show (1-Real.sqrt L)*(1+Real.sqrt L) = 1 - Real.sqrt L ^ 2 by ring,
          Real.sq_sqrt hL.le]
  constructor
  · change U / root S K x y = 1/Real.sqrt L
    rw [hs, ← mul_div_mul_left (1 : ℝ) (Real.sqrt L) hp.ne']
    rw [mul_one]
  · change root S K x y - K.shift (y+Δ) = x-K.p*Δ-2*E/(1+Real.sqrt L)
    rw [hs,hdiff]
    unfold U Shape.u Shape.shift
    ring

#print axioms normalized

#print axioms row
#print axioms mixture
#print axioms localization
#print axioms no_sky
#print axioms sky_tenth
end Trail.Weighted

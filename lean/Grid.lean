import Mathlib.MeasureTheory.Function.JacobianOneDim
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

noncomputable section

namespace Trail.Grid

/-- Linear interpolation between integer knots, expressed by chords. -/
def OnGrid (f : ℝ → ℝ) : Prop :=
  ∀ (n : ℤ) (a x b : ℝ), (n : ℝ) ≤ a → a ≤ x → x ≤ b → b ≤ (n : ℝ) + 1 →
    (b-a)*f x = (b-x)*f a + (x-a)*f b

/-- Five pairs to check at each knot, including zero displacement. -/
def Vertex (δ x y : ℝ) : Prop :=
  ∃ n : ℤ, (x = n ∧ y = n) ∨ (x = n-δ ∧ y = n) ∨ (x = n+δ ∧ y = n) ∨
    (x = n ∧ y = n-δ) ∨ (x = n ∧ y = n+δ)

variable {f g : ℝ → ℝ} {a x b y δ : ℝ}

theorem between {u v w z l r : ℝ} (hl : 0 ≤ l) (hr : 0 ≤ r)
    (hu : (l+r)*u = l*v+r*w) (hv : v ≤ z) (hw : w ≤ z) (h : 0 < l+r) : u ≤ z := by
  apply le_of_mul_le_mul_left _ h
  rw [hu,add_mul]
  exact add_le_add (mul_le_mul_of_nonneg_left hv hl) (mul_le_mul_of_nonneg_left hw hr)

theorem OnGrid.neg (hf : OnGrid f) : OnGrid (fun z => - f z) := by
  intro n a x b hn ha hb hm
  simp only [mul_neg]
  linarith only [hf n a x b hn ha hb hm]

theorem OnGrid.high (hf : OnGrid f) (n : ℤ) {z : ℝ}
    (hn : (n : ℝ) ≤ a) (ha : a ≤ x) (hb : x ≤ b) (hm : b ≤ (n : ℝ)+1)
    (hl : f a ≤ z) (hr : f b ≤ z) : f x ≤ z := by
  rcases (ha.trans hb).eq_or_lt with h|h
  · have e := le_antisymm ha (hb.trans h.ge)
    rwa [← e]
  · have hu := hf n a x b hn ha hb hm
    rw [show b-a = (b-x)+(x-a) by ring] at hu
    exact between (sub_nonneg.mpr hb) (sub_nonneg.mpr ha) hu hl hr (by linarith only [h])

theorem OnGrid.low (hf : OnGrid f) (n : ℤ) {z : ℝ}
    (hn : (n : ℝ) ≤ a) (ha : a ≤ x) (hb : x ≤ b) (hm : b ≤ (n : ℝ)+1)
    (hl : z ≤ f a) (hr : z ≤ f b) : z ≤ f x := by
  exact neg_le_neg_iff.mp
    (hf.neg.high n hn ha hb hm (neg_le_neg hl) (neg_le_neg hr))

theorem parallel (hf : OnGrid f) (hg : OnGrid g) (m n : ℤ) (d : ℝ)
    (hm : (m : ℝ) ≤ a) (ha : a ≤ x) (hb : x ≤ b) (hm' : b ≤ (m : ℝ)+1)
    (hn : (n : ℝ) ≤ a+d) (hn' : b+d ≤ (n : ℝ)+1)
    (hl : f a ≤ g (a+d)) (hr : f b ≤ g (b+d)) : f x ≤ g (x+d) := by
  rcases (ha.trans hb).eq_or_lt with h|h
  · have e := le_antisymm ha (hb.trans h.ge)
    rwa [← e]
  · have hf' := hf m a x b hm ha hb hm'
    have hg' := hg n (a+d) (x+d) (b+d) hn (by linarith only [ha]) (by linarith only [hb]) hn'
    have hl' := mul_le_mul_of_nonneg_left hl (sub_nonneg.mpr hb)
    have hr' := mul_le_mul_of_nonneg_left hr (sub_nonneg.mpr ha)
    apply le_of_mul_le_mul_left _ (sub_pos.mpr h)
    linarith only [hf',hg',hl',hr']

theorem right (hf : OnGrid f) (hg : OnGrid g) (hd : 0 ≤ δ) (hd' : δ ≤ 1)
    (ok : ∀ s t, Vertex δ s t → f s ≤ g t) (hxy : x ≤ y) (hy : y ≤ x+δ) :
    f x ≤ g y := by
  let i := ⌊x⌋
  let j := i+1
  have ij : (j : ℝ) = (i : ℝ)+1 := by simp [j]
  have hi : (i : ℝ) ≤ x := Int.floor_le x
  have hj : x ≤ (j : ℝ) := by rw [ij]; exact (Int.lt_floor_add_one x).le
  have hl (n : ℤ) : f n ≤ g n := ok _ _ ⟨n,Or.inl ⟨rfl,rfl⟩⟩
  have hleft (n : ℤ) : f (n-δ) ≤ g n := ok _ _ ⟨n,Or.inr (Or.inl ⟨rfl,rfl⟩)⟩
  have hright (n : ℤ) : f n ≤ g (n+δ) :=
    ok _ _ ⟨n,Or.inr (Or.inr (Or.inr (Or.inr ⟨rfl,rfl⟩)))⟩
  have diag : f x ≤ g x := by
    simpa only [add_zero] using parallel hf hg i i 0 (le_refl (i : ℝ)) hi hj ij.le
      (by simp) (by linarith only [ij]) (by simpa using hl i) (by simpa using hl j)
  by_cases left : x ≤ (j : ℝ)-δ
  · have hδ := parallel hf hg i i δ (le_refl (i : ℝ)) hi left (by linarith only [ij,hd])
      (by linarith only [hd]) (by linarith only [ij]) (hright i)
      (by simpa only [sub_add_cancel] using hleft j)
    exact hg.low i hi hxy hy (by linarith only [ij,left]) diag hδ
  · have hh : (j : ℝ)-δ ≤ x := (lt_of_not_ge left).le
    have low : (i : ℝ) ≤ (j : ℝ)-δ := by linarith only [ij,hd']
    have hv := hf.high i low hh hj ij.le (hleft j) (hl j)
    rcases le_total y (j : ℝ) with h|h
    · exact hg.low i hi hxy h ij.le diag hv
    · have hδ := parallel hf hg i j δ low hh hj ij.le
        (by linarith) (by linarith only [hd'])
        (by simpa only [sub_add_cancel] using hleft j) (hright j)
      exact hg.low j le_rfl h hy (by linarith only [hj,hd']) hv hδ

theorem one_dimensional (hf : OnGrid f) (hg : OnGrid g) (hd : 0 ≤ δ) (hd' : δ ≤ 1)
    (ok : ∀ s t, Vertex δ s t → f s ≤ g t) (hxy : |x-y| ≤ δ) : f x ≤ g y := by
  obtain ⟨h₁,h₂⟩ := abs_le.mp hxy
  rcases le_total x y with h|h
  · exact right hf hg hd hd' ok h (by linarith only [h₁])
  · apply neg_le_neg_iff.mp
    apply right hg.neg hf.neg hd hd' _ h (by linarith only [h₂])
    intro s t v
    apply neg_le_neg
    apply ok
    obtain ⟨n,hn⟩ := v
    use n
    tauto

/-- Bilinear between the grid lines in units of one pixel. -/
def Bilinear (A : ℝ → ℝ → ℝ) : Prop :=
  (∀ y, OnGrid (fun x => A x y)) ∧ (∀ x, OnGrid (A x))

/-- The comparison survives arbitrary two-coordinate perturbations. At each
knot the verifier only needs the Cartesian product of five pairs with itself. -/
theorem robust {A G : ℝ → ℝ → ℝ} (ha : Bilinear A) (hg : Bilinear G)
    (hd : 0 ≤ δ) (hd' : δ ≤ 1)
    (check : ∀ i j k l, Vertex δ i j → Vertex δ k l → A i k ≤ G j l)
    (x x' y y' : ℝ) (hx : |x-x'| ≤ δ) (hy : |y-y'| ≤ δ) :
    A x y ≤ G x' y' := by
  apply one_dimensional (ha.1 y) (hg.1 y') hd hd' _ hx
  intro i j hij
  exact one_dimensional (ha.2 i) (hg.2 j) hd hd' (fun k l h => check i j k l hij h) hy

#print axioms robust

end Trail.Grid

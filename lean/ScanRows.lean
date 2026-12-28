import ScanBound
noncomputable section
namespace ScanBound.Data

/-- All 54 rows are fixed integers. The five design columns multiply
    east, north, two proper motions and differential parallax, respectively.
    Readings, weights and design entries share a factor of 10^11. -/
structure Row where
  tid : ℕ
  side : ℤ
  a : ℤ
  b : ℤ
  c : ℤ
  d : ℤ
  p : ℤ
  w : ℤ
  y : ℤ

def S : ℝ := 100000000000
def total (f : Row → ℤ) : List Row → ℤ
  | [] => 0
  | r :: d => f r + total f d

def least (r : Row) : ℤ := min (90*r.w) (115*r.w)
def gram (d : List Row) (i j : Row → ℤ) :=
  total (fun r => least r * i r * j r) d

def line (r : Row) (x y u v z : ℝ) : ℝ :=
  r.a*x + r.b*y + r.c*u + r.d*v + r.p*z

def quad (d : List Row) (x y u v z : ℝ) : ℝ :=
    (gram d Row.a Row.a : ℝ) * x^2 +
    2 * (gram d Row.a Row.b : ℝ) * x * y +
    2 * (gram d Row.a Row.c : ℝ) * x * u +
    2 * (gram d Row.a Row.d : ℝ) * x * v +
    2 * (gram d Row.a Row.p : ℝ) * x * z +
    (gram d Row.b Row.b : ℝ) * y^2 +
    2 * (gram d Row.b Row.c : ℝ) * y * u +
    2 * (gram d Row.b Row.d : ℝ) * y * v +
    2 * (gram d Row.b Row.p : ℝ) * y * z +
    (gram d Row.c Row.c : ℝ) * u^2 +
    2 * (gram d Row.c Row.d : ℝ) * u * v +
    2 * (gram d Row.c Row.p : ℝ) * u * z +
    (gram d Row.d Row.d : ℝ) * v^2 +
    2 * (gram d Row.d Row.p : ℝ) * v * z +
    (gram d Row.p Row.p : ℝ) * z^2

lemma addQuad (r : Row) (d : List Row) (x y u v z : ℝ) :
    quad (r::d) x y u v z =
    (least r : ℝ) * (line r x y u v z)^2 + quad d x y u v z := by
  simp only [quad, gram, total, Int.cast_add, Int.cast_mul, line]
  ring

def bias (k : ℤ) (r : Row) : ℤ := -(2*k*r.w*r.y + k^2*r.w^2)
def sideWeight (r : Row) : ℤ := r.w * r.side

/-- Squared mismatch in (mas^2)^2 between the actual width reading
    and a pair having arbitrary scan gains and two telescope offsets. -/
def sqError (f : Row → ℝ) (x y u v z B F q : ℝ) (r : Row) : ℝ :=
  ((r.y : ℝ) / S - (B + F * r.side + q * f r * (line r x y u v z / S)^2))^2

lemma rowBound (f : Row → ℝ) (x y u v z B F q : ℝ) (k : ℤ)
    (r : Row) (gr : 90/100 ≤ f r ∧ f r ≤ 115/100)
    (hq : 0 ≤ q) (hk : 0 ≤ (k : ℝ)) :
    2*k / S * (B*r.w + F*(sideWeight r : ℝ)) + (bias k r : ℝ) / S^2 +
    2*k*q / (100*S^3) * ((least r : ℝ) * (line r x y u v z)^2) ≤
      sqError f x y u v z B F q r := by
  have hw : (least r : ℝ) ≤ (r.w : ℝ) * (100 * f r) := by
    have d := signed (w := (r.w : ℝ)) (l := 90) (h := 115) (a := 100*f r)
      (by linarith only [gr.1]) (by linarith only [gr.2])
    rw [least, Int.cast_min, Int.cast_mul, Int.cast_mul]
    push_cast
    simpa only [mul_comm (r.w : ℝ) 90, mul_comm (r.w : ℝ) 115] using d
  let L := line r x y u v z
  have h := sq_nonneg ((r.y : ℝ)/S - (B + F*r.side + q*f r*(L/S)^2) +
                       k * (r.w : ℝ) / S)
  have ss : 0 < S := by norm_num [S]
  have gg := mul_le_mul_of_nonneg_left hw
    (show 0 ≤ 2*(k : ℝ)*q / (100*S^3) * L^2 by positivity)
  simp only [bias, sideWeight, Int.cast_neg, Int.cast_add, Int.cast_mul,
             Int.cast_pow, sqError, S] at *
  push_cast
  dsimp only [L] at h gg
  linarith only [h,gg]

theorem combined (d : List Row) (f : Row → ℝ) (x y u v z B F q : ℝ) (k : ℤ)
    (gp : ∀ r ∈ d, 90/100 ≤ f r ∧ f r ≤ 115/100)
    (hq : 0 ≤ q) (hk : 0 ≤ (k : ℝ)) :
    2*k / S * (B*(total Row.w d : ℝ) + F*(total sideWeight d : ℝ)) +
    (total (bias k) d : ℝ) / S^2 +
    2*k*q / (100*S^3) * quad d x y u v z ≤
      (d.map (sqError f x y u v z B F q)).sum := by
  induction d with
  | nil => simp [total,quad,gram]
  | cons r d ih =>
    have h := rowBound f x y u v z B F q k r (gp r (by simp)) hq hk
    have j := ih (fun i hi => gp i (List.mem_cons_of_mem r hi))
    simp only [total,Int.cast_add,addQuad,List.map_cons,List.sum_cons]
    simp only [S] at h j ⊢
    linarith only [h,j]

theorem threshold (d : List Row) (f : Row → ℝ) (x y u v z B F q : ℝ) (k : ℤ)
    (r : ℝ) (gp : ∀ i ∈ d, 90/100 ≤ f i ∧ f i ≤ 115/100)
    (hq : 4/25 ≤ q) (hk : 0 ≤ (k : ℝ))
    (hw : total Row.w d = 0) (hs : total sideWeight d = 0)
    (hb : 54 * 25^2 ≤ (total (bias k) d : ℝ) / S^2 + 2*k*(4/25)*r^2)
    (calcBound : 100 * S^3 * r^2 ≤ quad d x y u v z) :
    54 * 25^2 ≤ (d.map (sqError f x y u v z B F q)).sum := by
  have hn : 0 ≤ q := by linarith only [hq]
  have h := combined d f x y u v z B F q k gp hn hk
  rw [hw,hs] at h
  have s : 0 < S := by norm_num [S]
  have small := mul_le_mul_of_nonneg_left hq (show 0 ≤ 2*(k : ℝ)*r^2 by positivity)
  have big := mul_le_mul_of_nonneg_left calcBound
    (show 0 ≤ 2*(k : ℝ)*q / (100*S^3) by positivity)
  simp only [S,Int.cast_zero,mul_zero,add_zero,zero_add] at hb big h
  linarith only [small,big,h,hb]

#print axioms addQuad
#print axioms rowBound
#print axioms combined
#print axioms threshold
end ScanBound.Data

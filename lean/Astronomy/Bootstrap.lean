import Std

/-!
A finite counting argument for the lower tail of a resampled sum.
Draws are ordered and made with replacement. Repeated entries have
their original multiplicities. All comparisons use integers.
-/
namespace Astronomy.Bootstrap

def prepend (xs : List Int) (tails : List (List Int)) : List (List Int) :=
  match xs with
  | [] => []
  | x :: rest => (tails.map (x :: ·)) ++ prepend rest tails

def draws (xs : List Int) : Nat → List (List Int)
  | 0 => [[]]
  | n+1 => prepend xs (draws xs n)

theorem prependLength (xs : List Int) (tails : List (List Int)) :
    (prepend xs tails).length = xs.length * tails.length := by
  induction xs with
  | nil => simp [prepend]
  | cons x xs ih => simp [prepend, ih, Nat.succ_mul, Nat.add_comm]

theorem drawCount (xs : List Int) (n : Nat) :
    (draws xs n).length = xs.length ^ n := by
  induction n with
  | zero => simp [draws]
  | succ n ih => rw [draws, prependLength, ih, Nat.pow_succ, Nat.mul_comm]

theorem drawSize (xs : List Int) (n : Nat) :
    ∀ row ∈ draws xs n, row.length = n := by
  induction n with
  | zero => simp [draws]
  | succ n ih =>
    suffices ∀ (heads : List Int), ∀ row ∈ prepend heads (draws xs n), row.length = n+1 from this xs
    intro heads
    induction heads with
    | nil => simp [prepend]
    | cons h hs hi =>
      intro row inRows
      rw [prepend, List.mem_append] at inRows
      rcases inRows with left | right
      · obtain ⟨tail, ht, rfl⟩ := List.mem_map.mp left
        exact congrArg Nat.succ (ih tail ht)
      · exact hi row right

def product (w : Int → Nat) (row : List Int) := (row.map w).prod

private theorem factor (f : List Int → Nat) (k : Nat) (xs : List (List Int)) :
    (xs.map (fun x => k * f x)).sum = k * (xs.map f).sum := by
  induction xs with
  | nil => simp
  | cons x xs ih => simp only [List.map_cons, List.sum_cons, ih, Nat.mul_add]

theorem prependMass (xs : List Int) (w : Int → Nat) (tails : List (List Int)) :
    ((prepend xs tails).map (product w)).sum = (xs.map w).sum * (tails.map (product w)).sum := by
  induction xs with
  | nil => simp [prepend]
  | cons x xs ih =>
    rw [prepend, List.map_append, List.sum_append, ih, List.map_map,
        List.map_cons, List.sum_cons, Nat.add_mul]
    exact congrArg (· + (xs.map w).sum * (tails.map (product w)).sum) (factor (product w) (w x) tails)

theorem totalMass (xs : List Int) (w : Int → Nat) (n : Nat) :
    ((draws xs n).map (product w)).sum = (xs.map w).sum ^ n := by
  induction n with
  | zero => simp [draws, product]
  | succ n ih => rw [draws, prependMass, ih, Nat.pow_succ, Nat.mul_comm]

def bad (xs : List Int) (n : Nat) :=
  ((draws xs n).filter (fun row => decide (row.sum ≤ 0))).length

private theorem countByMass (rows : List (List Int)) (w : Int → Nat) (c : Nat)
    (h : ∀ row ∈ rows, row.sum ≤ 0 → c ≤ product w row) :
    (rows.filter (fun row => decide (row.sum ≤ 0))).length * c ≤
      (rows.map (product w)).sum := by
  induction rows with
  | nil => simp
  | cons row rest ih =>
    have prev := ih (fun r hr => h r (List.mem_cons_of_mem _ hr))
    rw [List.filter_cons, List.map_cons, List.sum_cons]
    split <;> rename_i eq
    · have a := h row List.mem_cons_self (of_decide_eq_true eq)
      rw [List.length_cons, Nat.succ_mul]
      omega
    · omega

/-- Count bad draws by any nonnegative integral weight dominating the event. -/
theorem weightedBound (xs : List Int) (w : Int → Nat) (c n : Nat)
    (h : ∀ row : List Int, row.length = n → row.sum ≤ 0 → c ≤ product w row) :
    bad xs n * c ≤ (xs.map w).sum ^ n := by
  rw [← totalMass]
  exact countByMass _ _ _ (fun row hr => h row (drawSize _ _ _ hr))

/-- Lower-tail certificate for differences in units of 10⁻²⁰.
The exponent uses floor division, including for negative values. -/
def up (x : Int) := (90 - x / 25000000000000000000).toNat
def down (x : Int) := (90 + x / 25000000000000000000).toNat
def weight (x : Int) : Nat := 13 ^ up x * 12 ^ down x
def normalizer : Nat := (13 * 12) ^ 90
def mass (xs : List Int) : Nat := (xs.map weight).sum

private theorem powers (xs : List Int) :
    product weight xs = 13 ^ (xs.map up).sum * 12 ^ (xs.map down).sum := by
  induction xs with
  | nil => simp [product]
  | cons x xs ih =>
    change weight x * product weight xs = _
    rw [ih, weight]
    simp only [List.map_cons, List.sum_cons, Nat.pow_add]
    ac_rfl

private theorem exponentFirst (xs : List Int) :
    (90 * (xs.length : Int) - (xs.map up).sum) * 25000000000000000000 ≤ xs.sum := by
  induction xs with
  | nil => simp
  | cons x xs ih =>
    simp only [List.map_cons, List.sum_cons, List.length_cons, up, Int.natCast_add] at *
    omega

private theorem exponentBoth (xs : List Int) :
    2 * (90 * xs.length) ≤ (xs.map up).sum + (xs.map down).sum := by
  induction xs with
  | nil => simp
  | cons x xs ih =>
    simp only [List.map_cons, List.sum_cons, List.length_cons, up, down] at *
    omega

private theorem exponentBound {a b k : Nat} (ha : k ≤ a) (hab : 2*k ≤ a+b) :
    (13*12)^k ≤ 13^a * 12^b := by
  rw [Nat.mul_pow]
  calc
    _ ≤ 13^k * 12^(a-k+b) := Nat.mul_le_mul_left _
      (Nat.pow_le_pow_right (by decide) (by omega))
    _ = 13^k * (12^(a-k)*12^b) := by rw [Nat.pow_add]
    _ ≤ 13^k * (13^(a-k)*12^b) := Nat.mul_le_mul_left _
      (Nat.mul_le_mul_right _ (Nat.pow_le_pow_left (by decide) _))
    _ = _ := by rw [← Nat.mul_assoc, ← Nat.pow_add, Nat.add_sub_of_le ha]

theorem dominates (row : List Int) (h : row.sum ≤ 0) :
    normalizer ^ row.length ≤ product weight row := by
  rw [normalizer, ← Nat.pow_mul, powers]
  have first := exponentFirst row
  exact exponentBound (by omega) (exponentBoth row)

theorem submass {xs ys : List Int} (h : ys.Sublist xs) : mass ys ≤ mass xs := by
  induction h with
  | slnil => exact Nat.le_refl _
  | cons x _ ih =>
    simp only [mass, List.map_cons, List.sum_cons] at *
    omega
  | cons_cons x _ ih =>
    simp only [mass, List.map_cons, List.sum_cons] at *
    omega

private theorem ratio (n : Nat) (hn : 44 ≤ n) : 10000 * 81^n < 100^n := by
  induction hn with
  | refl => decide +kernel
  | step _ ih =>
    rw [Nat.pow_succ, Nat.pow_succ, ← Nat.mul_assoc]
    exact Nat.lt_of_lt_of_le (Nat.mul_lt_mul_of_pos_right ih (by decide))
      (Nat.mul_le_mul_left _ (by decide))

theorem conditionalBound {xs : List Int} {n : Nat} (hn : 44 ≤ n)
    (hm : 100 * mass xs ≤ 81 * n * normalizer) :
    10000 * bad xs n < n ^ n := by
  have event : bad xs n * normalizer^n ≤ mass xs ^ n :=
    weightedBound xs weight _ n (by intro row h e; rw [← h]; exact dominates row e)
  have hc : 0 < normalizer := by unfold normalizer; exact Nat.pow_pos (by decide)
  have hn' : 0 < n := by omega
  have key : 10000 * bad xs n * (100^n * normalizer^n) < n^n * (100^n * normalizer^n) := by
    calc
      _ = 10000 * (100^n * (bad xs n * normalizer^n)) := by ac_rfl
      _ ≤ 10000 * (100^n * mass xs ^ n) := Nat.mul_le_mul_left _ (Nat.mul_le_mul_left _ event)
      _ = 10000 * (100 * mass xs)^n := by rw [Nat.mul_pow]
      _ ≤ 10000 * (81*n*normalizer)^n := Nat.mul_le_mul_left _ (Nat.pow_le_pow_left hm _)
      _ = 10000 * 81^n * (n^n * normalizer^n) := by
        rw [Nat.mul_pow, Nat.mul_pow]
        ac_rfl
      _ < 100^n * (n^n * normalizer^n) := Nat.mul_lt_mul_of_pos_right (ratio n hn)
        (Nat.mul_pos (Nat.pow_pos hn') (Nat.pow_pos hc))
      _ = _ := by ac_rfl
  exact Nat.lt_of_mul_lt_mul_right key

/-- Only one mass comparison is needed for every subsequence of size at least 44. -/
theorem everyLargeSubsample {xs ys : List Int} (cut : 100 * mass xs ≤ 81 * 44 * normalizer)
    (sub : ys.Sublist xs) (size : 44 ≤ ys.length) :
    10000 * bad ys ys.length < (draws ys ys.length).length := by
  rw [drawCount]
  apply conditionalBound size
  exact Nat.le_trans (Nat.mul_le_mul_left 100 (submass sub)) (Nat.le_trans cut
    (Nat.mul_le_mul_right normalizer (Nat.mul_le_mul_left 81 size)))

end Astronomy.Bootstrap

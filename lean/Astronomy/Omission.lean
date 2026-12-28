import Std

/-!
A one-sided bound for every subsequence of observations.
The bound uses a cap on each removed observation, with no restriction
on whether the original measurements have either sign.
-/
namespace Astronomy

def capped (t : Int) (xs : List Int) : Int :=
  (xs.map (min t)).sum

theorem deletionBound {xs ys : List Int} (h : ys.Sublist xs) (t : Int) :
    capped t xs ≤ ys.sum + ((xs.length : Int) - ys.length) * t := by
  induction h with
  | slnil => simp [capped]
  | @cons l₁ l₂ x _ ih =>
    have hstep : ((l₂.length : Int) + 1 - l₁.length) * t =
        ((l₂.length : Int) - l₁.length) * t + t := by
      rw [show (l₂.length : Int) + 1 - l₁.length =
        ((l₂.length : Int) - l₁.length) + 1 by omega, Int.add_mul, Int.one_mul]
    have := Int.min_le_left t x
    simp only [capped, List.map_cons, List.sum_cons, List.length_cons,
      Int.natCast_add, Int.cast_ofNat_Int] at *
    omega
  | @cons_cons l₁ l₂ x _ ih =>
    have hstep : (l₂.length : Int) + 1 - (l₁.length + 1) =
        (l₂.length : Int) - l₁.length := by omega
    have := Int.min_le_right t x
    simp only [capped, List.map_cons, List.sum_cons, List.length_cons,
      Int.natCast_add, Int.cast_ofNat_Int] at *
    rw [hstep]
    omega

/-- A finite certificate consisting of a nonnegative cap and one comparison. -/
def passes (k : Nat) (t : Int) (xs : List Int) : Bool :=
  decide (0 ≤ t ∧ (k : Int) * t < capped t xs)

theorem survives {k : Nat} {t : Int} {xs ys : List Int}
    (valid : passes k t xs = true) (h : ys.Sublist xs)
    (budget : xs.length ≤ ys.length + k) : 0 < ys.sum := by
  obtain ⟨ht, hv⟩ := of_decide_eq_true valid
  have bound := deletionBound h t
  have hd : (xs.length : Int) - ys.length ≤ k := by omega
  have := Int.mul_le_mul_of_nonneg_right hd ht
  omega

/-- Drop the marked positions, retaining all remaining entries in order. -/
def dropMarked : List Bool → List Int → List Int
  | [], xs => xs
  | _ :: _, [] => []
  | false :: flags, x :: xs => x :: dropMarked flags xs
  | true :: flags, _ :: xs => dropMarked flags xs

theorem dropMarkedSublist (flags : List Bool) (xs : List Int) : (dropMarked flags xs).Sublist xs := by
  induction flags generalizing xs with
  | nil => simp [dropMarked]
  | cons b flags ih =>
    cases xs with
    | nil => simp [dropMarked]
    | cons x xs =>
      cases b
      · exact List.Sublist.cons_cons x (ih xs)
      · exact List.Sublist.cons x (ih xs)

end Astronomy

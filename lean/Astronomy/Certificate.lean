import Astronomy.Omission

/-!
A certificate for a sharp deletion threshold. A positive sum is guaranteed
through `radius` deletions. The mask exhibits failure at the next deletion.
-/
namespace Astronomy

structure Row where
  scores : List Int
  radius : Nat
  cap : Int
  marked : List Bool

def Row.remainder (r : Row) := dropMarked r.marked r.scores

def Row.checks (r : Row) : Bool :=
  passes r.radius r.cap r.scores &&
  decide (r.scores.length = 51 ∧ r.remainder.length + r.radius + 1 = 51 ∧
          r.remainder.sum < 0)

def StableThrough (scores : List Int) (k : Nat) : Prop :=
  ∀ ys : List Int, ys.Sublist scores → scores.length ≤ ys.length + k → 0 < ys.sum

def ReversedAt (scores : List Int) (k : Nat) : Prop :=
  ∃ ys : List Int, ys.Sublist scores ∧ ys.length + k = scores.length ∧ ys.sum < 0

theorem Row.exact {r : Row} (valid : r.checks = true) :
    StableThrough r.scores r.radius ∧ ReversedAt r.scores (r.radius + 1) := by
  obtain ⟨cert, info⟩ := Bool.and_eq_true_iff.mp valid
  obtain ⟨size, count, neg⟩ := of_decide_eq_true info
  exact ⟨fun _ h budget => survives cert h budget,
    r.remainder, dropMarkedSublist _ _, by omega, neg⟩

def checkFamily (rows : List Row) (k : Nat) : Bool :=
  decide (rows.length = 56) && rows.all (fun r => r.checks && decide (k ≤ r.radius))

theorem allStable {rows : List Row} {k : Nat} (valid : checkFamily rows k = true) :
    ∀ r ∈ rows, StableThrough r.scores k := by
  intro r hr ys sub count
  have good := List.all_eq_true.mp (Bool.and_eq_true_iff.mp valid).2 r hr
  obtain ⟨cert, ge⟩ := Bool.and_eq_true_iff.mp good
  have := of_decide_eq_true ge
  exact (Row.exact cert).1 ys sub (by omega)

theorem exactForEach {rows : List Row} {k : Nat} (valid : checkFamily rows k = true) :
    ∀ r ∈ rows, StableThrough r.scores r.radius ∧ ReversedAt r.scores (r.radius + 1) := by
  intro r hr
  have good := List.all_eq_true.mp (Bool.and_eq_true_iff.mp valid).2 r hr
  exact Row.exact (Bool.and_eq_true_iff.mp good).1

end Astronomy

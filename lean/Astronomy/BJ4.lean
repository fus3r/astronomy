import Astronomy.Scores
import Astronomy.Bootstrap

/-!
Sharp deletion radii for the 51-date BJ4 table. Scores are differences
in favour of the variable-date curve. Each shifted row is the unshifted
difference minus its shifted counterpart on the same dates.
-/
namespace Astronomy.BJ4

set_option maxHeartbeats 6000000
set_option maxRecDepth 8192

theorem kickCertificate : checkFamily Kick.rows 7 = true := by decide +kernel
theorem squareCertificate : checkFamily Square.rows 1 = true := by decide +kernel

/-- Each of the 112 rows has a sharp threshold and a concrete reversal. -/
theorem individualRadii : ∀ r ∈ Kick.rows ++ Square.rows,
    StableThrough r.scores r.radius ∧ ReversedAt r.scores (r.radius + 1) := by
  intro r hr
  rcases List.mem_append.mp hr with h | h
  · exact exactForEach kickCertificate r h
  · exact exactForEach squareCertificate r h

theorem impulseSign :
    StableThrough Kick.base.scores 23 ∧ ReversedAt Kick.base.scores 24 :=
  exactForEach kickCertificate Kick.base List.mem_cons_self

theorem accelerationSign :
    StableThrough Square.base.scores 11 ∧ ReversedAt Square.base.scores 12 :=
  exactForEach squareCertificate Square.base List.mem_cons_self

theorem impulseFamily :
    (∀ r ∈ Kick.rows, StableThrough r.scores 7) ∧
    Kick.skyP70 ∈ Kick.rows ∧ ReversedAt Kick.skyP70.scores 8 := by
  have h : Kick.skyP70 ∈ Kick.rows := List.mem_cons_of_mem _ List.mem_cons_self
  exact ⟨allStable kickCertificate, h, (exactForEach kickCertificate _ h).2⟩

theorem accelerationFamily :
    (∀ r ∈ Square.rows, StableThrough r.scores 1) ∧
    Square.skyM70 ∈ Square.rows ∧ ReversedAt Square.skyM70.scores 2 := by
  have h : Square.skyM70 ∈ Square.rows := List.mem_cons_of_mem _ List.mem_cons_self
  exact ⟨allStable squareCertificate, h, (exactForEach squareCertificate _ h).2⟩

open Bootstrap

theorem impulseMass : 100 * mass Kick.base.scores ≤ 81 * 44 * normalizer := by
  decide +kernel

/-- Fewer than one in ten thousand ordered empirical bootstrap samples
of the retained size has a nonpositive primary difference. -/
theorem retainedTail {ys : List Int} (sub : ys.Sublist Kick.base.scores)
    (size : 44 ≤ ys.length) :
    10000 * bad ys ys.length < (draws ys ys.length).length :=
  everyLargeSubsample impulseMass sub size

end Astronomy.BJ4

import Erdos708.Basic

/-!
# Concrete instances (Target 8)

Upper bounds `h ≤ k` at a concrete window are certified by an explicit cover checked with
`decide` (kernel evaluation, no `native_decide`).  Lower bounds `h ≥ k` need "no cover of size
`< k`", which is a search over all small subsets of the window; that is not attempted here.
-/

open Finset

namespace Erdos708

/-- `k ≤ h A x` as soon as every cover has at least `k` elements. -/
theorem le_h_of_forall {A : Finset ℕ} (hA : Admissible A) {x k : ℕ}
    (H : ∀ B, Covers A x B → k ≤ B.card) : k ≤ h A x := by
  obtain ⟨B, hB, hc⟩ := h_spec hA x
  rw [← hc]
  exact H B hB

/-- A single bad window refutes `GBound n k`. -/
theorem not_GBound_of_witness {n k : ℕ} {A : Finset ℕ} (hA : Admissible A) (hn : A.card = n)
    {x : ℕ} (hx : k < h A x) : ¬ GBound n k :=
  fun H => absurd (H A hA hn x) (by omega)

/-! ### Erdős–Surányi: `A = {77, 91, 143}`, `I = [5935, 6077]` -/

def ersuA : Finset ℕ := {77, 91, 143}
def ersuB : Finset ℕ := {6006, 5978, 6050, 5941}

theorem ersuA_adm : Admissible ersuA := by
  intro a ha
  simp only [ersuA, Finset.mem_insert, Finset.mem_singleton] at ha
  rcases ha with rfl | rfl | rfl <;> norm_num

theorem maxA_ersuA : maxA ersuA = 143 := by decide

theorem ersu_covers : Covers ersuA 5934 ersuB := by
  unfold Covers window prodA
  rw [maxA_ersuA]
  decide

theorem ersu_h_le : h ersuA 5934 ≤ 4 := by
  have := h_le_of_covers ersu_covers
  have hc : ersuB.card = 4 := by decide
  omega

/-! ### Entry 0 g(4) ≥ 5 instance: `A = {299, 323, 391, 437}`, `I = [96359, 96795]` -/

def g4A : Finset ℕ := {323, 391, 437, 299}
def g4B : Finset ℕ := {96577, 96387, 96526, 96370, 96393}

theorem maxA_g4A : maxA g4A = 437 := by decide

theorem g4_covers : Covers g4A 96358 g4B := by
  unfold Covers window prodA
  rw [maxA_g4A]
  decide

theorem g4_h_le : h g4A 96358 ≤ 5 := by
  have := h_le_of_covers g4_covers
  have hc : g4B.card = 5 := by decide
  omega

/-! ### The g(7) lower-bound family G1 (M = 1271 = 31·41) -/

def G1 : Finset ℕ := {23 * 37, 23 * 41, 29 * 37, 29 * 41, 31 * 37, 31 * 41, 41}

theorem G1_card : G1.card = 7 := by decide

theorem maxA_G1 : maxA G1 = 1271 := by decide

theorem G1_adm : Admissible G1 := by
  intro a ha
  simp only [G1, Finset.mem_insert, Finset.mem_singleton] at ha
  rcases ha with rfl | rfl | rfl | rfl | rfl | rfl | rfl <;> norm_num

/-- What a lower-bound witness for `g(7) ≥ 9` must provide: a window `x` on which every cover of
`G1` has at least 9 elements. Given that, `GBound 7 8` fails. -/
theorem g7_lower_of_G1 {x : ℕ} (H : ∀ B, Covers G1 x B → 9 ≤ B.card) : ¬ GBound 7 8 :=
  not_GBound_of_witness (x := x) G1_adm G1_card (by have := le_h_of_forall G1_adm H; omega)

end Erdos708

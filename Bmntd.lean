/-
Lean 4.19 + Mathlib. What this file proves, and what it does not: see README.md, section "Lean".
A tree is given by its clades (sets of tips below a branch) and one length per clade; two clades are nested or disjoint.
The tip distance is DEFINED here by the sum over clades (`tipDist`); it is not derived from a graph or from path lengths.
Lemma 1 of PROOF.md: `near_le`, `near_attained`.  Cross term of Theorem 2: `cross_term` (sample sizes a+1 and b+1,
sums over all pairs of sets, before division by the two binomial coefficients).
-/
import Mathlib.Data.Real.Basic
import Mathlib.Data.Finset.Powerset
import Mathlib.Data.Fintype.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith

open Finset

namespace Bmntd
variable {α : Type*} [Fintype α] [DecidableEq α]

/-- any two clades are nested or disjoint -/
def Laminar (F : Finset (Finset α)) : Prop :=
  ∀ v ∈ F, ∀ w ∈ F, v ⊆ w ∨ w ⊆ v ∨ Disjoint v w

/-- tip distance in an ultrametric tree: twice the branches above `x` that do not lie above `y` -/
noncomputable def tipDist (F : Finset (Finset α)) (l : Finset α → ℝ) (x y : α) : ℝ :=
  2 * ∑ v ∈ F with (x ∈ v ∧ y ∉ v), l v

noncomputable def near (F : Finset (Finset α)) (l : Finset α → ℝ) (x : α) (B : Finset α) : ℝ :=
  2 * ∑ v ∈ F with (x ∈ v ∧ Disjoint v B), l v

omit [Fintype α] in
theorem near_le (F : Finset (Finset α)) (l : Finset α → ℝ) (hl : ∀ v ∈ F, 0 ≤ l v)
    (x : α) (B : Finset α) (y : α) (hy : y ∈ B) : near F l x B ≤ tipDist F l x y := by
  unfold near tipDist
  have : ∑ v ∈ F with (x ∈ v ∧ Disjoint v B), l v ≤ ∑ v ∈ F with (x ∈ v ∧ y ∉ v), l v := by
    apply sum_le_sum_of_subset_of_nonneg
    · intro v hv
      simp only [mem_filter] at hv ⊢
      exact ⟨hv.1, hv.2.1, fun h => (disjoint_left.mp hv.2.2) h hy⟩
    · intro v hv _
      exact hl v (mem_filter.mp hv).1
  linarith

omit [Fintype α] in
/-- the bound is attained, so `near x B` is the minimum of `tipDist x` over `B` -/
theorem near_attained (F : Finset (Finset α)) (l : Finset α → ℝ) (hF : Laminar F)
    (x : α) (B : Finset α) (hB : B.Nonempty) : ∃ y ∈ B, tipDist F l x y = near F l x B := by
  suffices h : ∃ y ∈ B, ∀ v ∈ F, x ∈ v → (y ∉ v ↔ Disjoint v B) by
    obtain ⟨y, hy, h⟩ := h
    refine ⟨y, hy, ?_⟩
    unfold near tipDist
    congr 1
    apply sum_congr _ (fun _ _ => rfl)
    apply filter_congr
    intro v hv
    constructor
    · exact fun ⟨a, b⟩ => ⟨a, (h v hv a).mp b⟩
    · exact fun ⟨a, b⟩ => ⟨a, (h v hv a).mpr b⟩
  let G := F.filter (fun v => x ∈ v ∧ ¬ Disjoint v B)
  by_cases hG : G.Nonempty
  · obtain ⟨v0, hv0, hmin⟩ := exists_min_image G card hG
    have h0 := (mem_filter.mp hv0)
    obtain ⟨y, hy0, hyB⟩ := not_disjoint_iff.mp h0.2.2
    refine ⟨y, hyB, fun v hv hx => ⟨fun hyv => ?_, fun hd hyv => disjoint_left.mp hd hyv hyB⟩⟩
    by_contra hd
    have hvG : v ∈ G := mem_filter.mpr ⟨hv, hx, hd⟩
    rcases hF v hv v0 h0.1 with h | h | h
    · exact hyv ((eq_of_subset_of_card_le h (hmin v hvG)) ▸ hy0)
    · exact hyv (h hy0)
    · exact disjoint_left.mp h hx h0.2.1
  · obtain ⟨y, hy⟩ := hB
    refine ⟨y, hy, fun v hv hx => ⟨fun _ => ?_, fun hd hyv => disjoint_left.mp hd hyv hy⟩⟩
    by_contra hd
    exact hG ⟨v, mem_filter.mpr ⟨hv, hx, hd⟩⟩

omit [Fintype α] in
/-- `(k+1)`-subsets of `s` that contain a given element -/
theorem card_containing (s : Finset α) (x : α) (hx : x ∈ s) (k : ℕ) :
    ((powersetCard (k + 1) s).filter (fun A => x ∈ A)).card = (s.card - 1).choose k := by
  have h1 : (powersetCard (k + 1) s).filter (fun A => x ∉ A) = powersetCard (k + 1) (s.erase x) := by
    ext A
    simp only [mem_filter, mem_powersetCard, subset_erase]
    tauto
  have h2 := filter_card_add_filter_neg_card_eq_card (s := powersetCard (k + 1) s) (fun A => x ∈ A)
  rw [h1, card_powersetCard, card_powersetCard, card_erase_of_mem hx] at h2
  have h3 : s.card = (s.card - 1) + 1 := by
    have := card_pos.mpr ⟨x, hx⟩
    omega
  have h4 : s.card.choose (k + 1) = (s.card - 1).choose k + (s.card - 1).choose (k + 1) := by
    conv_lhs => rw [h3]
    exact Nat.choose_succ_succ _ _
  omega

/-- sum over all `(k+1)`-sets `A` missing `w` of `|v ∩ A|` -/
theorem sum_inter (v w : Finset α) (h : Disjoint v w) (k : ℕ) :
    ∑ A ∈ powersetCard (k + 1) (univ : Finset α), (if Disjoint w A then ((v ∩ A).card : ℝ) else 0)
      = v.card * ((Fintype.card α - w.card - 1).choose k : ℝ) := by
  rw [← sum_filter]
  have h1 : (powersetCard (k + 1) (univ : Finset α)).filter (fun A => Disjoint w A)
      = powersetCard (k + 1) wᶜ := by
    ext A
    simp only [mem_filter, mem_powersetCard, subset_univ, true_and]
    constructor
    · exact fun ⟨hc, hd⟩ => ⟨fun x hx => mem_compl.mpr (disjoint_right.mp hd hx), hc⟩
    · exact fun ⟨hs, hc⟩ => ⟨hc, disjoint_right.mpr (fun x hx => mem_compl.mp (hs hx))⟩
  rw [h1]
  have h2 : ∀ A : Finset α, ((v ∩ A).card : ℝ) = ∑ x ∈ v, if x ∈ A then (1 : ℝ) else 0 := by
    intro A
    rw [← filter_mem_eq_inter, card_filter]
    push_cast
    rfl
  simp_rw [h2]
  rw [sum_comm]
  have h3 : ∀ x ∈ v, ∑ A ∈ powersetCard (k + 1) wᶜ, (if x ∈ A then (1 : ℝ) else 0)
      = ((Fintype.card α - w.card - 1).choose k : ℝ) := by
    intro x hx
    have hx' : x ∈ wᶜ := mem_compl.mpr (disjoint_left.mp h hx)
    rw [← card_compl, ← card_containing wᶜ x hx' k, card_filter]
    push_cast
    rfl
  rw [sum_congr rfl h3, sum_const, nsmul_eq_mul]

theorem sum_near (F : Finset (Finset α)) (l : Finset α → ℝ) (A B : Finset α) :
    ∑ x ∈ A, near F l x B
      = 2 * ∑ v ∈ F, l v * (if Disjoint v B then ((v ∩ A).card : ℝ) else 0) := by
  unfold near
  rw [← mul_sum]
  congr 1
  simp_rw [sum_filter]
  rw [sum_comm]
  apply sum_congr rfl
  intro v _
  by_cases hd : Disjoint v B
  · simp only [hd, and_true, if_true]
    have h1 : A.filter (fun x => x ∈ v) = v ∩ A := by
      ext x; simp only [mem_filter, mem_inter]; tauto
    rw [← sum_filter, sum_const, nsmul_eq_mul, h1, mul_comm]
  · simp [hd]

/-- Cross term of Theorem 2: summed over all pairs of an `(a+1)`-set and a `(b+1)`-set, only pairs of
disjoint clades contribute, each with a plain product of two binomial coefficients. -/
theorem cross_term (F : Finset (Finset α)) (l : Finset α → ℝ) (hF : Laminar F) (a b : ℕ) :
    ∑ A ∈ powersetCard (a + 1) (univ : Finset α), ∑ B ∈ powersetCard (b + 1) (univ : Finset α),
        (∑ x ∈ A, near F l x B) * (∑ y ∈ B, near F l y A)
      = 4 * ∑ v ∈ F, ∑ w ∈ F, if Disjoint v w then
          l v * l w * (v.card * ((Fintype.card α - w.card - 1).choose a : ℝ))
            * (w.card * ((Fintype.card α - v.card - 1).choose b : ℝ)) else 0 := by
  have key : ∀ A B : Finset α, (∑ x ∈ A, near F l x B) * (∑ y ∈ B, near F l y A)
      = 4 * ∑ v ∈ F, ∑ w ∈ F, l v * l w * (if Disjoint w A then ((v ∩ A).card : ℝ) else 0)
          * (if Disjoint v B then ((w ∩ B).card : ℝ) else 0) := by
    intro A B
    rw [sum_near, sum_near, mul_mul_mul_comm, sum_mul_sum, show (2 : ℝ) * 2 = 4 by norm_num]
    congr 1
    apply sum_congr rfl; intro v _
    apply sum_congr rfl; intro w _
    by_cases h1 : Disjoint v B <;> by_cases h2 : Disjoint w A <;> simp only [h1, h2, if_true, if_false] <;> ring
  simp_rw [key, ← mul_sum]
  congr 1
  have sw : ∀ A : Finset α, ∑ B ∈ powersetCard (b + 1) (univ : Finset α), ∑ v ∈ F, ∑ w ∈ F,
        l v * l w * (if Disjoint w A then ((v ∩ A).card : ℝ) else 0)
          * (if Disjoint v B then ((w ∩ B).card : ℝ) else 0)
      = ∑ v ∈ F, ∑ w ∈ F, l v * l w * (if Disjoint w A then ((v ∩ A).card : ℝ) else 0)
          * ∑ B ∈ powersetCard (b + 1) (univ : Finset α), (if Disjoint v B then ((w ∩ B).card : ℝ) else 0) := by
    intro A
    rw [sum_comm]
    apply sum_congr rfl; intro v _
    rw [sum_comm]
    apply sum_congr rfl; intro w _
    rw [mul_sum]
  rw [sum_congr rfl (fun A _ => sw A), sum_comm]
  apply sum_congr rfl; intro v hv
  rw [sum_comm]
  apply sum_congr rfl; intro w hw
  rw [← sum_mul, ← mul_sum]
  by_cases h : Disjoint v w
  · rw [sum_inter v w h a, sum_inter w v h.symm b, if_pos h]
  · rw [if_neg h]
    rcases hF v hv w hw with h' | h' | h'
    · have : ∑ A ∈ powersetCard (a + 1) (univ : Finset α),
          (if Disjoint w A then ((v ∩ A).card : ℝ) else 0) = 0 := by
        apply sum_eq_zero; intro A _
        by_cases h2 : Disjoint w A
        · have : v ∩ A = ∅ := disjoint_iff_inter_eq_empty.mp (disjoint_of_subset_left h' h2)
          simp [h2, this]
        · simp [h2]
      rw [this]; ring
    · have : ∑ B ∈ powersetCard (b + 1) (univ : Finset α),
          (if Disjoint v B then ((w ∩ B).card : ℝ) else 0) = 0 := by
        apply sum_eq_zero; intro B _
        by_cases h2 : Disjoint v B
        · have : w ∩ B = ∅ := disjoint_iff_inter_eq_empty.mp (disjoint_of_subset_left h' h2)
          simp [h2, this]
        · simp [h2]
      rw [this]; ring
    · exact absurd h' h

end Bmntd

#print axioms Bmntd.near_attained
#print axioms Bmntd.cross_term

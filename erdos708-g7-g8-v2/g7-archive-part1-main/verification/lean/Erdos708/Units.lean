import Erdos708.Basic

/-!
# Stretch: Lemma 3 (free pieces) and the covering engine of Theorem R

`lemma3_free` is Lemma 3 of Entry 0: pieces `d_u` with `⌊M/d_u⌋ ≥ |C| + |F|` get distinct
representatives in `I` that avoid a prescribed set `C`.

`unit_cover` is the covering step of the proof of Theorem R (Entry 0 §2): prime-power "large
atoms" are placed prime by prime with Lemma 2 (elements may be shared across primes), and the
remaining "free pieces" are placed with Lemma 3 avoiding them; Lemma 1 glues the two.
The arithmetic decomposition of each `a ∈ A` into ≤ 2 units when `M ≥ 8n³` (the rest of
Theorem R) is NOT formalized here.
-/

open Finset

namespace Erdos708

/-- **Lemma 3 (free pieces).** -/
theorem lemma3_free {ι : Type*} [DecidableEq ι] (x M : ℕ) (C : Finset ℕ) (F : Finset ι)
    (d : ι → ℕ) (hd : ∀ u ∈ F, C.card + F.card ≤ M / d u) :
    ∃ t : ι → ℕ, Set.InjOn t F ∧ ∀ u ∈ F, t u ∈ window x M ∧ t u ∉ C ∧ d u ∣ t u := by
  let N : F → Finset ℕ := fun u => ((window x M).filter (fun t => d u ∣ t)) \ C
  have hall : ∀ s : Finset F, s.card ≤ (s.biUnion N).card := by
    intro s
    rcases s.eq_empty_or_nonempty with hs | ⟨u, hu⟩
    · rw [hs]
      simp
    have hsF : s.card ≤ F.card := (Finset.card_le_univ s).trans (Fintype.card_coe F).le
    have hsub : (window x M).filter (fun t => d u ∣ t) ⊆ N u ∪ C := by
      intro t ht
      rw [Finset.mem_union]
      by_cases htC : t ∈ C
      · exact Or.inr htC
      · exact Or.inl (Finset.mem_sdiff.mpr ⟨ht, htC⟩)
    have h1 := density_right x M (d u)
    have h2 := (Finset.card_le_card hsub).trans (Finset.card_union_le (N u) C)
    have h3 := hd u u.2
    have h4 := Finset.card_le_card (Finset.subset_biUnion_of_mem N hu)
    linarith
  obtain ⟨f, hf_inj, hf⟩ := (Finset.all_card_le_biUnion_card_iff_exists_injective N).mp hall
  refine ⟨fun u => if hu : u ∈ F then f ⟨u, hu⟩ else 0, ?_, ?_⟩
  · intro a ha b hb hab
    have ha' : a ∈ F := by simpa using ha
    have hb' : b ∈ F := by simpa using hb
    simp only [dif_pos ha', dif_pos hb'] at hab
    exact congrArg Subtype.val (hf_inj hab)
  · intro u hu
    simp only [dif_pos hu]
    have := hf ⟨u, hu⟩
    simp only [N, Finset.mem_sdiff, Finset.mem_filter] at this
    exact ⟨this.1.1, this.2, this.1.2⟩

lemma factorization_prime_pow_apply {p r K : ℕ} (hp : p.Prime) :
    (p ^ K).factorization r = if p = r then K else 0 := by
  rw [hp.factorization_pow, Finsupp.single_apply]

/-- **Covering engine of Theorem R.** Each `a ∈ L` contributes one large atom
`pr a ^ k a` (with `pr a` prime and `pr a ^ k a ∣ a`), placed prime by prime with Lemma 2
(elements may be shared across primes); the free pieces `d u` (`u ∈ F`) satisfy
`⌊M/d u⌋ ≥ |L| + |F|` and are placed with Lemma 3. If `P` divides the product of all atoms and
pieces, then `h ≤ |L| + |F|`. -/
theorem unit_cover {A : Finset ℕ} (hA : Admissible A) (x : ℕ) {ι : Type*} [DecidableEq ι]
    (L : Finset ℕ) (hL : L ⊆ A) (pr : ℕ → ℕ) (hpr : ∀ a ∈ L, (pr a).Prime)
    (k : ℕ → ℕ) (hk : ∀ a ∈ L, pr a ^ k a ∣ a)
    (F : Finset ι) (d : ι → ℕ)
    (hfree : ∀ u ∈ F, L.card + F.card ≤ maxA A / d u)
    (hP : prodA A ∣ (∏ a ∈ L, pr a ^ k a) * ∏ u ∈ F, d u) :
    h A x ≤ L.card + F.card := by
  -- large atoms, prime by prime (Lemma 2)
  have hT : ∀ r : ℕ, ∃ t : ℕ → ℕ, Set.InjOn t (L.filter (fun a => pr a = r)) ∧
      ∀ a ∈ L.filter (fun a => pr a = r), t a ∈ window x (maxA A) ∧ r ^ k a ∣ t a := by
    intro r
    apply lemma2_hall hA x r
    · intro a ha
      exact hL (Finset.mem_filter.mp ha).1
    · intro a ha
      have h' := Finset.mem_filter.mp ha
      rw [← h'.2]
      exact hk a h'.1
  choose t ht using hT
  have hmemr : ∀ a ∈ L, a ∈ L.filter (fun b => pr b = pr a) := fun a ha =>
    Finset.mem_filter.mpr ⟨ha, rfl⟩
  set BL : Finset ℕ := L.image (fun a => t (pr a) a) with hBL
  have hBLsub : BL ⊆ window x (maxA A) := by
    intro b hb
    rw [hBL, Finset.mem_image] at hb
    obtain ⟨a, ha, rfl⟩ := hb
    exact ((ht (pr a)).2 a (hmemr a ha)).1
  have hBLcard : BL.card ≤ L.card := by
    rw [hBL]
    exact Finset.card_image_le
  have hX0 : (∏ a ∈ L, pr a ^ k a) ≠ 0 :=
    Finset.prod_ne_zero_iff.mpr (fun a ha => pow_ne_zero _ (hpr a ha).ne_zero)
  have hX : (∏ a ∈ L, pr a ^ k a) ∣ ∏ b ∈ BL, b := by
    rw [dvd_prod_iff hX0 (fun b hb => ne_zero_of_mem_window (hBLsub hb))]
    intro r hr
    rw [Nat.factorization_prod (fun a ha => pow_ne_zero _ (hpr a ha).ne_zero),
      Finsupp.finsetSum_apply]
    have hterm : ∀ a ∈ L, (pr a ^ k a).factorization r = if pr a = r then k a else 0 :=
      fun a ha => factorization_prime_pow_apply (hpr a ha)
    rw [Finset.sum_congr rfl hterm, ← Finset.sum_filter]
    have hLr : ∀ a ∈ L.filter (fun a => pr a = r), (t r a) ∈ window x (maxA A) ∧
        r ^ k a ∣ t r a := (ht r).2
    calc ∑ a ∈ L.filter (fun a => pr a = r), k a
        ≤ ∑ a ∈ L.filter (fun a => pr a = r), (t r a).factorization r := by
          apply Finset.sum_le_sum
          intro a ha
          exact (hr.pow_dvd_iff_le_factorization
            (ne_zero_of_mem_window (hLr a ha).1)).mp (hLr a ha).2
      _ = ∑ b ∈ (L.filter (fun a => pr a = r)).image (t r), b.factorization r := by
          rw [Finset.sum_image]
          intro a ha b hb hab
          exact (ht r).1 (by simpa using ha) (by simpa using hb) hab
      _ ≤ ∑ b ∈ BL, b.factorization r := by
          apply Finset.sum_le_sum_of_subset
          intro b hb
          rw [Finset.mem_image] at hb
          obtain ⟨a, ha, rfl⟩ := hb
          have h' := Finset.mem_filter.mp ha
          rw [hBL, Finset.mem_image]
          exact ⟨a, h'.1, by rw [h'.2]⟩
  -- free pieces (Lemma 3), avoiding BL
  obtain ⟨t', hinj', ht'⟩ := lemma3_free x (maxA A) BL F d
    (fun u hu => le_trans (Nat.add_le_add_right hBLcard _) (hfree u hu))
  set BF : Finset ℕ := F.image t' with hBF
  have hBFsub : BF ⊆ window x (maxA A) := by
    intro b hb
    rw [hBF, Finset.mem_image] at hb
    obtain ⟨u, hu, rfl⟩ := hb
    exact (ht' u hu).1
  have hdisj : Disjoint BL BF := by
    rw [Finset.disjoint_left]
    intro b hb hb'
    rw [hBF, Finset.mem_image] at hb'
    obtain ⟨u, hu, rfl⟩ := hb'
    exact (ht' u hu).2.1 hb
  have hY : (∏ u ∈ F, d u) ∣ ∏ b ∈ BF, b := by
    rw [hBF, Finset.prod_image (by intro a ha b hb hab; exact hinj' ha hb hab)]
    exact Finset.prod_dvd_prod_of_dvd _ _ (fun u hu => (ht' u hu).2.2)
  have hcov : Covers A x (BL ∪ BF) :=
    ⟨Finset.union_subset hBLsub hBFsub,
      dvd_trans hP (lemma1_splitting hdisj hX hY)⟩
  have hcard : (BL ∪ BF).card ≤ L.card + F.card := by
    have h1 := Finset.card_union_le BL BF
    have h2 : BF.card ≤ F.card := by rw [hBF]; exact Finset.card_image_le
    omega
  exact (h_le_of_covers hcov).trans hcard

end Erdos708

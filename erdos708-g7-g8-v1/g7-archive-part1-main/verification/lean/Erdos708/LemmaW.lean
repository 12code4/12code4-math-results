import Erdos708.Basic

/-!
# Stretch: Lemma W′ and the Peeling Lemma (Entry 17; `notes/n6-rows-opus.md` §1–§2)

**Lemma W′.** Let `R ⊆ I`, `|R| = r`. Suppose `P ∣ ∏R · q₁⋯q_s · p₁⋯p_m` with
`1 ≤ q_i ≤ ⌊M/(r+i)⌋` (here indexed `i = 0, …, s-1` with cap `⌊M/(r+i+1)⌋`) and `p_j` arbitrary
primes (repetitions allowed). Then there is `E ⊆ I ∖ R` with `|E| ≤ s + m` and `P ∣ ∏(R ∪ E)`.
The hypothesis `P ∣ ∏R · X` is equivalent to `Q(R) ∣ X` for the residual `Q(R)` of the notes.

**Peeling Lemma.** If `S ⊆ A`, `max (A ∖ S) = max A`, and `∏S ∣ q₁⋯q_s·p₁⋯p_m` with caps
`⌊M/(h(A∖S, I)+i)⌋`, then `h(A, I) ≤ h(A ∖ S, I) + s + m`.
-/

open Finset

namespace Erdos708

/-- Step 1 of Lemma W′: pieces with nested capacities `⌊M/q_i⌋ ≥ |C| + i + 1` get distinct
representatives outside `C`. -/
theorem nested_free (x M : ℕ) (C : Finset ℕ) (s : ℕ) (q : ℕ → ℕ)
    (hq : ∀ i < s, C.card + i + 1 ≤ M / q i) :
    ∃ b : ℕ → ℕ, Set.InjOn b (range s) ∧
      ∀ i ∈ range s, b i ∈ window x M ∧ b i ∉ C ∧ q i ∣ b i := by
  let N : range s → Finset ℕ := fun i => ((window x M).filter (fun t => q i ∣ t)) \ C
  have hall : ∀ T : Finset (range s), T.card ≤ (T.biUnion N).card := by
    intro T
    rcases T.eq_empty_or_nonempty with hT | hT
    · rw [hT]
      simp
    obtain ⟨i₀, hi₀, himax⟩ := T.exists_max_image (fun i => (i : ℕ)) hT
    have hTcard : T.card ≤ (i₀ : ℕ) + 1 := by
      have : T.card ≤ (range ((i₀ : ℕ) + 1)).card := by
        apply Finset.card_le_card_of_injOn (fun i : range s => (i : ℕ))
        · intro i hi
          have hi' : i ∈ T := by simpa using hi
          have := himax i hi'
          have h2 : (i : ℕ) ∈ range ((i₀ : ℕ) + 1) := by
            rw [Finset.mem_range]
            omega
          simpa using h2
        · intro a _ b _ hab
          exact Subtype.ext hab
      simpa using this
    have hi₀s : (i₀ : ℕ) < s := Finset.mem_range.mp i₀.2
    have hsub : (window x M).filter (fun t => q i₀ ∣ t) ⊆ N i₀ ∪ C := by
      intro t ht
      rw [Finset.mem_union]
      by_cases htC : t ∈ C
      · exact Or.inr htC
      · exact Or.inl (Finset.mem_sdiff.mpr ⟨ht, htC⟩)
    have h1 := density_right x M (q i₀)
    have h2 := (Finset.card_le_card hsub).trans (Finset.card_union_le (N i₀) C)
    have h3 := hq i₀ hi₀s
    have h4 := Finset.card_le_card (Finset.subset_biUnion_of_mem N hi₀)
    linarith
  obtain ⟨f, hf_inj, hf⟩ := (Finset.all_card_le_biUnion_card_iff_exists_injective N).mp hall
  refine ⟨fun i => if hi : i ∈ range s then f ⟨i, hi⟩ else 0, ?_, ?_⟩
  · intro a ha b hb hab
    have ha' : a ∈ range s := by simpa using ha
    have hb' : b ∈ range s := by simpa using hb
    simp only [dif_pos ha', dif_pos hb'] at hab
    exact congrArg Subtype.val (hf_inj hab)
  · intro i hi
    simp only [dif_pos hi]
    have := hf ⟨i, hi⟩
    simp only [N, Finset.mem_sdiff, Finset.mem_filter] at this
    exact ⟨this.1.1, this.2, this.1.2⟩

/-- Step 3 of Lemma W′ for one prime: each missing unit of `v_p` costs one element, by (K). -/
theorem fill_prime {A : Finset ℕ} (hA : Admissible A) (x p : ℕ) (T : ℕ)
    (hT : T ≤ ∑ t ∈ window x (maxA A), t.factorization p) :
    ∀ m : ℕ, ∀ C : Finset ℕ, C ⊆ window x (maxA A) →
      T ≤ ∑ t ∈ C, t.factorization p + m →
      ∃ E : Finset ℕ, E ⊆ window x (maxA A) ∧ Disjoint C E ∧ E.card ≤ m ∧
        T ≤ ∑ t ∈ C ∪ E, t.factorization p := by
  intro m
  induction m with
  | zero =>
    intro C _ hC
    refine ⟨∅, Finset.empty_subset _, Finset.disjoint_empty_right _, by simp, ?_⟩
    simpa using hC
  | succ m ih =>
    intro C hCI hC
    by_cases hle : T ≤ ∑ t ∈ C, t.factorization p
    · exact ⟨∅, Finset.empty_subset _, Finset.disjoint_empty_right _, by simp,
        by simpa using hle⟩
    · push_neg at hle
      have hsplit : ∑ t ∈ window x (maxA A) \ C, t.factorization p +
          ∑ t ∈ C, t.factorization p = ∑ t ∈ window x (maxA A), t.factorization p :=
        Finset.sum_sdiff hCI
      have hpos : ∃ t ∈ window x (maxA A) \ C, t.factorization p ≠ 0 := by
        by_contra hno
        push_neg at hno
        have h0 : ∑ t ∈ window x (maxA A) \ C, t.factorization p = 0 :=
          Finset.sum_eq_zero hno
        omega
      obtain ⟨t, ht, htp⟩ := hpos
      obtain ⟨htI, htC⟩ := Finset.mem_sdiff.mp ht
      have hC' : insert t C ⊆ window x (maxA A) := Finset.insert_subset htI hCI
      have hsum' : ∑ u ∈ insert t C, u.factorization p =
          t.factorization p + ∑ u ∈ C, u.factorization p := Finset.sum_insert htC
      obtain ⟨E', hE'I, hE'd, hE'c, hE'T⟩ := ih (insert t C) hC' (by omega)
      refine ⟨insert t E', Finset.insert_subset htI hE'I, ?_, ?_, ?_⟩
      · rw [Finset.disjoint_insert_right]
        refine ⟨htC, ?_⟩
        exact Finset.disjoint_of_subset_left (Finset.subset_insert t C) hE'd
      · exact (Finset.card_insert_le t E').trans (by omega)
      · have : C ∪ insert t E' = insert t C ∪ E' := by
          ext u
          simp only [Finset.mem_union, Finset.mem_insert]
          tauto
        rw [this]
        exact hE'T

lemma factorization_list_prod_primes (ps : List ℕ) (hps : ∀ q ∈ ps, q.Prime) (p : ℕ) :
    ps.prod.factorization p = ps.count p := by
  induction ps with
  | nil => simp
  | cons a l ih =>
    have ha : a.Prime := hps a (by simp)
    have hl : ∀ q ∈ l, q.Prime := fun q hq => hps q (by simp [hq])
    have hl0 : l.prod ≠ 0 := by
      intro h0
      rw [List.prod_eq_zero_iff] at h0
      exact Nat.not_prime_zero (hl 0 h0)
    rw [List.prod_cons, Nat.factorization_mul ha.ne_zero hl0, Finsupp.add_apply, ih hl,
      ha.factorization, Finsupp.single_apply]
    by_cases h : a = p
    · subst h
      simp [List.count_cons]
      try omega
    · simp [List.count_cons, h]

/-- Step 3 of Lemma W′ for a list of primes. -/
theorem fill_list {A : Finset ℕ} (hA : Admissible A) (x : ℕ) :
    ∀ ps : List ℕ, ∀ C : Finset ℕ, C ⊆ window x (maxA A) →
      (∀ p, p.Prime → (prodA A).factorization p ≤ ∑ t ∈ C, t.factorization p + ps.count p) →
      ∃ E : Finset ℕ, E ⊆ window x (maxA A) ∧ Disjoint C E ∧ E.card ≤ ps.length ∧
        ∀ p, p.Prime → (prodA A).factorization p ≤ ∑ t ∈ C ∪ E, t.factorization p := by
  intro ps
  induction ps with
  | nil =>
    intro C _ hC
    refine ⟨∅, Finset.empty_subset _, Finset.disjoint_empty_right _, by simp, ?_⟩
    intro p hp
    simpa using hC p hp
  | cons p₀ ps ih =>
    intro C hCI hC
    by_cases hp₀ : p₀.Prime
    · obtain ⟨E₁, hE₁I, hE₁d, hE₁c, hE₁T⟩ := fill_prime hA x p₀
        ((prodA A).factorization p₀ - ps.count p₀)
        (le_trans (Nat.sub_le _ _) (inequality_K hA x p₀)) 1 C hCI (by
          have := hC p₀ hp₀
          have hc : (p₀ :: ps).count p₀ = ps.count p₀ + 1 := by simp [List.count_cons]
          omega)
      have hmono : ∀ p, ∑ t ∈ C, t.factorization p ≤ ∑ t ∈ C ∪ E₁, t.factorization p :=
        fun p => Finset.sum_le_sum_of_subset Finset.subset_union_left
      obtain ⟨E₂, hE₂I, hE₂d, hE₂c, hE₂T⟩ := ih (C ∪ E₁) (Finset.union_subset hCI hE₁I) (by
        intro p hp
        by_cases hpp : p = p₀
        · subst hpp
          omega
        · have h1 := hC p hp
          have hc : (p₀ :: ps).count p = ps.count p := by
            simp [List.count_cons, hpp, Ne.symm hpp]
          have h2 := hmono p
          omega)
      refine ⟨E₁ ∪ E₂, Finset.union_subset hE₁I hE₂I, ?_, ?_, ?_⟩
      · rw [Finset.disjoint_union_right]
        exact ⟨hE₁d, Finset.disjoint_of_subset_left Finset.subset_union_left hE₂d⟩
      · have := Finset.card_union_le E₁ E₂
        simp only [List.length_cons]
        omega
      · intro p hp
        rw [← Finset.union_assoc]
        exact hE₂T p hp
    · obtain ⟨E, hEI, hEd, hEc, hET⟩ := ih C hCI (by
        intro p hp
        have hpp : p ≠ p₀ := fun h => hp₀ (h ▸ hp)
        have hc : (p₀ :: ps).count p = ps.count p := by
          simp [List.count_cons, hpp, Ne.symm hpp]
        have := hC p hp
        omega)
      exact ⟨E, hEI, hEd, by simp only [List.length_cons]; omega, hET⟩

/-- **Lemma W′.** -/
theorem lemmaW' {A : Finset ℕ} (hA : Admissible A) (x : ℕ) (R : Finset ℕ)
    (hR : R ⊆ window x (maxA A)) (s : ℕ) (q : ℕ → ℕ) (hq0 : ∀ i < s, 0 < q i)
    (hq : ∀ i < s, q i ≤ maxA A / (R.card + i + 1))
    (ps : List ℕ) (hps : ∀ p ∈ ps, p.Prime)
    (hP : prodA A ∣ (∏ t ∈ R, t) * (∏ i ∈ range s, q i) * ps.prod) :
    ∃ E : Finset ℕ, E ⊆ window x (maxA A) ∧ Disjoint R E ∧ E.card ≤ s + ps.length ∧
      prodA A ∣ ∏ t ∈ R ∪ E, t := by
  have hcap : ∀ i < s, R.card + i + 1 ≤ maxA A / q i := by
    intro i hi
    have h1 := hq i hi
    have hc : 0 < R.card + i + 1 := by omega
    rw [Nat.le_div_iff_mul_le (hq0 i hi)]
    rw [Nat.le_div_iff_mul_le hc] at h1
    rw [mul_comm]
    exact h1
  obtain ⟨b, hbinj, hb⟩ := nested_free x (maxA A) R s q hcap
  set Bs := (range s).image b with hBs
  have hBsI : Bs ⊆ window x (maxA A) := by
    intro t ht
    rw [hBs, Finset.mem_image] at ht
    obtain ⟨i, hi, rfl⟩ := ht
    exact (hb i hi).1
  have hRB : Disjoint R Bs := by
    rw [Finset.disjoint_left]
    intro t htR htB
    rw [hBs, Finset.mem_image] at htB
    obtain ⟨i, hi, rfl⟩ := htB
    exact (hb i hi).2.1 htR
  have hBcard : Bs.card ≤ s := by
    rw [hBs]
    exact Finset.card_image_le.trans (by simp)
  have hR0 : ∀ t ∈ R, t ≠ 0 := fun t ht => ne_zero_of_mem_window (hR ht)
  have hps0 : ps.prod ≠ 0 := by
    intro h0
    rw [List.prod_eq_zero_iff] at h0
    exact Nat.not_prime_zero (hps 0 h0)
  have hQ0 : (∏ i ∈ range s, q i) ≠ 0 :=
    Finset.prod_ne_zero_iff.mpr (fun i hi => (hq0 i (Finset.mem_range.mp hi)).ne')
  have hRp0 : (∏ t ∈ R, t) ≠ 0 := Finset.prod_ne_zero_iff.mpr hR0
  have hX0 : (∏ t ∈ R, t) * (∏ i ∈ range s, q i) * ps.prod ≠ 0 :=
    mul_ne_zero (mul_ne_zero hRp0 hQ0) hps0
  have hval : ∀ p, p.Prime → (prodA A).factorization p ≤
      ∑ t ∈ R ∪ Bs, t.factorization p + ps.count p := by
    intro p hp
    have h1 := (Nat.factorization_prime_le_iff_dvd (prodA_ne_zero hA) hX0).mpr hP p hp
    rw [Nat.factorization_mul (mul_ne_zero hRp0 hQ0) hps0, Nat.factorization_mul hRp0 hQ0,
      Finsupp.add_apply, Finsupp.add_apply, factorization_prod_apply R hR0,
      factorization_list_prod_primes ps hps p] at h1
    have h2 : (∏ i ∈ range s, q i).factorization p ≤ ∑ t ∈ Bs, t.factorization p := by
      rw [Nat.factorization_prod (fun i hi => (hq0 i (Finset.mem_range.mp hi)).ne'),
        Finsupp.finsetSum_apply, hBs,
        Finset.sum_image (by intro i hi j hj hij; exact hbinj hi hj hij)]
      apply Finset.sum_le_sum
      intro i hi
      have hbi := hb i hi
      have hb0 := ne_zero_of_mem_window hbi.1
      exact (hp.pow_dvd_iff_le_factorization hb0).mp
        (dvd_trans (pow_factorization_dvd_self (q i) p
          (hq0 i (Finset.mem_range.mp hi)).ne') hbi.2.2)
    rw [Finset.sum_union hRB]
    omega
  obtain ⟨E₂, hE₂I, hE₂d, hE₂c, hE₂T⟩ :=
    fill_list hA x ps (R ∪ Bs) (Finset.union_subset hR hBsI) hval
  refine ⟨Bs ∪ E₂, Finset.union_subset hBsI hE₂I, ?_, ?_, ?_⟩
  · rw [Finset.disjoint_union_right]
    exact ⟨hRB, Finset.disjoint_of_subset_left Finset.subset_union_left hE₂d⟩
  · have := Finset.card_union_le Bs E₂
    omega
  · rw [← Finset.union_assoc, dvd_prod_iff (prodA_ne_zero hA) (fun t ht =>
      ne_zero_of_mem_window ((Finset.union_subset (Finset.union_subset hR hBsI) hE₂I) ht))]
    exact hE₂T

/-- **Peeling Lemma.** -/
theorem peeling {A S : Finset ℕ} (hA : Admissible A) (hS : S ⊆ A)
    (hmax : maxA (A \ S) = maxA A) (x s : ℕ) (q : ℕ → ℕ) (hq0 : ∀ i < s, 0 < q i)
    (hq : ∀ i < s, q i ≤ maxA A / (h (A \ S) x + i + 1)) (ps : List ℕ)
    (hps : ∀ p ∈ ps, p.Prime) (hdiv : (∏ a ∈ S, a) ∣ (∏ i ∈ range s, q i) * ps.prod) :
    h A x ≤ h (A \ S) x + s + ps.length := by
  have hA' : Admissible (A \ S) := fun a ha => hA a (Finset.mem_sdiff.mp ha).1
  obtain ⟨R, hR, hRc⟩ := h_spec hA' x
  have hRI : R ⊆ window x (maxA A) := by
    rw [← hmax]
    exact hR.1
  have hPA : prodA A = prodA (A \ S) * ∏ a ∈ S, a := by
    unfold prodA
    exact (Finset.prod_sdiff hS).symm
  have hP : prodA A ∣ (∏ t ∈ R, t) * (∏ i ∈ range s, q i) * ps.prod := by
    rw [hPA, mul_assoc]
    exact mul_dvd_mul hR.2 hdiv
  obtain ⟨E, hEI, _, hEc, hEdiv⟩ :=
    lemmaW' hA x R hRI s q hq0 (by rw [hRc]; exact hq) ps hps hP
  have hcov : Covers A x (R ∪ E) := ⟨Finset.union_subset hRI hEI, hEdiv⟩
  have h1 := h_le_of_covers hcov
  have h2 := Finset.card_union_le R E
  omega

end Erdos708

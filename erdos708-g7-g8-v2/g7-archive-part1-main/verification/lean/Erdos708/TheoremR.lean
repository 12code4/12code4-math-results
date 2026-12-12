import Erdos708.Units

/-!
# Theorem R (Entry 0 §2): if `M ≥ 8n³` then `h(A, I) ≤ 2n` on every window

Proof (a slight simplification of Entry 0's): write `T = M/(2n)`.
* (β) If some prime `p` has `p^{v_p(a)} > T`, use the large atom `q = p^{v_p(a)}` and the single
  free piece `s = a/q`; `2n·s ≤ M` because `(2n)²·a ≥ (M+1)²` would force `M < 4n²`.
* (α) Otherwise every prime factor of `a` is `≤ T`. Let `d₁` be the largest divisor of `a`
  with `d₁ ≤ T` and `d₂ = a/d₁`. If `d₂ > T`: when `d₁² ≥ T`, `a > T^{3/2} ≥ M`; when `d₁² < T`,
  a prime `p ∣ d₂` has `p ≤ T`, hence `p ≤ d₁`, so `p·d₁ ≤ d₁² < T` contradicts maximality.
  (Entry 0 merges prime-power atoms greedily instead; the divisor argument avoids that.)
At most `2n` units in all, each free piece has `⌊M/d⌋ ≥ 2n`; `unit_cover` finishes.
-/

open Finset

namespace Erdos708

/-- The (α) split: `a = d₁ d₂` with `2n·d₁ ≤ M`, `2n·d₂ ≤ M`. -/
lemma split_two {n M a : ℕ} (hn : 1 ≤ n) (hM : 8 * n ^ 3 ≤ M) (ha0 : a ≠ 0) (haM : a ≤ M)
    (hsmall : ∀ p, p.Prime → p ∣ a → 2 * n * p ≤ M) :
    ∃ d₁ d₂, d₁ * d₂ = a ∧ 2 * n * d₁ ≤ M ∧ 2 * n * d₂ ≤ M := by
  have hn3 : n ≤ n ^ 3 := by
    calc n = n ^ 1 := (pow_one n).symm
      _ ≤ n ^ 3 := Nat.pow_le_pow_right hn (by norm_num)
  have h2n : 2 * n ≤ M := by linarith
  have hM0 : 0 < M := by linarith
  set D := a.divisors.filter (fun d => 2 * n * d ≤ M) with hD
  have h1D : 1 ∈ D := by
    rw [hD, Finset.mem_filter, Nat.mem_divisors]
    exact ⟨⟨one_dvd a, ha0⟩, by omega⟩
  set d₁ := D.max' ⟨1, h1D⟩ with hd₁
  have hd₁D : d₁ ∈ D := Finset.max'_mem D _
  have hmax : ∀ d, d ∣ a → 2 * n * d ≤ M → d ≤ d₁ := by
    intro d hda hdM
    apply Finset.le_max'
    rw [hD, Finset.mem_filter, Nat.mem_divisors]
    exact ⟨⟨hda, ha0⟩, hdM⟩
  rw [hD, Finset.mem_filter, Nat.mem_divisors] at hd₁D
  obtain ⟨⟨hd₁a, _⟩, hd₁M⟩ := hd₁D
  obtain ⟨e, he⟩ := hd₁a
  have hd0 : 0 < d₁ := by
    rcases Nat.eq_zero_or_pos d₁ with h | h
    · rw [h, zero_mul] at he
      exact absurd he ha0
    · exact h
  refine ⟨d₁, e, he.symm, hd₁M, ?_⟩
  by_contra hcon
  push_neg at hcon
  have hcon' : M + 1 ≤ 2 * n * e := hcon
  rcases Nat.lt_or_ge (2 * n * d₁ ^ 2) M with hB | hA
  · have he1 : e ≠ 1 := by
      rintro rfl
      omega
    obtain ⟨p, hp, hpe⟩ := Nat.exists_prime_and_dvd he1
    have hpa : p ∣ a := by
      rw [he]
      exact dvd_mul_of_dvd_right hpe d₁
    have hpd : p ≤ d₁ := hmax p hpa (hsmall p hp hpa)
    have hpd1 : d₁ * p ∣ a := by
      rw [he]
      exact mul_dvd_mul_left d₁ hpe
    have hlt : ¬ (2 * n * (d₁ * p) ≤ M) := by
      intro hle
      have h3 := hmax _ hpd1 hle
      have h4 := hp.two_le
      nlinarith
    apply hlt
    calc 2 * n * (d₁ * p) ≤ 2 * n * (d₁ * d₁) :=
          Nat.mul_le_mul_left _ (Nat.mul_le_mul_left _ hpd)
      _ = 2 * n * d₁ ^ 2 := by ring
      _ ≤ M := hB.le
  · have e1 : 8 * n ^ 3 * a ^ 2 = (2 * n * d₁ ^ 2) * (2 * n * e) ^ 2 := by
      rw [he]; ring
    have e2 : M * (M + 1) ^ 2 ≤ (2 * n * d₁ ^ 2) * (2 * n * e) ^ 2 :=
      Nat.mul_le_mul hA (Nat.pow_le_pow_left hcon' 2)
    have e3 : 8 * n ^ 3 * a ^ 2 ≤ 8 * n ^ 3 * M ^ 2 :=
      Nat.mul_le_mul_left _ (Nat.pow_le_pow_left haM 2)
    have e4 : 8 * n ^ 3 * M ^ 2 ≤ M * M ^ 2 := Nat.mul_le_mul_right _ hM
    nlinarith [Nat.mul_pos hM0 hM0]

/-- The (β) cofactor: if `q ∣ a ≤ M` and `2n·q > M` then `2n·(a/q) ≤ M`. -/
lemma big_cofactor {n M a q : ℕ} (hn : 1 ≤ n) (hM : 8 * n ^ 3 ≤ M) (haM : a ≤ M)
    (hq : q ∣ a) (hqM : M < 2 * n * q) : 2 * n * (a / q) ≤ M := by
  obtain ⟨s, rfl⟩ := hq
  have hq0 : 0 < q := by
    rcases Nat.eq_zero_or_pos q with h | h
    · subst h
      simp at hqM
    · exact h
  rw [Nat.mul_div_cancel_left s hq0]
  by_contra hcon
  push_neg at hcon
  have hcon' : M + 1 ≤ 2 * n * s := hcon
  have hqM' : M + 1 ≤ 2 * n * q := hqM
  have e1 : 4 * n ^ 2 * (q * s) = (2 * n * q) * (2 * n * s) := by ring
  have e2 : (M + 1) * (M + 1) ≤ (2 * n * q) * (2 * n * s) := Nat.mul_le_mul hqM' hcon'
  have e3 : 4 * n ^ 2 * (q * s) ≤ 4 * n ^ 2 * M := Nat.mul_le_mul_left _ haM
  have hn2 : n ^ 2 ≤ n ^ 3 := Nat.pow_le_pow_right hn (by norm_num)
  have h4 : 4 * n ^ 2 ≤ M := by linarith
  have e4 : 4 * n ^ 2 * M ≤ M * M := Nat.mul_le_mul_right _ h4
  nlinarith

lemma card_filter_add_not (A : Finset ℕ) (q : ℕ → Prop) [DecidablePred q] :
    (A.filter q).card + (A.filter (fun a => ¬ q a)).card = A.card := by
  exact Finset.card_filter_add_card_filter_not q

/-- **Theorem R.** If `M ≥ 8n³` (with `n = |A| ≥ 1`) then `h(A, I_x) ≤ 2n` for every `x`. -/
theorem theoremR {A : Finset ℕ} (hA : Admissible A) (hn : 1 ≤ A.card)
    (hM : 8 * A.card ^ 3 ≤ maxA A) (x : ℕ) : h A x ≤ 2 * A.card := by
  classical
  set n := A.card with hn_def
  set M := maxA A with hM_def
  let big : ℕ → Prop := fun a => ∃ p, p.Prime ∧ M < 2 * n * p ^ (a.factorization p)
  let pr : ℕ → ℕ := fun a => if hb : big a then Classical.choose hb else 2
  have hpr : ∀ a, big a → (pr a).Prime ∧ M < 2 * n * (pr a) ^ (a.factorization (pr a)) := by
    intro a hb
    have hspec := Classical.choose_spec hb
    have hpra : pr a = Classical.choose hb := dif_pos hb
    rw [hpra]
    exact hspec
  let k : ℕ → ℕ := fun a => a.factorization (pr a)
  have hsplit : ∀ a, ∃ d₁ d₂ : ℕ, a ∈ A → ¬ big a →
      d₁ * d₂ = a ∧ 2 * n * d₁ ≤ M ∧ 2 * n * d₂ ≤ M := by
    intro a
    by_cases hc : a ∈ A ∧ ¬ big a
    · obtain ⟨haA, hnb⟩ := hc
      have ha0 := ne_zero_of_adm hA haA
      have hsm : ∀ p, p.Prime → p ∣ a → 2 * n * p ≤ M := by
        intro p hp hpa
        by_contra hlt
        push_neg at hlt
        apply hnb
        refine ⟨p, hp, ?_⟩
        have hv : 1 ≤ a.factorization p := hp.factorization_pos_of_dvd ha0 hpa
        have h1 := Nat.pow_le_pow_right hp.pos hv
        rw [pow_one] at h1
        calc M < 2 * n * p := hlt
          _ ≤ 2 * n * p ^ (a.factorization p) := Nat.mul_le_mul_left _ h1
      obtain ⟨d₁, d₂, hd⟩ := split_two hn hM ha0 (le_maxA haA) hsm
      exact ⟨d₁, d₂, fun _ _ => hd⟩
    · exact ⟨1, 1, fun ha hb => absurd ⟨ha, hb⟩ hc⟩
  choose D₁ D₂ hD using hsplit
  let d : ℕ × Bool → ℕ := fun u =>
    cond u.2 (D₂ u.1) (if big u.1 then u.1 / (pr u.1) ^ (k u.1) else D₁ u.1)
  set F : Finset (ℕ × Bool) :=
    (A.filter (fun a => ¬ big a)) ×ˢ (Finset.univ : Finset Bool) ∪
      (A.filter big) ×ˢ ({false} : Finset Bool) with hF
  -- cardinality: |L| + |F| ≤ 2n
  have hcardF : (A.filter big).card + F.card ≤ 2 * n := by
    have h1 := Finset.card_union_le ((A.filter (fun a => ¬ big a)) ×ˢ (Finset.univ : Finset Bool))
      ((A.filter big) ×ˢ ({false} : Finset Bool))
    rw [Finset.card_product, Finset.card_product, Finset.card_univ, Fintype.card_bool,
      Finset.card_singleton] at h1
    have h2 := card_filter_add_not A big
    have h3 : F.card ≤ (A.filter (fun a => ¬ big a)).card * 2 + (A.filter big).card * 1 := h1
    omega
  -- every free piece is positive and ≤ T
  have hpiece : ∀ u ∈ F, 0 < d u ∧ 2 * n * d u ≤ M := by
    rintro ⟨a, b⟩ hu
    rw [hF, Finset.mem_union, Finset.mem_product, Finset.mem_product] at hu
    rcases hu with ⟨ha, -⟩ | ⟨ha, hb⟩
    · obtain ⟨haA, hnb⟩ := Finset.mem_filter.mp ha
      have ha0 := ne_zero_of_adm hA haA
      obtain ⟨hprod, h₁, h₂⟩ := hD a haA hnb
      have hp1 : 0 < D₁ a := by
        rcases Nat.eq_zero_or_pos (D₁ a) with h | h
        · rw [h, zero_mul] at hprod; exact absurd hprod.symm ha0
        · exact h
      have hp2 : 0 < D₂ a := by
        rcases Nat.eq_zero_or_pos (D₂ a) with h | h
        · rw [h, mul_zero] at hprod; exact absurd hprod.symm ha0
        · exact h
      cases b
      · have : d (a, false) = D₁ a := by
          show (if big a then _ else D₁ a) = D₁ a
          exact if_neg hnb
        rw [this]
        exact ⟨hp1, h₁⟩
      · have : d (a, true) = D₂ a := rfl
        rw [this]
        exact ⟨hp2, h₂⟩
    · obtain ⟨haA, hb'⟩ := Finset.mem_filter.mp ha
      rw [Finset.mem_singleton] at hb
      subst hb
      have ha0 := ne_zero_of_adm hA haA
      have : d (a, false) = a / (pr a) ^ (k a) := by
        show (if big a then _ else D₁ a) = _
        exact if_pos hb'
      rw [this]
      have hq : (pr a) ^ (k a) ∣ a := pow_factorization_dvd_self a (pr a) ha0
      have hqpos : 0 < (pr a) ^ (k a) := pow_pos (hpr a hb').1.pos _
      refine ⟨Nat.div_pos (Nat.le_of_dvd (Nat.pos_of_ne_zero ha0) hq) hqpos, ?_⟩
      exact big_cofactor hn hM (le_maxA haA) hq (hpr a hb').2
  have hfree : ∀ u ∈ F, (A.filter big).card + F.card ≤ M / d u := by
    intro u hu
    obtain ⟨hpos, hle⟩ := hpiece u hu
    have h2 : 2 * n ≤ M / d u := by
      exact (Nat.le_div_iff_mul_le hpos).mpr hle
    exact le_trans hcardF h2
  -- the product identity P = X · Y
  have hdisjF : Disjoint ((A.filter (fun a => ¬ big a)) ×ˢ (Finset.univ : Finset Bool))
      ((A.filter big) ×ˢ ({false} : Finset Bool)) := by
    rw [Finset.disjoint_left]
    rintro ⟨a, b⟩ h1 h2
    rw [Finset.mem_product] at h1 h2
    exact (Finset.mem_filter.mp h1.1).2 (Finset.mem_filter.mp h2.1).2
  have hY : ∏ u ∈ F, d u =
      (∏ a ∈ A.filter (fun a => ¬ big a), a) * ∏ a ∈ A.filter big, a / (pr a) ^ (k a) := by
    show ∏ u ∈ (A.filter (fun a => ¬ big a)) ×ˢ (Finset.univ : Finset Bool) ∪
      (A.filter big) ×ˢ ({false} : Finset Bool), d u = _
    rw [Finset.prod_union hdisjF, Finset.prod_product, Finset.prod_product]
    congr 1
    · apply Finset.prod_congr rfl
      intro a ha
      have hnb := (Finset.mem_filter.mp ha).2
      rw [Fintype.prod_bool]
      show D₂ a * (if big a then _ else D₁ a) = a
      rw [if_neg hnb, mul_comm]
      exact (hD a (Finset.mem_filter.mp ha).1 hnb).1
    · apply Finset.prod_congr rfl
      intro a ha
      rw [Finset.prod_singleton]
      show (if big a then _ else D₁ a) = _
      exact if_pos (Finset.mem_filter.mp ha).2
  have hX : ∏ a ∈ A.filter big, a =
      (∏ a ∈ A.filter big, (pr a) ^ (k a)) * ∏ a ∈ A.filter big, a / (pr a) ^ (k a) := by
    rw [← Finset.prod_mul_distrib]
    apply Finset.prod_congr rfl
    intro a ha
    exact (Nat.mul_div_cancel' (pow_factorization_dvd_self a (pr a)
      (ne_zero_of_adm hA (Finset.mem_filter.mp ha).1))).symm
  have hPeq : prodA A = (∏ a ∈ A.filter big, (pr a) ^ (k a)) * ∏ u ∈ F, d u := by
    rw [hY, prodA, ← Finset.prod_filter_mul_prod_filter_not A big, hX]
    ring
  have hmain := unit_cover hA x (A.filter big)
    (fun a ha => (Finset.mem_filter.mp ha).1) pr
    (fun a ha => (hpr a (Finset.mem_filter.mp ha).2).1) k
    (fun a ha => pow_factorization_dvd_self a (pr a)
      (ne_zero_of_adm hA (Finset.mem_filter.mp ha).1))
    F d hfree (dvd_of_eq hPeq)
  exact hmain.trans hcardF

/-- Theorem R in `GBound` form: for `n ≥ 1`, sets with `M ≥ 8n³` never violate `h ≤ 2n`. -/
theorem theoremR_bound {A : Finset ℕ} (hA : Admissible A) (hn : 1 ≤ A.card)
    (hM : 8 * A.card ^ 3 ≤ maxA A) : ∀ x, h A x ≤ 2 * A.card :=
  fun x => theoremR hA hn hM x

/-- **g(n) is finite** (Entry 0 §1(a)): for `n ≥ 1`, `h ≤ 8n³` always (Theorem R above `8n³`,
`h ≤ M` below). -/
theorem GBound_finite {n : ℕ} (hn : 1 ≤ n) : GBound n (8 * n ^ 3) := by
  intro A hA hcard x
  have hn3 : n ≤ n ^ 3 := by
    calc n = n ^ 1 := (pow_one n).symm
      _ ≤ n ^ 3 := Nat.pow_le_pow_right hn (by norm_num)
  rcases Nat.lt_or_ge (maxA A) (8 * n ^ 3) with hM' | hM
  · exact (h_le_maxA hA x).trans hM'.le
  · have := theoremR hA (by rw [hcard]; exact hn) (by rw [hcard]; exact hM) x
    rw [hcard] at this
    linarith

theorem g_le {n : ℕ} (hn : 1 ≤ n) : g n ≤ 8 * n ^ 3 :=
  Nat.sInf_le (show GBound n (8 * n ^ 3) from GBound_finite hn)

end Erdos708

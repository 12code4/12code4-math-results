import Mathlib

/-!
# Erdős Problem #708: definitions and the core lemmas of Entry 0

`A` is a finset of naturals `≥ 2`, `M = max A`, `P = ∏ A`.
The window is `I_x = {x+1, …, x+M} = Ioc x (x+M)`.
`h A x = min {|B| : B ⊆ I_x, P ∣ ∏ B}` and `g n = sup_{|A| = n, x} h A x`.
Valuations are written with `Nat.factorization`, i.e. `n.factorization p = v_p(n)`.
-/

open Finset

namespace Erdos708

/-! ## Definitions -/

/-- The window `I_x = {x+1, …, x+M}`. -/
def window (x M : ℕ) : Finset ℕ := Ioc x (x + M)

/-- `M = max A` (and `0` for the empty set). -/
def maxA (A : Finset ℕ) : ℕ := A.sup id

/-- `P = ∏_{a ∈ A} a`. -/
def prodA (A : Finset ℕ) : ℕ := ∏ a ∈ A, a

/-- Admissible sets: all elements are `≥ 2` (distinctness is built into `Finset`). -/
def Admissible (A : Finset ℕ) : Prop := ∀ a ∈ A, 2 ≤ a

/-- `B` is a cover of `P = ∏ A` inside the window `I_x`. -/
def Covers (A : Finset ℕ) (x : ℕ) (B : Finset ℕ) : Prop :=
  B ⊆ window x (maxA A) ∧ prodA A ∣ ∏ b ∈ B, b

/-- `h(A, I_x)`: the least size of a cover. -/
noncomputable def h (A : Finset ℕ) (x : ℕ) : ℕ :=
  sInf {k | ∃ B, Covers A x B ∧ B.card = k}

/-- `GBound n k`: every admissible `n`-set has `h ≤ k` on every window. -/
def GBound (n k : ℕ) : Prop :=
  ∀ A : Finset ℕ, Admissible A → A.card = n → ∀ x : ℕ, h A x ≤ k

/-- `g n`: the least `k` with `GBound n k` (this is `sup h`, see `g_eq_of`). -/
noncomputable def g (n : ℕ) : ℕ := sInf {k | GBound n k}

/-- The claim `g(7) = 9`, split into its two halves. NOT proved here. -/
def G7Claim : Prop := GBound 7 9 ∧ ¬ GBound 7 8

/-! ## Elementary facts -/

lemma mem_window {x M t : ℕ} : t ∈ window x M ↔ x < t ∧ t ≤ x + M := Finset.mem_Ioc

lemma ne_zero_of_mem_window {x M t : ℕ} (ht : t ∈ window x M) : t ≠ 0 := by
  have := (mem_window.mp ht).1
  omega

lemma card_window (x M : ℕ) : (window x M).card = M := by
  simp [window]

lemma le_maxA {A : Finset ℕ} {a : ℕ} (ha : a ∈ A) : a ≤ maxA A :=
  Finset.le_sup (f := id) ha

lemma ne_zero_of_adm {A : Finset ℕ} (hA : Admissible A) {a : ℕ} (ha : a ∈ A) : a ≠ 0 := by
  have := hA a ha
  omega

lemma prodA_ne_zero {A : Finset ℕ} (hA : Admissible A) : prodA A ≠ 0 :=
  Finset.prod_ne_zero_iff.mpr (fun _ ha => ne_zero_of_adm hA ha)

/-- `(∏_{t ∈ (x, x+M]} t) · x! = (x+M)!`. -/
lemma prod_Ioc_mul_factorial (x M : ℕ) :
    (∏ t ∈ Ioc x (x + M), t) * x.factorial = (x + M).factorial := by
  induction M with
  | zero => simp
  | succ M ih =>
    rw [show x + (M + 1) = x + M + 1 by omega]
    have hs : Ioc x (x + M + 1) = insert (x + M + 1) (Ioc x (x + M)) := by
      ext t
      simp only [Finset.mem_Ioc, Finset.mem_insert]
      omega
    have hn : x + M + 1 ∉ Ioc x (x + M) := by
      simp only [Finset.mem_Ioc]
      omega
    rw [hs, Finset.prod_insert hn, Nat.factorial_succ, ← ih]
    ring

/-- `M! ∣ (x+1)(x+2)⋯(x+M)`. -/
lemma factorial_dvd_prod_window (x M : ℕ) : M.factorial ∣ ∏ t ∈ window x M, t := by
  have h1 := prod_Ioc_mul_factorial x M
  have h2 : x.factorial * M.factorial ∣ (x + M).factorial :=
    Nat.factorial_mul_factorial_dvd_factorial_add x M
  rw [← h1, mul_comm _ x.factorial] at h2
  exact (mul_dvd_mul_iff_left (Nat.factorial_ne_zero x)).mp h2

/-- A product of distinct integers of `[1, M]` divides `M!`. -/
lemma prod_dvd_factorial {A : Finset ℕ} {M : ℕ} (hA : ∀ a ∈ A, 1 ≤ a ∧ a ≤ M) :
    (∏ a ∈ A, a) ∣ M.factorial := by
  have h0 : (∏ t ∈ Ioc 0 M, t) = M.factorial := by
    simpa using prod_Ioc_mul_factorial 0 M
  rw [← h0]
  apply Finset.prod_dvd_prod_of_subset
  intro a ha
  have := hA a ha
  simp only [Finset.mem_Ioc]
  omega

/-- **Target 1a.** `P ∣ M!`. -/
theorem prodA_dvd_factorial {A : Finset ℕ} (hA : Admissible A) :
    prodA A ∣ (maxA A).factorial :=
  prod_dvd_factorial (fun a ha => ⟨by have := hA a ha; omega, le_maxA ha⟩)

/-- **Target 1b.** The whole window is a cover: `P ∣ M! ∣ ∏ I_x`. -/
theorem window_covers {A : Finset ℕ} (hA : Admissible A) (x : ℕ) :
    Covers A x (window x (maxA A)) :=
  ⟨subset_rfl, dvd_trans (prodA_dvd_factorial hA) (factorial_dvd_prod_window x _)⟩

lemma covers_nonempty {A : Finset ℕ} (hA : Admissible A) (x : ℕ) :
    ({k | ∃ B, Covers A x B ∧ B.card = k} : Set ℕ).Nonempty :=
  ⟨(window x (maxA A)).card, show ∃ B, Covers A x B ∧ B.card = _ from
    ⟨_, window_covers hA x, rfl⟩⟩

/-- **Target 1c.** `h` is attained: some cover has exactly `h A x` elements. -/
theorem h_spec {A : Finset ℕ} (hA : Admissible A) (x : ℕ) :
    ∃ B, Covers A x B ∧ B.card = h A x := by
  have := Nat.sInf_mem (covers_nonempty hA x)
  obtain ⟨B, hB, hc⟩ := this
  exact ⟨B, hB, hc⟩

/-- Any cover bounds `h`. -/
theorem h_le_of_covers {A : Finset ℕ} {x : ℕ} {B : Finset ℕ} (hB : Covers A x B) :
    h A x ≤ B.card :=
  Nat.sInf_le (show ∃ B', Covers A x B' ∧ B'.card = B.card from ⟨B, hB, rfl⟩)

/-- **Target 1d.** `h ≤ M`. -/
theorem h_le_maxA {A : Finset ℕ} (hA : Admissible A) (x : ℕ) : h A x ≤ maxA A := by
  have := h_le_of_covers (window_covers hA x)
  rwa [card_window] at this

/-! ## `g` -/

lemma GBound_mono {n k k' : ℕ} (hk : k ≤ k') (H : GBound n k) : GBound n k' :=
  fun A hA hn x => (H A hA hn x).trans hk

/-- `g n = k` as soon as `k` is a bound and `k - 1` is not. -/
theorem g_eq_of {n k : ℕ} (hk : 1 ≤ k) (H : GBound n k) (H' : ¬ GBound n (k - 1)) :
    g n = k := by
  apply le_antisymm
  · exact Nat.sInf_le (show GBound n k from H)
  · apply le_csInf ⟨k, show GBound n k from H⟩
    intro j hj
    by_contra hlt
    exact H' (GBound_mono (by omega) (show GBound n j from hj))

/-- `G7Claim → g 7 = 9`. -/
theorem g7_of_claim (H : G7Claim) : g 7 = 9 := g_eq_of (by norm_num) H.1 H.2

/-! ## Target 2: the density condition (D) -/

/-- Left half of (D): `#{a ∈ A : d ∣ a} ≤ ⌊M/d⌋`. -/
theorem density_left {A : Finset ℕ} (hA : Admissible A) (d : ℕ) :
    (A.filter (fun a => d ∣ a)).card ≤ maxA A / d := by
  have key : (A.filter (fun a => d ∣ a)).card ≤ (Icc 1 (maxA A / d)).card := by
    apply Finset.card_le_card_of_injOn (fun a => a / d)
    · intro a ha
      have ha' : a ∈ A.filter (fun a => d ∣ a) := by simpa using ha
      rw [Finset.mem_filter] at ha'
      obtain ⟨haA, hda⟩ := ha'
      have h2 := hA a haA
      have hle := le_maxA haA
      have hd : 0 < d := by
        rcases Nat.eq_zero_or_pos d with h0 | h0
        · subst h0
          rw [zero_dvd_iff] at hda
          omega
        · exact h0
      have hda' : d ≤ a := Nat.le_of_dvd (by omega) hda
      have : a / d ∈ Icc 1 (maxA A / d) := by
        rw [Finset.mem_Icc]
        exact ⟨Nat.div_pos hda' hd, Nat.div_le_div_right hle⟩
      simpa using this
    · intro a ha b hb hab
      have ha' : a ∈ A.filter (fun a => d ∣ a) := by simpa using ha
      have hb' : b ∈ A.filter (fun a => d ∣ a) := by simpa using hb
      rw [Finset.mem_filter] at ha' hb'
      have hab' : a / d = b / d := by simpa using hab
      rw [← Nat.div_mul_cancel ha'.2, ← Nat.div_mul_cancel hb'.2, hab']
  simpa using key

/-- Right half of (D): any `M` consecutive integers contain `≥ ⌊M/d⌋` multiples of `d`. -/
theorem density_right (x M d : ℕ) :
    M / d ≤ ((window x M).filter (fun t => d ∣ t)).card := by
  rcases Nat.eq_zero_or_pos d with h0 | hd
  · subst h0
    simp
  have key : (range (M / d)).card ≤ ((window x M).filter (fun t => d ∣ t)).card := by
    apply Finset.card_le_card_of_injOn (fun j => d * (x / d + 1 + j))
    · intro j hj
      have hj' : j < M / d := by simpa using hj
      have h1 : x < d * (x / d + 1) := Nat.lt_mul_div_succ x hd
      have h2 : d * (x / d) ≤ x := Nat.mul_div_le x d
      have h3 : d * (M / d) ≤ M := Nat.mul_div_le M d
      have h4 : d * (j + 1) ≤ d * (M / d) := Nat.mul_le_mul_left d (by omega)
      have h5 : d * (x / d + 1) ≤ d * (x / d + 1 + j) := Nat.mul_le_mul_left d (by omega)
      have h6 : d * (x / d + 1 + j) = d * (x / d) + d * (j + 1) := by ring
      have : d * (x / d + 1 + j) ∈ (window x M).filter (fun t => d ∣ t) := by
        rw [Finset.mem_filter, mem_window]
        refine ⟨⟨by omega, by omega⟩, dvd_mul_right _ _⟩
      simpa using this
    · intro i _ j _ hij
      have hij' : d * (x / d + 1 + i) = d * (x / d + 1 + j) := by simpa using hij
      have := Nat.eq_of_mul_eq_mul_left hd hij'
      omega
  simpa using key

/-- **Target 2.** The density condition (D). -/
theorem density {A : Finset ℕ} (hA : Admissible A) (x d : ℕ) :
    (A.filter (fun a => d ∣ a)).card ≤ maxA A / d ∧
      maxA A / d ≤ ((window x (maxA A)).filter (fun t => d ∣ t)).card :=
  ⟨density_left hA d, density_right x (maxA A) d⟩

/-! ## Valuations and Target 3: inequality (K) -/

lemma factorization_prod_apply (S : Finset ℕ) (h0 : ∀ t ∈ S, t ≠ 0) (p : ℕ) :
    (∏ t ∈ S, t).factorization p = ∑ t ∈ S, t.factorization p := by
  rw [Nat.factorization_prod h0, Finsupp.finsetSum_apply]

lemma factorization_non_prime (n : ℕ) {p : ℕ} (hp : ¬ p.Prime) : n.factorization p = 0 := by
  exact Nat.factorization_eq_zero_of_not_prime n hp

/-- Divisibility of a product is a per-prime valuation inequality. -/
theorem dvd_prod_iff {P : ℕ} {B : Finset ℕ} (hP : P ≠ 0) (hB : ∀ t ∈ B, t ≠ 0) :
    P ∣ ∏ t ∈ B, t ↔ ∀ p : ℕ, p.Prime → P.factorization p ≤ ∑ t ∈ B, t.factorization p := by
  have hPB : (∏ t ∈ B, t) ≠ 0 := Finset.prod_ne_zero_iff.mpr hB
  rw [← Nat.factorization_prime_le_iff_dvd hP hPB]
  constructor
  · intro H p hp
    rw [← factorization_prod_apply B hB p]
    exact H p hp
  · intro H p hp
    rw [factorization_prod_apply B hB p]
    exact H p hp

/-- **Target 3.** Inequality (K): `v_p(P) ≤ Σ_{t ∈ I} v_p(t)` for every `p`. -/
theorem inequality_K {A : Finset ℕ} (hA : Admissible A) (x p : ℕ) :
    (prodA A).factorization p ≤ ∑ t ∈ window x (maxA A), t.factorization p := by
  by_cases hp : p.Prime
  · exact (dvd_prod_iff (prodA_ne_zero hA) (fun t ht => ne_zero_of_mem_window ht)).mp
      (window_covers hA x).2 p hp
  · rw [factorization_non_prime _ hp]
    exact Nat.zero_le _

/-- (K) for `v_p(P)` written as `Σ_{a ∈ A} v_p(a)`. -/
theorem inequality_K' {A : Finset ℕ} (hA : Admissible A) (x p : ℕ) :
    ∑ a ∈ A, a.factorization p ≤ ∑ t ∈ window x (maxA A), t.factorization p := by
  rw [← factorization_prod_apply A (fun a ha => ne_zero_of_adm hA ha)]
  exact inequality_K hA x p

/-! ## Target 4: Lemma 1 (splitting) and monotonicity -/

/-- **Lemma 1 (splitting).** -/
theorem lemma1_splitting {X Y : ℕ} {B₁ B₂ : Finset ℕ} (hd : Disjoint B₁ B₂)
    (hX : X ∣ ∏ t ∈ B₁, t) (hY : Y ∣ ∏ t ∈ B₂, t) : X * Y ∣ ∏ t ∈ B₁ ∪ B₂, t := by
  rw [Finset.prod_union hd]
  exact mul_dvd_mul hX hY

/-- Lemma 1 in cover form. -/
theorem lemma1_covers {A : Finset ℕ} {x X Y : ℕ} {B₁ B₂ : Finset ℕ} (hP : prodA A = X * Y)
    (h₁ : B₁ ⊆ window x (maxA A)) (h₂ : B₂ ⊆ window x (maxA A)) (hd : Disjoint B₁ B₂)
    (hX : X ∣ ∏ t ∈ B₁, t) (hY : Y ∣ ∏ t ∈ B₂, t) : Covers A x (B₁ ∪ B₂) :=
  ⟨Finset.union_subset h₁ h₂, hP ▸ lemma1_splitting hd hX hY⟩

/-- **Monotonicity.** Enlarging a cover inside the window keeps it a cover. -/
theorem covers_mono {A : Finset ℕ} {x : ℕ} {B B' : Finset ℕ} (hB : Covers A x B)
    (hsub : B ⊆ B') (hB' : B' ⊆ window x (maxA A)) : Covers A x B' := by
  refine ⟨hB', dvd_trans hB.2 ?_⟩
  apply Finset.prod_dvd_prod_of_subset
  exact hsub

/-! ## Target 5: Lemma 2 (per-prime Hall) -/

/-- **Lemma 2 (per-prime Hall).** For `S ⊆ A` and exponents `k a` with `p^{k a} ∣ a`, there are
distinct `t_a ∈ I` with `p^{k a} ∣ t_a`. (Neither primality of `p` nor `k a ≥ 1` is needed.) -/
theorem lemma2_hall {A : Finset ℕ} (hA : Admissible A) (x p : ℕ) {S : Finset ℕ} (hS : S ⊆ A)
    (k : ℕ → ℕ) (hk : ∀ a ∈ S, p ^ k a ∣ a) :
    ∃ t : ℕ → ℕ, Set.InjOn t S ∧ ∀ a ∈ S, t a ∈ window x (maxA A) ∧ p ^ k a ∣ t a := by
  let N : S → Finset ℕ := fun a => (window x (maxA A)).filter (fun t => p ^ k a ∣ t)
  have hall : ∀ s : Finset S, s.card ≤ (s.biUnion N).card := by
    intro s
    rcases s.eq_empty_or_nonempty with hs | hs
    · rw [hs]
      simp
    obtain ⟨a₀, ha₀, hmin⟩ := s.exists_min_image (fun a => k a) hs
    calc s.card ≤ (A.filter (fun a => p ^ k a₀ ∣ a)).card := by
          apply Finset.card_le_card_of_injOn (fun a : S => (a : ℕ))
          · intro a ha
            have ha' : a ∈ s := by simpa using ha
            have : (a : ℕ) ∈ A.filter (fun a => p ^ k a₀ ∣ a) := by
              rw [Finset.mem_filter]
              exact ⟨hS a.2, dvd_trans (pow_dvd_pow p (hmin a ha')) (hk a a.2)⟩
            simpa using this
          · intro a _ b _ hab
            exact Subtype.ext hab
      _ ≤ maxA A / p ^ k a₀ := density_left hA _
      _ ≤ (N a₀).card := density_right x (maxA A) _
      _ ≤ (s.biUnion N).card := Finset.card_le_card (Finset.subset_biUnion_of_mem N ha₀)
  obtain ⟨f, hf_inj, hf⟩ := (Finset.all_card_le_biUnion_card_iff_exists_injective N).mp hall
  refine ⟨fun a => if ha : a ∈ S then f ⟨a, ha⟩ else 0, ?_, ?_⟩
  · intro a ha b hb hab
    have ha' : a ∈ S := by simpa using ha
    have hb' : b ∈ S := by simpa using hb
    simp only [dif_pos ha', dif_pos hb'] at hab
    have := hf_inj hab
    exact congrArg Subtype.val this
  · intro a ha
    simp only [dif_pos ha]
    have := hf ⟨a, ha⟩
    simp only [N, Finset.mem_filter] at this
    exact this

/-! ## Target 6: Corollary 2a, `h ≤ Σ ω(a)` -/

lemma pow_factorization_dvd_self (a p : ℕ) (ha : a ≠ 0) : p ^ a.factorization p ∣ a := by
  by_cases hp : p.Prime
  · exact (hp.pow_dvd_iff_le_factorization ha).mpr le_rfl
  · rw [factorization_non_prime _ hp, pow_zero]
    exact one_dvd a

/-- **Corollary 2a.** `h(A, I) ≤ Σ_{a ∈ A} ω(a)` with `ω(a) = #primeFactors a`. -/
theorem cor2a {A : Finset ℕ} (hA : Admissible A) (x : ℕ) :
    h A x ≤ ∑ a ∈ A, a.primeFactors.card := by
  have hall : ∀ p : ℕ, ∃ t : ℕ → ℕ, Set.InjOn t A ∧
      ∀ a ∈ A, t a ∈ window x (maxA A) ∧ p ^ a.factorization p ∣ t a :=
    fun p => lemma2_hall hA x p subset_rfl (fun a => a.factorization p)
      (fun a ha => pow_factorization_dvd_self a p (ne_zero_of_adm hA ha))
  choose t ht using hall
  set B : Finset ℕ := A.biUnion (fun a => a.primeFactors.image (fun p => t p a)) with hBdef
  have hBsub : B ⊆ window x (maxA A) := by
    intro b hb
    rw [hBdef, Finset.mem_biUnion] at hb
    obtain ⟨a, ha, hb⟩ := hb
    rw [Finset.mem_image] at hb
    obtain ⟨p, _, rfl⟩ := hb
    exact ((ht p).2 a ha).1
  have hcov : Covers A x B := by
    refine ⟨hBsub, ?_⟩
    rw [dvd_prod_iff (prodA_ne_zero hA) (fun b hb => ne_zero_of_mem_window (hBsub hb))]
    intro p hp
    rw [prodA, factorization_prod_apply A (fun a ha => ne_zero_of_adm hA ha)]
    set F := A.filter (fun a => p ∈ a.primeFactors) with hF
    have hFA : ∀ a ∈ F, a ∈ A := fun a ha => (Finset.mem_filter.mp ha).1
    calc ∑ a ∈ A, a.factorization p
        = ∑ a ∈ F, a.factorization p := by
          rw [hF]
          refine (Finset.sum_filter_of_ne ?_).symm
          intro a ha hne
          exact Nat.mem_primeFactors.mpr
            ⟨hp, Nat.dvd_of_factorization_pos hne, ne_zero_of_adm hA ha⟩
      _ ≤ ∑ a ∈ F, (t p a).factorization p := by
          apply Finset.sum_le_sum
          intro a ha
          have haA := hFA a ha
          exact (hp.pow_dvd_iff_le_factorization
            (ne_zero_of_mem_window ((ht p).2 a haA).1)).mp ((ht p).2 a haA).2
      _ = ∑ b ∈ F.image (t p), b.factorization p := by
          rw [Finset.sum_image]
          intro a ha b hb hab
          exact (ht p).1 (hFA a (by simpa using ha)) (hFA b (by simpa using hb)) hab
      _ ≤ ∑ b ∈ B, b.factorization p := by
          apply Finset.sum_le_sum_of_subset
          intro b hb
          rw [Finset.mem_image] at hb
          obtain ⟨a, ha, rfl⟩ := hb
          rw [hBdef, Finset.mem_biUnion]
          refine ⟨a, hFA a ha, ?_⟩
          rw [Finset.mem_image]
          exact ⟨p, (Finset.mem_filter.mp ha).2, rfl⟩
  have hcard : B.card ≤ ∑ a ∈ A, a.primeFactors.card := by
    rw [hBdef]
    exact Finset.card_biUnion_le.trans
      (Finset.sum_le_sum (fun a _ => Finset.card_image_le))
  exact (h_le_of_covers hcov).trans hcard

/-! ## Target 7: periodicity -/

lemma prod_add_mod' (B : Finset ℕ) (f : ℕ → ℕ) (c P : ℕ) (hc : P ∣ c) :
    (∏ t ∈ B, (f t + c)) % P = (∏ t ∈ B, f t) % P := by
  have h1 : (∏ t ∈ B, (f t + c)) % P = (∏ t ∈ B, (f t + c) % P) % P :=
    Finset.prod_nat_mod B P (fun t => f t + c)
  have h2 : (∏ t ∈ B, f t) % P = (∏ t ∈ B, f t % P) % P :=
    Finset.prod_nat_mod B P f
  have h3 : ∀ t ∈ B, (f t + c) % P = f t % P := by
    intro t _
    obtain ⟨m, rfl⟩ := hc
    exact Nat.add_mul_mod_self_left (f t) P m
  rw [Finset.prod_congr rfl h3] at h1
  exact h1.trans h2.symm

lemma dvd_prod_add_iff' (B : Finset ℕ) (f : ℕ → ℕ) {c P : ℕ} (hc : P ∣ c) :
    P ∣ ∏ t ∈ B, (f t + c) ↔ P ∣ ∏ t ∈ B, f t := by
  constructor
  · intro H
    apply Nat.dvd_of_mod_eq_zero
    rw [← prod_add_mod' B f c P hc]
    exact Nat.mod_eq_zero_of_dvd H
  · intro H
    apply Nat.dvd_of_mod_eq_zero
    rw [prod_add_mod' B f c P hc]
    exact Nat.mod_eq_zero_of_dvd H

lemma dvd_prod_add_iff (B : Finset ℕ) {c P : ℕ} (hc : P ∣ c) :
    P ∣ ∏ t ∈ B, (t + c) ↔ P ∣ ∏ t ∈ B, t :=
  dvd_prod_add_iff' B (fun t => t) hc

lemma h_shift_le {A : Finset ℕ} (hA : Admissible A) (x c : ℕ) (hc : prodA A ∣ c) :
    h A (x + c) ≤ h A x := by
  obtain ⟨B, hB, hcard⟩ := h_spec hA x
  rw [← hcard]
  have hinj : Function.Injective (fun t : ℕ => t + c) := add_left_injective c
  rw [← Finset.card_image_of_injective B hinj]
  apply h_le_of_covers
  refine ⟨?_, ?_⟩
  · intro s hs
    rw [Finset.mem_image] at hs
    obtain ⟨t, ht, rfl⟩ := hs
    have := mem_window.mp (hB.1 ht)
    rw [mem_window]
    omega
  · rw [Finset.prod_image (by intro a _ b _ hab; exact hinj hab)]
    exact (dvd_prod_add_iff B hc).mpr hB.2

lemma h_le_shift {A : Finset ℕ} (hA : Admissible A) (x c : ℕ) (hc : prodA A ∣ c) :
    h A x ≤ h A (x + c) := by
  obtain ⟨B, hB, hcard⟩ := h_spec hA (x + c)
  rw [← hcard]
  have hge : ∀ t ∈ B, c ≤ t := by
    intro t ht
    have := mem_window.mp (hB.1 ht)
    omega
  have hinj : Set.InjOn (fun t : ℕ => t - c) B := by
    intro a ha b hb hab
    have ha' := hge a ha
    have hb' := hge b hb
    have hab' : a - c = b - c := hab
    omega
  rw [← Finset.card_image_of_injOn hinj]
  apply h_le_of_covers
  refine ⟨?_, ?_⟩
  · intro s hs
    rw [Finset.mem_image] at hs
    obtain ⟨t, ht, rfl⟩ := hs
    have := mem_window.mp (hB.1 ht)
    rw [mem_window]
    omega
  · rw [Finset.prod_image (by intro a ha b hb hab; exact hinj ha hb hab)]
    have h1 : (∏ t ∈ B, t) = ∏ t ∈ B, ((t - c) + c) := by
      apply Finset.prod_congr rfl
      intro t ht
      have := hge t ht
      omega
    have h2 := hB.2
    rw [h1] at h2
    exact (dvd_prod_add_iff' B (fun t => t - c) hc).mp h2

/-- **Target 7.** Periodicity: `h(A, I_x)` depends only on `x mod P`. -/
theorem h_periodic {A : Finset ℕ} (hA : Admissible A) {x y : ℕ}
    (hxy : x ≡ y [MOD prodA A]) : h A x = h A y := by
  rcases le_total x y with hle | hle
  · have hd : prodA A ∣ y - x := (Nat.modEq_iff_dvd' hle).mp hxy
    have hy : y = x + (y - x) := by omega
    rw [hy]
    exact le_antisymm (h_le_shift hA x _ hd) (h_shift_le hA x _ hd)
  · have hd : prodA A ∣ x - y := (Nat.modEq_iff_dvd' hle).mp hxy.symm
    have hx : x = y + (x - y) := by omega
    rw [hx]
    exact le_antisymm (h_shift_le hA y _ hd) (h_le_shift hA y _ hd)

/-- Residues modulo the prime powers `p^{v_p(P)}` determine `x mod P` (CRT direction used in
Entry 0 §1(f)): hence `h(A, I_x)` depends only on `(x mod p^{v_p(P)})_p`. -/
theorem h_periodic_primePow {A : Finset ℕ} (hA : Admissible A) {x y : ℕ}
    (hxy : ∀ p : ℕ, p.Prime → x ≡ y [MOD p ^ (prodA A).factorization p]) :
    h A x = h A y := by
  apply h_periodic hA
  rcases le_total x y with hle | hle
  · rw [Nat.modEq_iff_dvd' hle]
    rcases Nat.eq_zero_or_pos (y - x) with h0 | h0
    · rw [h0]; exact dvd_zero _
    rw [← Nat.factorization_prime_le_iff_dvd (prodA_ne_zero hA) (by omega)]
    intro p hp
    exact (hp.pow_dvd_iff_le_factorization (by omega)).mp ((Nat.modEq_iff_dvd' hle).mp (hxy p hp))
  · apply Nat.ModEq.symm
    rw [Nat.modEq_iff_dvd' hle]
    rcases Nat.eq_zero_or_pos (x - y) with h0 | h0
    · rw [h0]; exact dvd_zero _
    rw [← Nat.factorization_prime_le_iff_dvd (prodA_ne_zero hA) (by omega)]
    intro p hp
    exact (hp.pow_dvd_iff_le_factorization (by omega)).mp
      ((Nat.modEq_iff_dvd' hle).mp (hxy p hp).symm)

end Erdos708

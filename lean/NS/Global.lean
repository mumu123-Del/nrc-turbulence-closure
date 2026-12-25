import NS.Moments

/-!
# Global solutions of 3D Navier–Stokes on `T³` for `‖u₀‖_{X⁻¹} < (125/47) ν`
-/

namespace NS

open Complex Finset Set Filter MeasureTheory
open scoped Topology

def cube (n : ℕ) : Finset K := Fintype.piFinset fun _ => Finset.Icc (-(n:ℤ)) n
def box (n : ℕ) : Finset K := (cube n).erase 0

lemma mem_cube {n : ℕ} {q : K} : q ∈ cube n ↔ ∀ i, -(n:ℤ) ≤ q i ∧ q i ≤ n := by
  simp [cube, Fintype.mem_piFinset]

lemma cube_mono : Monotone cube := fun a b h q hq => by
  rw [mem_cube] at *; intro i; have := hq i; omega

lemma mem_cube_eventually (q : K) : ∀ᶠ n in atTop, q ∈ cube n := by
  refine eventually_atTop.2 ⟨∑ i, (q i).natAbs, fun n hn => mem_cube.2 fun i => ?_⟩
  have : (q i).natAbs ≤ n := (single_le_sum (f := fun i => (q i).natAbs) (fun _ _ => Nat.zero_le _)
    (mem_univ i)).trans hn
  omega

lemma tendsto_cube : Tendsto cube atTop atTop :=
  tendsto_atTop_finset_of_monotone cube_mono fun q => (mem_cube_eventually q).exists

lemma neg_box (n : ℕ) : ∀ p ∈ box n, -p ∈ box n := by
  intro p hp
  simp only [box, mem_erase, mem_cube] at *
  refine ⟨neg_ne_zero.2 hp.1, fun i => ?_⟩
  have := hp.2 i
  simp only [Pi.neg_apply]; omega

lemma wv_zero : wv 0 = 0 := by ext i; simp [wv]
lemma klen_zero : klen 0 = 0 := by simp [klen, wv_zero, len, rdot]
lemma dot_zero_left (a : V) : dot 0 a = 0 := by simp [dot]

lemma klen_ge {M : ℕ} {q : K} (h : q ∉ cube M) : (M:ℝ) ≤ klen q := by
  rw [mem_cube] at h
  push Not at h
  obtain ⟨i, hi⟩ := h
  have h1 : (M:ℤ) ≤ |q i| := by
    rcases abs_cases (q i) with ⟨e, _⟩ | ⟨e, _⟩ <;> omega
  have h2 : (M:ℝ) ≤ |(q i : ℝ)| := by exact_mod_cast h1
  refine h2.trans ?_
  unfold klen len
  rw [← Real.sqrt_sq_eq_abs]
  refine Real.sqrt_le_sqrt ?_
  unfold rdot wv
  fin_cases i <;> simp <;>
    nlinarith [mul_self_nonneg (q 0 : ℝ), mul_self_nonneg (q 1 : ℝ), mul_self_nonneg (q 2 : ℝ)]

/-! ### the infinite convolution -/

noncomputable def term (a : K → V) (p q : K) : V := dot (wv p) (a q) • Pr (wv p) (a (p - q))
/-- `P (u·∇u)^(p)` (without the factor `i`) for a solenoidal field -/
noncomputable def Ninf (a : K → V) (p : K) : V := ∑' q, term a p q

lemma norm_Pr_le (k : R3) (a : V) : ‖Pr k a‖ ≤ ‖a‖ := by
  by_cases hk : rdot k k = 0
  · simp [Pr, hk]
  have h := norm_Pr_sq hk a
  have : 0 ≤ normSq (dot k a) / rdot k k := div_nonneg (normSq_nonneg _) (rdot_self_nonneg _)
  exact (pow_le_pow_iff_left₀ (norm_nonneg _) (norm_nonneg _) two_ne_zero).1 (by linarith)

lemma norm_dot_le (k : R3) (a : V) : ‖dot k a‖ ≤ len k * ‖a‖ := by
  rw [← inner_ofR]
  refine (norm_inner_le_norm _ _).trans (le_of_eq ?_)
  congr 1
  rw [len, ← norm_ofR_sq, Real.sqrt_sq (norm_nonneg _)]

lemma norm_term_le (a : K → V) (p q : K) : ‖term a p q‖ ≤ klen p * (‖a q‖ * ‖a (p - q)‖) := by
  unfold term
  rw [norm_smul, ← mul_assoc]
  exact mul_le_mul (norm_dot_le _ _) (norm_Pr_le _ _) (norm_nonneg _)
    (mul_nonneg (klen_nonneg _) (norm_nonneg _))

/-- finite energy `≤ E` -/
def EBound (a : K → V) (E : ℝ) : Prop := ∀ Q : Finset K, ∑ q ∈ Q, ‖a q‖ ^ 2 ≤ E

lemma shift_le {a : K → V} {E : ℝ} (h : EBound a E) (p : K) (Q : Finset K) :
    ∑ q ∈ Q, ‖a (p - q)‖ ^ 2 ≤ E := by
  have := h (Q.image fun q => p - q)
  rwa [sum_image fun x _ y _ e => sub_right_injective e] at this

lemma sum_norm_term_le {a : K → V} {E : ℝ} (h : EBound a E) (p : K) (Q : Finset K) :
    ∑ q ∈ Q, ‖term a p q‖ ≤ klen p * E := by
  refine (sum_le_sum fun q _ => norm_term_le a p q).trans ?_
  rw [← mul_sum]
  refine mul_le_mul_of_nonneg_left ?_ (klen_nonneg _)
  have : ∑ q ∈ Q, ‖a q‖ * ‖a (p - q)‖ ≤ ∑ q ∈ Q, (‖a q‖ ^ 2 + ‖a (p - q)‖ ^ 2) / 2 :=
    sum_le_sum fun q _ => by nlinarith [sq_nonneg (‖a q‖ - ‖a (p - q)‖)]
  rw [← sum_div, sum_add_distrib] at this
  linarith [h Q, shift_le h p Q]

lemma summable_term {a : K → V} {E : ℝ} (h : EBound a E) (p : K) : Summable (term a p) :=
  Summable.of_norm (summable_of_sum_le (fun _ => norm_nonneg _) (sum_norm_term_le h p))

lemma tendsto_cube_Ninf {a : K → V} {E : ℝ} (h : EBound a E) (p : K) :
    Tendsto (fun M => ∑ q ∈ cube M, term a p q) atTop (𝓝 (Ninf a p)) :=
  (summable_term h p).hasSum.comp tendsto_cube

/-- **High-frequency tail** of the convolution, controlled by the dissipation. -/
lemma tail_le {a : K → V} {E : ℝ} (h : EBound a E) (h0 : a 0 = 0) (p : K) (M : ℕ) (hM : 0 < M)
    (Q : Finset K) (hQ : cube M ⊆ Q) :
    ‖∑ q ∈ Q, term a p q - ∑ q ∈ cube M, term a p q‖
      ≤ klen p * ((∑ q ∈ Q, klen q ^ 2 * ‖a q‖ ^ 2) + E) / (2 * M) := by
  have hM' : (0:ℝ) < M := by exact_mod_cast hM
  rw [← sum_sdiff_eq_sub hQ]
  refine (norm_sum_le _ _).trans ?_
  have pt : ∀ q ∈ Q \ cube M, ‖term a p q‖
      ≤ klen p * ((klen q ^ 2 * ‖a q‖ ^ 2 + ‖a (p - q)‖ ^ 2) / (2 * M)) := by
    intro q hq
    refine (norm_term_le a p q).trans (mul_le_mul_of_nonneg_left ?_ (klen_nonneg _))
    have hk := klen_ge (mem_sdiff.1 hq).2
    have h1 : (M:ℝ) ^ 2 * ‖a q‖ ^ 2 ≤ klen q ^ 2 * ‖a q‖ ^ 2 :=
      mul_le_mul_of_nonneg_right (pow_le_pow_left₀ hM'.le hk 2) (sq_nonneg _)
    rw [le_div_iff₀ (by positivity)]
    nlinarith [sq_nonneg ((M:ℝ) * ‖a q‖ - ‖a (p - q)‖)]
  refine (sum_le_sum pt).trans ?_
  rw [← mul_sum, ← sum_div, sum_add_distrib, mul_div_assoc]
  refine mul_le_mul_of_nonneg_left (div_le_div_of_nonneg_right ?_ (by positivity)) (klen_nonneg _)
  refine add_le_add ?_ (shift_le h p _)
  exact sum_le_sum_of_subset_of_nonneg sdiff_subset fun _ _ _ => by positivity

/-- dominated convergence for uniformly bounded continuous functions on `[0,t]` -/
lemma tendsto_int {F : Type*} [NormedAddCommGroup F] [NormedSpace ℝ F] {f : ℕ → ℝ → F}
    {g : ℝ → F} {C t : ℝ} (ht : 0 ≤ t) (hf : ∀ n, ContinuousOn (f n) (Icc 0 t))
    (hb : ∀ n, ∀ s ∈ Icc 0 t, ‖f n s‖ ≤ C)
    (hl : ∀ s ∈ Icc 0 t, Tendsto (fun n => f n s) atTop (𝓝 (g s))) :
    Tendsto (fun n => ∫ s in (0:ℝ)..t, f n s) atTop (𝓝 (∫ s in (0:ℝ)..t, g s)) := by
  have sub : uIoc 0 t ⊆ Icc 0 t := by rw [uIoc_of_le ht]; exact Ioc_subset_Icc_self
  refine intervalIntegral.tendsto_integral_filter_of_dominated_convergence (fun _ => C) ?_ ?_
    intervalIntegrable_const ?_
  · exact Eventually.of_forall fun n =>
      ((hf n).mono sub).aestronglyMeasurable measurableSet_uIoc
  · exact Eventually.of_forall fun n => Eventually.of_forall fun s hs => hb n s (sub hs)
  · exact Eventually.of_forall fun s hs => hl s (sub hs)

lemma cont_cj : Continuous cj := by
  have : cj = fun a => WithLp.toLp 2 (fun i => (starRingEnd ℂ) (a i)) := rfl
  rw [this]
  exact (PiLp.continuous_toLp 2 _).comp
    (continuous_pi fun i => Complex.continuous_conj.comp (PiLp.continuous_apply 2 _ i))

lemma cont_dot (k : R3) : Continuous fun a : V => dot k a := by
  have : (fun a : V => dot k a) = fun a => inner ℂ (ofR k) a := funext fun a => (inner_ofR k a).symm
  rw [this]; exact continuous_const.inner continuous_id

lemma cont_Pr (k : R3) : Continuous fun a : V => Pr k a := by
  have h1 : Continuous fun a : V => dot k a / (rdot k k : ℂ) := (cont_dot k).div_const _
  have h2 : Continuous fun a : V => (dot k a / (rdot k k : ℂ)) • ofR k := h1.smul continuous_const
  exact continuous_id.sub h2

lemma lin_int (c : ℝ) {t : ℝ} (ht : 0 ≤ t) (v : ℝ → V) {M : ℝ → V} (hv : ContinuousOn v (Icc 0 t))
    (hM : IntervalIntegrable M volume 0 t) :
    IntervalIntegrable (fun s => -(c • v s) - I • M s) volume 0 t := by
  have h1 : ContinuousOn (fun s => -(c • v s)) (Icc 0 t) := (hv.const_smul c).neg
  have h2 : IntervalIntegrable (fun s => I • M s) volume 0 t := hM.smul I
  exact (h1.intervalIntegrable_of_Icc ht).sub h2

lemma split_int (c : ℝ) {t : ℝ} (ht : 0 ≤ t) (v M : ℝ → V) (hv : ContinuousOn v (Icc 0 t))
    (hM : IntervalIntegrable M volume 0 t) :
    (∫ s in (0:ℝ)..t, (-(c • v s) - I • M s))
      = -(c • ∫ s in (0:ℝ)..t, v s) - I • ∫ s in (0:ℝ)..t, M s := by
  have h1 : ContinuousOn (fun s => -(c • v s)) (Icc 0 t) := (hv.const_smul c).neg
  have h2 : IntervalIntegrable (fun s => I • M s) volume 0 t := hM.smul I
  rw [intervalIntegral.integral_sub (h1.intervalIntegrable_of_Icc ht) h2, intervalIntegral.integral_neg,
    intervalIntegral.integral_smul, intervalIntegral.integral_smul]

/-! ### data -/

structure Datum (a : K → V) : Prop where
  zero : a 0 = 0
  real : ∀ p, a (-p) = cj (a p)
  div : ∀ p, dot (wv p) (a p) = 0
  energy : Summable fun p => ‖a p‖ ^ 2
  crit : Summable fun p => ‖a p‖ / klen p

lemma Datum.field {a : K → V} (D : Datum a) (n : ℕ) : Field (box n) a :=
  ⟨by simp [box], neg_box n, fun p _ => D.real p, fun p _ => D.div p⟩

set_option maxHeartbeats 4000000 in
/-- **Main theorem.** Real solenoidal data of finite energy with
`‖u₀‖_{X⁻¹} < (125/47) ν` have a global solution of the full Navier–Stokes system on `T³`
(in Fourier–Duhamel-free integral form, mode by mode, with absolutely convergent nonlinearity). -/
theorem global_solution (ν : ℝ) (hν : 0 < ν) (a0 : K → V) (D : Datum a0)
    (small : 47 / 125 * ∑' p, ‖a0 p‖ / klen p < ν) :
    ∃ u : ℝ → K → V,
      (∀ p, u 0 p = a0 p) ∧
      (∀ p, ContinuousOn (fun t => u t p) (Ici 0)) ∧
      (∀ t, 0 ≤ t → u t 0 = 0 ∧ (∀ p, u t (-p) = cj (u t p)) ∧ (∀ p, dot (wv p) (u t p) = 0)) ∧
      (∀ t, 0 ≤ t → (Summable fun p => ‖u t p‖ / klen p) ∧
        ∑' p, ‖u t p‖ / klen p ≤ ∑' p, ‖a0 p‖ / klen p) ∧
      (∀ t, 0 ≤ t → (Summable fun p => ‖u t p‖ ^ 2) ∧ ∑' p, ‖u t p‖ ^ 2 ≤ ∑' p, ‖a0 p‖ ^ 2) ∧
      (∀ t, 0 ≤ t → ∀ Q : Finset K,
        (ν - 47 / 125 * ∑' p, ‖a0 p‖ / klen p) * (∫ s in (0:ℝ)..t, ∑ p ∈ Q, ‖u s p‖ * klen p)
          ≤ ∑' p, ‖a0 p‖ / klen p) ∧
      (∀ t, 0 ≤ t → ∀ p, Summable (term (u t) p) ∧
        u t p = a0 p + ∫ s in (0:ℝ)..t,
          (-((ν * klen p ^ 2 : ℝ) • u s p) - I • Ninf (u s) p)) ∧
      (∀ t, 0 < t → ∀ Q : Finset K,
        ∑ p ∈ Q, Real.exp ((ν - 47 / 125 * ∑' p, ‖a0 p‖ / klen p) / (2 * Real.sqrt ν)
              * Real.sqrt t * klen p) * ‖u t p‖ / klen p
          ≤ (∑' p, ‖a0 p‖ / klen p)
              * Real.exp ((ν - 47 / 125 * ∑' p, ‖a0 p‖ / klen p) / (8 * ν))) ∧
      (∀ w : K → ℝ, (∀ p, 0 ≤ w p) → (∀ p, w (-p) = w p) → (∀ p q, w (p + q) ≤ w p * w q) →
        (Summable fun p => w p * ‖a0 p‖ / klen p) →
        47 / 125 * (∑' p, w p * ‖a0 p‖ / klen p) < ν →
        ∀ t, 0 ≤ t → ∀ Q : Finset K,
          ∑ p ∈ Q, w p * ‖u t p‖ / klen p ≤ ∑' p, w p * ‖a0 p‖ / klen p) := by
  set X0 := ∑' p, ‖a0 p‖ / klen p with hX0
  set E0 := ∑' p, ‖a0 p‖ ^ 2 with hE0
  have E00 : 0 ≤ E0 := tsum_nonneg fun _ => sq_nonneg _
  have gex := fun n => galerkin_exists (box n) ν hν.le a0 (D.field n)
  choose u h0 hd hf hc using gex
  have sol : ∀ n, Sol (box n) ν (u n) := fun n => ⟨hd n, hf n, hc n⟩
  set U : ℕ → ℝ → K → V := fun n t p => ext (box n) (u n t) p with hU
  -- initial values
  have U0 : ∀ n, ∀ p ∈ box n, U n 0 p = a0 p := fun n p hp => h0 n p hp
  have Uout : ∀ n t, ∀ p ∉ box n, U n t p = 0 := fun n t p hp => by simp [hU, ext, hp]
  have Uzero : ∀ n t, U n t 0 = 0 := fun n t => Uout n t 0 (by simp [box])
  have toSub : ∀ n t (g : K → V → ℝ), ∑ p : box n, g p (u n t p) = ∑ p ∈ box n, g p (U n t p) := by
    intro n t g
    rw [← sum_coe_sort (box n)]
    exact sum_congr rfl fun p _ => by rw [hU]; simp only [ext_mem _ _ p.2, Subtype.coe_eta]
  have sumU : ∀ n t (g : K → V → ℝ), (∀ p, g p 0 = 0) → (∀ p v, 0 ≤ g p v) → ∀ Q : Finset K,
      ∑ p ∈ Q, g p (U n t p) ≤ ∑ p : box n, g p (u n t p) := by
    intro n t g g0 gp Q
    rw [toSub]
    have : ∑ p ∈ Q, g p (U n t p) = ∑ p ∈ Q ∩ box n, g p (U n t p) := by
      refine (sum_subset inter_subset_left fun p hp hn => ?_).symm
      rw [Uout n t p (fun h => hn (mem_inter.2 ⟨hp, h⟩)), g0]
    rw [this]
    exact sum_le_sum_of_subset_of_nonneg inter_subset_right fun p _ _ => gp _ _
  have U0n : ∀ n p, ‖u n 0 p‖ = ‖a0 p‖ := fun n p => by
    have := h0 n p p.2
    rw [ext_mem _ _ p.2] at this
    rw [this]
  -- energy
  have en0 : ∀ n, energy (box n) (u n 0) ≤ E0 := fun n => by
    unfold energy
    simp only [U0n]
    rw [sum_coe_sort (box n) (fun p => ‖a0 p‖ ^ 2)]
    exact D.energy.sum_le_tsum _ fun _ _ => sq_nonneg _
  have Dint : ∀ n t, 0 ≤ t → 0 ≤ ∫ s in (0:ℝ)..t, Dn (box n) (u n s) := fun n t ht =>
    intervalIntegral.integral_nonneg ht fun _ _ => sum_nonneg fun _ _ => by positivity
  have enU : ∀ n t, 0 ≤ t → EBound (U n t) E0 := by
    intro n t ht Q
    refine (sumU n t (fun _ v => ‖v‖ ^ 2) (by simp) (fun _ _ => sq_nonneg _) Q).trans ?_
    change energy (box n) (u n t) ≤ E0
    have := energy_identity (box n) ν (u n) (sol n) t ht
    nlinarith [en0 n, Dint n t ht]
  have DU : ∀ n t, 0 ≤ t → ∫ s in (0:ℝ)..t, Dn (box n) (u n s) ≤ E0 / (2 * ν) := by
    intro n t ht
    have h1 := energy_identity (box n) ν (u n) (sol n) t ht
    have h2 : 0 ≤ energy (box n) (u n t) := sum_nonneg fun _ _ => sq_nonneg _
    rw [le_div_iff₀ (by positivity)]
    nlinarith [en0 n]
  -- critical norm
  have X0n : ∀ n, Xn (box n) (u n 0) ≤ X0 := fun n => by
    unfold Xn
    simp only [U0n]
    rw [sum_coe_sort (box n) (fun p => ‖a0 p‖ / klen p)]
    exact D.crit.sum_le_tsum _ fun _ _ => div_nonneg (norm_nonneg _) (klen_nonneg _)
  have crit : ∀ n t, 0 ≤ t → Xn (box n) (u n t)
      + (ν - 47 / 125 * X0) * (∫ s in (0:ℝ)..t, Yn (box n) (u n s)) ≤ X0 := by
    intro n t ht
    have h := apriori (box n) ν hν.le (u n) (sol n) (by linarith [X0n n]) t ht
    have : 0 ≤ ∫ s in (0:ℝ)..t, Yn (box n) (u n s) := intervalIntegral.integral_nonneg ht
      fun _ _ => sum_nonneg fun _ _ => mul_nonneg (norm_nonneg _) (klen_nonneg _)
    have := mul_le_mul_of_nonneg_right
      (show ν - 47 / 125 * X0 ≤ ν - 47 / 125 * Xn (box n) (u n 0) by linarith [X0n n]) this
    linarith [X0n n]
  have XU : ∀ n t, 0 ≤ t → ∀ Q : Finset K, ∑ p ∈ Q, ‖U n t p‖ / klen p ≤ X0 := by
    intro n t ht Q
    refine (sumU n t (fun p v => ‖v‖ / klen p) (by simp)
      (fun _ _ => div_nonneg (norm_nonneg _) (klen_nonneg _)) Q).trans ?_
    have : 0 ≤ ∫ s in (0:ℝ)..t, Yn (box n) (u n s) := intervalIntegral.integral_nonneg ht
      fun _ _ => sum_nonneg fun _ _ => mul_nonneg (norm_nonneg _) (klen_nonneg _)
    have := mul_nonneg (show 0 ≤ ν - 47 / 125 * X0 by linarith) this
    change Xn (box n) (u n t) ≤ X0
    linarith [crit n t ht]
  -- uniform Lipschitz bounds in time
  have normU : ∀ n t, 0 ≤ t → ∀ p, ‖U n t p‖ ≤ Real.sqrt E0 := by
    intro n t ht p
    refine Real.le_sqrt_of_sq_le ?_
    simpa using enU n t ht {p}
  have Ucont : ∀ n p, ContinuousOn (fun t => U n t p) (Ici 0) := by
    intro n p
    by_cases hp : p ∈ box n
    · exact (cont_comp (box n) (hc n) ⟨p, hp⟩).congr fun t _ => ext_mem _ _ hp
    · exact continuousOn_const.congr fun t _ => Uout n t p hp
  have NlU : ∀ n s p, Nl (box n) (U n s) p = Ninf (U n s) p := by
    intro n s p
    have h1 : Nl (box n) (U n s) p = ∑ q ∈ box n, term (U n s) p q := by
      unfold Nl
      refine sum_congr rfl fun a _ => ?_
      have : ∀ b, (a + b = p) = (p - a = b) := fun b => by
        rw [eq_iff_iff, sub_eq_iff_eq_add', eq_comm]
      simp only [this, sum_ite_eq]
      split_ifs with h
      · rfl
      · unfold term; rw [Uout n s _ h]; simp [Pr, dot]
    rw [h1, Ninf, tsum_eq_sum]
    intro q hq
    unfold term; rw [Uout n s q hq]; simp [dot]
  have rhsU : ∀ n, ∀ p ∈ box n, ∀ s, 0 ≤ s → HasDerivWithinAt (fun t => U n t p)
      (-((ν * klen p ^ 2 : ℝ) • U n s p) - I • Ninf (U n s) p) (Ici s) s := by
    intro n p hp s hs
    have h := comp_apply' (box n) (hd n s hs) ⟨p, hp⟩
    have e : (fun t => U n t p) = fun t => u n t ⟨p, hp⟩ := funext fun t => ext_mem _ _ hp
    rw [e, ← NlU]
    refine h.congr_deriv ?_
    have : U n s p = u n s ⟨p, hp⟩ := ext_mem _ _ hp
    rw [this]; rfl
  have rhs_le : ∀ n s, 0 ≤ s → ∀ p,
      ‖-((ν * klen p ^ 2 : ℝ) • U n s p) - I • Ninf (U n s) p‖
        ≤ ν * klen p ^ 2 * Real.sqrt E0 + klen p * E0 := by
    intro n s hs p
    refine (norm_sub_le _ _).trans (add_le_add ?_ ?_)
    · rw [norm_neg, norm_smul, Real.norm_of_nonneg (mul_nonneg hν.le (sq_nonneg _))]
      exact mul_le_mul_of_nonneg_left (normU n s hs p) (mul_nonneg hν.le (sq_nonneg _))
    · rw [norm_smul, Complex.norm_I, one_mul, ← NlU, NlU, Ninf]
      refine (norm_tsum_le_tsum_norm (summable_term (enU n s hs) p).norm).trans ?_
      exact Real.tsum_le_of_sum_le (fun _ => norm_nonneg _) (sum_norm_term_le (enU n s hs) p)
  set Lp : K → ℝ := fun p => ν * klen p ^ 2 * Real.sqrt E0 + klen p * E0 with hLp
  have Lp0 : ∀ p, 0 ≤ Lp p := fun p => add_nonneg
    (mul_nonneg (mul_nonneg hν.le (sq_nonneg _)) (Real.sqrt_nonneg _))
    (mul_nonneg (klen_nonneg _) E00)
  have lip : ∀ n p s t, 0 ≤ s → s ≤ t → ‖U n t p - U n s p‖ ≤ Lp p * (t - s) := by
    intro n p s t hs hst
    by_cases hp : p ∈ box n
    · exact norm_image_sub_le_of_norm_deriv_right_le_segment
        ((Ucont n p).mono fun x hx => hs.trans hx.1)
        (fun x hx => rhsU n p hp x (hs.trans hx.1))
        (fun x hx => rhs_le n x (hs.trans hx.1) p) t ⟨hst, le_rfl⟩
    · rw [Uout n t p hp, Uout n s p hp, sub_zero, norm_zero]
      exact mul_nonneg (Lp0 p) (by linarith)
  have lip' : ∀ n p s t, 0 ≤ s → 0 ≤ t → dist (U n t p) (U n s p) ≤ Lp p * |t - s| := by
    intro n p s t hs ht
    rw [dist_eq_norm]
    rcases le_total s t with h | h
    · rw [abs_of_nonneg (sub_nonneg.2 h)]; exact lip n p s t hs h
    · rw [norm_sub_rev, abs_sub_comm, abs_of_nonneg (sub_nonneg.2 h)]; exact lip n p t s ht h
  -- compactness: a subsequence converging at all rational times
  set G : ℕ → (ℚ × K) → V := fun n i => U n (max (i.1:ℝ) 0) i.2 with hG
  have Gmem : ∀ n, G n ∈ Set.pi Set.univ fun _ : ℚ × K => Metric.closedBall (0:V) (Real.sqrt E0) :=
    fun n i _ => by
      simpa [hG] using normU n _ (le_max_right _ _) i.2
  obtain ⟨L, _, φ, φm, hL⟩ :=
    (isCompact_univ_pi fun _ : ℚ × K => isCompact_closedBall (0:V) (Real.sqrt E0)).tendsto_subseq Gmem
  have rat : ∀ (r : ℚ), (0:ℝ) ≤ r → ∀ p, CauchySeq fun n => U (φ n) r p := by
    intro r hr p
    have := (tendsto_pi_nhds.1 hL) (r, p)
    simp only [hG, Function.comp, max_eq_left hr] at this
    exact this.cauchySeq
  have cau : ∀ t, 0 ≤ t → ∀ p, CauchySeq fun n => U (φ n) t p := by
    intro t ht p
    refine Metric.cauchySeq_iff.2 fun ε hε => ?_
    have hL1 : 0 < Lp p + 1 := by linarith [Lp0 p]
    obtain ⟨r, hr1, hr2⟩ := exists_rat_btwn (show t < t + ε / (3 * (Lp p + 1)) by
      have : 0 < ε / (3 * (Lp p + 1)) := div_pos hε (by positivity)
      linarith)
    have hr0 : (0:ℝ) ≤ r := ht.trans hr1.le
    have near : ∀ n, dist (U n t p) (U n r p) ≤ ε / 3 := by
      intro n
      refine (lip' n p r t hr0 ht).trans ?_
      have : |t - r| ≤ ε / (3 * (Lp p + 1)) := by
        rw [abs_sub_comm, abs_of_nonneg (by linarith)]; linarith
      refine (mul_le_mul (show Lp p ≤ Lp p + 1 by linarith) this (abs_nonneg _) hL1.le).trans
        (le_of_eq ?_)
      field_simp
    obtain ⟨N, hN⟩ := Metric.cauchySeq_iff.1 (rat r hr0 p) (ε / 3) (by positivity)
    refine ⟨N, fun m hm n hn => ?_⟩
    have := dist_triangle4 (U (φ m) t p) (U (φ m) r p) (U (φ n) r p) (U (φ n) t p)
    have a := near (φ m)
    have b := near (φ n)
    rw [dist_comm] at b
    linarith [hN m hm n hn]
  set w : ℝ → K → V := fun t p => limUnder atTop fun n => U (φ n) t p with hw
  have lim : ∀ t, 0 ≤ t → ∀ p, Tendsto (fun n => U (φ n) t p) atTop (𝓝 (w t p)) :=
    fun t ht p => (cau t ht p).tendsto_limUnder
  have evbox : ∀ p : K, p ≠ 0 → ∀ᶠ n in atTop, p ∈ box (φ n) := by
    intro p hp
    filter_upwards [φm.tendsto_atTop.eventually (mem_cube_eventually p)] with n hn
    exact mem_erase.2 ⟨hp, hn⟩
  -- properties of the limit
  have wzero : ∀ t, 0 ≤ t → w t 0 = 0 := fun t ht =>
    tendsto_nhds_unique (lim t ht 0) (by simp only [Uzero]; exact tendsto_const_nhds)
  have winit : ∀ p, w 0 p = a0 p := by
    intro p
    by_cases hp : p = 0
    · rw [hp, wzero 0 le_rfl, D.zero]
    refine tendsto_nhds_unique (lim 0 le_rfl p) (tendsto_const_nhds.congr' ?_)
    filter_upwards [evbox p hp] with n hn
    exact (U0 _ p hn).symm
  have wreal : ∀ t, 0 ≤ t → ∀ p, w t (-p) = cj (w t p) := by
    intro t ht p
    refine tendsto_nhds_unique (lim t ht (-p)) (((cont_cj.tendsto _).comp (lim t ht p)).congr' ?_)
    by_cases hp : p = 0
    · refine Eventually.of_forall fun n => ?_
      rw [hp]; simp only [Function.comp, neg_zero, Uzero]; ext i; simp
    filter_upwards [evbox p hp] with n hn
    have := ((sol (φ n)).field t ht).real p hn
    exact this.symm
  have wdiv : ∀ t, 0 ≤ t → ∀ p, dot (wv p) (w t p) = 0 := by
    intro t ht p
    by_cases hp : p = 0
    · rw [hp, wv_zero, dot_zero_left]
    refine tendsto_nhds_unique (((cont_dot _).tendsto _).comp (lim t ht p))
      (tendsto_const_nhds.congr' ?_)
    filter_upwards [evbox p hp] with n hn
    exact (((sol (φ n)).field t ht).div p hn).symm
  have wE : ∀ t, 0 ≤ t → EBound (w t) E0 := fun t ht Q =>
    le_of_tendsto' (tendsto_finsetSum _ fun p _ => (lim t ht p).norm.pow 2) fun n => enU _ t ht Q
  have wX : ∀ t, 0 ≤ t → ∀ Q : Finset K, ∑ p ∈ Q, ‖w t p‖ / klen p ≤ X0 := fun t ht Q =>
    le_of_tendsto' (tendsto_finsetSum _ fun p _ => (lim t ht p).norm.div_const _)
      fun n => XU _ t ht Q
  have wcont : ∀ p, ContinuousOn (fun t => w t p) (Ici 0) := by
    intro p
    refine (LipschitzOnWith.of_dist_le_mul (K := (Lp p).toNNReal) fun s hs t ht => ?_).continuousOn
    rw [Real.coe_toNNReal _ (Lp0 p), Real.dist_eq]
    exact le_of_tendsto' ((lim s hs p).dist (lim t ht p)) fun n => lip' _ p t s ht hs
  -- dissipation bounds pass to the limit
  have int_lim : ∀ t, 0 ≤ t → ∀ (Q : Finset K) (c : K → ℝ) (m : ℕ), (∀ p, 0 ≤ c p) →
      Tendsto (fun n => ∫ s in (0:ℝ)..t, ∑ p ∈ Q, c p * ‖U (φ n) s p‖ ^ m) atTop
        (𝓝 (∫ s in (0:ℝ)..t, ∑ p ∈ Q, c p * ‖w s p‖ ^ m)) := by
    intro t ht Q c m c0
    refine tendsto_int (C := ∑ p ∈ Q, c p * Real.sqrt E0 ^ m) ht (fun n => ?_) (fun n s hs => ?_)
      (fun s hs => ?_)
    · exact continuousOn_finsetSum _ fun p _ => continuousOn_const.mul
        ((((Ucont (φ n) p).mono Icc_subset_Ici_self).norm).pow m)
    · rw [Real.norm_of_nonneg (sum_nonneg fun p _ => mul_nonneg (c0 p) (by positivity))]
      exact sum_le_sum fun p _ => mul_le_mul_of_nonneg_left
        (pow_le_pow_left₀ (norm_nonneg _) (normU _ s hs.1 p) m) (c0 p)
    · exact tendsto_finsetSum _ fun p _ => ((lim s hs.1 p).norm.pow m).const_mul _
  have partU : ∀ n t, 0 ≤ t → ∀ (Q : Finset K),
      ∫ s in (0:ℝ)..t, ∑ p ∈ Q, klen p ^ 2 * ‖U n s p‖ ^ 2 ≤ E0 / (2 * ν) := by
    intro n t ht Q
    refine le_trans (intervalIntegral.integral_mono_on ht ?_ ?_ fun s _ => ?_) (DU n t ht)
    · refine ContinuousOn.intervalIntegrable_of_Icc ht (continuousOn_finsetSum _ fun p _ =>
        continuousOn_const.mul ((((Ucont n p).mono Icc_subset_Ici_self).norm).pow 2))
    · exact ContinuousOn.intervalIntegrable_of_Icc ht
        ((cont_Dn (box n) (hc n)).mono Icc_subset_Ici_self)
    · exact sumU n s (fun p v => klen p ^ 2 * ‖v‖ ^ 2) (by simp) (fun _ _ => by positivity) Q
  have partW : ∀ t, 0 ≤ t → ∀ (Q : Finset K),
      ∫ s in (0:ℝ)..t, ∑ p ∈ Q, klen p ^ 2 * ‖w s p‖ ^ 2 ≤ E0 / (2 * ν) := fun t ht Q =>
    le_of_tendsto' (int_lim t ht Q (fun p => klen p ^ 2) 2 fun _ => sq_nonneg _)
      fun n => partU _ t ht Q
  have wY : ∀ t, 0 ≤ t → ∀ Q : Finset K,
      (ν - 47 / 125 * X0) * (∫ s in (0:ℝ)..t, ∑ p ∈ Q, ‖w s p‖ * klen p) ≤ X0 := by
    intro t ht Q
    have T := (int_lim t ht Q klen 1 klen_nonneg).const_mul (ν - 47 / 125 * X0)
    simp only [pow_one] at T
    simp only [mul_comm ‖_‖ (klen _)]
    refine le_of_tendsto' T fun n => ?_
    have le : ∫ s in (0:ℝ)..t, ∑ p ∈ Q, klen p * ‖U (φ n) s p‖
        ≤ ∫ s in (0:ℝ)..t, Yn (box (φ n)) (u (φ n) s) := by
      refine intervalIntegral.integral_mono_on ht ?_ ?_ fun s _ => ?_
      · exact ContinuousOn.intervalIntegrable_of_Icc ht (continuousOn_finsetSum _ fun p _ =>
          continuousOn_const.mul (((Ucont _ p).mono Icc_subset_Ici_self).norm))
      · exact ContinuousOn.intervalIntegrable_of_Icc ht
          ((cont_Yn (box _) (hc _)).mono Icc_subset_Ici_self)
      · have := sumU (φ n) s (fun p v => ‖v‖ * klen p) (by simp)
          (fun _ _ => mul_nonneg (norm_nonneg _) (klen_nonneg _)) Q
        simp only [mul_comm ‖_‖ (klen _)] at this
        refine this.trans (le_of_eq ?_)
        unfold Yn; exact sum_congr rfl fun _ _ => mul_comm _ _
    have := mul_le_mul_of_nonneg_left le (show 0 ≤ ν - 47 / 125 * X0 by linarith)
    have X00 : 0 ≤ Xn (box (φ n)) (u (φ n) t) :=
      sum_nonneg fun _ _ => div_nonneg (norm_nonneg _) (klen_nonneg _)
    linarith [crit (φ n) t ht]
  -- analyticity passes to the limit
  have wG : ∀ t, 0 < t → ∀ Q : Finset K,
      ∑ p ∈ Q, Real.exp ((ν - 47 / 125 * X0) / (2 * Real.sqrt ν) * Real.sqrt t * klen p)
          * ‖w t p‖ / klen p ≤ X0 * Real.exp ((ν - 47 / 125 * X0) / (8 * ν)) := by
    intro t ht Q
    refine le_of_tendsto' (tendsto_finsetSum _ fun p _ =>
      ((lim t ht.le p).norm.const_mul _).div_const _) fun n => ?_
    refine (sumU (φ n) t (fun p v => Real.exp ((ν - 47 / 125 * X0) / (2 * Real.sqrt ν)
      * Real.sqrt t * klen p) * ‖v‖ / klen p) (by simp)
      (fun _ _ => div_nonneg (mul_nonneg (Real.exp_pos _).le (norm_nonneg _)) (klen_nonneg _))
      Q).trans ?_
    exact gevrey_apriori (box (φ n)) ν hν (u (φ n)) (sol (φ n)) X0 (X0n _) small t ht
  -- weighted bounds pass to the limit
  have wW : ∀ w' : K → ℝ, (∀ p, 0 ≤ w' p) → (∀ p, w' (-p) = w' p) →
      (∀ p q, w' (p + q) ≤ w' p * w' q) → (Summable fun p => w' p * ‖a0 p‖ / klen p) →
      47 / 125 * (∑' p, w' p * ‖a0 p‖ / klen p) < ν → ∀ t, 0 ≤ t → ∀ Q : Finset K,
        ∑ p ∈ Q, w' p * ‖w t p‖ / klen p ≤ ∑' p, w' p * ‖a0 p‖ / klen p := by
    intro w' w0 ev sub hs hsm t ht Q
    have nn : ∀ p, ∀ v : V, 0 ≤ w' p * ‖v‖ / klen p := fun p v =>
      div_nonneg (mul_nonneg (w0 _) (norm_nonneg _)) (klen_nonneg _)
    refine le_of_tendsto' (tendsto_finsetSum _ fun p _ =>
      ((lim t ht p).norm.const_mul _).div_const _) fun n => ?_
    refine (sumU (φ n) t (fun p v => w' p * ‖v‖ / klen p) (by simp) nn Q).trans ?_
    refine weighted_apriori (box (φ n)) ν hν.le w' w0 ev sub (u (φ n)) (sol (φ n)) _ ?_ hsm t ht
    unfold Xw
    simp only [U0n]
    rw [sum_coe_sort (box (φ n)) (fun p => w' p * ‖a0 p‖ / klen p)]
    exact hs.sum_le_tsum _ fun p _ => nn p _
  refine ⟨w, winit, wcont, fun t ht => ⟨wzero t ht, wreal t ht, wdiv t ht⟩, fun t ht => ?_,
    fun t ht => ?_, wY, fun t ht p => ⟨summable_term (wE t ht) p, ?_⟩, wG, wW⟩
  · have n0 : ∀ p, 0 ≤ ‖w t p‖ / klen p := fun p => div_nonneg (norm_nonneg _) (klen_nonneg _)
    exact ⟨summable_of_sum_le n0 (wX t ht), Real.tsum_le_of_sum_le n0 (wX t ht)⟩
  · exact ⟨summable_of_sum_le (fun _ => sq_nonneg _) (wE t ht),
      Real.tsum_le_of_sum_le (fun _ => sq_nonneg _) (wE t ht)⟩
  -- the equation
  by_cases hp : p = 0
  · have z : ∀ s ∈ uIcc 0 t, (-((ν * klen p ^ 2 : ℝ) • w s p) - I • Ninf (w s) p) = 0 := by
      intro s _
      have : ∀ q, term (w s) p q = 0 := fun q => by
        unfold term; rw [hp, wv_zero, dot_zero_left, zero_smul]
      have hz : Ninf (w s) p = 0 := by
        unfold Ninf; simp only [this, tsum_zero]
      have hk : klen p = 0 := by rw [hp, klen_zero]
      rw [hz, hk]; simp
    rw [intervalIntegral.integral_congr z, hp, wzero t ht, D.zero]; simp
  set S : ℕ → (ℝ → V) := fun M s => ∑ q ∈ cube M, term (w s) p q with hS
  set Sn : ℕ → ℕ → (ℝ → V) := fun M n s => ∑ q ∈ cube M, term (U (φ n) s) p q with hSn
  have termc : ∀ (v : ℝ → K → V), (∀ q, ContinuousOn (fun s => v s q) (Icc 0 t)) → ∀ M : ℕ,
      ContinuousOn (fun s => ∑ q ∈ cube M, term (v s) p q) (Icc 0 t) := by
    intro v hv M
    refine continuousOn_finsetSum _ fun q _ => ?_
    exact ((cont_dot _).comp_continuousOn (hv q)).smul ((cont_Pr _).comp_continuousOn (hv (p - q)))
  have Sc : ∀ M, ContinuousOn (S M) (Icc 0 t) := termc w fun q => (wcont q).mono Icc_subset_Ici_self
  have Snc : ∀ M n, ContinuousOn (Sn M n) (Icc 0 t) := fun M n =>
    termc _ (fun q => (Ucont _ q).mono Icc_subset_Ici_self) M
  have Sb : ∀ (v : K → V), EBound v E0 → ∀ M : ℕ, ‖∑ q ∈ cube M, term v p q‖ ≤ klen p * E0 :=
    fun v hv M => (norm_sum_le _ _).trans (sum_norm_term_le hv p _)
  set N : ℝ → V := fun s => Ninf (w s) p with hN
  have Nint : Tendsto (fun M => ∫ s in (0:ℝ)..t, S M s) atTop (𝓝 (∫ s in (0:ℝ)..t, N s)) :=
    tendsto_int (C := klen p * E0) ht Sc (fun M s hs => Sb _ (wE s hs.1) M)
      (fun s hs => tendsto_cube_Ninf (wE s hs.1) p)
  set C := klen p * (E0 / (2 * ν) + E0 * t) with hC
  -- uniform tail estimate after integration in time
  have tail : ∀ (v : ℝ → K → V), (∀ q, ContinuousOn (fun s => v s q) (Icc 0 t)) →
      (∀ s ∈ Icc 0 t, EBound (v s) E0) → (∀ s ∈ Icc 0 t, v s 0 = 0) →
      (∀ Q : Finset K, ∫ s in (0:ℝ)..t, ∑ q ∈ Q, klen q ^ 2 * ‖v s q‖ ^ 2 ≤ E0 / (2 * ν)) →
      ∀ M M' : ℕ, 0 < M → M ≤ M' →
        ‖(∫ s in (0:ℝ)..t, ∑ q ∈ cube M', term (v s) p q)
          - ∫ s in (0:ℝ)..t, ∑ q ∈ cube M, term (v s) p q‖ ≤ C / (2 * M) := by
    intro v vc vE v0 vD M M' hM hMM
    have i1 := ContinuousOn.intervalIntegrable_of_Icc (μ := volume) ht (termc v vc M')
    have i2 := ContinuousOn.intervalIntegrable_of_Icc (μ := volume) ht (termc v vc M)
    have Dc : ContinuousOn (fun s => ∑ q ∈ cube M', klen q ^ 2 * ‖v s q‖ ^ 2) (Icc 0 t) :=
      continuousOn_finsetSum _ fun q _ => continuousOn_const.mul (((vc q).norm).pow 2)
    have Di := ContinuousOn.intervalIntegrable_of_Icc (μ := volume) ht Dc
    rw [← intervalIntegral.integral_sub i1 i2]
    have bi : IntervalIntegrable (fun s => klen p / (2 * M)
        * ((∑ q ∈ cube M', klen q ^ 2 * ‖v s q‖ ^ 2) + E0)) volume 0 t :=
      (Di.add intervalIntegrable_const).const_mul _
    refine (intervalIntegral.norm_integral_le_of_norm_le ht
      (Eventually.of_forall fun s hs => ?_) bi).trans ?_
    · have hs' : s ∈ Icc 0 t := Ioc_subset_Icc_self hs
      refine (tail_le (vE s hs') (v0 s hs') p M hM _ (cube_mono hMM)).trans (le_of_eq ?_)
      ring
    · rw [intervalIntegral.integral_const_mul, intervalIntegral.integral_add Di
        intervalIntegrable_const, intervalIntegral.integral_const, smul_eq_mul, sub_zero]
      refine (mul_le_mul_of_nonneg_left (add_le_add (vD (cube M')) (le_of_eq (mul_comm t E0)))
        (div_nonneg (klen_nonneg _) (by positivity))).trans (le_of_eq ?_)
      rw [hC]; ring
  have tailW : ∀ M : ℕ, 0 < M →
      ‖(∫ s in (0:ℝ)..t, N s) - ∫ s in (0:ℝ)..t, S M s‖ ≤ C / (2 * M) := by
    intro M hM
    refine le_of_tendsto ((Nint.sub_const _).norm) ?_
    filter_upwards [eventually_ge_atTop M] with M' hM'
    exact tail w (fun q => (wcont q).mono Icc_subset_Ici_self) (fun s hs => wE s hs.1)
      (fun s hs => wzero s hs.1) (partW t ht) M M' hM hM'
  have tailU : ∀ M : ℕ, 0 < M → ∀ n,
      ‖(∫ s in (0:ℝ)..t, Ninf (U (φ n) s) p) - ∫ s in (0:ℝ)..t, Sn M n s‖ ≤ C / (2 * M) := by
    intro M hM n
    have e : ∀ s, Ninf (U (φ n) s) p = ∑ q ∈ cube (max M (φ n)), term (U (φ n) s) p q := by
      intro s
      refine tsum_eq_sum fun q hq => ?_
      have : q ∉ box (φ n) := fun h =>
        hq (cube_mono (le_max_right _ _) (mem_erase.1 h).2)
      unfold term; rw [Uout _ _ _ this]; simp [dot]
    simp only [e]
    exact tail (U (φ n)) (fun q => (Ucont _ q).mono Icc_subset_Ici_self)
      (fun s hs => enU _ s hs.1) (fun s _ => Uzero _ s) (partU _ t ht) M _ hM (le_max_left _ _)
  have Nlim : Tendsto (fun n => ∫ s in (0:ℝ)..t, Ninf (U (φ n) s) p) atTop
      (𝓝 (∫ s in (0:ℝ)..t, N s)) := by
    refine Metric.tendsto_atTop.2 fun ε hε => ?_
    obtain ⟨M, hM⟩ := exists_nat_gt (2 * C / ε)
    have C0 : 0 ≤ C := mul_nonneg (klen_nonneg _)
      (add_nonneg (div_nonneg E00 (by positivity)) (mul_nonneg E00 ht))
    have M0 : (0:ℝ) < M := lt_of_le_of_lt (div_nonneg (by linarith) hε.le) hM
    have Mn : 0 < M := by exact_mod_cast M0
    have small' : C / (2 * M) < ε / 3 := by
      rw [div_lt_iff₀ hε] at hM
      rw [div_lt_iff₀ (by positivity)]; nlinarith [mul_pos M0 hε]
    have mid : Tendsto (fun n => ∫ s in (0:ℝ)..t, Sn M n s) atTop (𝓝 (∫ s in (0:ℝ)..t, S M s)) :=
      tendsto_int (C := klen p * E0) ht (Snc M) (fun n s hs => Sb _ (enU _ s hs.1) M)
        (fun s hs => tendsto_finsetSum _ fun q _ =>
          (((cont_dot _).tendsto _).comp (lim s hs.1 q)).smul
            (((cont_Pr _).tendsto _).comp (lim s hs.1 (p - q))))
    obtain ⟨n0, hn0⟩ := Metric.tendsto_atTop.1 mid (ε / 3) (by positivity)
    refine ⟨n0, fun n hn => ?_⟩
    have a := tailU M Mn n
    have b := tailW M Mn
    rw [← dist_eq_norm] at a b
    rw [dist_comm] at b
    have := dist_triangle4 (∫ s in (0:ℝ)..t, Ninf (U (φ n) s) p) (∫ s in (0:ℝ)..t, Sn M n s)
      (∫ s in (0:ℝ)..t, S M s) (∫ s in (0:ℝ)..t, N s)
    linarith [hn0 n hn]
  -- pass to the limit in the integral equation
  have Ni : IntervalIntegrable N volume 0 t := by
    have meas : AEStronglyMeasurable N (volume.restrict (uIoc 0 t)) := by
      refine aestronglyMeasurable_of_tendsto_ae atTop (f := S) (fun M => ?_) ?_
      · refine ((Sc M).mono ?_).aestronglyMeasurable measurableSet_uIoc
        rw [uIoc_of_le ht]; exact Ioc_subset_Icc_self
      · refine (ae_restrict_iff' measurableSet_uIoc).2 (Eventually.of_forall fun s hs => ?_)
        rw [uIoc_of_le ht] at hs
        exact tendsto_cube_Ninf (wE s hs.1.le) p
    refine (intervalIntegrable_const (c := klen p * E0)).mono_fun' meas ?_
    refine (ae_restrict_iff' measurableSet_uIoc).2 (Eventually.of_forall fun s hs => ?_)
    rw [uIoc_of_le ht] at hs
    exact le_of_tendsto' (tendsto_cube_Ninf (wE s hs.1.le) p).norm fun M => Sb _ (wE s hs.1.le) M
  have UNi : ∀ n, IntervalIntegrable (fun s => Ninf (U n s) p) volume 0 t := by
    intro n
    refine ContinuousOn.intervalIntegrable_of_Icc ht ?_
    have : ∀ s, Ninf (U n s) p = ∑ q ∈ cube n, term (U n s) p q := by
      intro s
      refine tsum_eq_sum fun q hq => ?_
      have : q ∉ box n := fun h => hq (mem_erase.1 h).2
      unfold term; rw [Uout _ _ _ this]; simp [dot]
    simp only [this]
    exact termc _ (fun q => (Ucont _ q).mono Icc_subset_Ici_self) n
  have eqn : ∀ᶠ n in atTop, U (φ n) t p = a0 p
      + (-((ν * klen p ^ 2 : ℝ) • ∫ s in (0:ℝ)..t, U (φ n) s p)
        - I • ∫ s in (0:ℝ)..t, Ninf (U (φ n) s) p) := by
    filter_upwards [evbox p hp] with n hn
    have vc : ContinuousOn (fun s => U (φ n) s p) (Icc 0 t) :=
      (Ucont _ p).mono Icc_subset_Ici_self
    have ftc := intervalIntegral.integral_eq_sub_of_hasDeriv_right_of_le
      (f := fun s => U (φ n) s p)
      (f' := fun s => -((ν * klen p ^ 2 : ℝ) • U (φ n) s p) - I • Ninf (U (φ n) s) p) ht vc
      (fun s hs => (rhsU (φ n) p hn s hs.1.le).mono Ioi_subset_Ici_self)
      (lin_int _ ht _ vc (UNi _))
    rw [split_int _ ht _ _ vc (UNi _), U0 _ p hn] at ftc
    rw [ftc]; abel
  have vlim : Tendsto (fun n => ∫ s in (0:ℝ)..t, U (φ n) s p) atTop
      (𝓝 (∫ s in (0:ℝ)..t, w s p)) :=
    tendsto_int (C := Real.sqrt E0) ht (fun n => (Ucont _ p).mono Icc_subset_Ici_self)
      (fun n s hs => normU _ s hs.1 p) (fun s hs => lim s hs.1 p)
  rw [split_int _ ht _ _ ((wcont p).mono Icc_subset_Ici_self) Ni]
  refine tendsto_nhds_unique (lim t ht p) (Tendsto.congr' (EventuallyEq.symm eqn) ?_)
  exact tendsto_const_nhds.add (((vlim.const_smul _).neg).sub (Nlim.const_smul I))

end NS

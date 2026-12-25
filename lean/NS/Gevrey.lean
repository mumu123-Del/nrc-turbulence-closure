import NS.Apriori

/-!
# Analytic (Gevrey) a priori bound with the same constant `47/125`
-/

namespace NS

open Complex Finset Set MeasureTheory
open scoped Topology

/-! ### the estimate for the majorant -/

/-- the pair-by-pair majorant of the nonlinearity obeys the integrated estimate -/
lemma plus_le (S : Finset K) (a : K → V) (F : Field S a) :
    (∑ p ∈ S, ∑ q ∈ S, ‖T (wv (p + q)) (a p) (a q)‖) / 2
      ≤ 47 / 125 * ((∑ p ∈ S, ‖a p‖ / klen p) * (∑ p ∈ S, ‖a p‖ * klen p)) := by
  set plus := ∑ p ∈ S, ∑ q ∈ S, ‖T (wv (p + q)) (a p) (a q)‖ with hplus
  have h2 : plus = ∑ p ∈ S, ∑ q ∈ S, ‖T (wv (p - q)) (a p) (cj (a q))‖ := by
    refine sum_congr rfl fun p _ => ?_
    rw [← sum_neg_reindex S F.neg]
    refine sum_congr rfl fun q hq => ?_
    rw [F.real q hq, ← sub_eq_add_neg]
  have h3 : plus + plus ≤ ∑ p ∈ S, ∑ q ∈ S, 4 * (kern (klen p) (klen q) * (‖a p‖ * ‖a q‖)) := by
    conv_lhs => arg 2; rw [h2]
    rw [hplus, ← sum_add_distrib]
    refine sum_le_sum fun p hp => ?_
    rw [← sum_add_distrib]
    refine sum_le_sum fun q hq => ?_
    have hp0 : p ≠ 0 := fun h => F.zero (h ▸ hp)
    have hq0 : q ≠ 0 := fun h => F.zero (h ▸ hq)
    exact pair_kern p q hp0 hq0 _ _ (F.div p hp) (F.div q hq)
  simp only [← mul_sum] at h3
  have h4 := sum_kern_le S F.zero (fun p => ‖a p‖) (fun _ _ => norm_nonneg _)
  linarith

/-- multiply every mode by a real weight -/
noncomputable def weight (w : K → ℝ) (a : K → V) : K → V := fun p => (w p : ℂ) • a p

lemma Pr_smul (k : R3) (c : ℂ) (a : V) : Pr k (c • a) = c • Pr k a := by
  unfold Pr; rw [dot_smul, smul_sub, smul_smul, mul_div_assoc]

lemma T_smul (k : R3) (c d : ℂ) (a b : V) : T k (c • a) (d • b) = (c * d) • T k a b := by
  unfold T
  rw [dot_smul, dot_smul, Pr_smul, Pr_smul, smul_smul, smul_smul, smul_comm (c * d)]
  congr 1
  rw [smul_add, smul_smul, smul_smul]
  congr 2 <;> ring

lemma cj_smul_real (c : ℝ) (a : V) : cj ((c : ℂ) • a) = (c : ℂ) • cj a := by
  ext i; simp

lemma Field.weight {S : Finset K} {a : K → V} (F : Field S a) (w : K → ℝ)
    (ev : ∀ p, w (-p) = w p) : Field S (weight w a) where
  zero := F.zero
  neg := F.neg
  real p hp := by
    unfold NS.weight; rw [ev, F.real p hp, cj_smul_real]
  div p hp := by
    unfold NS.weight; rw [dot_smul, F.div p hp, mul_zero]

/-- **Weighted estimate**: any even, submultiplicative weight costs nothing. -/
theorem weighted_bound (S M : Finset K) (a : K → V) (F : Field S a) (w : K → ℝ)
    (w0 : ∀ p, 0 ≤ w p) (ev : ∀ p, w (-p) = w p) (sub : ∀ p q, w (p + q) ≤ w p * w q) :
    ∑ k ∈ M, w k * (‖Nl S a k‖ / klen k)
      ≤ 47 / 125 * ((∑ p ∈ S, ‖weight w a p‖ / klen p)
          * (∑ p ∈ S, ‖weight w a p‖ * klen p)) := by
  refine le_trans ?_ (plus_le S _ (F.weight w ev))
  have h1 : ∀ k ∈ M, w k * (‖Nl S a k‖ / klen k)
      ≤ (∑ p ∈ S, ∑ q ∈ S, if p + q = k
          then ‖T (wv (p + q)) (weight w a p) (weight w a q)‖ else 0) / 2 := by
    intro k _
    refine (mul_le_mul_of_nonneg_left (norm_Nl_le S a k) (w0 k)).trans ?_
    rw [← mul_div_assoc, mul_sum]
    refine div_le_div_of_nonneg_right (sum_le_sum fun p _ => ?_) two_pos.le
    rw [mul_sum]
    refine sum_le_sum fun q _ => ?_
    split_ifs with h
    · unfold weight
      rw [T_smul, norm_smul, norm_mul, Complex.norm_real, Complex.norm_real,
        Real.norm_of_nonneg (w0 p), Real.norm_of_nonneg (w0 q)]
      exact mul_le_mul_of_nonneg_right (h ▸ sub p q) (norm_nonneg _)
    · simp
  refine (sum_le_sum h1).trans ?_
  rw [← sum_div]
  refine div_le_div_of_nonneg_right ?_ two_pos.le
  rw [sum_comm]
  refine sum_le_sum fun p _ => ?_
  rw [sum_comm]
  refine sum_le_sum fun q _ => ?_
  rw [sum_ite_eq]
  split_ifs
  · exact le_rfl
  · exact norm_nonneg _

/-! ### the exponential weight -/

lemma len_eq_norm (k : R3) : len k = ‖ofR k‖ := by
  rw [len, ← norm_ofR_sq, Real.sqrt_sq (norm_nonneg _)]

lemma klen_add_le (p q : K) : klen (p + q) ≤ klen p + klen q := by
  unfold klen
  rw [len_eq_norm, len_eq_norm, len_eq_norm, wv_add]
  have : ofR (wv p + wv q) = ofR (wv p) + ofR (wv q) := by
    ext i; simp
  rw [this]; exact norm_add_le _ _

lemma klen_neg (p : K) : klen (-p) = klen p := by
  unfold klen
  rw [len_eq_norm, len_eq_norm, wv_neg]
  have : ofR (-wv p) = -ofR (wv p) := by
    ext i; simp
  rw [this, norm_neg]

set_option maxHeartbeats 2000000 in
/-- **Gevrey a priori bound** for the Galerkin system: at time `τ` the solution is analytic with
radius `d √τ / (2 √ν)`, where `d = ν - (47/125) X₀`, uniformly in the truncation. -/
theorem gevrey_apriori (S : Finset K) (ν : ℝ) (hν : 0 < ν) (u : ℝ → E S) (H : Sol S ν u)
    (X0 : ℝ) (hX : Xn S (u 0) ≤ X0) (small : 47 / 125 * X0 < ν) (τ : ℝ) (hτ : 0 < τ) :
    ∑ p : S, Real.exp ((ν - 47 / 125 * X0) / (2 * Real.sqrt ν) * Real.sqrt τ * klen p)
        * ‖u τ p‖ / klen p
      ≤ X0 * Real.exp ((ν - 47 / 125 * X0) / (8 * ν)) := by
  set d := ν - 47 / 125 * X0 with hd
  have d0 : 0 < d := by linarith
  have X00 : 0 ≤ X0 := le_trans (sum_nonneg fun _ _ =>
    div_nonneg (norm_nonneg _) (klen_nonneg _)) hX
  have dν : d ≤ ν := by linarith
  set η := d / (2 * Real.sqrt (ν * τ)) with hη
  have sq0 : 0 < Real.sqrt (ν * τ) := Real.sqrt_pos.2 (mul_pos hν hτ)
  have η0 : 0 ≤ η := div_nonneg d0.le (by positivity)
  have η2 : η ^ 2 = d ^ 2 / (4 * (ν * τ)) := by
    rw [hη, div_pow, mul_pow, Real.sq_sqrt (mul_pos hν hτ).le]; ring
  have ητ : η * τ = d / (2 * Real.sqrt ν) * Real.sqrt τ := by
    have h1 : 0 < Real.sqrt ν := Real.sqrt_pos.2 hν
    have h2 : 0 < Real.sqrt τ := Real.sqrt_pos.2 hτ
    have h3 : Real.sqrt τ ^ 2 = τ := Real.sq_sqrt hτ.le
    rw [hη, Real.sqrt_mul hν.le]
    field_simp
    linear_combination -h3
  set c := η ^ 2 / (2 * d) with hc
  have c0 : 0 ≤ c := div_nonneg (sq_nonneg _) (by positivity)
  set x := d / (8 * ν) with hx
  have x0 : 0 ≤ x := div_nonneg d0.le (by positivity)
  have x1 : x ≤ 1 / 8 := by rw [hx, div_le_iff₀ (by positivity)]; linarith
  have cτ : c * τ = x := by
    rw [hc, η2, hx]
    field_simp
    ring
  have expx : Real.exp x ≤ 1 + 2 * x := by
    have h := Real.abs_exp_sub_one_sub_id_le (x := x) (by rw [abs_of_nonneg x0]; linarith)
    have := (le_abs_self _).trans h
    nlinarith
  set E : S → ℝ := fun p => Real.exp (η * τ * klen p) with hE
  set C := ∑ p : S, E p * (ν * klen p + η) with hC
  set C' := ∑ p : S, (klen p)⁻¹ with hC'
  have C0 : 0 ≤ C := sum_nonneg fun p _ => mul_nonneg (Real.exp_pos _).le
    (add_nonneg (mul_nonneg hν.le (klen_nonneg _)) η0)
  have C'0 : 0 ≤ C' := sum_nonneg fun _ _ => inv_nonneg.2 (klen_nonneg _)
  set ex : ℝ → S → ℝ := fun s p => Real.exp (η * s * klen p) with hex
  set g : ℝ → ℝ → ℝ := fun ε s => ∑ p : S,
    ex s p * Real.sqrt (‖u s p‖ ^ 2 + ε ^ 2) / klen p with hg
  set g' : ℝ → ℝ → ℝ := fun ε s => ∑ p : S,
    (ex s p * (η * klen p) * Real.sqrt (‖u s p‖ ^ 2 + ε ^ 2)
      + ex s p * (2 * (inner ℂ (u s p) (Fv S ν (u s) p)).re
          / (2 * Real.sqrt (‖u s p‖ ^ 2 + ε ^ 2)))) / klen p with hg'
  have gd : ∀ ε, 0 < ε → ∀ s, 0 ≤ s → HasDerivWithinAt (g ε) (g' ε s) (Ici s) s := by
    intro ε hε s hs
    refine HasDerivWithinAt.fun_sum fun p _ => HasDerivWithinAt.div_const ?_ _
    have h1 : HasDerivWithinAt (fun r => ex r p) (ex s p * (η * klen p)) (Ici s) s := by
      have := (((hasDerivWithinAt_id s (Ici s)).const_mul η).mul_const (klen p)).exp
      exact this.congr_deriv (by simp only [hex, id_eq]; ring)
    have h2 : HasDerivWithinAt (fun r => Real.sqrt (‖u r p‖ ^ 2 + ε ^ 2))
        (2 * (inner ℂ (u s p) (Fv S ν (u s) p)).re
          / (2 * Real.sqrt (‖u s p‖ ^ 2 + ε ^ 2))) (Ici s) s := by
      refine HasDerivWithinAt.sqrt ?_ (by positivity)
      exact (hasDerivWithinAt_normSq (comp_apply' S (H.deriv s hs) p)).add_const _
    exact h1.mul h2
  have gc : ∀ ε s', ContinuousOn (g ε) (Icc 0 s') := by
    intro ε s'
    refine continuousOn_finsetSum _ fun p _ => ContinuousOn.div_const ?_ _
    refine ContinuousOn.mul (show Continuous fun r => Real.exp (η * r * klen p) by fun_prop).continuousOn ?_
    exact (((((cont_comp S H.cont p).mono Icc_subset_Ici_self).norm).pow 2).add
      continuousOn_const).sqrt
  -- the weighted norm is dominated by the regularised one
  have Xle : ∀ ε s, ∑ p : S, ex s p * ‖u s p‖ / klen p ≤ g ε s := by
    intro ε s
    refine sum_le_sum fun p _ => div_le_div_of_nonneg_right
      (mul_le_mul_of_nonneg_left ?_ (Real.exp_pos _).le) (klen_nonneg _)
    exact Real.le_sqrt_of_sq_le (by nlinarith [sq_nonneg ε])
  have g0 : ∀ ε, 0 ≤ ε → g ε 0 ≤ X0 + ε * C' := by
    intro ε hε
    refine le_trans ?_ (add_le_add_left hX _)
    rw [hC', Xn, mul_sum, ← sum_add_distrib]
    refine sum_le_sum fun p _ => ?_
    have : ex 0 p = 1 := by simp [hex]
    rw [this, one_mul, ← div_eq_mul_inv, ← add_div]
    refine div_le_div_of_nonneg_right ?_ (klen_nonneg _)
    rw [Real.sqrt_le_left (by positivity)]
    nlinarith [mul_nonneg (norm_nonneg (u 0 p)) hε]
  -- the differential inequality
  have dineq : ∀ ε, 0 < ε → ∀ s, 0 ≤ s → s ≤ τ →
      g' ε s ≤ -(ν - d / 2 - 47 / 125 * ∑ p : S, ex s p * ‖u s p‖ / klen p)
          * (∑ p : S, ex s p * ‖u s p‖ * klen p)
        + c * (∑ p : S, ex s p * ‖u s p‖ / klen p) + ε * C := by
    intro ε hε s hs hsτ
    have F := H.field s hs
    have pt : ∀ p : S,
        (ex s p * (η * klen p) * Real.sqrt (‖u s p‖ ^ 2 + ε ^ 2)
          + ex s p * (2 * (inner ℂ (u s p) (Fv S ν (u s) p)).re
              / (2 * Real.sqrt (‖u s p‖ ^ 2 + ε ^ 2)))) / klen p
          ≤ -((ν - d / 2) * (ex s p * ‖u s p‖ * klen p)) + c * (ex s p * ‖u s p‖ / klen p)
            + ε * (E p * (ν * klen p + η))
            + ex s p * (‖Nl S (ext S (u s)) p‖ / klen p) := by
      intro p
      have hp0 : (p:K) ≠ 0 := fun h => F.zero (h ▸ p.2)
      have hk := klen_pos hp0
      have eE : ex s p ≤ E p := Real.exp_le_exp.2
        (mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left hsτ η0) (klen_nonneg _))
      have e0 : 0 ≤ ex s p := (Real.exp_pos _).le
      set a := ‖u s p‖ with ha
      set r := Real.sqrt (a ^ 2 + ε ^ 2) with hr
      set N := ‖Nl S (ext S (u s)) p‖ with hN
      set k := klen p with hkk
      set e := ex s p with he
      have a0 : 0 ≤ a := norm_nonneg _
      have N0 : 0 ≤ N := norm_nonneg _
      have r0 : 0 < r := Real.sqrt_pos.2 (by positivity)
      have ar : a ≤ r := Real.le_sqrt_of_sq_le (by nlinarith)
      have rae : r ≤ a + ε := by
        rw [hr, Real.sqrt_le_left (by positivity)]; nlinarith [mul_nonneg a0 hε.le]
      have re : (inner ℂ (u s p) (Fv S ν (u s) p)).re ≤ -(ν * k ^ 2) * a ^ 2 + a * N := by
        have hn : (inner ℂ (u s p) (u s p)).re = a ^ 2 := inner_self_eq_norm_sq (𝕜 := ℂ) (u s p)
        unfold Fv
        rw [inner_sub_right, inner_neg_right, ← Complex.coe_smul, inner_smul_right,
          Complex.sub_re, Complex.neg_re, Complex.re_ofReal_mul, hn]
        have : -(inner ℂ (u s p) (I • Nl S (ext S (u s)) p)).re ≤ a * N := by
          refine (neg_le_abs _).trans ((Complex.abs_re_le_norm _).trans ?_)
          refine (norm_inner_le_norm _ _).trans (le_of_eq ?_)
          rw [norm_smul, Complex.norm_I, one_mul]
        linarith
      have key : (inner ℂ (u s p) (Fv S ν (u s) p)).re / r ≤ -(ν * k ^ 2) * (a - ε) + N := by
        rw [div_le_iff₀ r0]
        have h1 : (a - ε) * r ≤ a ^ 2 := by
          rcases le_total a ε with h | h
          · exact (mul_nonpos_of_nonpos_of_nonneg (by linarith) r0.le).trans (sq_nonneg _)
          · calc (a - ε) * r ≤ (a - ε) * (a + ε) := mul_le_mul_of_nonneg_left rae (by linarith)
              _ ≤ a ^ 2 := by nlinarith
        have h2 := mul_le_mul_of_nonneg_left h1 (mul_nonneg hν.le (sq_nonneg k))
        have h3 := mul_le_mul_of_nonneg_right ar N0
        nlinarith
      rw [mul_div_mul_left _ _ (two_ne_zero), div_le_iff₀ hk]
      have B : e * (η * k) * r + e * ((inner ℂ (u s p) (Fv S ν (u s) p)).re / r)
          ≤ e * (η * k) * (a + ε) + e * (-(ν * k ^ 2) * (a - ε) + N) :=
        add_le_add (mul_le_mul_of_nonneg_left rae (mul_nonneg e0 (mul_nonneg η0 hk.le)))
          (mul_le_mul_of_nonneg_left key e0)
      have young : η * (e * a) * k ≤ d / 2 * (e * a) * k ^ 2 + c * (e * a) := by
        have : d / 2 * (e * a) * k ^ 2 + c * (e * a) - η * (e * a) * k
            = (e * a) * (d * k - η) ^ 2 / (2 * d) := by
          rw [hc]; field_simp; ring
        have : 0 ≤ (e * a) * (d * k - η) ^ 2 / (2 * d) :=
          div_nonneg (mul_nonneg (mul_nonneg e0 a0) (sq_nonneg _)) (by positivity)
        linarith
      have err : e * (ε * (ν * k ^ 2 + η * k)) ≤ E p * (ε * (ν * k ^ 2 + η * k)) :=
        mul_le_mul_of_nonneg_right eE (mul_nonneg hε.le
          (add_nonneg (mul_nonneg hν.le (sq_nonneg _)) (mul_nonneg η0 hk.le)))
      have rhs : (-((ν - d / 2) * (e * a * k)) + c * (e * a / k)
            + ε * (E p * (ν * k + η)) + e * (N / k)) * k
          = -((ν - d / 2) * (e * a) * k ^ 2) + c * (e * a) + E p * (ε * (ν * k ^ 2 + η * k))
            + e * N := by
        field_simp
      rw [rhs]
      refine B.trans ?_
      nlinarith
    refine (sum_le_sum fun p _ => pt p).trans ?_
    rw [sum_add_distrib, sum_add_distrib, sum_add_distrib, sum_neg_distrib, ← mul_sum,
      ← mul_sum, ← mul_sum]
    have nb := weighted_bound S S (ext S (u s)) F (fun k => Real.exp (η * s * klen k))
      (fun _ => (Real.exp_pos _).le) (fun p => by rw [klen_neg]) (fun p q => by
        rw [← Real.exp_add, ← mul_add]
        exact Real.exp_le_exp.2 (mul_le_mul_of_nonneg_left (klen_add_le p q) (mul_nonneg η0 hs)))
    rw [← sum_coe_sort S, ← sum_coe_sort S (fun p => ‖_‖ / klen p),
      ← sum_coe_sort S (fun p => ‖_‖ * klen p)] at nb
    have ew : ∀ p : S, ‖weight (fun k => Real.exp (η * s * klen k)) (ext S (u s)) p‖
        = ex s p * ‖u s p‖ := fun p => by
      unfold weight
      rw [norm_smul, Complex.norm_real, Real.norm_of_nonneg (Real.exp_pos _).le, ext_mem S _ p.2]
    simp only [ew] at nb
    have nb' : ∑ p : S, ex s p * (‖Nl S (ext S (u s)) p‖ / klen p)
        ≤ 47 / 125 * ((∑ p : S, ex s p * ‖u s p‖ / klen p)
          * (∑ p : S, ex s p * ‖u s p‖ * klen p)) := nb
    rw [← hC]
    linarith
  -- barrier argument
  refine le_of_forall_pos_le_add fun δ hδ => ?_
  set M := (C' + (C + 1) * τ) * Real.exp x with hM
  have M0 : 0 ≤ M := mul_nonneg (add_nonneg C'0 (mul_nonneg (by linarith) hτ.le)) (Real.exp_pos _).le
  set ε := min (δ / (M + 1)) (d / 4 / (M + 1)) with hε'
  have hε : 0 < ε := lt_min (div_pos hδ (by linarith)) (div_pos (by positivity) (by linarith))
  have εM : ε * M ≤ δ ∧ ε * M ≤ d / 4 := by
    have : ∀ y, 0 < y → ε ≤ y / (M + 1) → ε * M ≤ y := by
      intro y _ h
      rw [le_div_iff₀ (by linarith)] at h
      nlinarith
    exact ⟨this δ hδ (min_le_left _ _), this _ (by positivity) (min_le_right _ _)⟩
  set e := ε * (C + 1) with he
  have e0 : 0 ≤ e := mul_nonneg hε.le (by linarith)
  set B : ℝ → ℝ := fun r => (g ε 0 + e * r) * Real.exp (c * r) with hB
  have gnn : 0 ≤ g ε 0 := sum_nonneg fun p _ => div_nonneg
    (mul_nonneg (Real.exp_pos _).le (Real.sqrt_nonneg _)) (klen_nonneg _)
  have Ble : ∀ r, 0 ≤ r → r ≤ τ → B r ≤ X0 * Real.exp x + ε * M := by
    intro r hr hrτ
    have h1 : Real.exp (c * r) ≤ Real.exp x :=
      Real.exp_le_exp.2 (cτ ▸ mul_le_mul_of_nonneg_left hrτ c0)
    have h2 : g ε 0 + e * r ≤ X0 + ε * C' + e * τ :=
      add_le_add (g0 ε hε.le) (mul_le_mul_of_nonneg_left hrτ e0)
    refine (mul_le_mul h2 h1 (Real.exp_pos _).le
      (add_nonneg (add_nonneg X00 (mul_nonneg hε.le C'0)) (mul_nonneg e0 hτ.le))).trans
      (le_of_eq ?_)
    rw [hM, he]; ring
  have thr : 47 / 125 * (X0 * Real.exp x + ε * M) ≤ ν - d / 2 := by
    have h1 : X0 * Real.exp x ≤ X0 * (1 + 2 * x) := mul_le_mul_of_nonneg_left expx X00
    have h2 : 47 / 125 * X0 * (2 * x) ≤ ν * (2 * x) :=
      mul_le_mul_of_nonneg_right small.le (by linarith)
    have h3 : ν * (2 * x) = d / 4 := by rw [hx]; field_simp; ring
    have h4 : 0 ≤ ε * M := mul_nonneg hε.le M0
    nlinarith [εM.2]
  have fence := image_le_of_deriv_right_lt_deriv_boundary' (a := 0) (b := τ) (f := g ε)
    (f' := g' ε) (B := B)
    (B' := fun r => e * Real.exp (c * r) + (g ε 0 + e * r) * (Real.exp (c * r) * c))
    (gc ε τ) (fun r hr => gd ε hε r hr.1) (by simp [hB]) (by simp only [hB]; fun_prop)
    (fun r _ => by
      have h1 : HasDerivWithinAt (fun r => g ε 0 + e * r) e (Ici r) r := by
        have := ((hasDerivWithinAt_id r (Ici r)).const_mul e).const_add (g ε 0)
        exact this.congr_deriv (mul_one _)
      have h2 : HasDerivWithinAt (fun r => Real.exp (c * r)) (Real.exp (c * r) * c) (Ici r) r := by
        have := ((hasDerivWithinAt_id r (Ici r)).const_mul c).exp
        exact this.congr_deriv (by simp)
      exact h1.mul h2)
    (fun r hr heq => by
      have h1 := dineq ε hε r hr.1 hr.2.le
      set X := ∑ p : S, ex r p * ‖u r p‖ / klen p with hXr
      set Y := ∑ p : S, ex r p * ‖u r p‖ * klen p with hY
      have Y0 : 0 ≤ Y := sum_nonneg fun p _ =>
        mul_nonneg (mul_nonneg (Real.exp_pos _).le (norm_nonneg _)) (klen_nonneg _)
      have XB : X ≤ B r := heq ▸ Xle ε r
      have pos : 0 ≤ ν - d / 2 - 47 / 125 * X := by
        have := Ble r hr.1 hr.2.le
        linarith
      have := mul_nonneg pos Y0
      have cX : c * X ≤ c * B r := mul_le_mul_of_nonneg_left XB c0
      have ee : e ≤ e * Real.exp (c * r) :=
        le_mul_of_one_le_right e0 (Real.one_le_exp (mul_nonneg c0 hr.1))
      have eC : ε * C < e := by rw [he]; nlinarith
      have eq : (g ε 0 + e * r) * (Real.exp (c * r) * c) = c * B r := by rw [hB]; ring
      change g' ε r < e * Real.exp (c * r) + (g ε 0 + e * r) * (Real.exp (c * r) * c)
      rw [eq]
      linarith)
  have h1 := fence ⟨hτ.le, le_rfl⟩
  have h2 := (Xle ε τ).trans (h1.trans (Ble τ hτ.le le_rfl))
  have h3 : ∀ p : S, Real.exp (d / (2 * Real.sqrt ν) * Real.sqrt τ * klen p) = ex τ p :=
    fun p => by simp only [hex, ητ]
  simp only [h3]
  linarith [εM.1]

end NS

import NS.Global

/-!
# Uniqueness in the class `L^∞ X⁻¹ ∩ L¹ X¹` (data of any size)
-/

namespace NS

open Complex Finset Set Filter MeasureTheory
open scoped Topology ENNReal

/-! ### a single damped mode with merely integrable forcing -/

lemma mode_bound {F : Type*} [NormedAddCommGroup F] [NormedSpace ℝ F] [CompleteSpace F]
    (y f : ℝ → F) (lam T : ℝ) (lam0 : 0 ≤ lam) (T0 : 0 < T) (yc : Continuous y) (y0 : y 0 = 0)
    (fi : IntervalIntegrable f volume 0 T)
    (eq : ∀ t ∈ Icc 0 T, y t = ∫ s in (0:ℝ)..t, (-(lam • y s) + f s)) :
    ‖y T‖ + lam * (∫ s in (0:ℝ)..T, ‖y s‖) ≤ ∫ s in (0:ℝ)..T, ‖f s‖ := by
  refine le_of_forall_pos_le_add fun η hη => ?_
  set δ := η / (2 * lam * T + 1) with hδ
  have d0 : 0 < δ := div_pos hη (by positivity)
  have dle : 2 * lam * δ * T ≤ η := by
    have : δ * (2 * lam * T + 1) = η := by rw [hδ]; field_simp
    nlinarith
  obtain ⟨ρ, ρ0, hρ⟩ := Metric.uniformContinuousOn_iff_le.1
    (isCompact_Icc.uniformContinuousOn_of_continuous (s := Icc 0 T) yc.continuousOn) δ d0
  obtain ⟨n, hn⟩ := exists_nat_gt (max (T / ρ) (lam * T) + 1)
  have n0 : (0:ℝ) < n := by
    have : 0 ≤ max (T / ρ) (lam * T) := le_trans (mul_nonneg lam0 T0.le) (le_max_right _ _)
    linarith
  set h := T / n with hh
  have h0 : 0 < h := div_pos T0 n0
  have hρ' : h ≤ ρ := by
    have : T / ρ < n := by linarith [le_max_left (T / ρ) (lam * T)]
    rw [div_lt_iff₀ ρ0] at this
    rw [hh, div_le_iff₀ n0]; linarith
  have hl : lam * h ≤ 1 := by
    have : lam * T < n := by linarith [le_max_right (T / ρ) (lam * T)]
    rw [hh, ← mul_div_assoc, div_le_one n0]; linarith
  set t : ℕ → ℝ := fun i => i * h with ht
  have tn : t n = T := by simp only [ht, hh]; field_simp
  have t0 : t 0 = 0 := by simp [ht]
  have mem : ∀ i ≤ n, t i ∈ Icc 0 T := by
    intro i hi
    refine ⟨mul_nonneg (Nat.cast_nonneg _) h0.le, ?_⟩
    rw [← tn]; exact mul_le_mul_of_nonneg_right (Nat.cast_le.2 hi) h0.le
  have ts : ∀ i, t (i + 1) - t i = h := fun i => by simp only [ht]; push_cast; ring
  have tle : ∀ i, t i ≤ t (i + 1) := fun i => by linarith [ts i]
  have sub : ∀ i < n, uIcc (t i) (t (i+1)) ⊆ uIcc 0 T := by
    intro i hi
    rw [Set.uIcc_of_le (tle i), Set.uIcc_of_le T0.le]
    exact Icc_subset_Icc (mem i hi.le).1 (mem (i+1) hi).2
  have fint : ∀ i < n, IntervalIntegrable f volume (t i) (t (i+1)) :=
    fun i hi => fi.mono_set (sub i hi)
  have total : IntervalIntegrable (fun s => -(lam • y s) + f s) volume 0 T :=
    ((yc.const_smul lam).neg.intervalIntegrable _ _).add fi
  have step : ∀ i ∈ range n, ‖y (t (i+1))‖ - ‖y (t i)‖ + lam * (∫ s in t i..t (i+1), ‖y s‖)
      ≤ (∫ s in t i..t (i+1), ‖f s‖) + 2 * lam * δ * h := by
    intro i hi
    have hi' := mem_range.1 hi
    have i1 := mem i hi'.le
    have i2 := mem (i+1) hi'
    have inc : y (t (i+1)) - y (t i) = ∫ s in t i..t (i+1), (-(lam • y s) + f s) := by
      rw [eq _ i2, eq _ i1]
      refine intervalIntegral.integral_interval_sub_left
        (total.mono_set ?_) (total.mono_set ?_) <;>
      · rw [Set.uIcc_of_le T0.le, Set.uIcc_of_le]
        · exact Icc_subset_Icc le_rfl (by first | exact i2.2 | exact i1.2)
        · first | exact i2.1 | exact i1.1
    have g1 : IntervalIntegrable (fun s => lam • (y (t i) - y s)) volume (t i) (t (i+1)) :=
      ((continuous_const.sub yc).const_smul lam).intervalIntegrable _ _
    have split : y (t (i+1)) = (1 - lam * h) • y (t i)
        + ∫ s in t i..t (i+1), (lam • (y (t i) - y s) + f s) := by
      have e : (∫ s in t i..t (i+1), (lam • (y (t i) - y s) + f s))
          = (∫ s in t i..t (i+1), (-(lam • y s) + f s)) + (lam * h) • y (t i) := by
        have : (fun s => lam • (y (t i) - y s) + f s)
            = fun s => (-(lam • y s) + f s) + lam • y (t i) := by
          funext s; rw [smul_sub]; abel
        rw [this, intervalIntegral.integral_add (total.mono_set (sub i hi'))
          intervalIntegrable_const, intervalIntegral.integral_const, ts, smul_smul, mul_comm]
      rw [e, ← inc, sub_smul, one_smul]; abel
    have cont1 : Continuous fun s => ‖y s - y (t i)‖ := (yc.sub continuous_const).norm
    have near : (∫ s in t i..t (i+1), ‖y s - y (t i)‖) ≤ δ * h := by
      refine (intervalIntegral.integral_mono_on (tle i) (cont1.intervalIntegrable _ _)
        (intervalIntegrable_const (c := δ)) fun s hs => ?_).trans (le_of_eq ?_)
      · rw [← dist_eq_norm]
        refine hρ s ⟨i1.1.trans hs.1, hs.2.trans i2.2⟩ (t i) i1 ?_
        rw [Real.dist_eq, abs_of_nonneg (by linarith [hs.1])]
        linarith [hs.2, ts i]
      · rw [intervalIntegral.integral_const, ts, smul_eq_mul, mul_comm]
    have b1 : ‖y (t (i+1))‖ ≤ (1 - lam * h) * ‖y (t i)‖
        + (lam * (∫ s in t i..t (i+1), ‖y s - y (t i)‖) + ∫ s in t i..t (i+1), ‖f s‖) := by
      conv_lhs => rw [split]
      refine (norm_add_le _ _).trans (add_le_add (le_of_eq ?_) ?_)
      · rw [norm_smul, Real.norm_of_nonneg (by linarith)]
      have g2 : IntervalIntegrable (fun s => lam * ‖y s - y (t i)‖) volume (t i) (t (i+1)) :=
        (cont1.const_mul lam).intervalIntegrable _ _
      have g3 := (fint i hi').norm
      refine (intervalIntegral.norm_integral_le_integral_norm (tle i)).trans ?_
      rw [← intervalIntegral.integral_const_mul, ← intervalIntegral.integral_add g2 g3]
      refine intervalIntegral.integral_mono_on (tle i) (g1.add (fint i hi')).norm (g2.add g3)
        fun s _ => ?_
      refine (norm_add_le _ _).trans (add_le_add (le_of_eq ?_) le_rfl)
      rw [norm_smul, Real.norm_of_nonneg lam0, norm_sub_rev]
    have b2 : (∫ s in t i..t (i+1), ‖y s‖)
        ≤ h * ‖y (t i)‖ + ∫ s in t i..t (i+1), ‖y s - y (t i)‖ := by
      have e : h * ‖y (t i)‖ = ∫ _ in t i..t (i+1), ‖y (t i)‖ := by
        rw [intervalIntegral.integral_const, ts, smul_eq_mul]
      rw [e, ← intervalIntegral.integral_add intervalIntegrable_const
        (cont1.intervalIntegrable _ _)]
      refine intervalIntegral.integral_mono_on (tle i) (yc.norm.intervalIntegrable _ _)
        (intervalIntegrable_const.add (cont1.intervalIntegrable _ _)) fun s _ => ?_
      exact norm_le_norm_add_norm_sub' _ _
    have b3 := mul_le_mul_of_nonneg_left b2 lam0
    have b4 := mul_le_mul_of_nonneg_left near (show 0 ≤ 2 * lam by positivity)
    nlinarith
  have S := sum_le_sum step
  rw [sum_add_distrib, sum_add_distrib, sum_range_sub (fun i => ‖y (t i)‖), ← mul_sum,
    intervalIntegral.sum_integral_adjacent_intervals
      (fun i _ => yc.norm.intervalIntegrable _ _),
    intervalIntegral.sum_integral_adjacent_intervals (fun i hi => (fint i hi).norm),
    sum_const, card_range, nsmul_eq_mul, tn, t0, y0, norm_zero, sub_zero] at S
  have : (n:ℝ) * (2 * lam * δ * h) = 2 * lam * δ * T := by rw [hh]; field_simp
  linarith

/-! ### Gronwall with an integrable weight -/

lemma gronwall_zero (X F : ℝ → ℝ≥0∞) (T : ℝ) (C M : ℝ≥0∞) (hC : C ≠ ∞) (hM : M ≠ ∞)
    (hF : Measurable F) (Ffin : ∫⁻ s in Ioc 0 T, F s ≠ ∞)
    (bd : ∀ t ∈ Icc 0 T, X t ≤ M)
    (ineq : ∀ t ∈ Icc 0 T, X t ≤ C * ∫⁻ s in Ioc 0 t, F s * X s) :
    ∀ t ∈ Icc 0 T, X t = 0 := by
  set Z : Set ℝ := {t | t ∈ Icc 0 T ∧ ∀ r ∈ Icc 0 t, X r = 0} with hZ
  intro t1 ht1
  have T0 : 0 ≤ T := ht1.1.trans ht1.2
  have Z0 : (0:ℝ) ∈ Z := by
    refine ⟨⟨le_rfl, T0⟩, fun r hr => ?_⟩
    have r0 : r = 0 := le_antisymm hr.2 hr.1
    have := ineq 0 ⟨le_rfl, T0⟩
    rw [r0]; simpa using this
  have Zbdd : BddAbove Z := ⟨T, fun t ht => ht.1.2⟩
  set τ := sSup Z with hτ
  have τ0 : 0 ≤ τ := le_csSup Zbdd Z0
  have τT : τ ≤ T := csSup_le ⟨0, Z0⟩ fun t ht => ht.1.2
  have below : ∀ r, 0 ≤ r → r < τ → X r = 0 := by
    intro r r0 rτ
    obtain ⟨t, ht, rt⟩ := exists_lt_of_lt_csSup ⟨0, Z0⟩ rτ
    exact ht.2 r ⟨r0, rt.le⟩
  -- the integral up to any `t` only sees times after `τ`
  have cut : ∀ t, ∫⁻ s in Ioc 0 t, F s * X s ≤ ∫⁻ s in Ioc τ t, F s * X s := by
    intro t
    have : ∫⁻ s in Ioo 0 τ, F s * X s = 0 := by
      refine (setLIntegral_congr_fun measurableSet_Ioo fun s hs => ?_).trans lintegral_zero
      rw [below s hs.1.le hs.2, mul_zero]
    have cover : Ioc 0 t ⊆ Ioo 0 τ ∪ ({τ} ∪ Ioc τ t) := by
      intro s hs
      rcases lt_trichotomy s τ with h | h | h
      · exact Or.inl ⟨hs.1, h⟩
      · exact Or.inr (Or.inl h)
      · exact Or.inr (Or.inr ⟨h, hs.2⟩)
    refine (lintegral_mono_set cover).trans ((lintegral_union_le _ _ _).trans ?_)
    rw [this, zero_add]
    refine (lintegral_union_le _ _ _).trans ?_
    rw [setLIntegral_measure_zero _ _ Real.volume_singleton, zero_add]
  have atτ : ∀ r ∈ Icc 0 τ, X r = 0 := by
    intro r hr
    rcases lt_or_eq_of_le hr.2 with h | h
    · exact below r hr.1 h
    have := (ineq τ ⟨τ0, τT⟩).trans (mul_le_mul_right (cut τ) C)
    rw [h]; simpa using this
  have τeq : τ = T := by
    by_contra hne
    have τlt : τ < T := lt_of_le_of_ne τT hne
    set μ := (volume.restrict (Ioc 0 T)).withDensity F with hμ
    set A : ℕ → Set ℝ := fun n => Ioc τ (min T (τ + 1 / ((n:ℝ) + 1))) with hA
    have anti : Antitone A := by
      intro a b hab
      refine Ioc_subset_Ioc le_rfl (min_le_min le_rfl (add_le_add le_rfl ?_))
      exact one_div_le_one_div_of_le (by positivity) (by exact_mod_cast Nat.succ_le_succ hab)
    have inter : ⋂ n, A n = ∅ := by
      refine eq_empty_of_forall_notMem fun s hs => ?_
      rw [mem_iInter] at hs
      have s0 : 0 < s - τ := by have := (hs 0).1; linarith
      obtain ⟨n, hn⟩ := exists_nat_one_div_lt s0
      have := (hs n).2.trans (min_le_right _ _)
      linarith
    have fin : μ univ ≠ ∞ := by
      rw [hμ, withDensity_apply _ MeasurableSet.univ, Measure.restrict_univ]; exact Ffin
    have lim : Tendsto (fun n => C * μ (A n)) atTop (𝓝 0) := by
      have h := tendsto_measure_iInter_atTop (μ := μ) (s := A)
        (fun n => measurableSet_Ioc.nullMeasurableSet) anti
        ⟨0, ne_top_of_le_ne_top fin (measure_mono (subset_univ _))⟩
      rw [inter, measure_empty] at h
      simpa using ENNReal.Tendsto.const_mul h (Or.inr hC)
    obtain ⟨n, hn⟩ := (lim.eventually (gt_mem_nhds (show (0:ℝ≥0∞) < 1 by simp))).exists
    set b := min T (τ + 1 / ((n:ℝ) + 1)) with hb
    have τb : τ < b := lt_min τlt (by
      have : (0:ℝ) < 1 / ((n:ℝ) + 1) := by positivity
      linarith)
    have bT : b ≤ T := min_le_left _ _
    have muA : μ (A n) = ∫⁻ s in Ioc τ b, F s := by
      rw [hμ, withDensity_apply _ measurableSet_Ioc, Measure.restrict_restrict measurableSet_Ioc]
      congr 2
      exact inter_eq_left.2 (Ioc_subset_Ioc τ0 bT)
    set Sb := ⨆ r ∈ Icc 0 b, X r with hSb
    have Sle : Sb ≤ M := iSup₂_le fun r hr => bd r ⟨hr.1, hr.2.trans bT⟩
    have Sfin : Sb ≠ ∞ := ne_top_of_le_ne_top hM Sle
    have le : Sb ≤ (C * μ (A n)) * Sb := by
      refine iSup₂_le fun r hr => ?_
      refine (ineq r ⟨hr.1, hr.2.trans bT⟩).trans ?_
      rw [mul_assoc]
      refine mul_le_mul_right ((cut r).trans ?_) C
      rw [muA, ← lintegral_mul_const _ hF]
      refine (lintegral_mono_set (Ioc_subset_Ioc le_rfl hr.2)).trans ?_
      refine setLIntegral_mono (hF.mul_const _) fun s hs => mul_le_mul_right ?_ _
      exact le_iSup₂ (f := fun r (_ : r ∈ Icc 0 b) => X r) s ⟨τ0.trans hs.1.le, hs.2⟩
    have S0 : Sb = 0 := by
      by_contra h
      have := ENNReal.mul_lt_mul_left h Sfin hn
      rw [one_mul] at this
      exact absurd le (not_le.2 this)
    have bZ : b ∈ Z := by
      refine ⟨⟨τ0.trans τb.le, bT⟩, fun r hr => ?_⟩
      have := le_iSup₂ (f := fun r (_ : r ∈ Icc 0 b) => X r) r hr
      rw [← hSb, S0] at this
      exact nonpos_iff_eq_zero.1 this
    exact absurd (le_csSup Zbdd bZ) (not_le.2 τb)
  exact atτ t1 (τeq.symm ▸ ht1)

/-! ### the solution class -/

/-- a mild (mode by mode integral) solution with bounded `X⁻¹` norm, bounded energy and
locally integrable `X¹` norm; no smallness, reality or incompressibility is assumed -/
structure Mild (ν : ℝ) (a0 : K → V) (u : ℝ → K → V) : Prop where
  init : ∀ p, u 0 p = a0 p
  cont : ∀ p, ContinuousOn (fun t => u t p) (Ici 0)
  zero : ∀ t, 0 ≤ t → u t 0 = 0
  energy : ∃ E, ∀ t, 0 ≤ t → EBound (u t) E
  crit : ∃ M, ∀ t, 0 ≤ t → ∀ Q : Finset K, ∑ p ∈ Q, ‖u t p‖ / klen p ≤ M
  diss : ∀ t, 0 ≤ t → ∃ B, ∀ Q : Finset K,
    (∫ s in (0:ℝ)..t, ∑ p ∈ Q, ‖u s p‖ * klen p) ≤ B
  eq : ∀ t, 0 ≤ t → ∀ p, u t p = a0 p + ∫ s in (0:ℝ)..t,
    (-((ν * klen p ^ 2 : ℝ) • u s p) - I • Ninf (u s) p)

/-- the same class on a bounded time window `[0, T]` -/
structure MildOn (ν : ℝ) (a0 : K → V) (u : ℝ → K → V) (T : ℝ) : Prop where
  init : ∀ p, u 0 p = a0 p
  cont : ∀ p, ContinuousOn (fun t => u t p) (Ici 0)
  zero : ∀ t, 0 ≤ t → t ≤ T → u t 0 = 0
  energy : ∃ E, ∀ t, 0 ≤ t → t ≤ T → EBound (u t) E
  crit : ∃ M, ∀ t, 0 ≤ t → t ≤ T → ∀ Q : Finset K, ∑ p ∈ Q, ‖u t p‖ / klen p ≤ M
  diss : ∃ B, ∀ Q : Finset K, (∫ s in (0:ℝ)..T, ∑ p ∈ Q, ‖u s p‖ * klen p) ≤ B
  eq : ∀ t, 0 ≤ t → t ≤ T → ∀ p, u t p = a0 p + ∫ s in (0:ℝ)..t,
    (-((ν * klen p ^ 2 : ℝ) • u s p) - I • Ninf (u s) p)

lemma Mild.on {ν : ℝ} {a0 : K → V} {u : ℝ → K → V} (H : Mild ν a0 u) {T : ℝ} (hT : 0 ≤ T) :
    MildOn ν a0 u T :=
  ⟨H.init, H.cont, fun t ht _ => H.zero t ht,
    H.energy.imp fun _ h t ht _ => h t ht, H.crit.imp fun _ h t ht _ => h t ht,
    H.diss T hT, fun t ht _ => H.eq t ht⟩

/-- symmetrised symbol `(k·b) P_k c + (k·c) P_k b` -/
noncomputable def Sy (k : R3) (b c : V) : V := dot k b • Pr k c + dot k c • Pr k b

lemma norm_Sy_le (k : R3) (b c : V) : ‖Sy k b c‖ ≤ len k * (‖b‖ * ‖c‖) := by
  by_cases hk : rdot k k = 0
  · have : k = 0 := rdot_self_eq_zero hk
    subst this
    simp [Sy, dot_zero_left, len, rdot]
  have hl : 0 < len k := Real.sqrt_pos.2 (lt_of_le_of_ne (rdot_self_nonneg k) (Ne.symm hk))
  have e : Sy k b c = (len k : ℂ) • T k b c := by
    unfold Sy T
    rw [smul_smul, mul_inv_cancel₀ (by exact_mod_cast hl.ne'), one_smul]
  rw [e, norm_smul, Complex.norm_real, Real.norm_of_nonneg hl.le]
  exact mul_le_mul_of_nonneg_left (norm_T_le k b c) hl.le

lemma Sy_diff (k : R3) (a b c d : V) :
    Sy k a b - Sy k c d = Sy k (a - c) ((1/2 : ℂ) • (b + d)) + Sy k ((1/2 : ℂ) • (a + c)) (b - d) := by
  ext i
  simp [Sy, Pr, dot]
  ring

lemma two_Ninf {a : K → V} {E : ℝ} (h : EBound a E) (p : K) :
    Summable (fun q => Sy (wv p) (a q) (a (p - q))) ∧
      (2:ℂ) • Ninf a p = ∑' q, Sy (wv p) (a q) (a (p - q)) := by
  have s1 := summable_term h p
  have s2 : Summable fun q => term a p (p - q) :=
    s1.comp_injective (i := fun q => p - q) fun x y e => sub_right_injective e
  have e : (fun q => Sy (wv p) (a q) (a (p - q))) = fun q => term a p q + term a p (p - q) := by
    funext q; unfold Sy term; rw [sub_sub_cancel]
  have r : ∑' q, term a p (p - q) = ∑' q, term a p q :=
    (Equiv.subLeft p).tsum_eq (fun q => term a p q)
  refine ⟨e ▸ s1.add s2, ?_⟩
  rw [e, s1.tsum_add s2, r, two_smul]; rfl

lemma Ninf_diff_le {a b : K → V} {E E' : ℝ} (ha : EBound a E) (hb : EBound b E') (p : K) :
    ‖Ninf a p - Ninf b p‖ₑ ≤ ENNReal.ofReal (klen p)
      * ∑' q, ‖a q - b q‖ₑ * ‖(1/2 : ℂ) • (a (p - q) + b (p - q))‖ₑ := by
  set w := fun q => a q - b q with hw
  set m := fun q => (1/2 : ℂ) • (a q + b q) with hm
  obtain ⟨sa, ea⟩ := two_Ninf ha p
  obtain ⟨sb, eb⟩ := two_Ninf hb p
  have e : (2:ℂ) • (Ninf a p - Ninf b p)
      = ∑' q, (Sy (wv p) (w q) (m (p - q)) + Sy (wv p) (m q) (w (p - q))) := by
    rw [smul_sub, ea, eb, ← sa.tsum_sub sb]
    exact tsum_congr fun q => Sy_diff _ _ _ _ _
  have le : ∀ x y : V, ‖Sy (wv p) x y‖ₑ ≤ ENNReal.ofReal (klen p) * (‖x‖ₑ * ‖y‖ₑ) := by
    intro x y
    rw [← ofReal_norm, ← ofReal_norm x, ← ofReal_norm y,
      ← ENNReal.ofReal_mul (norm_nonneg _), ← ENNReal.ofReal_mul (klen_nonneg _)]
    exact ENNReal.ofReal_le_ofReal (norm_Sy_le _ _ _)
  have re : ∑' q, ‖m q‖ₑ * ‖w (p - q)‖ₑ = ∑' q, ‖w q‖ₑ * ‖m (p - q)‖ₑ := by
    rw [← (Equiv.subLeft p).tsum_eq (fun q => ‖w q‖ₑ * ‖m (p - q)‖ₑ)]
    refine tsum_congr fun q => ?_
    simp only [Equiv.subLeft_apply, sub_sub_cancel, mul_comm]
  have h2 : ‖(2:ℂ) • (Ninf a p - Ninf b p)‖ₑ
      ≤ 2 * (ENNReal.ofReal (klen p) * ∑' q, ‖w q‖ₑ * ‖m (p - q)‖ₑ) := by
    rw [e]
    refine enorm_tsum_le_tsum_enorm.trans ?_
    refine (ENNReal.tsum_le_tsum fun q =>
      (enorm_add_le _ _).trans (add_le_add (le _ _) (le _ _))).trans (le_of_eq ?_)
    rw [ENNReal.tsum_add, ENNReal.tsum_mul_left, ENNReal.tsum_mul_left, re, two_mul]
  have two : ‖(2:ℂ)‖ₑ = 2 := by
    rw [← ofReal_norm]; simp
  rw [enorm_smul, two] at h2
  exact (ENNReal.mul_le_mul_iff_right two_ne_zero ENNReal.ofNat_ne_top).1 h2

/-! ### the norms as extended non-negative numbers -/

noncomputable def Xe (a : K → V) : ℝ≥0∞ := ∑' p, ENNReal.ofReal (‖a p‖ / klen p)
noncomputable def Ye (a : K → V) : ℝ≥0∞ := ∑' p, ENNReal.ofReal (‖a p‖ * klen p)

/-- `Σ|a_q| Σ|b_r| ≤ ε |a|₁ |b|₋₁ + (4ε)⁻¹ |a|₋₁ |b|₁`, mode pair by mode pair -/
lemma product_le (a b : K → V) (a0 : a 0 = 0) (b0 : b 0 = 0) (ε : ℝ) (hε : 0 < ε) :
    (∑' q, ‖a q‖ₑ) * (∑' r, ‖b r‖ₑ)
      ≤ ENNReal.ofReal ε * (Ye a * Xe b) + ENNReal.ofReal (1 / (4 * ε)) * (Xe a * Ye b) := by
  have pt : ∀ q r, ‖a q‖ₑ * ‖b r‖ₑ
      ≤ ENNReal.ofReal ε * (ENNReal.ofReal (‖a q‖ * klen q) * ENNReal.ofReal (‖b r‖ / klen r))
        + ENNReal.ofReal (1 / (4 * ε))
          * (ENNReal.ofReal (‖a q‖ / klen q) * ENNReal.ofReal (‖b r‖ * klen r)) := by
    intro q r
    by_cases hq : q = 0
    · simp [hq, a0]
    by_cases hr : r = 0
    · simp [hr, b0]
    have k0 := klen_pos hq
    have l0 := klen_pos hr
    have h1 : 0 ≤ ‖a q‖ * klen q := mul_nonneg (norm_nonneg _) k0.le
    have h2 : 0 ≤ ‖b r‖ / klen r := div_nonneg (norm_nonneg _) l0.le
    have h3 : 0 ≤ ‖a q‖ / klen q := div_nonneg (norm_nonneg _) k0.le
    have h4 : 0 ≤ ‖b r‖ * klen r := mul_nonneg (norm_nonneg _) l0.le
    have h5 : (0:ℝ) ≤ 1 / (4 * ε) := by positivity
    rw [← ofReal_norm, ← ofReal_norm (b r), ← ENNReal.ofReal_mul h1,
      ← ENNReal.ofReal_mul h3, ← ENNReal.ofReal_mul hε.le, ← ENNReal.ofReal_mul h5,
      ← ENNReal.ofReal_add (mul_nonneg hε.le (mul_nonneg h1 h2))
        (mul_nonneg h5 (mul_nonneg h3 h4)), ← ENNReal.ofReal_mul (norm_nonneg _)]
    refine ENNReal.ofReal_le_ofReal ?_
    have key : ε * (‖a q‖ * klen q * (‖b r‖ / klen r))
        + 1 / (4 * ε) * (‖a q‖ / klen q * (‖b r‖ * klen r)) - ‖a q‖ * ‖b r‖
        = ‖a q‖ * ‖b r‖ * (2 * ε * klen q - klen r) ^ 2 / (4 * ε * klen q * klen r) := by
      field_simp
      ring
    have : 0 ≤ ‖a q‖ * ‖b r‖ * (2 * ε * klen q - klen r) ^ 2 / (4 * ε * klen q * klen r) :=
      div_nonneg (mul_nonneg (mul_nonneg (norm_nonneg _) (norm_nonneg _)) (sq_nonneg _))
        (by positivity)
    linarith
  have expand : ∀ f g : K → ℝ≥0∞, (∑' q, f q) * (∑' r, g r) = ∑' q, ∑' r, f q * g r := by
    intro f g
    rw [← ENNReal.tsum_mul_right]
    exact tsum_congr fun q => ENNReal.tsum_mul_left.symm
  unfold Xe Ye
  rw [expand, expand, expand, ← ENNReal.tsum_mul_left, ← ENNReal.tsum_mul_left,
    ← ENNReal.tsum_add]
  refine ENNReal.tsum_le_tsum fun q => ?_
  rw [← ENNReal.tsum_mul_left, ← ENNReal.tsum_mul_left, ← ENNReal.tsum_add]
  exact ENNReal.tsum_le_tsum fun r => pt q r

/-! ### uniqueness -/

attribute [local irreducible] Ninf in
set_option maxHeartbeats 1000000 in
/-- **Uniqueness.** Two solutions of the class with the same datum coincide, whatever its size. -/
theorem uniqueness_on (ν : ℝ) (hν : 0 < ν) (a0 : K → V) (u v : ℝ → K → V) (T : ℝ)
    (hT0 : 0 ≤ T) (Hu : MildOn ν a0 u T) (Hv : MildOn ν a0 v T) : ∀ p, u T p = v T p := by
  intro p0
  rcases hT0.lt_or_eq with T0 | h
  swap
  · rw [← h, Hu.init, Hv.init]
  obtain ⟨Eu, hEu⟩ := Hu.energy
  obtain ⟨Ev, hEv⟩ := Hv.energy
  obtain ⟨Mu, hMu⟩ := Hu.crit
  obtain ⟨Mv, hMv⟩ := Hv.crit
  obtain ⟨Bu, hBu⟩ := Hu.diss
  obtain ⟨Bv, hBv⟩ := Hv.diss
  -- extend continuously to negative times
  set U : ℝ → K → V := fun t => u (max (min t T) 0) with hU
  set W : ℝ → K → V := fun t => v (max (min t T) 0) with hW
  have Uc : ∀ p, Continuous fun t => U t p := fun p =>
    (Hu.cont p).comp_continuous ((continuous_id.min continuous_const).max continuous_const) fun x => show (0:ℝ) ≤ max (min x T) 0 from le_max_right _ _
  have Wc : ∀ p, Continuous fun t => W t p := fun p =>
    (Hv.cont p).comp_continuous ((continuous_id.min continuous_const).max continuous_const) fun x => show (0:ℝ) ≤ max (min x T) 0 from le_max_right _ _
  have cl : ∀ t, max (min t T) 0 ≤ T := fun t => max_le (min_le_right _ _) hT0
  have Ue : ∀ t, 0 ≤ t → t ≤ T → U t = u t := fun t ht h => by
    simp only [hU, min_eq_left h, max_eq_left ht]
  have We : ∀ t, 0 ≤ t → t ≤ T → W t = v t := fun t ht h => by
    simp only [hW, min_eq_left h, max_eq_left ht]
  have UE : ∀ t, EBound (U t) Eu := fun t => hEu _ (le_max_right _ _) (cl _)
  have WE : ∀ t, EBound (W t) Ev := fun t => hEv _ (le_max_right _ _) (cl _)
  have U0 : ∀ t, U t 0 = 0 := fun t => Hu.zero _ (le_max_right _ _) (cl _)
  have W0 : ∀ t, W t 0 = 0 := fun t => Hv.zero _ (le_max_right _ _) (cl _)
  set d : ℝ → K → V := fun t p => U t p - W t p with hd
  set m : ℝ → K → V := fun t p => (1/2 : ℂ) • (U t p + W t p) with hm
  have dc : ∀ p, Continuous fun t => d t p := fun p => (Uc p).sub (Wc p)
  have mc : ∀ p, Continuous fun t => m t p := fun p => show Continuous fun t => (1/2 : ℂ) • (U t p + W t p) from ((Uc p).add (Wc p)).const_smul (1/2 : ℂ)
  have d0 : ∀ t, d t 0 = 0 := fun t => by simp only [hd, U0, W0, sub_zero]
  have m0 : ∀ t, m t 0 = 0 := fun t => by simp only [hm, U0, W0, add_zero, smul_zero]
  -- the nonlinear term is measurable and bounded in time
  have Nm : ∀ (Z : ℝ → K → V), (∀ p, Continuous fun t => Z t p) → ∀ E : ℝ, (∀ t, EBound (Z t) E)
      → ∀ p, Measurable (fun s => Ninf (Z s) p)
        ∧ ∀ t, IntervalIntegrable (fun s => Ninf (Z s) p) volume 0 t := by
    intro Z Zc E ZE p
    have meas : Measurable (fun s => Ninf (Z s) p) := by
      refine measurable_of_tendsto_metrizable
        (f := fun M s => ∑ q ∈ cube M, term (Z s) p q) (fun M => ?_)
        (tendsto_pi_nhds.2 fun s => tendsto_cube_Ninf (ZE s) p)
      refine (continuous_finsetSum _ fun q _ => ?_).measurable
      exact ((cont_dot _).comp (Zc q)).smul ((cont_Pr _).comp (Zc (p - q)))
    refine ⟨meas, fun t => ?_⟩
    refine IntervalIntegrable.mono_fun' (g := fun _ => klen p * E) intervalIntegrable_const
      meas.aestronglyMeasurable (Eventually.of_forall fun s => ?_)
    show ‖Ninf (Z s) p‖ ≤ klen p * E
    unfold Ninf
    exact (norm_tsum_le_tsum_norm (summable_term (ZE s) p).norm).trans
      (Real.tsum_le_of_sum_le (fun _ => norm_nonneg _) (sum_norm_term_le (ZE s) p))
  have NU := Nm U Uc Eu UE
  have NW := Nm W Wc Ev WE
  set f : ℝ → K → V := fun s p => -(I • (Ninf (U s) p - Ninf (W s) p)) with hf
  have fn : ∀ s p, ‖f s p‖ = ‖Ninf (U s) p - Ninf (W s) p‖ := fun s p => by
    simp only [hf, norm_neg, norm_smul, Complex.norm_I, one_mul]
  have fi : ∀ p t, IntervalIntegrable (fun s => f s p) volume 0 t := fun p t =>
    ((((NU p).2 t).sub ((NW p).2 t)).smul I).neg
  have deq : ∀ p, ∀ t, 0 ≤ t → t ≤ T → d t p
      = ∫ s in (0:ℝ)..t, (-((ν * klen p ^ 2 : ℝ) • d s p) + f s p) := by
    intro p t ht htT
    have inner : ∀ (Z : ℝ → K → V), (∀ p, Continuous fun t => Z t p) →
        IntervalIntegrable (fun s => Ninf (Z s) p) volume 0 t →
        IntervalIntegrable (fun s => -((ν * klen p ^ 2 : ℝ) • Z s p) - I • Ninf (Z s) p)
          volume 0 t := fun Z Zc hN =>
      by
        have h1 : Continuous (fun s => -((ν * klen p ^ 2 : ℝ) • Z s p)) :=
          ((Zc p).const_smul (ν * klen p ^ 2 : ℝ)).neg
        have h2 : IntervalIntegrable (fun s => I • Ninf (Z s) p) volume 0 t := hN.smul (I : ℂ)
        exact (h1.intervalIntegrable 0 t).sub h2
    have conv : ∀ (z : ℝ → K → V) (Z : ℝ → K → V), (∀ s, 0 ≤ s → s ≤ T → Z s = z s) →
        (∫ s in (0:ℝ)..t, (-((ν * klen p ^ 2 : ℝ) • z s p) - I • Ninf (z s) p))
          = ∫ s in (0:ℝ)..t, (-((ν * klen p ^ 2 : ℝ) • Z s p) - I • Ninf (Z s) p) := by
      intro z Z e
      refine intervalIntegral.integral_congr fun s hs => ?_
      rw [Set.uIcc_of_le ht] at hs
      simp only [e s hs.1 (hs.2.trans htT)]
    simp only [hd]
    rw [Ue t ht htT, We t ht htT, Hu.eq t ht htT p, Hv.eq t ht htT p, conv u U Ue, conv v W We,
      add_sub_add_left_eq_sub, ← intervalIntegral.integral_sub (inner U Uc ((NU p).2 t))
        (inner W Wc ((NW p).2 t))]
    refine intervalIntegral.integral_congr fun s _ => ?_
    simp only [hf, smul_sub]
    abel
  -- measurability of the norms
  have xm : ∀ (Z : ℝ → K → V), (∀ p, Continuous fun t => Z t p) → ∀ p,
      Measurable (fun s => ENNReal.ofReal (‖Z s p‖ / klen p)) := fun Z Zc p =>
    ((Zc p).norm.div_const _).measurable.ennreal_ofReal
  have ym : ∀ (Z : ℝ → K → V), (∀ p, Continuous fun t => Z t p) → ∀ p,
      Measurable (fun s => ENNReal.ofReal (‖Z s p‖ * klen p)) := fun Z Zc p =>
    ((Zc p).norm.mul_const _).measurable.ennreal_ofReal
  have Xm : ∀ (Z : ℝ → K → V), (∀ p, Continuous fun t => Z t p) →
      Measurable (fun s => Xe (Z s)) := fun Z Zc => Measurable.tsum (xm Z Zc)
  have Ym : ∀ (Z : ℝ → K → V), (∀ p, Continuous fun t => Z t p) →
      Measurable (fun s => Ye (Z s)) := fun Z Zc => Measurable.tsum (ym Z Zc)
  -- bounds on the two solutions
  have Xb : ∀ (a : K → V) (M : ℝ), (∀ Q : Finset K, ∑ p ∈ Q, ‖a p‖ / klen p ≤ M) →
      Xe a ≤ ENNReal.ofReal M := by
    intro a M h
    refine ENNReal.summable.tsum_le_of_sum_le fun Q => ?_
    rw [← ENNReal.ofReal_sum_of_nonneg fun p _ => div_nonneg (norm_nonneg _) (klen_nonneg _)]
    exact ENNReal.ofReal_le_ofReal (h Q)
  have UX : ∀ t, Xe (U t) ≤ ENNReal.ofReal Mu := fun t => Xb _ _ (hMu _ (le_max_right _ _) (cl _))
  have WX : ∀ t, Xe (W t) ≤ ENNReal.ofReal Mv := fun t => Xb _ _ (hMv _ (le_max_right _ _) (cl _))
  have half : ‖(1/2 : ℂ)‖ ≤ 1 := by norm_num
  have mle : ∀ t p, ‖m t p‖ ≤ ‖U t p‖ + ‖W t p‖ := fun t p => by
    simp only [hm, norm_smul]
    exact (mul_le_of_le_one_left (norm_nonneg _) half).trans (norm_add_le _ _)
  have dle : ∀ t p, ‖d t p‖ ≤ ‖U t p‖ + ‖W t p‖ := fun t p => norm_sub_le _ _
  have Xsum : ∀ (z : ℝ → K → V), (∀ t p, ‖z t p‖ ≤ ‖U t p‖ + ‖W t p‖) → ∀ t,
      Xe (z t) ≤ ENNReal.ofReal Mu + ENNReal.ofReal Mv := by
    intro z hz t
    refine le_trans ?_ (add_le_add (UX t) (WX t))
    unfold Xe
    rw [← ENNReal.tsum_add]
    refine ENNReal.tsum_le_tsum fun p => ?_
    rw [← ENNReal.ofReal_add (div_nonneg (norm_nonneg _) (klen_nonneg _))
      (div_nonneg (norm_nonneg _) (klen_nonneg _)), ← add_div]
    exact ENNReal.ofReal_le_ofReal (div_le_div_of_nonneg_right (hz t p) (klen_nonneg _))
  have Yint : ∀ (Z : ℝ → K → V) (z : ℝ → K → V), (∀ p, Continuous fun t => Z t p) →
      (∀ t, 0 ≤ t → t ≤ T → Z t = z t) → ∀ B : ℝ,
      (∀ Q : Finset K, (∫ s in (0:ℝ)..T, ∑ p ∈ Q, ‖z s p‖ * klen p) ≤ B) →
      ∫⁻ s in Ioc 0 T, Ye (Z s) ≤ ENNReal.ofReal B := by
    intro Z z Zc e B hB
    unfold Ye
    rw [lintegral_tsum fun p => (ym Z Zc p).aemeasurable]
    refine ENNReal.summable.tsum_le_of_sum_le fun Q => ?_
    rw [← lintegral_finsetSum _ fun p _ => ym Z Zc p]
    have nn : ∀ s, 0 ≤ ∑ p ∈ Q, ‖Z s p‖ * klen p := fun s =>
      sum_nonneg fun _ _ => mul_nonneg (norm_nonneg _) (klen_nonneg _)
    have ci : Continuous fun s => ∑ p ∈ Q, ‖Z s p‖ * klen p :=
      continuous_finsetSum _ fun p _ => (Zc p).norm.mul_const _
    have e1 : ∫⁻ s in Ioc 0 T, ∑ p ∈ Q, ENNReal.ofReal (‖Z s p‖ * klen p)
        = ENNReal.ofReal (∫ s in (0:ℝ)..T, ∑ p ∈ Q, ‖Z s p‖ * klen p) := by
      rw [intervalIntegral.integral_of_le hT0,
        ofReal_integral_eq_lintegral_ofReal
          (ci.intervalIntegrable (μ := volume) 0 T).1 (Eventually.of_forall nn)]
      refine lintegral_congr fun s => ?_
      rw [ENNReal.ofReal_sum_of_nonneg fun _ _ => mul_nonneg (norm_nonneg _) (klen_nonneg _)]
    rw [e1]
    refine ENNReal.ofReal_le_ofReal (le_of_eq_of_le ?_ (hB Q))
    refine intervalIntegral.integral_congr fun s hs => ?_
    rw [Set.uIcc_of_le hT0] at hs
    simp only [e s hs.1 hs.2]
  have YU := Yint U u Uc Ue Bu hBu
  have YW := Yint W v Wc We Bv hBv
  have Ysum : ∀ (z : ℝ → K → V), (∀ t p, ‖z t p‖ ≤ ‖U t p‖ + ‖W t p‖) →
      ∫⁻ s in Ioc 0 T, Ye (z s) ≠ ∞ := by
    intro z hz
    have le : ∀ s, Ye (z s) ≤ Ye (U s) + Ye (W s) := by
      intro s
      unfold Ye
      rw [← ENNReal.tsum_add]
      refine ENNReal.tsum_le_tsum fun p => ?_
      rw [← ENNReal.ofReal_add (mul_nonneg (norm_nonneg _) (klen_nonneg _))
        (mul_nonneg (norm_nonneg _) (klen_nonneg _)), ← add_mul]
      exact ENNReal.ofReal_le_ofReal (mul_le_mul_of_nonneg_right (hz s p) (klen_nonneg _))
    refine ne_top_of_le_ne_top ?_ (lintegral_mono le)
    rw [lintegral_add_left (Ym U Uc)]
    exact ENNReal.add_ne_top.2 ⟨ne_top_of_le_ne_top ENNReal.ofReal_ne_top YU,
      ne_top_of_le_ne_top ENNReal.ofReal_ne_top YW⟩
  have Ydfin := Ysum d dle
  have Ymfin := Ysum m mle
  -- constants
  set Mx : ℝ := max 0 Mu + max 0 Mv with hMx
  have Mx0 : 0 ≤ Mx := add_nonneg (le_max_left _ _) (le_max_left _ _)
  have MxE : ENNReal.ofReal Mu + ENNReal.ofReal Mv ≤ ENNReal.ofReal Mx := by
    rw [hMx, ENNReal.ofReal_add (le_max_left _ _) (le_max_left _ _)]
    exact add_le_add (ENNReal.ofReal_le_ofReal (le_max_right _ _))
      (ENNReal.ofReal_le_ofReal (le_max_right _ _))
  set ε := ν / (Mx + 1) with hε
  have ε0 : 0 < ε := div_pos hν (by linarith)
  have εM : ENNReal.ofReal ε * ENNReal.ofReal Mx ≤ ENNReal.ofReal ν := by
    rw [← ENNReal.ofReal_mul ε0.le]
    refine ENNReal.ofReal_le_ofReal ?_
    rw [hε, div_mul_eq_mul_div, div_le_iff₀ (by linarith)]
    nlinarith
  set C := ENNReal.ofReal (1 / (4 * ε)) with hC
  -- the basic inequality for the difference
  have main : ∀ t ∈ Icc 0 T, Xe (d t) ≤ C * ∫⁻ s in Ioc 0 t, Ye (m s) * Xe (d s) := by
    intro t ht
    rcases ht.1.lt_or_eq with t0 | t0
    swap
    · have : d t = 0 := by
        funext p; simp only [hd, ← t0, Ue 0 le_rfl hT0, We 0 le_rfl hT0, Hu.init, Hv.init, sub_self,
          Pi.zero_apply]
      simp [this, Xe]
    set D : K → ℝ → ℝ≥0∞ := fun p s =>
      ENNReal.ofReal (‖Ninf (U s) p - Ninf (W s) p‖ / klen p) with hD
    have Dm : ∀ p, Measurable (D p) := fun p =>
      (((NU p).1.sub (NW p).1).norm.div_const _).ennreal_ofReal
    have mode : ∀ p, ENNReal.ofReal (‖d t p‖ / klen p)
        + ENNReal.ofReal ν * ∫⁻ s in Ioc 0 t, ENNReal.ofReal (‖d s p‖ * klen p)
          ≤ ∫⁻ s in Ioc 0 t, D p s := by
      intro p
      by_cases hp : p = 0
      · have : ∀ s, d s p = 0 := fun s => hp ▸ d0 s
        simp [this]
      have k0 := klen_pos hp
      have h := mode_bound (fun s => d s p) (fun s => f s p) (ν * klen p ^ 2) t
        (mul_nonneg hν.le (sq_nonneg _)) t0 (dc p)
        (by simp only [hd, Ue 0 le_rfl hT0, We 0 le_rfl hT0, Hu.init, Hv.init, sub_self])
        (fi p t) (fun s hs => deq p s hs.1 (hs.2.trans ht.2))
      simp only [fn] at h
      have i1 : IntervalIntegrable (fun s => ‖d s p‖ * klen p) volume 0 t :=
        ((dc p).norm.mul_const _).intervalIntegrable _ _
      have i2 : IntervalIntegrable
          (fun s => ‖Ninf (U s) p - Ninf (W s) p‖ / klen p) volume 0 t :=
        (((NU p).2 t).sub ((NW p).2 t)).norm.div_const _
      have c1 : ∫⁻ s in Ioc 0 t, ENNReal.ofReal (‖d s p‖ * klen p)
          = ENNReal.ofReal (∫ s in (0:ℝ)..t, ‖d s p‖ * klen p) := by
        rw [intervalIntegral.integral_of_le ht.1, ofReal_integral_eq_lintegral_ofReal i1.1
          (Eventually.of_forall fun _ => mul_nonneg (norm_nonneg _) k0.le)]
      have c2 : ∫⁻ s in Ioc 0 t, D p s
          = ENNReal.ofReal (∫ s in (0:ℝ)..t, ‖Ninf (U s) p - Ninf (W s) p‖ / klen p) := by
        rw [intervalIntegral.integral_of_le ht.1, ofReal_integral_eq_lintegral_ofReal i2.1
          (Eventually.of_forall fun _ => div_nonneg (norm_nonneg _) k0.le)]
      have n1 : 0 ≤ ∫ s in (0:ℝ)..t, ‖d s p‖ * klen p :=
        intervalIntegral.integral_nonneg ht.1 fun _ _ => mul_nonneg (norm_nonneg _) k0.le
      rw [c1, c2, ← ENNReal.ofReal_mul hν.le, ← ENNReal.ofReal_add
        (div_nonneg (norm_nonneg _) k0.le) (mul_nonneg hν.le n1)]
      refine ENNReal.ofReal_le_ofReal ?_
      rw [intervalIntegral.integral_mul_const, intervalIntegral.integral_div,
        div_add' _ _ _ k0.ne', div_le_div_iff_of_pos_right k0]
      refine le_of_eq_of_le ?_ h
      ring
    have sumD : ∀ s, ∑' p, D p s ≤ (∑' q, ‖d s q‖ₑ) * (∑' r, ‖m s r‖ₑ) := by
      intro s
      have h1 : ∀ p, D p s ≤ ∑' q, ‖d s q‖ₑ * ‖m s (p - q)‖ₑ := by
        intro p
        by_cases hp : p = 0
        · simp only [hD, hp, klen_zero, div_zero, ENNReal.ofReal_zero, zero_le]
        have k0 := klen_pos hp
        have h := Ninf_diff_le (UE s) (WE s) p
        rw [← ofReal_norm] at h
        simp only [hD]
        rw [ENNReal.ofReal_div_of_pos k0]
        exact ENNReal.div_le_of_le_mul' h
      refine (ENNReal.tsum_le_tsum h1).trans (le_of_eq ?_)
      rw [ENNReal.tsum_comm, ← ENNReal.tsum_mul_right]
      refine tsum_congr fun q => ?_
      rw [ENNReal.tsum_mul_left]
      congr 1
      exact (Equiv.subRight q).tsum_eq (fun r => ‖m s r‖ₑ)
    have lhs : Xe (d t) + ENNReal.ofReal ν * ∫⁻ s in Ioc 0 t, Ye (d s)
        ≤ ∫⁻ s in Ioc 0 t, ∑' p, D p s := by
      unfold Xe Ye
      rw [lintegral_tsum fun p => (ym d dc p).aemeasurable, ← ENNReal.tsum_mul_left,
        ← ENNReal.tsum_add, lintegral_tsum fun p => (Dm p).aemeasurable]
      exact ENNReal.tsum_le_tsum mode
    have rhs : ∫⁻ s in Ioc 0 t, ∑' p, D p s
        ≤ ENNReal.ofReal ν * (∫⁻ s in Ioc 0 t, Ye (d s))
          + C * ∫⁻ s in Ioc 0 t, Ye (m s) * Xe (d s) := by
      rw [← lintegral_const_mul _ (Ym d dc),
        ← lintegral_const_mul C (μ := volume.restrict (Ioc 0 t))
          (show Measurable (fun s => Ye (m s) * Xe (d s)) from (Ym m mc).mul (Xm d dc)),
        ← lintegral_add_left ((Ym d dc).const_mul _)]
      refine lintegral_mono fun s => (sumD s).trans ?_
      refine (product_le (d s) (m s) (d0 s) (m0 s) ε ε0).trans (add_le_add ?_ (le_of_eq ?_))
      · have mx : Xe (m s) ≤ ENNReal.ofReal Mx := (Xsum m mle s).trans MxE
        calc ENNReal.ofReal ε * (Ye (d s) * Xe (m s))
            ≤ ENNReal.ofReal ε * (Ye (d s) * ENNReal.ofReal Mx) := by gcongr
          _ = (ENNReal.ofReal ε * ENNReal.ofReal Mx) * Ye (d s) := by ring
          _ ≤ ENNReal.ofReal ν * Ye (d s) := by gcongr
      · rw [← hC, mul_comm (Xe (d s))]
    have fin : ENNReal.ofReal ν * (∫⁻ s in Ioc 0 t, Ye (d s)) ≠ ∞ :=
      ENNReal.mul_ne_top ENNReal.ofReal_ne_top
        (ne_top_of_le_ne_top Ydfin (lintegral_mono_set (Ioc_subset_Ioc le_rfl ht.2)))
    have := lhs.trans rhs
    rw [add_comm (ENNReal.ofReal ν * _) (C * _)] at this
    exact (ENNReal.add_le_add_iff_right fin).1 this
  have zero := gronwall_zero (fun t => Xe (d t)) (fun t => Ye (m t)) T C (ENNReal.ofReal Mx)
    ENNReal.ofReal_ne_top ENNReal.ofReal_ne_top (Ym m mc) Ymfin
    (fun t _ => (Xsum d dle t).trans MxE) main T ⟨hT0, le_rfl⟩
  have z := ENNReal.tsum_eq_zero.1 zero p0
  by_cases hp : p0 = 0
  · rw [hp, Hu.zero T hT0 le_rfl, Hv.zero T hT0 le_rfl]
  have k0 := klen_pos hp
  rw [ENNReal.ofReal_eq_zero, div_le_iff₀ k0, zero_mul] at z
  have : d T p0 = 0 := norm_le_zero_iff.1 z
  simp only [hd, Ue T hT0 le_rfl, We T hT0 le_rfl] at this
  exact sub_eq_zero.1 this

theorem uniqueness (ν : ℝ) (hν : 0 < ν) (a0 : K → V) (u v : ℝ → K → V)
    (Hu : Mild ν a0 u) (Hv : Mild ν a0 v) : ∀ t, 0 ≤ t → ∀ p, u t p = v t p :=
  fun T hT => uniqueness_on ν hν a0 u v T hT (Hu.on hT) (Hv.on hT)

end NS

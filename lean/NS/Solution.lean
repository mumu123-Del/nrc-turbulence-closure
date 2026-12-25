import NS.Classical

/-!
# Classical solutions, and the Clay statement (B)

`IsSolution` and `FeffermanB` below mention only functions on `ℝ × ℝ³`: no Fourier series.
-/

namespace NS

open Complex Finset Set Filter MeasureTheory
open scoped Topology ContDiff

/-! ## The statement in physical space -/

/-- smooth, `2π`-periodic, divergence free initial velocity -/
structure SmoothDatum (u0 : R3 → R3) : Prop where
  smooth : ContDiff ℝ ∞ u0
  periodic : ∀ x j, u0 (x + Pi.single j (2 * Real.pi)) = u0 x
  divfree : ∀ x, ∑ i, pd i (fun y => u0 y i) x = 0

/-- `(u, P)` is a smooth periodic solution of Navier–Stokes on `[0,∞) × ℝ³` from `u0` -/
structure IsSolution (ν : ℝ) (u0 : R3 → R3) (u : ℝ → R3 → R3) (P : ℝ → R3 → ℝ) : Prop where
  smooth_u : ContDiffOn ℝ ∞ (fun z : ℝ × R3 => u z.1 z.2) (Set.Ici 0 ×ˢ Set.univ)
  smooth_P : ContDiffOn ℝ ∞ (fun z : ℝ × R3 => P z.1 z.2) (Set.Ici 0 ×ˢ Set.univ)
  periodic_u : ∀ t, 0 ≤ t → ∀ x j, u t (x + Pi.single j (2 * Real.pi)) = u t x
  periodic_P : ∀ t, 0 ≤ t → ∀ x j, P t (x + Pi.single j (2 * Real.pi)) = P t x
  init : ∀ x, u 0 x = u0 x
  divfree : ∀ t, 0 ≤ t → ∀ x, ∑ i, pd i (fun y => u t y i) x = 0
  momentum : ∀ t, 0 ≤ t → ∀ x i,
    derivWithin (fun s => u s x i) (Set.Ici 0) t + ∑ j, u t x j * pd j (fun y => u t y i) x
      = ν * ∑ j, pd j (pd j (fun y => u t y i)) x - pd i (P t) x

/-- Statement (B) of the Clay problem (periodic, no force), with period `2π`.
**This is NOT proved here**; it is open. -/
def FeffermanB : Prop :=
  ∀ ν : ℝ, 0 < ν → ∀ u0 : R3 → R3, SmoothDatum u0 → ∃ u P, IsSolution ν u0 u P

/-! ## Decay of all moments, uniformly in time -/

lemma one_le_klen {p : K} (hp : p ≠ 0) : 1 ≤ klen p := by
  obtain ⟨i, hi⟩ := Function.ne_iff.1 hp
  refine le_trans ?_ (abs_le_klen p i)
  exact_mod_cast Int.one_le_abs hi

lemma uniform_decay (ν : ℝ) (hν : 0 < ν) (a0 : K → V)
    (small : 47 / 125 * ∑' p, ‖a0 p‖ / klen p < ν)
    (hs : ∀ n : ℕ, ∃ C, ∀ p, ‖a0 p‖ * W p ^ n ≤ C) (u : ℝ → K → V)
    (z : ∀ t, 0 ≤ t → u t 0 = 0)
    (wb : ∀ w : K → ℝ, (∀ p, 0 ≤ w p) → (∀ p, w (-p) = w p) → (∀ p q, w (p + q) ≤ w p * w q) →
        (Summable fun p => w p * ‖a0 p‖ / klen p) →
        47 / 125 * (∑' p, w p * ‖a0 p‖ / klen p) < ν →
        ∀ t, 0 ≤ t → ∀ Q : Finset K,
          ∑ p ∈ Q, w p * ‖u t p‖ / klen p ≤ ∑' p, w p * ‖a0 p‖ / klen p) :
    ∀ n : ℕ, ∃ C, 0 ≤ C ∧ ∀ t, 0 ≤ t → ∀ p, ‖u t p‖ * W p ^ n ≤ C := by
  intro n
  set m := n + 1 with hm
  set w : ℝ → K → ℝ := fun ε p => (1 + ε * klen p) ^ m with hw
  have base : ∀ ε, 0 ≤ ε → ∀ p, 0 ≤ 1 + ε * klen p := fun ε hε p =>
    add_nonneg zero_le_one (mul_nonneg hε (klen_nonneg _))
  -- a summable majorant
  obtain ⟨C, hC⟩ := hs (m + 6)
  have C0 : 0 ≤ C := le_trans (mul_nonneg (norm_nonneg _) (pow_nonneg (W_pos 0).le _)) (hC 0)
  set g : K → ℝ := fun p => C * (W p ^ 6)⁻¹ with hg
  have gs : Summable g := summW.mul_left C
  have maj : ∀ ε, 0 ≤ ε → ε ≤ 1 → ∀ p, w ε p * ‖a0 p‖ / klen p ≤ g p := by
    intro ε hε h1 p
    by_cases hp : p = 0
    · simp only [hp, klen_zero, div_zero]
      exact mul_nonneg C0 (inv_nonneg.2 (pow_nonneg (W_pos 0).le _))
    have k1 := one_le_klen hp
    refine (div_le_self (mul_nonneg (pow_nonneg (base ε hε p) _) (norm_nonneg _)) k1).trans ?_
    have le : w ε p ≤ W p ^ m :=
      pow_le_pow_left₀ (base ε hε p)
        (add_le_add_right (mul_le_of_le_one_left (klen_nonneg _) h1) 1) m
    refine (mul_le_mul_of_nonneg_right le (norm_nonneg _)).trans ?_
    simp only [hg]
    rw [← div_eq_mul_inv, le_div_iff₀ (pow_pos (W_pos p) _)]
    refine le_trans (le_of_eq ?_) (hC p)
    rw [pow_add]; ring
  have nn : ∀ ε, 0 ≤ ε → ∀ p, 0 ≤ w ε p * ‖a0 p‖ / klen p := fun ε hε p =>
    div_nonneg (mul_nonneg (pow_nonneg (base ε hε p) _) (norm_nonneg _)) (klen_nonneg _)
  -- the weighted norm tends to the unweighted one
  have lim : Tendsto (fun ε => ∑' p, w ε p * ‖a0 p‖ / klen p) (𝓝[>] 0)
      (𝓝 (∑' p, ‖a0 p‖ / klen p)) := by
    refine tendsto_tsum_of_dominated_convergence gs (fun p => ?_) ?_
    · have c : Continuous fun ε => w ε p * ‖a0 p‖ / klen p := by
        simp only [hw]; fun_prop
      have := c.tendsto 0
      simp only [hw, zero_mul, add_zero, one_pow, one_mul] at this
      exact this.mono_left nhdsWithin_le_nhds
    · filter_upwards [Ioo_mem_nhdsGT one_pos] with ε hε p
      rw [Real.norm_of_nonneg (nn ε hε.1.le p)]
      exact maj ε hε.1.le hε.2.le p
  have ev : ∀ᶠ ε in 𝓝[>] (0:ℝ), 47 / 125 * (∑' p, w ε p * ‖a0 p‖ / klen p) < ν :=
    (lim.const_mul (47 / 125)).eventually_lt_const small
  obtain ⟨ε, hsm, hε⟩ := (ev.and (Ioo_mem_nhdsGT one_pos)).exists
  have e0 : 0 < ε := hε.1
  have su : Summable fun p => w ε p * ‖a0 p‖ / klen p :=
    Summable.of_nonneg_of_le (nn ε e0.le) (maj ε e0.le hε.2.le) gs
  set X := ∑' p, w ε p * ‖a0 p‖ / klen p with hX
  have X0 : 0 ≤ X := tsum_nonneg (nn ε e0.le)
  refine ⟨2 ^ n * (X / ε ^ m), mul_nonneg (by positivity) (div_nonneg X0 (by positivity)),
    fun t ht p => ?_⟩
  by_cases hp : p = 0
  · rw [hp, z t ht, norm_zero, zero_mul]
    exact mul_nonneg (by positivity) (div_nonneg X0 (by positivity))
  have k1 := one_le_klen hp
  have k0 : 0 < klen p := one_pos.trans_le k1
  have h := wb (w ε) (fun p => pow_nonneg (base ε e0.le p) _)
    (fun p => by simp only [hw, klen_neg])
    (fun p q => by
      simp only [hw]
      rw [← mul_pow]
      refine pow_le_pow_left₀ (base ε e0.le _) ?_ m
      have := mul_le_mul_of_nonneg_left (klen_add_le p q) e0.le
      nlinarith [mul_nonneg (mul_nonneg e0.le (klen_nonneg p)) (mul_nonneg e0.le (klen_nonneg q))])
    su hsm t ht {p}
  rw [sum_singleton, ← hX, div_le_iff₀ k0] at h
  have low : (ε * klen p) ^ m ≤ w ε p :=
    pow_le_pow_left₀ (mul_nonneg e0.le k0.le) (le_add_of_nonneg_left zero_le_one) m
  have h2 := (mul_le_mul_of_nonneg_right low (norm_nonneg (u t p))).trans h
  have h3 : ‖u t p‖ * klen p ^ n ≤ X / ε ^ m := by
    rw [le_div_iff₀ (pow_pos e0 _)]
    refine le_of_mul_le_mul_right ?_ k0
    refine le_trans (le_of_eq ?_) h2
    rw [hm, mul_pow, pow_succ (klen p)]; ring
  have h4 : W p ^ n ≤ 2 ^ n * klen p ^ n := by
    rw [← mul_pow]
    exact pow_le_pow_left₀ (W_pos p).le (by unfold W; linarith) n
  refine (mul_le_mul_of_nonneg_left h4 (norm_nonneg _)).trans ?_
  refine le_trans (le_of_eq (by ring)) (mul_le_mul_of_nonneg_left h3 (by positivity : (0:ℝ) ≤ 2 ^ n))

/-! ## Time derivative of the modes -/

lemma hasDerivWithinAt_primitive' {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]
    [CompleteSpace E] {f : ℝ → E} (hf : ContinuousOn f (Set.Ici 0)) {t : ℝ} (ht : 0 ≤ t) :
    HasDerivWithinAt (fun s => ∫ x in (0:ℝ)..s, f x) (f t) (Set.Ici 0) t := by
  have hsub : uIcc 0 t ⊆ Set.Ici (0:ℝ) := by
    rw [Set.uIcc_of_le ht]; exact Icc_subset_Ici_self
  have hi : IntervalIntegrable f volume 0 t := (hf.mono hsub).intervalIntegrable
  rcases ht.lt_or_eq with h | h
  · refine (intervalIntegral.integral_hasDerivAt_right hi ?_ ?_).hasDerivWithinAt
    · exact (hf.mono Ioi_subset_Ici_self).stronglyMeasurableAtFilter isOpen_Ioi t h
    · exact hf.continuousAt (Ici_mem_nhds h)
  · subst h
    refine intervalIntegral.integral_hasDerivWithinAt_right hi (s := Set.Ici 0) (t := Set.Ioi 0) ?_ ?_
    · exact (hf.mono Ioi_subset_Ici_self).stronglyMeasurableAtFilter_nhdsWithin measurableSet_Ioi 0
    · exact (hf 0 Set.self_mem_Ici).mono Ioi_subset_Ici_self

/-- component families of a mode solution -/
def cu (u : ℝ → K → V) : Fin 3 → Fam := fun i t p => u t p i

lemma Nc_eq (u : ℝ → K → V) (r : ∀ i, Rap (cu u i)) {t : ℝ} (ht : 0 ≤ t) {E : ℝ}
    (hE : EBound (u t) E) (i : Fin 3) (p : K) :
    Nc (cu u) i t p = Ninf (u t) p i := by
  have sc : ∀ j l, Summable fun q => cu u j t q * cu u l t (p - q) := fun j l =>
    conv_summable (r j) (r l) ht p
  have comp : Ninf (u t) p i = ∑' q, term (u t) p q i := by
    unfold Ninf
    exact (EuclideanSpace.proj i : V →L[ℂ] ℂ).map_tsum (summable_term hE p)
  have pt : ∀ q, term (u t) p q i
      = (∑ j, (p j : ℂ) * (cu u j t q * cu u i t (p - q)))
        + ∑ j, ∑ l, (-((p i : ℂ) * mq j l p)) * (cu u j t q * cu u l t (p - q)) := by
    intro q
    have e : term (u t) p q i = dot (wv p) (u t q)
        * (u t (p - q) i - dot (wv p) (u t (p - q)) / (rdot (wv p) (wv p) : ℂ) * (wv p i : ℂ)) := by
      unfold term Pr
      simp
    rw [e, rdot_wv]
    simp only [dot, wv, cu, mq, Fin.sum_univ_three, Complex.ofReal_intCast]
    ring
  rw [comp, tsum_congr pt]
  unfold Nc NS.conv
  have s1 : ∀ j ∈ (univ : Finset (Fin 3)),
      Summable fun q => (p j : ℂ) * (cu u j t q * cu u i t (p - q)) := fun j _ =>
    (sc j i).mul_left _
  have s2 : ∀ j l, Summable fun q => (-((p i : ℂ) * mq j l p))
      * (cu u j t q * cu u l t (p - q)) := fun j l => (sc j l).mul_left _
  rw [Summable.tsum_add (summable_sum s1) (summable_sum fun j _ => summable_sum fun l _ => s2 j l),
    Summable.tsum_finsetSum s1,
    Summable.tsum_finsetSum fun j _ => summable_sum fun l _ => s2 j l]
  refine congrArg₂ (· + ·) (sum_congr rfl fun j _ => tsum_mul_left.symm) (sum_congr rfl fun j _ => ?_)
  rw [Summable.tsum_finsetSum fun l _ => s2 j l]
  exact sum_congr rfl fun l _ => tsum_mul_left.symm

lemma modes_der (ν : ℝ) (a0 : K → V) (u : ℝ → K → V) (M : Mild ν a0 u)
    (r : ∀ i, Rap (cu u i)) :
    (∀ k i, Sm k (cu u i)) ∧ ∀ i, Der (cu u i) (Fc ν (cu u) i) := by
  have s0 : ∀ i, Sm 0 (cu u i) := fun i =>
    ⟨r i, fun p => (EuclideanSpace.proj i : V →L[ℂ] ℂ).continuous.comp_continuousOn (M.cont p)⟩
  obtain ⟨E, hE⟩ := M.energy
  have der : ∀ i, Der (cu u i) (Fc ν (cu u) i) := by
    intro i p t ht
    set f : ℝ → V := fun s => -((ν * klen p ^ 2 : ℝ) • u s p) - I • Ninf (u s) p with hf
    have fi : ∀ s, 0 ≤ s → ∀ j, f s j = Fc ν (cu u) j s p := by
      intro s hs j
      unfold Fc
      rw [Nc_eq u r hs (hE s hs)]
      simp only [hf, cu, PiLp.sub_apply, PiLp.neg_apply, PiLp.smul_apply, Complex.real_smul,
        smul_eq_mul]
      ring
    have Fcont : ∀ j, ContinuousOn (fun s => Fc ν (cu u) j s p) (Set.Ici 0) := fun j =>
      (Sm_Fc (k := 0) ν s0 j).cont p
    have fc : ContinuousOn f (Set.Ici 0) := by
      have c : ContinuousOn (fun s => WithLp.toLp 2 fun j => Fc ν (cu u) j s p) (Set.Ici 0) :=
        (PiLp.continuous_toLp 2 _).comp_continuousOn (continuousOn_pi.2 Fcont)
      refine c.congr fun s hs => ?_
      ext j
      exact fi s hs j
    have eq : ∀ s ∈ Set.Ici (0:ℝ), cu u i s p = a0 p i + ∫ x in (0:ℝ)..s, Fc ν (cu u) i x p := by
      intro s (hs : 0 ≤ s)
      have sub : uIcc 0 s ⊆ Set.Ici (0:ℝ) := by
        rw [Set.uIcc_of_le hs]; exact Icc_subset_Ici_self
      have h := (EuclideanSpace.proj i : V →L[ℂ] ℂ).intervalIntegral_comp_comm
        (μ := volume) (a := 0) (b := s) (f := f) (fc.mono sub).intervalIntegrable
      have h2 : ∫ x in (0:ℝ)..s, f x i = ∫ x in (0:ℝ)..s, Fc ν (cu u) i x p :=
        intervalIntegral.integral_congr fun x hx => fi x (sub hx) i
      change u s p i = _
      rw [M.eq s hs p, PiLp.add_apply, ← h2]
      exact congrArg _ h.symm
    exact ((hasDerivWithinAt_primitive' (Fcont i) ht).const_add (a0 p i)).congr eq (eq t ht)
  refine ⟨fun k => ?_, der⟩
  induction k with
  | zero => exact s0
  | succ k ih => exact fun i => ⟨r i, _, der i, Sm_Fc ν ih i⟩

/-! ## The solution in physical space -/

lemma ec_periodic (p : K) (x : R3) (j : Fin 3) :
    ec p (x + Pi.single j (2 * Real.pi)) = ec p x := by
  unfold ec
  have : (∑ i, (p i : ℝ) * (x + Pi.single j (2 * Real.pi) : R3) i)
      = (∑ i, (p i : ℝ) * x i) + (p j : ℝ) * (2 * Real.pi) := by
    simp only [Pi.add_apply, mul_add, sum_add_distrib, Pi.single_apply, mul_ite, mul_zero,
      sum_ite_eq', Finset.mem_univ, ite_true]
  rw [this, Complex.ofReal_add, add_mul, Complex.exp_add]
  have h1 : Complex.exp ((((p j : ℝ) * (2 * Real.pi) : ℝ) : ℂ) * I) = 1 := by
    rw [← Complex.exp_int_mul_two_pi_mul_I (p j)]
    congr 1; push_cast; ring
  rw [h1, mul_one]

lemma Φ_periodic (c : Fam) (t : ℝ) (x : R3) (j : Fin 3) :
    Φ c (t, x + Pi.single j (2 * Real.pi)) = Φ c (t, x) :=
  tsum_congr fun p => by simp only [ec_periodic]

lemma conj_ec (p : K) (x : R3) : (starRingEnd ℂ) (ec p x) = ec (-p) x := by
  unfold ec
  rw [← Complex.exp_conj, map_mul, Complex.conj_ofReal, Complex.conj_I]
  congr 1
  simp

lemma Φ_im {c : Fam} {t : ℝ} (h : ∀ p, c t (-p) = (starRingEnd ℂ) (c t p)) (x : R3) :
    (Φ c (t, x)).im = 0 := by
  refine Complex.conj_eq_iff_im.1 ?_
  unfold Φ
  rw [Complex.conj_tsum, ← (Equiv.neg K).tsum_eq fun p => c t p * ec p x]
  exact tsum_congr fun p => by rw [map_mul, conj_ec, ← h]; rfl

/-- **Classical solution.** Rapidly decaying data below the threshold have a smooth solution on
`[0,∞) × ℝ³` with pressure, satisfying Navier–Stokes pointwise. -/
theorem classical_of_coeff (ν : ℝ) (hν : 0 < ν) (a0 : K → V) (D : Datum a0)
    (small : 47 / 125 * ∑' p, ‖a0 p‖ / klen p < ν)
    (hs : ∀ n : ℕ, ∃ C, ∀ p, ‖a0 p‖ * W p ^ n ≤ C)
    (u0 : R3 → R3) (h0 : ∀ x i, ∑' p, a0 p i * ec p x = (u0 x i : ℂ)) :
    ∃ u P, IsSolution ν u0 u P := by
  obtain ⟨u, h0u, hc, hsym, hX, hE, hY, heq, _, hW⟩ := global_solution ν hν a0 D small
  have gap : 0 < ν - 47 / 125 * ∑' p, ‖a0 p‖ / klen p := by linarith
  have M : Mild ν a0 u := by
    refine ⟨h0u, hc, fun t ht => (hsym t ht).1, ⟨∑' p, ‖a0 p‖ ^ 2, fun t ht Q => ?_⟩,
      ⟨∑' p, ‖a0 p‖ / klen p, fun t ht Q => ?_⟩, fun t ht => ?_, fun t ht p => (heq t ht p).2⟩
    · exact ((hE t ht).1.sum_le_tsum Q fun _ _ => sq_nonneg _).trans (hE t ht).2
    · exact ((hX t ht).1.sum_le_tsum Q fun _ _ =>
        div_nonneg (norm_nonneg _) (klen_nonneg _)).trans (hX t ht).2
    · refine ⟨(∑' p, ‖a0 p‖ / klen p) / (ν - 47 / 125 * ∑' p, ‖a0 p‖ / klen p), fun Q => ?_⟩
      rw [le_div_iff₀ gap, mul_comm]
      exact hY t ht Q
  have dec := uniform_decay ν hν a0 small hs u (fun t ht => (hsym t ht).1) hW
  have r : ∀ i, Rap (cu u i) := by
    intro i n
    obtain ⟨C, C0, h⟩ := dec n
    refine ⟨C, C0, fun t ht p => le_trans ?_ (h t ht p)⟩
    exact mul_le_mul_of_nonneg_right (PiLp.norm_apply_le (u t p) i) (pow_nonneg (W_pos p).le _)
  obtain ⟨sm, der⟩ := modes_der ν a0 u M r
  set c := cu u with hcdef
  have spr : ∀ k, Sm k (Pc c) := fun k => Sm_Pc (sm k)
  have real : ∀ i t, 0 ≤ t → ∀ x, (Φ (c i) (t, x)).im = 0 := by
    intro i t ht x
    refine Φ_im (fun p => ?_) x
    change u t (-p) i = _
    rw [(hsym t ht).2.1 p]; rfl
  refine ⟨fun t x i => (Φ (c i) (t, x)).re, fun t x => (Φ (Pc c) (t, x)).re,
    ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · exact contDiffOn_pi.2 fun i =>
      Complex.reCLM.contDiff.comp_contDiffOn (Φ_smooth fun k => sm k i)
  · exact Complex.reCLM.contDiff.comp_contDiffOn (Φ_smooth spr)
  · intro t _ x j; funext i; simp only [Φ_periodic]
  · intro t _ x j; simp only [Φ_periodic]
  · intro x; funext i
    have : Φ (c i) (0, x) = (u0 x i : ℂ) := by
      rw [← h0]
      exact tsum_congr fun p => by simp only [hcdef, cu, h0u]
    simp only [this, Complex.ofReal_re]
  · -- incompressibility
    intro t ht x
    have rd : ∀ i, Rap (dx i (c i)) := fun i => ((sm 0 i).dx i).rap
    simp only [fun i => pd_re_Φ (sm 1 i) ht i]
    rw [← Complex.re_sum, ← Φ_sum _ _ (fun i _ => rd i) ht]
    have z : (fun r p => ∑ i, dx i (c i) r p) t = fun _ => (0:ℂ) := by
      funext p
      have h := (hsym t ht).2.2 p
      simp only [dot, wv, Complex.ofReal_intCast] at h
      simp only [dx, hcdef, cu, Fin.sum_univ_three]
      linear_combination I * h
    have : Φ (fun r p => ∑ i, dx i (c i) r p) (t, x) = 0 := by
      unfold Φ
      rw [show (fun p => (∑ i, dx i (c i) t p) * ec p x) = fun _ => (0:ℂ) from
        funext fun p => by rw [show (∑ i, dx i (c i) t p) = 0 from congrFun z p, zero_mul], tsum_zero]
    rw [this, Complex.zero_re]
  · -- momentum
    intro t ht x i
    have rc : ∀ j, Rap (c j) := r
    have rF : Rap (Fc ν c i) := (Sm_Fc (k := 0) ν (sm 0) i).rap
    have cF : Cont (Fc ν c i) := (Sm_Fc (k := 0) ν (sm 0) i).cont
    have rdx : ∀ j l, Rap (dx j (c l)) := fun j l => ((sm 0 l).dx j).rap
    have rdd : ∀ j l, Rap (dx j (dx j (c l))) := fun j l => (((sm 0 l).dx j).dx j).rap
    have dtu : derivWithin (fun s => (Φ (c i) (s, x)).re) (Set.Ici 0) t = (Φ (Fc ν c i) (t, x)).re := by
      have h := Φ_dt (rc i) rF cF (der i) ht x
      have h' : HasDerivWithinAt (fun s => (Φ (c i) (s, x)).re) (Φ (Fc ν c i) (t, x)).re (Set.Ici 0) t :=
        Complex.reCLM.hasFDerivAt.comp_hasDerivWithinAt t h
      exact h'.derivWithin (uniqueDiffOn_Ici 0 t ht)
    have adv : ∀ j, (Φ (c j) (t, x)).re * (Φ (dx j (c i)) (t, x)).re
        = (Φ (conv (c j) (dx j (c i))) (t, x)).re := by
      intro j
      rw [← Φ_mul (rc j) (rdx j i) ht, Complex.mul_re, real j t ht, zero_mul, sub_zero]
    have lap : ∀ j, pd j (pd j (fun y => (Φ (c i) (t, y)).re)) x
        = (Φ (dx j (dx j (c i))) (t, x)).re := by
      intro j
      rw [pd_re_Φ (sm 1 i) ht j, pd_re_Φ ((sm 1 i).dx j) ht j]
    have gP : pd i (fun y => (Φ (Pc c) (t, y)).re) x = (Φ (dx i (Pc c)) (t, x)).re := by
      rw [pd_re_Φ (spr 1) ht i]
    change derivWithin (fun s => (Φ (c i) (s, x)).re) (Set.Ici 0) t
        + ∑ j, (Φ (c j) (t, x)).re * pd j (fun y => (Φ (c i) (t, y)).re) x
      = ν * ∑ j, pd j (pd j (fun y => (Φ (c i) (t, y)).re)) x
        - pd i (fun y => (Φ (Pc c) (t, y)).re) x
    simp only [fun j => pd_re_Φ (sm 1 i) ht j]
    rw [dtu]
    simp only [adv, fun j => pd_re_Φ ((sm 1 i).dx j) ht j]
    rw [pd_re_Φ (spr 1) ht i]
    have rA : Rap fun r p => ∑ j, conv (c j) (dx j (c i)) r p :=
      (Sm.sum (k := 0) _ _ fun j _ => (sm 0 j).conv ((sm 0 i).dx j)).rap
    have rL : Rap fun r p => ∑ j, dx j (dx j (c i)) r p :=
      (Sm.sum (k := 0) _ _ fun j _ => ((sm 0 i).dx j).dx j).rap
    have rP : Rap (dx i (Pc c)) := ((spr 0).dx i).rap
    have key : Φ (Fc ν c i) (t, x) + ∑ j, Φ (conv (c j) (dx j (c i))) (t, x)
          + Φ (dx i (Pc c)) (t, x)
        = (ν:ℂ) * ∑ j, Φ (dx j (dx j (c i))) (t, x) := by
      rw [← Φ_sum _ _ (fun j _ => (rc j).conv (rdx j i)) ht,
        ← Φ_sum _ _ (fun j _ => rdd j i) ht, ← Φ_add rF rA ht, ← Φ_add (rF.add rA) rP ht]
      unfold Φ
      rw [← tsum_mul_left]
      refine tsum_congr fun p => ?_
      dsimp only
      rw [← mul_assoc]
      congr 1
      -- the identity between Fourier coefficients
      have sc : ∀ j l, Summable fun q => c j t q * c l t (p - q) := fun j l =>
        conv_summable (rc j) (rc l) ht p
      have sd : ∀ j, Summable fun q => c j t q * dx j (c i) t (p - q) := fun j =>
        conv_summable (rc j) (rdx j i) ht p
      have A : ∑ j, conv (c j) (dx j (c i)) t p = I * ∑ j, (p j : ℂ) * conv (c j) (c i) t p := by
        unfold NS.conv
        rw [← Summable.tsum_finsetSum fun j _ => sd j, mul_sum]
        simp only [← tsum_mul_left]
        rw [← Summable.tsum_finsetSum fun j _ => ((sc j i).mul_left _).mul_left _]
        refine tsum_congr fun q => ?_
        have h := (hsym t ht).2.2 q
        simp only [dot, wv, Complex.ofReal_intCast] at h
        simp only [dx, hcdef, cu, Fin.sum_univ_three, Pi.sub_apply, Int.cast_sub]
        linear_combination (-I * u t (p - q) i) * h
      rw [A]
      have k2 : ((klen p ^ 2 : ℝ) : ℂ) = (p 0 : ℂ) ^ 2 + (p 1 : ℂ) ^ 2 + (p 2 : ℂ) ^ 2 := by
        rw [klen_sq3]; push_cast; ring
      have P1 : (∑ j, ∑ l, (-((p i : ℂ) * mq j l p)) * conv (c j) (c l) t p)
          = (p i : ℂ) * Pc c t p := by
        unfold Pc
        rw [mul_sum]
        refine sum_congr rfl fun j _ => ?_
        rw [mul_sum]
        exact sum_congr rfl fun l _ => by ring
      have L : ∑ j, dx j (dx j (c i)) t p = -((klen p ^ 2 : ℝ) : ℂ) * c i t p := by
        rw [k2]
        simp only [dx, Fin.sum_univ_three]
        linear_combination (((p 0 : ℂ) ^ 2 + (p 1 : ℂ) ^ 2 + (p 2 : ℂ) ^ 2) * c i t p) * I_sq
      rw [L]
      unfold Fc Nc
      rw [P1]
      unfold dx
      push_cast
      ring
    have := congrArg Complex.re key
    simp only [Complex.add_re, Complex.re_ofReal_mul, Complex.re_sum] at this
    simp only [Complex.re_sum]
    linarith

end NS

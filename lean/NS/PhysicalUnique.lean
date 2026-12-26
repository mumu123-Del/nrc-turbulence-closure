import NS.Clay
import NS.Unique

/-!
# Uniqueness of classical solutions in physical space, for data of any size

Two smooth periodic solutions of Navier–Stokes on `[0,∞) × ℝ³` with the same initial velocity
coincide.  No smallness.  The Fourier coefficients of a classical solution satisfy the mode
equations on every `[0,T]`, after which `uniqueness_on` applies.
-/

namespace NS

open Complex Finset Set Filter MeasureTheory UnitAddTorus
open scoped Topology ContDiff

attribute [local irreducible] ec klen

noncomputable section

local instance : MeasureSpace UnitAddCircle := ⟨AddCircle.haarAddCircle⟩
local instance : Measure.IsAddHaarMeasure (volume : Measure UnitAddCircle) :=
  inferInstanceAs (Measure.IsAddHaarMeasure AddCircle.haarAddCircle)
local instance : IsProbabilityMeasure (volume : Measure UnitAddCircle) :=
  inferInstanceAs (IsProbabilityMeasure AddCircle.haarAddCircle)

/-! ### jointly smooth periodic functions on `[0,∞) × ℝ³` -/

abbrev ST : Set (ℝ × R3) := Set.Ici 0 ×ˢ Set.univ

lemma ST_unique : UniqueDiffOn ℝ ST := (uniqueDiffOn_Ici 0).prod uniqueDiffOn_univ

lemma ST_mem {t : ℝ} (ht : 0 ≤ t) (x : R3) : ((t, x) : ℝ × R3) ∈ ST := ⟨ht, Set.mem_univ _⟩

structure JS (F : ℝ × R3 → ℂ) : Prop where
  smooth : ContDiffOn ℝ ∞ F ST
  per : ∀ t, 0 ≤ t → Per fun x => F (t, x)

def dX (j : Fin 3) (F : ℝ × R3 → ℂ) (z : ℝ × R3) : ℂ := fderivWithin ℝ F ST z (0, Pi.single j 1)
def dT (F : ℝ × R3 → ℂ) (z : ℝ × R3) : ℂ := fderivWithin ℝ F ST z (1, 0)

lemma JS.slice {F} (h : JS F) {t : ℝ} (ht : 0 ≤ t) : SP fun x => F (t, x) := by
  refine ⟨?_, h.per t ht⟩
  rw [← contDiffOn_univ]
  exact h.smooth.comp (contDiff_const.prodMk contDiff_id).contDiffOn fun y _ => ST_mem ht y

lemma JS.hasF {F} (h : JS F) {t : ℝ} (ht : 0 ≤ t) (y : R3) :
    HasFDerivWithinAt F (fderivWithin ℝ F ST (t, y)) ST (t, y) :=
  ((h.smooth.differentiableOn (by simp)) _ (ST_mem ht y)).hasFDerivWithinAt

lemma dX_eq {F} (h : JS F) (j : Fin 3) {t : ℝ} (ht : 0 ≤ t) (y : R3) :
    dX j F (t, y) = pd j (fun x => F (t, x)) y := by
  have g : HasFDerivWithinAt (fun z : R3 => (t, z)) (ContinuousLinearMap.inr ℝ ℝ R3) Set.univ y :=
    ((hasFDerivAt_const t y).prodMk (hasFDerivAt_id y)).hasFDerivWithinAt
  have c := (h.hasF ht y).comp y g fun z _ => ST_mem ht z
  rw [hasFDerivWithinAt_univ] at c
  have e : (fun x => F (t, x)) = F ∘ fun z : R3 => (t, z) := rfl
  unfold pd dX
  rw [e, c.fderiv]
  rfl

lemma dT_eq {F} (h : JS F) {t : ℝ} (ht : 0 ≤ t) (y : R3) :
    HasDerivWithinAt (fun s => F (s, y)) (dT F (t, y)) (Set.Ici 0) t := by
  have g : HasDerivWithinAt (fun s : ℝ => (s, y)) ((1:ℝ), (0:R3)) (Set.Ici 0) t :=
    (hasDerivWithinAt_id t _).prodMk (hasDerivWithinAt_const t _ y)
  exact (h.hasF ht y).comp_hasDerivWithinAt t g fun s hs => ST_mem hs y

lemma cd_partial {F} (h : JS F) (v : ℝ × R3) :
    ContDiffOn ℝ ∞ (fun z => fderivWithin ℝ F ST z v) ST := by
  have a : ContDiffOn ℝ ∞ (fderivWithin ℝ F ST) ST :=
    h.smooth.fderivWithin ST_unique (m := ∞) le_rfl
  exact a.clm_apply contDiffOn_const

lemma JS.dX {F} (h : JS F) (j : Fin 3) : JS (NS.dX j F) := by
  have s : ContDiffOn ℝ ∞ (NS.dX j F) ST := cd_partial h (0, Pi.single j 1)
  have pr : ∀ t, 0 ≤ t → Per fun x => NS.dX j F (t, x) := by
    intro t ht x k
    have e : (fun x => NS.dX j F (t, x)) = pd j (fun x => F (t, x)) := funext (dX_eq h j ht)
    rw [e]
    exact ((h.slice ht).pd j).per x k
  exact JS.mk s pr

lemma JS.dT {F} (h : JS F) : JS (NS.dT F) := by
  have s : ContDiffOn ℝ ∞ (NS.dT F) ST := cd_partial h (1, 0)
  have pr : ∀ t, 0 ≤ t → Per fun x => NS.dT F (t, x) := by
    intro t ht x k
    have a := (dT_eq h ht (x + Pi.single k (2 * Real.pi))).derivWithin (uniqueDiffOn_Ici 0 t ht)
    have b := (dT_eq h ht x).derivWithin (uniqueDiffOn_Ici 0 t ht)
    have c : derivWithin (fun s => F (s, x + Pi.single k (2 * Real.pi))) (Set.Ici 0) t
        = derivWithin (fun s => F (s, x)) (Set.Ici 0) t :=
      derivWithin_congr (fun s hs => h.per s hs x k) (h.per t ht x k)
    exact a.symm.trans (c.trans b)
  exact JS.mk s pr

lemma JS.bound {F} (h : JS F) (T : ℝ) :
    ∃ M, 0 ≤ M ∧ ∀ t ∈ Icc 0 T, ∀ θ, ‖lift (fun x => F (t, x)) θ‖ ≤ M := by
  set Q : Set (ℝ × R3) := Icc 0 T ×ˢ Set.pi Set.univ fun _ => Icc 0 (2 * Real.pi) with hQ
  have Qc : IsCompact Q := isCompact_Icc.prod (isCompact_univ_pi fun _ => isCompact_Icc)
  have sub : Q ⊆ ST := fun z hz => ⟨hz.1.1, Set.mem_univ _⟩
  obtain ⟨M, hM⟩ := Qc.exists_bound_of_continuousOn (h.smooth.continuousOn.mono sub)
  refine ⟨max M 0, le_max_right _ _, fun t ht θ => le_trans (hM _ ⟨ht, fun i _ => ?_⟩)
    (le_max_left _ _)⟩
  have m := (AddCircle.equivIco (1:ℝ) 0 (θ i)).2
  have m2 := m.2.trans_eq (zero_add (1:ℝ))
  have p := Real.pi_pos
  exact ⟨mul_nonneg (by positivity) m.1, by nlinarith [m.1]⟩

/-- Fourier coefficients decay rapidly, uniformly on `[0,T]` -/
lemma JS.decay {F} (h : JS F) (T : ℝ) (n : ℕ) :
    ∃ C, 0 ≤ C ∧ ∀ t ∈ Icc 0 T, ∀ p, ‖coef (fun x => F (t, x)) p‖ * W p ^ n ≤ C := by
  have it : ∀ j : Fin 3, ∀ m : ℕ, ∃ G, JS G ∧ ∀ t, 0 ≤ t → ∀ p,
      coef (fun x => G (t, x)) p = (I * (p j : ℂ)) ^ m * coef (fun x => F (t, x)) p := by
    intro j m
    induction m with
    | zero => exact ⟨F, h, fun t _ p => by simp⟩
    | succ m ih =>
      obtain ⟨G, sg, hg⟩ := ih
      refine ⟨NS.dX j G, sg.dX j, fun t ht p => ?_⟩
      have e : (fun x => NS.dX j G (t, x)) = pd j (fun x => G (t, x)) :=
        funext fun x => dX_eq sg j ht x
      rw [e, coef_pd (sg.slice ht), hg t ht, pow_succ]; ring
  choose G sg hg using fun j => it j n
  choose M M0 hM using fun j => (sg j).bound T
  obtain ⟨B, B0, hB⟩ := h.bound T
  have S0 : 0 ≤ ∑ j, M j := sum_nonneg fun j _ => M0 j
  refine ⟨B + 4 ^ n * ∑ j, M j, add_nonneg B0 (mul_nonneg (by positivity) S0), fun t ht p => ?_⟩
  by_cases hp : p = 0
  · have : W p = 1 := by unfold W; rw [hp, klen_zero, add_zero]
    rw [this, one_pow, mul_one]
    exact (coef_bound (hB t ht) p).trans (le_add_of_nonneg_right (mul_nonneg (by positivity) S0))
  obtain ⟨j, _, hj⟩ := Finset.exists_max_image univ (fun i => |(p i : ℝ)|) univ_nonempty
  have k1 := one_le_klen hp
  have kj : klen p ≤ 3 * |(p j : ℝ)| := by
    have a0 := abs_nonneg (p j : ℝ)
    have sq : ∀ i, (p i : ℝ) ^ 2 ≤ |(p j : ℝ)| ^ 2 := fun i => by
      rw [← sq_abs]
      exact pow_le_pow_left₀ (abs_nonneg _) (hj i (mem_univ _)) 2
    have : klen p ^ 2 ≤ (3 * |(p j : ℝ)|) ^ 2 := by
      rw [klen_sq3]; nlinarith [sq 0, sq 1, sq 2, sq_nonneg |(p j : ℝ)|]
    exact (pow_le_pow_iff_left₀ (klen_nonneg _) (by positivity) two_ne_zero).1 this
  have Wj : W p ≤ 4 * |(p j : ℝ)| := by
    have : 1 ≤ |(p j : ℝ)| := by
      have : p j ≠ 0 := fun h0 => by
        rw [h0, Int.cast_zero, abs_zero] at kj; linarith
      exact_mod_cast Int.one_le_abs this
    unfold W; linarith
  have bj : |(p j : ℝ)| ^ n * ‖coef (fun x => F (t, x)) p‖ ≤ M j := by
    have := coef_bound (hM j t ht) p
    rwa [hg j t ht.1 p, norm_mul, norm_pow, norm_mul, Complex.norm_I, one_mul,
      Complex.norm_intCast] at this
  calc ‖coef (fun x => F (t, x)) p‖ * W p ^ n
      ≤ ‖coef (fun x => F (t, x)) p‖ * (4 * |(p j : ℝ)|) ^ n :=
        mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (W_pos p).le Wj n) (norm_nonneg _)
    _ = 4 ^ n * (|(p j : ℝ)| ^ n * ‖coef (fun x => F (t, x)) p‖) := by rw [mul_pow]; ring
    _ ≤ 4 ^ n * ∑ i, M i := mul_le_mul_of_nonneg_left
        (bj.trans (single_le_sum (fun i _ => M0 i) (mem_univ j))) (by positivity)
    _ ≤ B + 4 ^ n * ∑ i, M i := le_add_of_nonneg_left B0

/-! ### linearity of `coef` -/

lemma coef_int {f : R3 → ℂ} (h : SP f) (p : K) :
    Integrable fun θ => mFourier (-p) θ • lift f θ :=
  (((mFourier (-p)).continuous).smul
    (lift_cont h.per h.smooth.continuous)).integrable_of_hasCompactSupport
      (HasCompactSupport.of_compactSpace _)

lemma SP.add {f g : R3 → ℂ} (hf : SP f) (hg : SP g) : SP fun x => f x + g x :=
  ⟨hf.smooth.add hg.smooth, fun x j => by simp only [hf.per x j, hg.per x j]⟩
lemma SP.sub {f g : R3 → ℂ} (hf : SP f) (hg : SP g) : SP fun x => f x - g x :=
  ⟨hf.smooth.sub hg.smooth, fun x j => by simp only [hf.per x j, hg.per x j]⟩
lemma SP.mul {f g : R3 → ℂ} (hf : SP f) (hg : SP g) : SP fun x => f x * g x :=
  ⟨hf.smooth.mul hg.smooth, fun x j => by simp only [hf.per x j, hg.per x j]⟩
lemma SP.cmul {f : R3 → ℂ} (hf : SP f) (c : ℂ) : SP fun x => c * f x :=
  ⟨contDiff_const.mul hf.smooth, fun x j => by simp only [hf.per x j]⟩
lemma SP.sum {f : Fin 3 → R3 → ℂ} (hf : ∀ i, SP (f i)) : SP fun x => ∑ i, f i x :=
  ⟨ContDiff.sum fun i _ => (hf i).smooth, fun x j => by simp only [(hf _).per x j]⟩

lemma coef_add {f g : R3 → ℂ} (hf : SP f) (hg : SP g) (p : K) :
    coef (fun x => f x + g x) p = coef f p + coef g p := by
  unfold coef mFourierCoeff
  rw [← integral_add (coef_int hf p) (coef_int hg p)]
  exact integral_congr_ae (Eventually.of_forall fun θ => smul_add _ _ _)

lemma coef_sub {f g : R3 → ℂ} (hf : SP f) (hg : SP g) (p : K) :
    coef (fun x => f x - g x) p = coef f p - coef g p := by
  unfold coef mFourierCoeff
  rw [← integral_sub (coef_int hf p) (coef_int hg p)]
  exact integral_congr_ae (Eventually.of_forall fun θ => smul_sub _ _ _)

lemma coef_cmul (f : R3 → ℂ) (c : ℂ) (p : K) : coef (fun x => c * f x) p = c * coef f p := by
  unfold coef mFourierCoeff
  rw [← smul_eq_mul c, ← integral_smul]
  refine integral_congr_ae (Eventually.of_forall fun θ => ?_)
  change mFourier (-p) θ • (c * lift f θ) = c • (mFourier (-p) θ • lift f θ)
  simp only [smul_eq_mul]; ring

lemma coef_sum {f : Fin 3 → R3 → ℂ} (hf : ∀ i, SP (f i)) (p : K) :
    coef (fun x => ∑ i, f i x) p = ∑ i, coef (f i) p := by
  unfold coef mFourierCoeff
  rw [← integral_finsetSum _ fun i _ => coef_int (hf i) p]
  exact integral_congr_ae (Eventually.of_forall fun θ => smul_sum)

lemma lift_series {f : R3 → ℂ} (h : SP f) (θ : Torus3) :
    HasSum (fun q => coef f q * mFourier q θ) (lift f θ) := by
  set F : C(Torus3, ℂ) := ⟨lift f, lift_cont h.per h.smooth.continuous⟩ with hF
  have su : Summable (mFourierCoeff (F : Torus3 → ℂ)) := coef_summable h
  exact (hasSum_mFourier_series_of_summable su).mapL (ContinuousMap.evalCLM ℂ θ)

/-- convolution theorem -/
lemma coef_mul {g h : R3 → ℂ} (hg : SP g) (hh : SP h) (p : K) :
    coef (fun x => g x * h x) p = ∑' q, coef g q * coef h (p - q) := by
  obtain ⟨M, M0, hM⟩ := torus_bound hh.per hh.smooth.continuous
  set G : K → Torus3 → ℂ := fun q θ => coef g q * (mFourier q θ * (mFourier (-p) θ * lift h θ))
    with hG
  have Gc : ∀ q, Continuous (G q) := fun q => continuous_const.mul
    ((mFourier q).continuous.mul ((mFourier (-p)).continuous.mul
      (lift_cont hh.per hh.smooth.continuous)))
  have Gi : ∀ q, Integrable (G q) := fun q =>
    (Gc q).integrable_of_hasCompactSupport (HasCompactSupport.of_compactSpace _)
  have Gn : ∀ q θ, ‖G q θ‖ ≤ ‖coef g q‖ * M := by
    intro q θ
    simp only [hG, norm_mul]
    refine mul_le_mul_of_nonneg_left ?_ (norm_nonneg _)
    refine (mul_le_of_le_one_left (by positivity) (norm_mF _ _)).trans ?_
    exact (mul_le_of_le_one_left (norm_nonneg _) (norm_mF _ _)).trans (hM θ)
  have Gs : Summable fun q => ∫ θ, ‖G q θ‖ := by
    refine Summable.of_nonneg_of_le (fun q => integral_nonneg fun _ => norm_nonneg _)
      (fun q => ?_) ((coef_summable hg).norm.mul_right M)
    refine (integral_mono (Gi q).norm (integrable_const _) (Gn q)).trans_eq ?_
    simp
  have H := integral_tsum_of_summable_integral_norm Gi Gs
  have e1 : ∀ q, ∫ θ, G q θ = coef g q * coef h (p - q) := by
    intro q
    simp only [hG]
    rw [integral_const_mul]
    congr 1
    refine integral_congr_ae (Eventually.of_forall fun θ => ?_)
    change mFourier q θ * (mFourier (-p) θ * lift h θ) = mFourier (-(p - q)) θ • lift h θ
    rw [smul_eq_mul, ← mul_assoc, ← mFourier_add]
    congr 3
    abel
  rw [← tsum_congr e1, H]
  unfold coef mFourierCoeff
  refine integral_congr_ae (Eventually.of_forall fun θ => ?_)
  change mFourier (-p) θ • (lift g θ * lift h θ) = ∑' q, G q θ
  have s := (lift_series hg θ).mul_right (mFourier (-p) θ * lift h θ)
  have s' : HasSum (fun q => G q θ) (lift g θ * (mFourier (-p) θ * lift h θ)) := by
    refine s.congr_fun fun q => ?_
    simp only [hG]; unfold coef; ring
  rw [s'.tsum_eq, smul_eq_mul]; ring

/-! ### time integration of the coefficients -/

lemma coef_ftc {F} (h : JS F) {t : ℝ} (ht : 0 ≤ t) (p : K) :
    coef (fun x => F (t, x)) p = coef (fun x => F (0, x)) p
      + ∫ s in (0:ℝ)..t, coef (fun x => dT F (s, x)) p := by
  have d := h.dT
  set G : ℝ → Torus3 → ℂ := fun s θ => lift (fun x => dT F (max s 0, x)) θ with hG
  have Gc : Continuous fun z : ℝ × Torus3 => G z.1 z.2 := by
    have q : IsOpenQuotientMap qm :=
      IsOpenQuotientMap.piMap fun _ : Fin 3 => QuotientAddGroup.isOpenQuotientMap_mk
    refine (IsOpenQuotientMap.id.prodMap q).isQuotientMap.continuous_iff.2 ?_
    have e : ((fun z : ℝ × Torus3 => G z.1 z.2) ∘ Prod.map id qm)
        = fun z : ℝ × R3 => dT F (max z.1 0, (2 * Real.pi) • z.2) := by
      funext z
      exact lift_qm (d.per _ (le_max_right _ _)) z.2
    rw [e]
    exact d.smooth.continuousOn.comp_continuous
      ((continuous_fst.max continuous_const).prodMk (continuous_snd.const_smul (2 * Real.pi)))
      fun z => ST_mem (le_max_right _ _) _
  have pt : ∀ θ, lift (fun x => F (t, x)) θ - lift (fun x => F (0, x)) θ
      = ∫ s in (0:ℝ)..t, G s θ := by
    intro θ
    set x : R3 := fun i => 2 * Real.pi * (AddCircle.equivIco (1:ℝ) 0 (θ i) : ℝ) with hx
    have c : ContinuousOn (fun s => F (s, x)) (Icc 0 t) :=
      h.smooth.continuousOn.comp (Continuous.prodMk_left x).continuousOn
        fun s hs => ST_mem hs.1 x
    have der : ∀ s ∈ Ioo 0 t, HasDerivAt (fun s => F (s, x)) (dT F (s, x)) s := fun s hs =>
      (dT_eq h hs.1.le x).hasDerivAt (Ici_mem_nhds hs.1)
    have ci : IntervalIntegrable (fun s => dT F (s, x)) volume 0 t := by
      refine ContinuousOn.intervalIntegrable ?_
      rw [Set.uIcc_of_le ht]
      exact d.smooth.continuousOn.comp (Continuous.prodMk_left x).continuousOn
        fun s hs => ST_mem hs.1 x
    change F (t, x) - F (0, x) = _
    rw [← intervalIntegral.integral_eq_sub_of_hasDerivAt_of_le ht c der ci]
    refine intervalIntegral.integral_congr fun s hs => ?_
    rw [Set.uIcc_of_le ht] at hs
    change dT F (s, x) = dT F (max s 0, x)
    rw [max_eq_left hs.1]
  set H : ℝ → Torus3 → ℂ := fun s θ => mFourier (-p) θ • G s θ with hH
  have Hc : Continuous (Function.uncurry H) :=
    ((mFourier (-p)).continuous.comp continuous_snd).smul Gc
  have Hi : Integrable (Function.uncurry H)
      ((volume.restrict (uIoc 0 t)).prod (volume : Measure Torus3)) := by
    have a : IntegrableOn (Function.uncurry H) (uIcc 0 t ×ˢ Set.univ)
        ((volume : Measure ℝ).prod (volume : Measure Torus3)) :=
      Hc.continuousOn.integrableOn_compact (isCompact_uIcc.prod isCompact_univ)
    have b := a.mono_set (Set.prod_mono (uIoc_subset_uIcc (a := 0) (b := t)) Subset.rfl)
    unfold IntegrableOn at b
    rwa [← Measure.prod_restrict, Measure.restrict_univ] at b
  have sw := intervalIntegral_integral_swap Hi
  have i0 := coef_int (h.slice ht) p
  have i1 := coef_int (h.slice le_rfl) p
  have rhs : (∫ s in (0:ℝ)..t, coef (fun x => dT F (s, x)) p) = ∫ s in (0:ℝ)..t, ∫ θ, H s θ := by
    refine intervalIntegral.integral_congr fun s hs => ?_
    rw [Set.uIcc_of_le ht] at hs
    change coef (fun x => dT F (s, x)) p = ∫ θ, mFourier (-p) θ • lift (fun x => dT F (max s 0, x)) θ
    rw [max_eq_left hs.1]
    rfl
  rw [rhs, sw, ← sub_eq_iff_eq_add']
  unfold coef mFourierCoeff
  rw [← integral_sub i0 i1]
  refine integral_congr_ae (Eventually.of_forall fun θ => ?_)
  simp only [hH]
  rw [← smul_sub, pt θ, intervalIntegral.integral_smul]

lemma coef_time_cont {F} (h : JS F) (p : K) :
    ContinuousOn (fun s => coef (fun x => F (s, x)) p) (Set.Ici 0) := by
  set G : ℝ → Torus3 → ℂ := fun s θ => lift (fun x => F (max s 0, x)) θ with hG
  have Gc : Continuous fun z : ℝ × Torus3 => G z.1 z.2 := by
    have q : IsOpenQuotientMap qm :=
      IsOpenQuotientMap.piMap fun _ : Fin 3 => QuotientAddGroup.isOpenQuotientMap_mk
    refine (IsOpenQuotientMap.id.prodMap q).isQuotientMap.continuous_iff.2 ?_
    have e : ((fun z : ℝ × Torus3 => G z.1 z.2) ∘ Prod.map id qm)
        = fun z : ℝ × R3 => F (max z.1 0, (2 * Real.pi) • z.2) := by
      funext z
      exact lift_qm (h.per _ (le_max_right _ _)) z.2
    rw [e]
    exact h.smooth.continuousOn.comp_continuous
      ((continuous_fst.max continuous_const).prodMk (continuous_snd.const_smul (2 * Real.pi)))
      fun z => ST_mem (le_max_right _ _) _
  have c : Continuous fun s => ∫ θ in Set.univ, mFourier (-p) θ • G s θ :=
    continuous_parametric_integral_of_continuous
      (((mFourier (-p)).continuous.comp continuous_snd).smul Gc) isCompact_univ
  refine c.continuousOn.congr fun s (hs : 0 ≤ s) => ?_
  rw [Measure.restrict_univ]
  change coef (fun x => F (s, x)) p = ∫ θ, mFourier (-p) θ • lift (fun x => F (max s 0, x)) θ
  rw [max_eq_left hs]
  rfl

/-- a smooth periodic field on `[0,∞) × ℝ³` which solves the momentum equation up to time `σ` -/
structure IsSolUpto (ν : ℝ) (u0 : R3 → R3) (u : ℝ → R3 → R3) (P : ℝ → R3 → ℝ) (σ : ℝ) : Prop where
  smooth_u : ContDiffOn ℝ ∞ (fun z : ℝ × R3 => u z.1 z.2) (Set.Ici 0 ×ˢ Set.univ)
  smooth_P : ContDiffOn ℝ ∞ (fun z : ℝ × R3 => P z.1 z.2) (Set.Ici 0 ×ˢ Set.univ)
  periodic_u : ∀ t, 0 ≤ t → ∀ x j, u t (x + Pi.single j (2 * Real.pi)) = u t x
  periodic_P : ∀ t, 0 ≤ t → ∀ x j, P t (x + Pi.single j (2 * Real.pi)) = P t x
  init : ∀ x, u 0 x = u0 x
  divfree : ∀ t, 0 ≤ t → ∀ x, ∑ i, pd i (fun y => u t y i) x = 0
  momentum : ∀ t, 0 ≤ t → t ≤ σ → ∀ x i,
    derivWithin (fun s => u s x i) (Set.Ici 0) t + ∑ j, u t x j * pd j (fun y => u t y i) x
      = ν * ∑ j, pd j (pd j (fun y => u t y i)) x - pd i (P t) x

lemma IsSolution.upto {ν : ℝ} {u0 : R3 → R3} {u : ℝ → R3 → R3} {P : ℝ → R3 → ℝ}
    (S : IsSolution ν u0 u P) (σ : ℝ) : IsSolUpto ν u0 u P σ :=
  ⟨S.smooth_u, S.smooth_P, S.periodic_u, S.periodic_P, S.init, S.divfree,
    fun t ht _ => S.momentum t ht⟩

lemma IsSolUpto.boost {ν σ : ℝ} {v0 : R3 → R3} {v : ℝ → R3 → R3} {P : ℝ → R3 → ℝ}
    (S : IsSolUpto ν v0 v P σ) (m : R3) :
    IsSolUpto ν (fun x => m + v0 x) (fun t x => m + v t (x - t • m)) (fun t x => P t (x - t • m)) σ := by
  set A : ℝ × R3 → ℝ × R3 := fun z => (z.1, z.2 - z.1 • m) with hA
  have As : ContDiff ℝ ∞ A := contDiff_fst.prodMk (contDiff_snd.sub (contDiff_fst.smul contDiff_const))
  have maps : Set.MapsTo A (Set.Ici 0 ×ˢ Set.univ) (Set.Ici 0 ×ˢ Set.univ) := fun z hz =>
    ⟨hz.1, Set.mem_univ _⟩
  have mem : ∀ t, 0 ≤ t → ∀ y : R3, ((t, y) : ℝ × R3) ∈ Set.Ici (0:ℝ) ×ˢ (Set.univ : Set R3) :=
    fun t ht y => ⟨ht, Set.mem_univ _⟩
  -- the spatial slices are smooth
  have slice : ∀ t, 0 ≤ t → ∀ i, Differentiable ℝ fun y => v t y i := by
    intro t ht i
    have h : ContDiff ℝ ∞ fun y => v t y := by
      rw [← contDiffOn_univ]
      exact S.smooth_u.comp (contDiff_const.prodMk contDiff_id).contDiffOn fun y _ => mem t ht y
    exact ((contDiff_pi.1 h) i).differentiable (by simp)
  have pdv : ∀ t, 0 ≤ t → ∀ i j x,
      pd j (fun y => m i + v t (y - t • m) i) x = pd j (fun y => v t y i) (x - t • m) := by
    intro t _ i j x
    unfold NS.pd
    rw [fderiv_const_add, fderiv_comp_sub (𝕜 := ℝ) (f := fun w => v t w i) (x := x) (t • m)]
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · exact contDiffOn_const.add (S.smooth_u.comp As.contDiffOn maps)
  · exact S.smooth_P.comp As.contDiffOn maps
  · intro t ht x j
    have : x + Pi.single j (2 * Real.pi) - t • m = (x - t • m) + Pi.single j (2 * Real.pi) := by abel
    simp only [this, S.periodic_u t ht]
  · intro t ht x j
    have : x + Pi.single j (2 * Real.pi) - t • m = (x - t • m) + Pi.single j (2 * Real.pi) := by abel
    simp only [this, S.periodic_P t ht]
  · intro x
    simp only [zero_smul, sub_zero, S.init]
  · intro t ht x
    simp only [Pi.add_apply, pdv t ht]
    exact S.divfree t ht _
  · intro t ht htσ x i
    set y := x - t • m with hy
    simp only [Pi.add_apply]
    have pdd : ∀ j, pd j (pd j (fun z => m i + v t (z - t • m) i)) x
        = pd j (pd j (fun z => v t z i)) y := by
      intro j
      have e : pd j (fun z => m i + v t (z - t • m) i)
          = fun z => pd j (fun w => v t w i) (z - t • m) := funext fun z => pdv t ht i j z
      rw [e]
      unfold NS.pd
      rw [fderiv_comp_sub (𝕜 := ℝ) (f := fun w => fderiv ℝ (fun w => v t w i) w (Pi.single j 1))
        (x := x) (t • m)]
    have gP : pd i (fun z => P t (z - t • m)) x = pd i (P t) y := by
      unfold NS.pd
      rw [fderiv_comp_sub (𝕜 := ℝ) (f := P t) (x := x) (t • m)]
    simp only [pdv t ht, ← hy, pdd, gP]
    -- the time derivative in the moving frame
    set G : ℝ × R3 → ℝ := fun z => v z.1 z.2 i with hG
    have Gs : ContDiffOn ℝ ∞ G (Set.Ici 0 ×ˢ Set.univ) := contDiffOn_pi.1 S.smooth_u i
    have F : HasFDerivWithinAt G (fderivWithin ℝ G (Set.Ici 0 ×ˢ Set.univ) (t, y))
        (Set.Ici 0 ×ˢ Set.univ) (t, y) :=
      ((Gs.differentiableOn (by simp)) _ (mem t ht y)).hasFDerivWithinAt
    set L := fderivWithin ℝ G (Set.Ici 0 ×ˢ Set.univ) (t, y) with hL
    have uq := uniqueDiffOn_Ici (0:ℝ) t ht
    have dt : derivWithin (fun s => v s y i) (Set.Ici 0) t = L (1, 0) := by
      have g : HasDerivWithinAt (fun s : ℝ => (s, y)) ((1:ℝ), (0:R3)) (Set.Ici 0) t :=
        (hasDerivWithinAt_id t _).prodMk (hasDerivWithinAt_const t _ y)
      exact (F.comp_hasDerivWithinAt t g fun s hs => mem s hs y).derivWithin uq
    have dm : derivWithin (fun s => m i + v s (x - s • m) i) (Set.Ici 0) t = L (1, -m) := by
      have l : HasDerivWithinAt (fun s : ℝ => x - s • m) (-m) (Set.Ici 0) t := by
        simpa using (((hasDerivAt_id t).smul_const m).const_sub x).hasDerivWithinAt
      have g : HasDerivWithinAt (fun s : ℝ => (s, x - s • m)) ((1:ℝ), -m) (Set.Ici 0) t :=
        (hasDerivWithinAt_id t _).prodMk l
      have F' : HasFDerivWithinAt G L (Set.Ici 0 ×ˢ Set.univ) ((fun s : ℝ => (s, x - s • m)) t) := F
      exact ((F'.comp_hasDerivWithinAt t g fun s hs => mem s hs _).const_add (m i)).derivWithin uq
    have dsp : L (0, m) = ∑ j, m j * pd j (fun z => v t z i) y := by
      have g : HasFDerivWithinAt (fun z : R3 => (t, z)) (ContinuousLinearMap.inr ℝ ℝ R3) Set.univ y :=
        ((hasFDerivAt_const t y).prodMk (hasFDerivAt_id y)).hasFDerivWithinAt
      have c := F.comp y g fun z _ => mem t ht z
      rw [hasFDerivWithinAt_univ] at c
      have c' : fderiv ℝ (fun z => v t z i) y = L.comp (ContinuousLinearMap.inr ℝ ℝ R3) := c.fderiv
      have em : m = ∑ j, m j • (Pi.single j 1 : R3) := by
        funext k; simp [Pi.single_apply]
      have : L (0, m) = fderiv ℝ (fun z => v t z i) y m := by rw [c']; rfl
      rw [this]
      conv_lhs => arg 2; rw [em]
      rw [map_sum]
      exact sum_congr rfl fun j _ => by rw [map_smul]; rfl
    have split : L (1, -m) = L (1, 0) - L (0, m) := by
      rw [← map_sub]; congr 1; simp
    have M := S.momentum t ht htσ y i
    rw [dt] at M
    rw [dm, split, dsp]
    simp only [add_mul, sum_add_distrib]
    linarith

/-! ### the Fourier coefficients of a classical solution -/

def Uc (u : ℝ → R3 → R3) (i : Fin 3) (z : ℝ × R3) : ℂ := (u z.1 z.2 i : ℂ)
def Qc (P : ℝ → R3 → ℝ) (z : ℝ × R3) : ℂ := (P z.1 z.2 : ℂ)

def am (u : ℝ → R3 → R3) (t : ℝ) (p : K) : V := uhat (u t) p

lemma am_apply (u : ℝ → R3 → R3) (t : ℝ) (p : K) (i : Fin 3) :
    am u t p i = coef (fun x => Uc u i (t, x)) p := rfl

section
variable {ν σ : ℝ} {u0 : R3 → R3} {u : ℝ → R3 → R3} {P : ℝ → R3 → ℝ}

lemma IsSolUpto.jsU (S : IsSolUpto ν u0 u P σ) (i : Fin 3) : JS (Uc u i) :=
  ⟨Complex.ofRealCLM.contDiff.comp_contDiffOn (contDiffOn_pi.1 S.smooth_u i),
    fun t ht x j => by simp only [Uc, S.periodic_u t ht]⟩

lemma IsSolUpto.jsP (S : IsSolUpto ν u0 u P σ) : JS (Qc P) :=
  ⟨Complex.ofRealCLM.contDiff.comp_contDiffOn S.smooth_P,
    fun t ht x j => by simp only [Qc, S.periodic_P t ht]⟩

lemma pd_ofReal (f : R3 → ℝ) (j : Fin 3) (x : R3) (hf : DifferentiableAt ℝ f x) :
    pd j (fun y => (f y : ℂ)) x = ((pd j f x : ℝ) : ℂ) := by
  have h : HasFDerivAt (fun y => (f y : ℂ)) (Complex.ofRealCLM.comp (fderiv ℝ f x)) x :=
    Complex.ofRealCLM.hasFDerivAt.comp x hf.hasFDerivAt
  unfold pd
  rw [h.fderiv]
  rfl

lemma IsSolUpto.sliceR (S : IsSolUpto ν u0 u P σ) {t : ℝ} (ht : 0 ≤ t) (i : Fin 3) :
    ContDiff ℝ ∞ fun y => u t y i := by
  rw [← contDiffOn_univ]
  exact (contDiffOn_pi.1 S.smooth_u i).comp (contDiff_const.prodMk contDiff_id).contDiffOn
    fun y _ => ST_mem ht y

lemma IsSolUpto.sliceP (S : IsSolUpto ν u0 u P σ) {t : ℝ} (ht : 0 ≤ t) :
    ContDiff ℝ ∞ fun y => P t y := by
  rw [← contDiffOn_univ]
  exact S.smooth_P.comp (contDiff_const.prodMk contDiff_id).contDiffOn fun y _ => ST_mem ht y

/-- the momentum equation, complexified and solved for `∂ₜ` -/
lemma IsSolUpto.momentumC (S : IsSolUpto ν u0 u P σ) {t : ℝ} (ht : 0 ≤ t) (htσ : t ≤ σ) (i : Fin 3) (x : R3) :
    dT (Uc u i) (t, x) = (ν : ℂ) * (∑ j, pd j (pd j fun y => Uc u i (t, y)) x)
      - pd i (fun y => Qc P (t, y)) x
      - ∑ j, Uc u j (t, x) * pd j (fun y => Uc u i (t, y)) x := by
  have d1 : ∀ j y, pd j (fun z => (u t z i : ℂ)) y = ((pd j (fun z => u t z i) y : ℝ) : ℂ) :=
    fun j y => pd_ofReal _ j y ((S.sliceR ht i).differentiable (by simp) y)
  have sd : ∀ j, ContDiff ℝ ∞ (pd j fun z => u t z i) := fun j => by
    have e : pd j (fun z => u t z i)
        = fun y => fderiv ℝ (fun z => u t z i) y (Pi.single j 1) := by
      funext y; unfold pd; rfl
    rw [e]
    exact ((S.sliceR ht i).fderiv_right (m := ∞) (by simp)).clm_apply contDiff_const
  have d2 : ∀ j, pd j (pd j fun y => (u t y i : ℂ)) x
      = ((pd j (pd j fun y => u t y i) x : ℝ) : ℂ) := by
    intro j
    have e : (pd j fun y => (u t y i : ℂ)) = fun y => ((pd j (fun z => u t z i) y : ℝ) : ℂ) :=
      funext (d1 j)
    rw [e]
    exact pd_ofReal _ j x ((sd j).differentiable (by simp) x)
  have dP : pd i (fun y => (P t y : ℂ)) x = ((pd i (P t) x : ℝ) : ℂ) :=
    pd_ofReal (P t) i x ((S.sliceP ht).differentiable (by simp) x)
  have uq := uniqueDiffOn_Ici (0:ℝ) t ht
  have dr : DifferentiableWithinAt ℝ (fun s => u s x i) (Set.Ici 0) t := by
    have g : HasDerivWithinAt (fun s : ℝ => (s, x)) ((1:ℝ), (0:R3)) (Set.Ici 0) t :=
      (hasDerivWithinAt_id t _).prodMk (hasDerivWithinAt_const t _ x)
    have F := (((contDiffOn_pi.1 S.smooth_u i).differentiableOn (by simp)) _
      (ST_mem ht x)).hasFDerivWithinAt
    exact (F.comp_hasDerivWithinAt t g fun s hs => ST_mem hs x).differentiableWithinAt
  have dt : dT (Uc u i) (t, x) = ((derivWithin (fun s => u s x i) (Set.Ici 0) t : ℝ) : ℂ) := by
    have a := (dT_eq (S.jsU i) ht x).derivWithin uq
    have b : HasDerivWithinAt (fun s => ((u s x i : ℝ) : ℂ))
        ((derivWithin (fun s => u s x i) (Set.Ici 0) t : ℝ) : ℂ) (Set.Ici 0) t :=
      Complex.ofRealCLM.hasFDerivAt.comp_hasDerivWithinAt t dr.hasDerivWithinAt
    exact a.symm.trans (b.derivWithin uq)
  have M := S.momentum t ht htσ x i
  have M' : derivWithin (fun s => u s x i) (Set.Ici 0) t
      = ν * (∑ j, pd j (pd j fun y => u t y i) x) - pd i (P t) x
        - ∑ j, u t x j * pd j (fun y => u t y i) x := by linarith
  rw [dt, M']
  simp only [Uc, Qc, d1, d2, dP]
  push_cast
  rfl

lemma IsSolUpto.div_coef (S : IsSolUpto ν u0 u P σ) {t : ℝ} (ht : 0 ≤ t) (p : K) :
    dot (wv p) (am u t p) = 0 := by
  have sp : ∀ i, SP fun x => Uc u i (t, x) := fun i => (S.jsU i).slice ht
  have z : (fun x => ∑ i, pd i (fun y => Uc u i (t, y)) x) = fun _ => (0:ℂ) * 0 := by
    funext x
    have e : ∀ i, pd i (fun y => Uc u i (t, y)) x = ((pd i (fun y => u t y i) x : ℝ) : ℂ) :=
      fun i => pd_ofReal _ i x ((S.sliceR ht i).differentiable (by simp) x)
    rw [mul_zero, sum_congr rfl fun i _ => e i, ← Complex.ofReal_sum, S.divfree t ht x,
      Complex.ofReal_zero]
  have h := congrArg (fun f => coef f p) z
  rw [coef_sum (fun i => (sp i).pd i), coef_cmul (fun _ => 0), zero_mul] at h
  simp only [coef_pd (sp _)] at h
  have e : ∑ i, I * (p i : ℂ) * coef (fun y => Uc u i (t, y)) p = I * dot (wv p) (am u t p) := by
    simp only [dot, wv, Fin.sum_univ_three, am_apply, Complex.ofReal_intCast]
    ring
  rw [e] at h
  exact (mul_eq_zero.1 h).resolve_left Complex.I_ne_zero

end

/-- the Leray projection as a continuous linear map -/
def PrL (k : R3) : V →L[ℂ] V :=
  LinearMap.toContinuousLinearMap
    { toFun := Pr k
      map_add' := fun a b => by
        ext i; simp [Pr, dot]; ring
      map_smul' := fun c a => by
        ext i; simp [Pr, dot]; ring }

lemma PrL_apply (k : R3) (a : V) : PrL k a = Pr k a := rfl

lemma Pr_of_dot {k : R3} {a : V} (h : dot k a = 0) : Pr k a = a := by
  unfold Pr; rw [h, zero_div, zero_smul, sub_zero]

lemma Pr_ofR (k : R3) : Pr k (ofR k) = 0 := by
  by_cases hk : rdot k k = 0
  · have : k = 0 := rdot_self_eq_zero hk
    subst this
    have z : ofR (0 : R3) = 0 := by ext i; simp [ofR]
    simp [z, Pr, dot]
  have e : dot k (ofR k) = (rdot k k : ℂ) := by
    simp [dot, rdot, ofR]
  unfold Pr
  rw [e, div_self (by exact_mod_cast hk), one_smul, sub_self]

lemma dot_PrL_sum (p : K) (a : V) : dot (wv p) a = 0 → Pr (wv p) a = a := Pr_of_dot

section
variable {ν σ : ℝ} {u0 : R3 → R3} {u : ℝ → R3 → R3} {P : ℝ → R3 → ℝ}

/-- the coefficient of `∂ₜu` is the right hand side of the mode equation -/
lemma IsSolUpto.mode_rhs (S : IsSolUpto ν u0 u P σ) {t : ℝ} (ht : 0 ≤ t) (htσ : t ≤ σ) (p : K)
    (b : V) (hb : ∀ i, b i = coef (fun x => dT (Uc u i) (t, x)) p)
    (hdiv : dot (wv p) b = 0) :
    b = -((ν * klen p ^ 2 : ℝ) • am u t p) - I • Ninf (am u t) p := by
  have sp : ∀ i, SP fun x => Uc u i (t, x) := fun i => (S.jsU i).slice ht
  have sq : SP fun x => Qc P (t, x) := S.jsP.slice ht
  set a : K → V := am u t with ha
  have dec : ∃ C, 0 ≤ C ∧ ∀ q, ‖a q‖ ≤ C := by
    choose C C0 hC using fun i => (S.jsU i).decay t 0
    refine ⟨∑ i, C i, sum_nonneg fun i _ => C0 i, fun q => ?_⟩
    have h : ∀ i, ‖a q i‖ ≤ C i := fun i => by
      simpa [ha, am_apply] using hC i t ⟨ht, le_rfl⟩ q
    have e : a q = ∑ i, EuclideanSpace.single i (a q i) := by
      ext j; simp [Finset.sum_apply, Pi.single_apply]
    rw [e]
    refine (norm_sum_le _ _).trans (sum_le_sum fun i _ => ?_)
    rw [PiLp.norm_single]; exact h i
  obtain ⟨C, C0, hC⟩ := dec
  set raw : K → V := fun q => dot (wv p) (a q) • a (p - q) with hraw
  have rs : Summable raw := by
    have s1 : Summable fun q => ‖a q‖ := by
      choose D D0 hD using fun i => (S.jsU i).decay t 6
      refine Summable.of_nonneg_of_le (fun _ => norm_nonneg _) (fun q => ?_)
        (summW.mul_left (∑ i, D i))
      have h : ∀ i, ‖a q i‖ ≤ D i * (W q ^ 6)⁻¹ := fun i => by
        rw [← div_eq_mul_inv, le_div_iff₀ (pow_pos (W_pos q) _)]
        exact hD i t ⟨ht, le_rfl⟩ q
      have e : a q = ∑ i, EuclideanSpace.single i (a q i) := by
        ext j; simp [Finset.sum_apply, Pi.single_apply]
      conv_lhs => rw [e]
      rw [sum_mul]
      refine (norm_sum_le _ _).trans (sum_le_sum fun i _ => ?_)
      rw [PiLp.norm_single]; exact h i
    refine Summable.of_norm_bounded (s1.mul_right (3 * klen p * C)) fun q => ?_
    simp only [hraw, norm_smul]
    have d : ‖dot (wv p) (a q)‖ ≤ 3 * klen p * ‖a q‖ := by
      have h : ∀ i : Fin 3, ‖((wv p i : ℝ) : ℂ) * a q i‖ ≤ klen p * ‖a q‖ := fun i => by
        rw [norm_mul, Complex.norm_real, Real.norm_eq_abs]
        exact mul_le_mul (abs_le_klen p i) (PiLp.norm_apply_le _ i) (norm_nonneg _)
          (klen_nonneg _)
      unfold dot
      refine (norm_add₃_le).trans ?_
      linarith [h 0, h 1, h 2]
    calc ‖dot (wv p) (a q)‖ * ‖a (p - q)‖ ≤ (3 * klen p * ‖a q‖) * C :=
          mul_le_mul d (hC _) (norm_nonneg _)
            (mul_nonneg (mul_nonneg (by norm_num) (klen_nonneg _)) (norm_nonneg _))
      _ = ‖a q‖ * (3 * klen p * C) := by ring
  have nin : Ninf a p = Pr (wv p) (∑' q, raw q) := by
    rw [← PrL_apply, (PrL (wv p)).map_tsum rs]
    unfold Ninf term
    refine tsum_congr fun q => ?_
    rw [PrL_apply, ← PrL_apply, ← PrL_apply, hraw]
    exact ((PrL (wv p)).map_smul _ _).symm
  -- coefficient of each component of the equation
  have comp : ∀ i, b i = -((klen p ^ 2 * ν : ℝ) : ℂ) * a p i
      - I * coef (fun x => Qc P (t, x)) p * ((wv p i : ℝ) : ℂ) - I * (∑' q, raw q) i := by
    intro i
    have s2 : ∀ j, SP (pd j (pd j fun y => Uc u i (t, y))) := fun j => ((sp i).pd j).pd j
    have s3 : ∀ j, SP fun x => Uc u j (t, x) * pd j (fun y => Uc u i (t, y)) x := fun j =>
      (sp j).mul ((sp i).pd j)
    have e : (fun x => dT (Uc u i) (t, x)) = fun x =>
        (ν : ℂ) * (∑ j, pd j (pd j fun y => Uc u i (t, y)) x)
        - pd i (fun y => Qc P (t, y)) x
        - ∑ j, Uc u j (t, x) * pd j (fun y => Uc u i (t, y)) x :=
      funext (S.momentumC ht htσ i)
    rw [hb, e, coef_sub (((SP.sum s2).cmul _).sub (sq.pd i)) (SP.sum s3),
      coef_sub ((SP.sum s2).cmul _) (sq.pd i), coef_cmul, coef_sum s2, coef_sum s3,
      coef_pd sq]
    have lap : ∑ j, coef (pd j (pd j fun y => Uc u i (t, y))) p
        = -((klen p ^ 2 : ℝ) : ℂ) * a p i := by
      simp only [coef_pd ((sp i).pd _), coef_pd (sp i)]
      rw [klen_sq3, ha, am_apply]
      simp only [Fin.sum_univ_three]
      push_cast
      linear_combination (((p 0 : ℂ)) ^ 2 + ((p 1 : ℂ)) ^ 2 + ((p 2 : ℂ)) ^ 2)
        * coef (fun x => Uc u i (t, x)) p * Complex.I_sq
    have conv : ∑ j, coef (fun x => Uc u j (t, x) * pd j (fun y => Uc u i (t, y)) x) p
        = I * (∑' q, raw q) i := by
      have term_eq : ∀ j q, coef (fun x => Uc u j (t, x)) q
          * coef (pd j fun y => Uc u i (t, y)) (p - q)
          = a q j * (I * (((p - q) j : ℤ) : ℂ) * a (p - q) i) := by
        intro j q
        rw [coef_pd (sp i)]; rfl
      have sm : ∀ j, Summable fun q => a q j * (I * (((p - q) j : ℤ) : ℂ) * a (p - q) i) := by
        intro j
        -- bounded by a multiple of the decaying coefficient of the derivative
        obtain ⟨D, D0, hD⟩ := ((S.jsU i).dX j).decay t 0
        have s1 : Summable fun q => ‖a q j‖ := by
          have := (coef_summable (sp j)).norm
          exact this
        refine Summable.of_norm_bounded (s1.mul_right D) fun q => ?_
        rw [norm_mul]
        refine mul_le_mul_of_nonneg_left ?_ (norm_nonneg _)
        have h := hD t ⟨ht, le_rfl⟩ (p - q)
        have e : (fun x => dX j (Uc u i) (t, x)) = pd j (fun y => Uc u i (t, y)) :=
          funext fun x => dX_eq (S.jsU i) j ht x
        rw [e, coef_pd (sp i), pow_zero, mul_one] at h
        exact h
      have c : ∀ j, coef (fun x => Uc u j (t, x) * pd j (fun y => Uc u i (t, y)) x) p
          = ∑' q, a q j * (I * (((p - q) j : ℤ) : ℂ) * a (p - q) i) := fun j => by
        rw [coef_mul (sp j) ((sp i).pd j)]
        exact tsum_congr (term_eq j)
      simp only [c]
      rw [← Summable.tsum_finsetSum fun j _ => sm j]
      have rc : (∑' q, raw q) i = ∑' q, raw q i :=
        (EuclideanSpace.proj i : V →L[ℂ] ℂ).map_tsum rs
      rw [rc, ← tsum_mul_left]
      refine tsum_congr fun q => ?_
      have dq := S.div_coef ht q
      rw [← ha] at dq
      simp only [hraw, PiLp.smul_apply, smul_eq_mul, dot, wv, Complex.ofReal_intCast,
        Fin.sum_univ_three, Pi.sub_apply, Int.cast_sub] at dq ⊢
      linear_combination (-(I * a (p - q) i)) * dq
    rw [lap, conv]
    simp only [wv, Complex.ofReal_intCast]
    push_cast
    ring
  have vec : b = -((klen p ^ 2 * ν : ℝ) : ℂ) • a p
      - (I * coef (fun x => Qc P (t, x)) p) • ofR (wv p) - I • (∑' q, raw q) := by
    ext i
    rw [comp i]
    simp [ofR]
  have key := congrArg (PrL (wv p)) vec
  rw [map_sub, map_sub, map_smul, map_smul, map_smul] at key
  simp only [PrL_apply] at key
  rw [Pr_of_dot hdiv, Pr_of_dot (S.div_coef ht p), Pr_ofR, smul_zero, sub_zero, ← nin] at key
  rw [key, ← ha, mul_comm (klen p ^ 2), neg_smul, Complex.coe_smul]

/-- **Every classical solution satisfies the mode equations** (on every `[0,T]`). -/
lemma IsSolUpto.mildOn (S : IsSolUpto ν u0 u P σ) (mean : am u 0 0 = 0) (T : ℝ) (T0 : 0 ≤ T) (Tσ : T ≤ σ) :
    MildOn ν (am u 0) (am u) T := by
  set d : ℝ → K → V := fun t p => WithLp.toLp 2 fun i => coef (fun x => dT (Uc u i) (t, x)) p
    with hd
  have dc : ∀ p, ContinuousOn (fun t => d t p) (Set.Ici 0) := fun p =>
    (PiLp.continuous_toLp 2 _).comp_continuousOn
      (continuousOn_pi.2 fun i => coef_time_cont (S.jsU i).dT p)
  have ac : ∀ p, ContinuousOn (fun t => am u t p) (Set.Ici 0) := fun p =>
    (PiLp.continuous_toLp 2 _).comp_continuousOn
      (continuousOn_pi.2 fun i => coef_time_cont (S.jsU i) p)
  have sub : ∀ t : ℝ, 0 ≤ t → uIcc 0 t ⊆ Set.Ici (0:ℝ) := fun t ht => by
    rw [Set.uIcc_of_le ht]; exact Icc_subset_Ici_self
  have ftc : ∀ t, 0 ≤ t → ∀ p, am u t p = am u 0 p + ∫ s in (0:ℝ)..t, d s p := by
    intro t ht p
    ext i
    have h := (EuclideanSpace.proj i : V →L[ℂ] ℂ).intervalIntegral_comp_comm
      (μ := volume) (a := 0) (b := t) (f := fun s => d s p)
      ((dc p).mono (sub t ht)).intervalIntegrable
    rw [PiLp.add_apply]
    change _ = _ + (EuclideanSpace.proj i : V →L[ℂ] ℂ) (∫ s in (0:ℝ)..t, d s p)
    rw [← h]
    exact coef_ftc (S.jsU i) ht p
  have divd : ∀ t, 0 ≤ t → ∀ p, dot (wv p) (d t p) = 0 := by
    intro t ht p
    set L : V →L[ℂ] ℂ := LinearMap.toContinuousLinearMap
      { toFun := dot (wv p)
        map_add' := fun a b => by simp [dot]; ring
        map_smul' := fun c a => by simp [dot]; ring } with hL
    have Ld : ∀ v, L v = dot (wv p) v := fun v => rfl
    have c1 : ContinuousOn (fun s => d s p) (Set.Ici 0) := dc p
    have D : HasDerivWithinAt (fun s => ∫ x in (0:ℝ)..s, L (d x p)) (L (d t p)) (Set.Ici 0) t :=
      hasDerivWithinAt_primitive' (L.continuous.comp_continuousOn c1) ht
    have z : ∀ s ∈ Set.Ici (0:ℝ), (∫ x in (0:ℝ)..s, L (d x p)) = 0 := by
      intro s (hs : 0 ≤ s)
      rw [L.intervalIntegral_comp_comm (c1.mono (sub s hs)).intervalIntegrable]
      have e : (∫ x in (0:ℝ)..s, d x p) = am u s p - am u 0 p := by
        rw [ftc s hs p, add_sub_cancel_left]
      rw [e, map_sub, Ld, Ld, S.div_coef hs, S.div_coef le_rfl, sub_zero]
    have D0 : HasDerivWithinAt (fun s => ∫ x in (0:ℝ)..s, L (d x p)) 0 (Set.Ici 0) t :=
      (hasDerivWithinAt_const t (Set.Ici (0:ℝ)) (0:ℂ)).congr z (z t ht)
    exact (uniqueDiffOn_Ici (0:ℝ) t ht).eq_deriv _ D D0
  have rhs : ∀ t, 0 ≤ t → t ≤ T → ∀ p, d t p
      = -((ν * klen p ^ 2 : ℝ) • am u t p) - I • Ninf (am u t) p := fun t ht htT p =>
    S.mode_rhs ht (htT.trans Tσ) p (d t p) (fun i => rfl) (divd t ht p)
  have eq : ∀ t, 0 ≤ t → t ≤ T → ∀ p, am u t p = am u 0 p + ∫ s in (0:ℝ)..t,
      (-((ν * klen p ^ 2 : ℝ) • am u s p) - I • Ninf (am u s) p) := by
    intro t ht htT p
    rw [ftc t ht p]
    congr 1
    refine intervalIntegral.integral_congr fun s hs => ?_
    have hs' := hs
    rw [Set.uIcc_of_le ht] at hs'
    exact rhs s (sub t ht hs) (hs'.2.trans htT) p
  have zero : ∀ t, 0 ≤ t → t ≤ T → am u t 0 = 0 := by
    intro t ht htT
    have z : ∀ s, 0 ≤ s → s ≤ T → d s 0 = 0 := by
      intro s hs hsT
      have k0 : klen 0 = 0 := klen_zero
      have n0 : Ninf (am u s) 0 = 0 := by
        unfold Ninf
        have : ∀ q, term (am u s) 0 q = 0 := fun q => by
          have w : wv (0:K) = 0 := by funext i; simp [wv]
          simp [term, w, dot]
        simp [this]
      rw [rhs s hs hsT 0, k0, n0]
      simp
    have i0 : (∫ s in (0:ℝ)..t, d s 0) = 0 := by
      rw [intervalIntegral.integral_congr (g := fun _ => (0:V)) fun s hs => by
        have hs' := hs
        rw [Set.uIcc_of_le ht] at hs'
        exact z s (sub t ht hs) (hs'.2.trans htT)]
      simp
    rw [ftc t ht 0, mean, i0, add_zero]
  have dec : ∃ C, 0 ≤ C ∧ ∀ t ∈ Icc 0 T, ∀ p, ‖am u t p‖ * W p ≤ C * (W p ^ 6)⁻¹ := by
    choose D D0 hD using fun i => (S.jsU i).decay T 7
    refine ⟨∑ i, D i, sum_nonneg fun i _ => D0 i, fun t ht p => ?_⟩
    have h : ∀ i, ‖am u t p i‖ ≤ D i * (W p ^ 7)⁻¹ := fun i => by
      rw [← div_eq_mul_inv, le_div_iff₀ (pow_pos (W_pos p) _)]
      exact hD i t ht p
    have n : ‖am u t p‖ ≤ (∑ i, D i) * (W p ^ 7)⁻¹ := by
      have e : am u t p = ∑ i, EuclideanSpace.single i (am u t p i) := by
        ext j; simp [Finset.sum_apply, Pi.single_apply]
      conv_lhs => rw [e]
      rw [sum_mul]
      refine (norm_sum_le _ _).trans (sum_le_sum fun i _ => ?_)
      rw [PiLp.norm_single]; exact h i
    refine (mul_le_mul_of_nonneg_right n (W_pos p).le).trans_eq ?_
    have := (W_pos p).ne'
    field_simp
  obtain ⟨C, C0, hC⟩ := dec
  have s6 : ∀ Q : Finset K, ∑ p ∈ Q, C * (W p ^ 6)⁻¹ ≤ C * ∑' p : K, (W p ^ 6)⁻¹ := by
    intro Q
    rw [← mul_sum]
    exact mul_le_mul_of_nonneg_left (summW.sum_le_tsum Q fun p _ =>
      inv_nonneg.2 (pow_nonneg (W_pos p).le _)) C0
  have n1 : ∀ t ∈ Icc 0 T, ∀ p, ‖am u t p‖ ≤ C * (W p ^ 6)⁻¹ := fun t ht p =>
    (le_mul_of_one_le_right (norm_nonneg _) (W_one p)).trans (hC t ht p)
  have kW : ∀ p, klen p ≤ W p := fun p => by unfold W; linarith
  have diss : ∀ t ∈ Icc 0 T, ∀ Q : Finset K,
      ∑ p ∈ Q, ‖am u t p‖ * klen p ≤ C * ∑' p : K, (W p ^ 6)⁻¹ := fun t ht Q =>
    (sum_le_sum fun p _ => (mul_le_mul_of_nonneg_left (kW p) (norm_nonneg _)).trans
      (hC t ht p)).trans (s6 Q)
  refine ⟨fun p => rfl, ac, fun t ht htT => zero t ht htT, ?_, ?_, ?_, fun t ht htT p => eq t ht htT p⟩
  · refine ⟨C * (C * ∑' p : K, (W p ^ 6)⁻¹), fun t ht htT Q => ?_⟩
    have b : ∀ p, ‖am u t p‖ ^ 2 ≤ C * (C * (W p ^ 6)⁻¹) := fun p => by
      have h := n1 t ⟨ht, htT⟩ p
      have h1 : (W p ^ 6)⁻¹ ≤ 1 := inv_le_one_of_one_le₀ (one_le_pow₀ (W_one p))
      have h2 : ‖am u t p‖ ≤ C := h.trans (mul_le_of_le_one_right C0 h1)
      rw [sq]
      exact mul_le_mul h2 h (norm_nonneg _) C0
    refine (sum_le_sum fun p _ => b p).trans ?_
    rw [← mul_sum]
    exact mul_le_mul_of_nonneg_left (s6 Q) C0
  · refine ⟨C * ∑' p : K, (W p ^ 6)⁻¹, fun t ht htT Q => ?_⟩
    refine (sum_le_sum fun p _ => ?_).trans (s6 Q)
    by_cases hp : p = 0
    · rw [hp, klen_zero, div_zero]
      exact mul_nonneg C0 (inv_nonneg.2 (pow_nonneg (W_pos _).le _))
    exact (div_le_self (norm_nonneg _) (one_le_klen hp)).trans (n1 t ⟨ht, htT⟩ p)
  · refine ⟨∫ _ in (0:ℝ)..T, C * ∑' p : K, (W p ^ 6)⁻¹, fun Q => ?_⟩
    have ci : ContinuousOn (fun s => ∑ p ∈ Q, ‖am u s p‖ * klen p) (uIcc 0 T) :=
      (continuousOn_finsetSum _ fun p _ => (ac p).norm.mul continuousOn_const).mono (sub T T0)
    exact intervalIntegral.integral_mono_on T0 ci.intervalIntegrable intervalIntegrable_const
      fun s hs => diss s hs Q

end

/-! ### uniqueness -/

lemma coef_const (c : ℂ) : coef (fun _ => c) 0 = c := by
  unfold coef mFourierCoeff
  have h : ∀ θ : Torus3, mFourier (-(0:K)) θ • lift (fun _ => c) θ = c := fun θ => by
    rw [neg_zero, mFourier_zero]
    simp [lift]
  simp only [h, integral_const, probReal_univ, one_smul]

/-- uniqueness on a time window -/
theorem uniqueness_upto (ν : ℝ) (hν : 0 < ν) (σ : ℝ) (u0 : R3 → R3) (u v : ℝ → R3 → R3)
    (P Q : ℝ → R3 → ℝ) (S : IsSolUpto ν u0 u P σ) (S' : IsSolUpto ν u0 v Q σ) :
    ∀ t, 0 ≤ t → t ≤ σ → u t = v t := by
  -- remove the mean velocity by a Galilean boost
  set m : R3 := fun i => (coef (fun x => (u0 x i : ℂ)) 0).re with hm
  have B := S.boost (-m)
  have B' := S'.boost (-m)
  have u00 : ∀ i, SP fun x => (u0 x i : ℂ) := fun i => by
    have h := (S.jsU i).slice le_rfl
    have e : (fun x => Uc u i (0, x)) = fun x => (u0 x i : ℂ) :=
      funext fun x => by simp only [Uc, S.init]
    rwa [e] at h
  have mr : ∀ i, (m i : ℂ) = coef (fun x => (u0 x i : ℂ)) 0 := by
    intro i
    have := coef_real (f := fun x => (u0 x i : ℂ)) (fun x => Complex.conj_ofReal _) 0
    rw [neg_zero] at this
    exact Complex.conj_eq_iff_re.1 this.symm
  have mean : ∀ {w : ℝ → R3 → R3} {R : ℝ → R3 → ℝ},
      IsSolUpto ν (fun x => -m + u0 x) w R σ → am w 0 0 = 0 := by
    intro w R H
    ext i
    have e : (fun x => Uc w i (0, x)) = fun x => (u0 x i : ℂ) - (m i : ℂ) := by
      funext x
      simp only [Uc, H.init, Pi.add_apply, Pi.neg_apply]
      push_cast; ring
    have c : SP fun _ : R3 => (m i : ℂ) := ⟨contDiff_const, fun _ _ => rfl⟩
    rw [am_apply, e, coef_sub (u00 i) c, coef_const, mr, sub_self]
    simp
  have same : ∀ {w : ℝ → R3 → R3} {R : ℝ → R3 → ℝ},
      IsSolUpto ν (fun x => -m + u0 x) w R σ → am w 0 = uhat (fun x => -m + u0 x) := by
    intro w R H
    have e : w 0 = fun x => -m + u0 x := funext H.init
    unfold am; rw [e]
  have key : ∀ t, 0 ≤ t → t ≤ σ →
      (fun x => -m + u t (x - t • -m)) = fun x => -m + v t (x - t • -m) := by
    intro t ht htσ
    have M1 := B.mildOn (mean B) t ht htσ
    have M2 := B'.mildOn (mean B') t ht htσ
    rw [same B] at M1
    rw [same B'] at M2
    have U := uniqueness_on ν hν _ _ _ t ht M1 M2
    funext x i
    have s1 := (B.jsU i).slice ht
    have s2 := (B'.jsU i).slice ht
    have c : coef (fun y => Uc (fun t x => -m + u t (x - t • -m)) i (t, y))
        = coef (fun y => Uc (fun t x => -m + v t (x - t • -m)) i (t, y)) :=
      funext fun p => congrArg (fun z : V => z i) (U p)
    have h1 := coef_inv s1 x
    have h2 := coef_inv s2 x
    rw [c] at h1
    have := h1.unique h2
    exact Complex.ofReal_injective this
  intro t ht htσ
  funext x
  have h := congrFun (key t ht htσ) (x + t • -m)
  simp only [add_sub_cancel_right] at h
  exact add_left_cancel h

/-- **Uniqueness of classical solutions, data of any size** (period `2π`). -/
theorem uniqueness_physical (ν : ℝ) (hν : 0 < ν) (u0 : R3 → R3) (u v : ℝ → R3 → R3)
    (P Q : ℝ → R3 → ℝ) (S : IsSolution ν u0 u P) (S' : IsSolution ν u0 v Q) :
    ∀ t, 0 ≤ t → u t = v t :=
  fun t ht => uniqueness_upto ν hν t u0 u v P Q (S.upto t) (S'.upto t) t ht le_rfl

/-- the pressure gradient is then determined as well -/
theorem pressure_gradient_unique (ν : ℝ) (hν : 0 < ν) (u0 : R3 → R3) (u v : ℝ → R3 → R3)
    (P Q : ℝ → R3 → ℝ) (S : IsSolution ν u0 u P) (S' : IsSolution ν u0 v Q) :
    ∀ t, 0 ≤ t → ∀ x i, pd i (P t) x = pd i (Q t) x := by
  intro t ht x i
  have U := uniqueness_physical ν hν u0 u v P Q S S'
  have d : derivWithin (fun s => u s x i) (Set.Ici 0) t
      = derivWithin (fun s => v s x i) (Set.Ici 0) t :=
    derivWithin_congr (fun s hs => by rw [U s hs]) (by rw [U t ht])
  have a := S.momentum t ht x i
  have b := S'.momentum t ht x i
  rw [d, U t ht] at a
  linarith

/-- **Small data: there is a classical solution and it is the only one.** -/
theorem navierStokes_small_unique (ν : ℝ) (hν : 0 < ν) (u0 : R3 → R3) (h : SmoothDatum u0)
    (small : 47 / 125 * critNorm u0 < ν) : ∃ u P, IsSolution ν u0 u P ∧
      ∀ v Q, IsSolution ν u0 v Q → ∀ t, 0 ≤ t → v t = u t := by
  obtain ⟨u, P, S⟩ := navierStokes_small ν hν u0 h small
  exact ⟨u, P, S, fun v Q S' => uniqueness_physical ν hν u0 v u Q P S' S⟩

end

end NS

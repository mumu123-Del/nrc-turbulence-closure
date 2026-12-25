import NS.Solution

/-!
# From a physical initial velocity to the classical solution

No hypothesis in the final theorem mentions Fourier coefficients except the size of `critNorm`.
-/

namespace NS

open Complex Finset Filter MeasureTheory UnitAddTorus
open scoped Topology ContDiff

attribute [local irreducible] ec klen

noncomputable section

local instance : MeasureSpace UnitAddCircle := ⟨AddCircle.haarAddCircle⟩
local instance : Measure.IsAddHaarMeasure (volume : Measure UnitAddCircle) :=
  inferInstanceAs (Measure.IsAddHaarMeasure AddCircle.haarAddCircle)
local instance : IsProbabilityMeasure (volume : Measure UnitAddCircle) :=
  inferInstanceAs (IsProbabilityMeasure AddCircle.haarAddCircle)

abbrev Torus3 := UnitAddTorus (Fin 3)

/-- `2π`-periodic in each variable -/
def Per (f : R3 → ℂ) : Prop := ∀ x j, f (x + Pi.single j (2 * Real.pi)) = f x

def qm (r : R3) : Torus3 := fun i => (r i : UnitAddCircle)

lemma qm_add (r s : R3) : qm (r + s) = qm r + qm s := by
  funext i; rfl

lemma qm_surj : Function.Surjective qm := fun θ => by
  choose r hr using fun i => QuotientAddGroup.mk_surjective (θ i)
  exact ⟨r, funext hr⟩

lemma Per.shift {f : R3 → ℂ} (hf : Per f) (x : R3) (n : Fin 3 → ℤ) :
    f (x + fun i => (n i : ℝ) * (2 * Real.pi)) = f x := by
  have h : ∀ j, Function.Periodic f (Pi.single j (2 * Real.pi)) := fun j y => hf y j
  have H := ((h 0).zsmul (n 0)).add_period (((h 1).zsmul (n 1)).add_period ((h 2).zsmul (n 2)))
  have e : (fun i => (n i : ℝ) * (2 * Real.pi))
      = n 0 • (Pi.single 0 (2 * Real.pi) : R3) + (n 1 • (Pi.single 1 (2 * Real.pi) : R3)
        + n 2 • (Pi.single 2 (2 * Real.pi) : R3)) := by
    funext i; fin_cases i <;> simp
  rw [e]; exact H x

/-- the function on the unit torus -/
noncomputable def lift (f : R3 → ℂ) (θ : Torus3) : ℂ :=
  f fun i => 2 * Real.pi * (AddCircle.equivIco (1:ℝ) 0 (θ i) : ℝ)

lemma lift_qm {f : R3 → ℂ} (hf : Per f) (r : R3) : lift f (qm r) = f ((2 * Real.pi) • r) := by
  unfold lift qm
  have e : (fun i => 2 * Real.pi * (AddCircle.equivIco (1:ℝ) 0 ((r i : UnitAddCircle)) : ℝ))
      = (2 * Real.pi) • r + fun i => ((-⌊r i⌋ : ℤ) : ℝ) * (2 * Real.pi) := by
    funext i
    rw [AddCircle.coe_equivIco_mk_apply]
    simp only [div_one, mul_one, Pi.add_apply, Pi.smul_apply, smul_eq_mul, Int.fract]
    push_cast; ring
  rw [e, hf.shift]

lemma lift_cont {f : R3 → ℂ} (hf : Per f) (c : Continuous f) : Continuous (lift f) := by
  have q : IsOpenQuotientMap qm :=
    IsOpenQuotientMap.piMap fun _ : Fin 3 => QuotientAddGroup.isOpenQuotientMap_mk
  refine q.isQuotientMap.continuous_iff.2 ?_
  have : lift f ∘ qm = fun r => f ((2 * Real.pi) • r) := funext (lift_qm hf)
  rw [this]; exact c.comp (continuous_const_smul _)

noncomputable def coef (f : R3 → ℂ) (p : K) : ℂ := mFourierCoeff (lift f) p

lemma mF_qm (p : K) (r : R3) : mFourier p (qm r) = ec p ((2 * Real.pi) • r) := by
  unfold ec
  change (∏ i, AddCircle.fourier (p i) ((r i : UnitAddCircle))) = _
  simp only [AddCircle.fourier_coe_apply]
  rw [← Complex.exp_sum]
  congr 1
  push_cast
  rw [sum_mul]
  refine sum_congr rfl fun i _ => ?_
  simp only [Pi.smul_apply, smul_eq_mul]
  push_cast; ring

lemma torus_bound {f : R3 → ℂ} (hf : Per f) (c : Continuous f) :
    ∃ M, 0 ≤ M ∧ ∀ θ, ‖lift f θ‖ ≤ M := by
  obtain ⟨M, hM⟩ := isCompact_univ.exists_bound_of_continuousOn (lift_cont hf c).continuousOn
  exact ⟨M, (norm_nonneg _).trans (hM 0 (Set.mem_univ _)), fun θ => hM θ (Set.mem_univ _)⟩

lemma norm_mF (p : K) (θ : Torus3) : ‖mFourier p θ‖ ≤ 1 :=
  ((mFourier p).norm_coe_le_norm θ).trans_eq mFourier_norm

lemma coef_bound {f : R3 → ℂ} {M : ℝ} (hM : ∀ θ, ‖lift f θ‖ ≤ M) (p : K) : ‖coef f p‖ ≤ M := by
  refine (norm_integral_le_of_norm_le_const (C := M) (Eventually.of_forall fun θ => ?_)).trans
    (by simp)
  rw [norm_smul]
  exact (mul_le_of_le_one_left (norm_nonneg _) (norm_mF _ _)).trans (hM θ)

/-! ### derivatives -/

structure SP (f : R3 → ℂ) : Prop where
  smooth : ContDiff ℝ ∞ f
  per : Per f

lemma SP.pd {f : R3 → ℂ} (h : SP f) (j : Fin 3) : SP (NS.pd j f) := by
  refine ⟨?_, fun x k => ?_⟩
  · unfold NS.pd
    exact (h.smooth.fderiv_right (m := ∞) (by simp)).clm_apply contDiff_const
  · unfold NS.pd
    have e : (fun y => f (y + Pi.single k (2 * Real.pi))) = f := funext fun y => h.per y k
    have h2 := fderiv_comp_add_right (𝕜 := ℝ) (f := f) (x := x) (Pi.single k (2 * Real.pi) : R3)
    rw [e] at h2
    rw [← h2]

lemma coef_pd {f : R3 → ℂ} (h : SP f) (j : Fin 3) (p : K) :
    coef (pd j f) p = I * (p j : ℂ) * coef f p := by
  have g := h.pd j
  have fc := lift_cont h.per h.smooth.continuous
  have gc := lift_cont g.per g.smooth.continuous
  obtain ⟨Mg, _, hMg⟩ := torus_bound g.per g.smooth.continuous
  set s : ℝ → Torus3 := fun t => qm (Pi.single j t) with hs
  have sc : ∀ θ : Torus3, Continuous fun t => θ + s t := by
    intro θ
    refine continuous_const.add (continuous_pi fun i => ?_)
    exact continuous_quotient_mk'.comp ((continuous_apply i).comp (continuous_single (A := fun _ : Fin 3 => ℝ) j))
  set F : ℝ → Torus3 → ℂ := fun t θ => mFourier (-p) θ * lift f (θ + s t) with hF
  set F' : ℝ → Torus3 → ℂ := fun t θ =>
    mFourier (-p) θ * ((2 * Real.pi : ℂ) * lift (pd j f) (θ + s t)) with hF'
  have m : Continuous fun θ => mFourier (-p) θ := (mFourier (-p)).continuous
  have Fc : ∀ t, Continuous (F t) := fun t => m.mul (fc.comp (continuous_id.add continuous_const))
  have F'c : ∀ t, Continuous (F' t) := fun t =>
    m.mul (continuous_const.mul (gc.comp (continuous_id.add continuous_const)))
  have integ : ∀ {G : Torus3 → ℂ}, Continuous G → Integrable G := fun c =>
    c.integrable_of_hasCompactSupport (HasCompactSupport.of_compactSpace _)
  have der : ∀ θ t, HasDerivAt (fun t => F t θ) (F' t θ) t := by
    intro θ t
    obtain ⟨r, rfl⟩ := qm_surj θ
    set e : R3 := Pi.single j (2 * Real.pi) with he
    have pt : ∀ t : ℝ, (2 * Real.pi) • (r + Pi.single j t) = (2 * Real.pi) • r + t • e := by
      intro t
      rw [smul_add, he]
      congr 1
      funext i
      by_cases hi : i = j
      · subst hi; simp [mul_comm]
      · simp [hi]
    have e1 : (fun t => F t (qm r))
        = fun t => mFourier (-p) (qm r) * f ((2 * Real.pi) • r + t • e) := by
      funext t
      simp only [hF, hs, ← qm_add, lift_qm h.per, pt]
    have e2 : F' t (qm r) = mFourier (-p) (qm r)
        * ((2 * Real.pi : ℂ) * pd j f ((2 * Real.pi) • r + t • e)) := by
      simp only [hF', hs, ← qm_add, lift_qm g.per, pt]
    rw [e1, e2]
    refine HasDerivAt.const_mul _ ?_
    have line : HasDerivAt (fun t : ℝ => (2 * Real.pi) • r + t • e) e t := by
      simpa using ((hasDerivAt_id t).smul_const e).const_add ((2 * Real.pi) • r)
    have hd := ((h.smooth.differentiable (by simp)) _).hasFDerivAt.comp_hasDerivAt t line
    refine hd.congr_deriv ?_
    have es : e = (2 * Real.pi) • (Pi.single j 1 : R3) := by
      funext i
      by_cases hi : i = j
      · subst hi; simp [he]
      · simp [he, hi]
    unfold NS.pd
    conv_lhs => arg 2; rw [es]
    rw [map_smul, Complex.real_smul]
    push_cast; ring
  have D := (hasDerivAt_integral_of_dominated_loc_of_deriv_le (μ := (volume : Measure Torus3))
    (F := F) (F' := F') (x₀ := (0:ℝ)) (s := Set.univ) (bound := fun _ => 2 * Real.pi * Mg)
    univ_mem (Eventually.of_forall fun t => (Fc t).aestronglyMeasurable) (integ (Fc 0))
    (F'c 0).aestronglyMeasurable
    (Eventually.of_forall fun θ t _ => by
      simp only [hF', norm_mul]
      refine (mul_le_of_le_one_left (by positivity) (norm_mF _ _)).trans ?_
      refine mul_le_mul (le_of_eq ?_) (hMg _) (norm_nonneg _) (by positivity)
      rw [Complex.norm_ofNat, Complex.norm_real, Real.norm_of_nonneg Real.pi_pos.le])
    (integrable_const _)
    (Eventually.of_forall fun θ t _ => der θ t)).2
  -- translation invariance
  have s0 : s 0 = 0 := by
    funext i; simp [hs, qm]
  have I0 : ∫ θ, F 0 θ = coef f p := by
    simp only [hF, s0, add_zero]; rfl
  have I1 : ∫ θ, F' 0 θ = (2 * Real.pi : ℂ) * coef (pd j f) p := by
    simp only [hF', s0, add_zero, coef, mFourierCoeff, smul_eq_mul]
    rw [← integral_const_mul]
    exact integral_congr_ae (Eventually.of_forall fun θ => by ring)
  have tr : ∀ t, ∫ θ, F t θ = Complex.exp ((t:ℂ) * (2 * Real.pi * (p j : ℂ) * I)) * coef f p := by
    intro t
    have shift : ∀ θ : Torus3, mFourier (-p) θ
        = Complex.exp ((t:ℂ) * (2 * Real.pi * (p j : ℂ) * I)) * mFourier (-p) (θ + s t) := by
      intro θ
      obtain ⟨r, rfl⟩ := qm_surj θ
      have ph : mFourier (-p) (qm (Pi.single j t))
          = Complex.exp (-((t:ℂ) * (2 * Real.pi * (p j : ℂ) * I))) := by
        rw [mF_qm]
        unfold ec
        congr 1
        have : (∑ i, ((-p) i : ℝ) * ((2 * Real.pi) • (Pi.single j t : R3)) i)
            = -((p j : ℝ) * (2 * Real.pi * t)) := by
          rw [sum_eq_single j]
          · simp
          · intro i _ hi; simp [hi]
          · simp
        rw [this]; push_cast; ring
      have mul : mFourier (-p) (qm r + qm (Pi.single j t))
          = mFourier (-p) (qm r) * mFourier (-p) (qm (Pi.single j t)) := by
        rw [← qm_add, mF_qm, mF_qm, mF_qm, smul_add]
        unfold ec
        rw [← Complex.exp_add, ← add_mul, ← Complex.ofReal_add, ← sum_add_distrib]
        congr 3
        exact sum_congr rfl fun i _ => by rw [Pi.add_apply, mul_add]
      simp only [hs]
      rw [mul, ph, mul_left_comm, ← Complex.exp_add, add_neg_cancel, Complex.exp_zero, mul_one]
    have : ∀ θ, F t θ = Complex.exp ((t:ℂ) * (2 * Real.pi * (p j : ℂ) * I))
        * (fun φ => mFourier (-p) φ * lift f φ) (θ + s t) := by
      intro θ
      simp only [hF]
      rw [shift θ, mul_assoc]
    simp only [this]
    rw [integral_const_mul,
      integral_add_right_eq_self (fun φ => mFourier (-p) φ * lift f φ) (s t)]
    rfl
  have D2 : HasDerivAt (fun t : ℝ => ∫ θ, F t θ) (2 * Real.pi * (p j : ℂ) * I * coef f p) 0 := by
    rw [show (fun t : ℝ => ∫ θ, F t θ) = fun t : ℝ =>
      Complex.exp ((t:ℂ) * (2 * Real.pi * (p j : ℂ) * I)) * coef f p from funext tr]
    have a : HasDerivAt (fun t : ℝ => (t:ℂ) * (2 * Real.pi * (p j : ℂ) * I))
        (2 * Real.pi * (p j : ℂ) * I) 0 := by
      simpa using (Complex.ofRealCLM.hasDerivAt (x := (0:ℝ))).mul_const (2 * Real.pi * (p j : ℂ) * I)
    refine (a.cexp.mul_const (coef f p)).congr_deriv ?_
    simp
  have U := D.unique D2
  rw [I1] at U
  have pi0 : (2 * Real.pi : ℂ) ≠ 0 := by
    exact_mod_cast (by positivity : (2 * Real.pi : ℝ) ≠ 0)
  refine mul_left_cancel₀ pi0 (U.trans ?_)
  ring

/-! ### rapid decay and inversion -/

lemma coef_decay {f : R3 → ℂ} (h : SP f) (n : ℕ) : ∃ C, ∀ p, ‖coef f p‖ * W p ^ n ≤ C := by
  have it : ∀ j : Fin 3, ∀ m : ℕ, ∃ g, SP g ∧ ∀ p, coef g p = (I * (p j : ℂ)) ^ m * coef f p := by
    intro j m
    induction m with
    | zero => exact ⟨f, h, fun p => by simp⟩
    | succ m ih =>
      obtain ⟨g, sg, hg⟩ := ih
      refine ⟨pd j g, sg.pd j, fun p => ?_⟩
      rw [coef_pd sg, hg, pow_succ]; ring
  choose g sg hg using fun j => it j n
  choose M M0 hM using fun j => torus_bound (sg j).per (sg j).smooth.continuous
  obtain ⟨B, B0, hB⟩ := torus_bound h.per h.smooth.continuous
  refine ⟨B + 4 ^ n * ∑ j, M j, fun p => ?_⟩
  have S0 : 0 ≤ ∑ j, M j := sum_nonneg fun j _ => M0 j
  by_cases hp : p = 0
  · have : W p = 1 := by unfold W; rw [hp, klen_zero, add_zero]
    rw [this, one_pow, mul_one]
    exact (coef_bound hB p).trans (le_add_of_nonneg_right (mul_nonneg (by positivity) S0))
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
  have j1 : 1 ≤ |(p j : ℝ)| := by
    have : p j ≠ 0 := fun h0 => by
      rw [h0, Int.cast_zero, abs_zero] at kj; linarith
    exact_mod_cast Int.one_le_abs this
  have Wj : W p ≤ 4 * |(p j : ℝ)| := by
    unfold W; linarith
  have bj : |(p j : ℝ)| ^ n * ‖coef f p‖ ≤ M j := by
    have := coef_bound (hM j) p
    rwa [hg j p, norm_mul, norm_pow, norm_mul, Complex.norm_I, one_mul,
      Complex.norm_intCast] at this
  calc ‖coef f p‖ * W p ^ n ≤ ‖coef f p‖ * (4 * |(p j : ℝ)|) ^ n :=
        mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (W_pos p).le Wj n) (norm_nonneg _)
    _ = 4 ^ n * (|(p j : ℝ)| ^ n * ‖coef f p‖) := by rw [mul_pow]; ring
    _ ≤ 4 ^ n * ∑ i, M i := mul_le_mul_of_nonneg_left
        (bj.trans (single_le_sum (fun i _ => M0 i) (mem_univ j))) (by positivity)
    _ ≤ B + 4 ^ n * ∑ i, M i := le_add_of_nonneg_left B0

lemma coef_summable {f : R3 → ℂ} (h : SP f) : Summable (coef f) := by
  obtain ⟨C, hC⟩ := coef_decay h 6
  refine Summable.of_norm_bounded (summW.mul_left C) fun p => ?_
  rw [← div_eq_mul_inv, le_div_iff₀ (pow_pos (W_pos p) _)]
  exact hC p

lemma coef_inv {f : R3 → ℂ} (h : SP f) (x : R3) : HasSum (fun p => coef f p * ec p x) (f x) := by
  set F : C(Torus3, ℂ) := ⟨lift f, lift_cont h.per h.smooth.continuous⟩ with hF
  have su : Summable (mFourierCoeff (F : Torus3 → ℂ)) := coef_summable h
  have H := (hasSum_mFourier_series_of_summable su).mapL
    (ContinuousMap.evalCLM ℂ (qm ((2 * Real.pi)⁻¹ • x)))
  have e : (2 * Real.pi) • ((2 * Real.pi)⁻¹ • x) = x := by
    rw [smul_smul, mul_inv_cancel₀ (by positivity), one_smul]
  have v : F (qm ((2 * Real.pi)⁻¹ • x)) = f x := by
    change lift f _ = _
    rw [lift_qm h.per, e]
  simp only [ContinuousMap.evalCLM_apply, ContinuousMap.smul_apply, smul_eq_mul, mF_qm, e, v] at H
  exact H

lemma coef_real {f : R3 → ℂ} (h : ∀ x, (starRingEnd ℂ) (f x) = f x) (p : K) :
    coef f (-p) = (starRingEnd ℂ) (coef f p) := by
  unfold coef mFourierCoeff
  rw [← integral_conj]
  refine integral_congr_ae (Eventually.of_forall fun θ => ?_)
  simp only [neg_neg, smul_eq_mul, map_mul]
  rw [show (starRingEnd ℂ) (lift f θ) = lift f θ from h _, ← mFourier_neg, neg_neg]

/-! ### vector data -/

/-- the Fourier coefficients of a real velocity field -/
noncomputable def uhat (u0 : R3 → R3) (p : K) : V :=
  WithLp.toLp 2 fun i => coef (fun x => (u0 x i : ℂ)) p

/-- `‖u₀‖_{X⁻¹} = ∑_{p ≠ 0} |û₀(p)| / |p|` (the term `p = 0` is `x / 0 = 0`) -/
noncomputable def critNorm (u0 : R3 → R3) : ℝ := ∑' p, ‖uhat u0 p‖ / klen p

/-! ### Galilean change of frame -/

lemma IsSolution.boost {ν : ℝ} {v0 : R3 → R3} {v : ℝ → R3 → R3} {P : ℝ → R3 → ℝ}
    (S : IsSolution ν v0 v P) (m : R3) :
    IsSolution ν (fun x => m + v0 x) (fun t x => m + v t (x - t • m)) (fun t x => P t (x - t • m)) := by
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
  · intro t ht x i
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
    have M := S.momentum t ht y i
    rw [dt] at M
    rw [dm, split, dsp]
    simp only [add_mul, sum_add_distrib]
    linarith

/-! ## The theorem -/

/-- **Global smooth solutions on `T³` from a physical datum.**
If `u₀` is smooth, `2π`-periodic, divergence free and `(47/125) ‖u₀‖_{X⁻¹} < ν`, then the
periodic Navier–Stokes problem (Clay statement (B), period `2π`) is solvable for `u₀`. -/
theorem navierStokes_small (ν : ℝ) (hν : 0 < ν) (u0 : R3 → R3) (h : SmoothDatum u0)
    (small : 47 / 125 * critNorm u0 < ν) : ∃ u P, IsSolution ν u0 u P := by
  set f : Fin 3 → R3 → ℂ := fun i x => (u0 x i : ℂ) with hf
  have sf : ∀ i, SP (f i) := fun i =>
    ⟨Complex.ofRealCLM.contDiff.comp (contDiff_pi.1 h.smooth i), fun x j => by
      simp only [hf, h.periodic]⟩
  have fr : ∀ i x, (starRingEnd ℂ) (f i x) = f i x := fun i x => Complex.conj_ofReal _
  set a : K → V := fun p => if p = 0 then 0 else uhat u0 p with ha
  set m : R3 := fun i => (coef (f i) 0).re with hm
  have mr : ∀ i, (m i : ℂ) = coef (f i) 0 := by
    intro i
    have := coef_real (fr i) 0
    rw [neg_zero] at this
    exact (Complex.conj_eq_iff_re.1 this.symm)
  have ai : ∀ p, p ≠ 0 → ∀ i, a p i = coef (f i) p := fun p hp i => by
    simp only [ha, if_neg hp]; rfl
  have a0 : a 0 = 0 := by simp [ha]
  have decay : ∀ n : ℕ, ∃ C, ∀ p, ‖a p‖ * W p ^ n ≤ C := by
    intro n
    choose C hC using fun i => coef_decay (sf i) n
    refine ⟨∑ i, C i, fun p => ?_⟩
    have le : ‖a p‖ ≤ ∑ i, ‖coef (f i) p‖ := by
      by_cases hp : p = 0
      · rw [hp, a0, norm_zero]; exact sum_nonneg fun _ _ => norm_nonneg _
      have s : ‖a p‖ ^ 2 ≤ (∑ i, ‖coef (f i) p‖) ^ 2 := by
        rw [EuclideanSpace.norm_sq_eq]
        simp only [ai p hp]
        exact sum_sq_le_sq_sum_of_nonneg fun _ _ => norm_nonneg _
      exact (pow_le_pow_iff_left₀ (norm_nonneg _) (sum_nonneg fun _ _ => norm_nonneg _)
        two_ne_zero).1 s
    refine (mul_le_mul_of_nonneg_right le (pow_nonneg (W_pos p).le _)).trans ?_
    rw [sum_mul]
    exact sum_le_sum fun i _ => hC i p
  obtain ⟨C, hC⟩ := decay 6
  have C0 : 0 ≤ C := le_trans (mul_nonneg (norm_nonneg _) (pow_nonneg (W_pos 0).le _)) (hC 0)
  have le6 : ∀ p, ‖a p‖ ≤ C * (W p ^ 6)⁻¹ := fun p => by
    rw [← div_eq_mul_inv, le_div_iff₀ (pow_pos (W_pos p) _)]; exact hC p
  have leC : ∀ p, ‖a p‖ ≤ C := fun p =>
    (le_mul_of_one_le_right (norm_nonneg _) (one_le_pow₀ (W_one p))).trans (hC p)
  have D : Datum a := by
    refine ⟨a0, fun p => ?_, fun p => ?_, ?_, ?_⟩
    · by_cases hp : p = 0
      · rw [hp, neg_zero, a0]; ext i; simp
      ext i
      rw [cj_apply, ai _ (neg_ne_zero.2 hp), ai _ hp]
      exact coef_real (fr i) p
    · by_cases hp : p = 0
      · rw [hp, a0]; simp [dot]
      have z : ∑ i, I * (p i : ℂ) * coef (f i) p = 0 := by
        simp only [← coef_pd (sf _)]
        unfold coef mFourierCoeff
        have integ : ∀ i ∈ (univ : Finset (Fin 3)),
            Integrable fun θ : Torus3 => mFourier (-p) θ • lift (pd i (f i)) θ := by
          intro i _
          have g := (sf i).pd i
          exact ((mFourier (-p)).continuous.smul
            (lift_cont g.per g.smooth.continuous)).integrable_of_hasCompactSupport
              (HasCompactSupport.of_compactSpace _)
        rw [← integral_finsetSum _ integ]
        have zero : ∀ x, ∑ i, pd i (f i) x = 0 := by
          intro x
          have e : ∀ i, pd i (f i) x = ((pd i (fun y => u0 y i) x : ℝ) : ℂ) := by
            intro i
            have d := ((contDiff_pi.1 h.smooth i).differentiable (by simp)) x
            have c := Complex.ofRealCLM.hasFDerivAt.comp x d.hasFDerivAt
            unfold NS.pd
            rw [show f i = Complex.ofRealCLM ∘ fun y => u0 y i from rfl, c.fderiv]
            rfl
          simp only [e, ← Complex.ofReal_sum, h.divfree, Complex.ofReal_zero]
        refine integral_eq_zero_of_ae (Eventually.of_forall fun θ => ?_)
        simp only [Pi.zero_apply, ← smul_sum]
        unfold lift
        rw [zero, smul_zero]
      simp only [dot, wv, ai p hp, Complex.ofReal_intCast]
      rw [Fin.sum_univ_three] at z
      have : I * ((p 0 : ℂ) * coef (f 0) p + (p 1 : ℂ) * coef (f 1) p + (p 2 : ℂ) * coef (f 2) p)
          = 0 := by rw [← z]; ring
      exact (mul_eq_zero.1 this).resolve_left I_ne_zero
    · refine Summable.of_nonneg_of_le (fun _ => sq_nonneg _) (fun p => ?_) (summW.mul_left (C * C))
      rw [sq, mul_assoc]
      exact mul_le_mul (leC p) (le6 p) (norm_nonneg _) C0
    · refine Summable.of_nonneg_of_le (fun _ => div_nonneg (norm_nonneg _) (klen_nonneg _))
        (fun p => ?_) (summW.mul_left C)
      by_cases hp : p = 0
      · rw [hp, klen_zero, div_zero]; exact mul_nonneg C0 (inv_nonneg.2 (pow_nonneg (W_pos 0).le _))
      exact (div_le_self (norm_nonneg _) (one_le_klen hp)).trans (le6 p)
  have crit : ∑' p, ‖a p‖ / klen p = critNorm u0 := by
    refine tsum_congr fun p => ?_
    by_cases hp : p = 0
    · rw [hp, klen_zero, div_zero, div_zero]
    · simp only [ha, if_neg hp]
  set v0 : R3 → R3 := fun x i => u0 x i - m i with hv0
  have inv : ∀ x i, ∑' p, a p i * ec p x = (v0 x i : ℂ) := by
    intro x i
    have H := (coef_inv (sf i) x).sub (hasSum_ite_eq (0 : K) (coef (f i) 0))
    have e : (fun p => a p i * ec p x)
        = fun p => coef (f i) p * ec p x - if p = 0 then coef (f i) 0 else 0 := by
      funext p
      by_cases hp : p = 0
      · have e1 : ec 0 x = 1 := by
          have : (∑ k, (((0:K) k : ℤ) : ℝ) * x k) = 0 := by simp
          rw [ec.eq_def, this]; simp
        rw [if_pos hp, hp, a0, e1]; simp
      · rw [if_neg hp, sub_zero, ai p hp]
    rw [e, H.tsum_eq]
    simp only [hv0, Complex.ofReal_sub, mr]
    rfl
  obtain ⟨v, P, S⟩ := classical_of_coeff ν hν a D (by rwa [crit]) decay v0 inv
  have e : (fun x => m + v0 x) = u0 := by
    funext x i; simp [hv0]
  exact ⟨_, _, e ▸ S.boost m⟩

/-- Every smooth periodic solenoidal datum is globally solvable once the viscosity is large
enough.  (The hypothesis of `navierStokes_small` is therefore never vacuous.) -/
theorem navierStokes_large_viscosity (u0 : R3 → R3) (h : SmoothDatum u0) :
    ∃ ν0, 0 ≤ ν0 ∧ ∀ ν, ν0 < ν → ∃ u P, IsSolution ν u0 u P := by
  have c : 0 ≤ critNorm u0 := tsum_nonneg fun p => div_nonneg (norm_nonneg _) (klen_nonneg _)
  refine ⟨47 / 125 * critNorm u0, mul_nonneg (by norm_num) c, fun ν hν => ?_⟩
  exact navierStokes_small ν (lt_of_le_of_lt (mul_nonneg (by norm_num) c) hν) u0 h hν

end

end NS

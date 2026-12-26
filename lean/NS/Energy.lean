import NS.Continuation

/-!
# Energy identity, and the exact finite-time form of global regularity

Every global smooth periodic solution has `∫₀^∞ D < ∞` (`D` = dissipation), hence gets below the
`X⁻¹` threshold at some time.  Together with `continuation` this gives an equivalence.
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

/-! ### product rules on `ℝ³` -/

lemma pd_mul (f g : R3 → ℂ) (j : Fin 3) (x : R3) (hf : DifferentiableAt ℝ f x)
    (hg : DifferentiableAt ℝ g x) :
    pd j (fun y => f y * g y) x = f x * pd j g x + pd j f x * g x := by
  unfold pd
  rw [fderiv_fun_mul hf hg]
  simp [mul_comm]

lemma pd_sub' (f g : R3 → ℂ) (j : Fin 3) (x : R3) (hf : DifferentiableAt ℝ f x)
    (hg : DifferentiableAt ℝ g x) : pd j (fun y => f y - g y) x = pd j f x - pd j g x := by
  unfold pd
  rw [fderiv_fun_sub hf hg]; rfl

lemma pd_sum' (f : Fin 3 → R3 → ℂ) (j : Fin 3) (x : R3) (hf : ∀ i, DifferentiableAt ℝ (f i) x) :
    pd j (fun y => ∑ i, f i y) x = ∑ i, pd j (f i) x := by
  unfold pd
  rw [fderiv_fun_sum fun i _ => hf i]
  simp

lemma pd_cmul (f : R3 → ℂ) (c : ℂ) (j : Fin 3) (x : R3) (hf : DifferentiableAt ℝ f x) :
    pd j (fun y => c * f y) x = c * pd j f x := by
  unfold pd
  rw [fderiv_const_mul hf]; simp

lemma SP.diff {f : R3 → ℂ} (h : SP f) (x : R3) : DifferentiableAt ℝ f x :=
  (h.smooth.differentiable (by simp)) x

/-! ### Parseval -/

lemma parseval {g : R3 → ℂ} (h : SP g) (re : ∀ x, (starRingEnd ℂ) (g x) = g x) :
    HasSum (fun q => ((‖coef g q‖ ^ 2 : ℝ) : ℂ)) (coef (fun x => g x * g x) 0) := by
  have s := (coef_summable h).norm
  have s2 : Summable fun q => ‖coef g q‖ ^ 2 := by
    obtain ⟨M, _, hM⟩ := torus_bound h.per h.smooth.continuous
    refine Summable.of_nonneg_of_le (fun q => sq_nonneg _) (fun q => ?_) (s.mul_left M)
    rw [sq]
    exact mul_le_mul_of_nonneg_right (coef_bound hM q) (norm_nonneg _)
  have e : coef (fun x => g x * g x) 0 = ∑' q, ((‖coef g q‖ ^ 2 : ℝ) : ℂ) := by
    rw [coef_mul h h]
    refine tsum_congr fun q => ?_
    rw [zero_sub, coef_real re, Complex.mul_conj']
    push_cast; rfl
  rw [e]
  exact (Complex.summable_ofReal.2 s2).hasSum

/-! ### energy and dissipation -/

def diss (u : ℝ → R3 → R3) (t : ℝ) : ℝ := ∑' p, klen p ^ 2 * ‖am u t p‖ ^ 2
def energyF (u : ℝ → R3 → R3) (t : ℝ) : ℝ := ∑' p, ‖am u t p‖ ^ 2

def Ef (u : ℝ → R3 → R3) (z : ℝ × R3) : ℂ := ∑ i, Uc u i z * Uc u i z
def Df (u : ℝ → R3 → R3) (z : ℝ × R3) : ℂ := ∑ i, ∑ j, dX j (Uc u i) z * dX j (Uc u i) z

section
variable {ν : ℝ} {u0 : R3 → R3} {u : ℝ → R3 → R3} {P : ℝ → R3 → ℝ}

lemma jsE (S : IsSolution ν u0 u P) : JS (Ef u) :=
  ⟨ContDiffOn.sum fun i _ => ((S.upto 0).jsU i).smooth.mul ((S.upto 0).jsU i).smooth,
    fun t ht x j => by
      change (∑ i, _) = ∑ i, _
      refine sum_congr rfl fun i _ => ?_
      have h := ((S.upto 0).jsU i).per t ht x j
      simp only at h ⊢; rw [h]⟩

lemma jsD (S : IsSolution ν u0 u P) : JS (Df u) := by
  have d : ∀ i j, JS (dX j (Uc u i)) := fun i j => ((S.upto 0).jsU i).dX j
  refine ⟨ContDiffOn.sum fun i _ => ContDiffOn.sum fun j _ => (d i j).smooth.mul (d i j).smooth,
    fun t ht x k => ?_⟩
  change (∑ i, _) = ∑ i, _
  refine sum_congr rfl fun i _ => sum_congr rfl fun j _ => ?_
  have h := (d i j).per t ht x k
  simp only at h ⊢; rw [h]

lemma am_real (S : IsSolution ν u0 u P) (t : ℝ) (i : Fin 3) :
    ∀ x, (starRingEnd ℂ) (Uc u i (t, x)) = Uc u i (t, x) := fun _ => Complex.conj_ofReal _

lemma energy_hasSum (S : IsSolution ν u0 u P) {t : ℝ} (ht : 0 ≤ t) :
    HasSum (fun q => ((‖am u t q‖ ^ 2 : ℝ) : ℂ)) (coef (fun x => Ef u (t, x)) 0) := by
  have sp : ∀ i, SP fun x => Uc u i (t, x) := fun i => ((S.upto 0).jsU i).slice ht
  have e : coef (fun x => Ef u (t, x)) 0
      = ∑ i, coef (fun x => Uc u i (t, x) * Uc u i (t, x)) 0 :=
    coef_sum (fun i => (sp i).mul (sp i)) 0
  rw [e]
  refine (hasSum_sum fun i _ => parseval (sp i) (am_real S t i)).congr_fun fun q => ?_
  rw [EuclideanSpace.norm_sq_eq, Complex.ofReal_sum]
  rfl

lemma diss_hasSum (S : IsSolution ν u0 u P) {t : ℝ} (ht : 0 ≤ t) :
    HasSum (fun q => ((klen q ^ 2 * ‖am u t q‖ ^ 2 : ℝ) : ℂ)) (coef (fun x => Df u (t, x)) 0) := by
  have sp : ∀ i, SP fun x => Uc u i (t, x) := fun i => ((S.upto 0).jsU i).slice ht
  have eX : ∀ i j, (fun x => dX j (Uc u i) (t, x)) = pd j (fun x => Uc u i (t, x)) :=
    fun i j => funext fun x => dX_eq ((S.upto 0).jsU i) j ht x
  have e : coef (fun x => Df u (t, x)) 0 = ∑ i, ∑ j, coef (fun x =>
      pd j (fun y => Uc u i (t, y)) x * pd j (fun y => Uc u i (t, y)) x) 0 := by
    have e0 : (fun x => Df u (t, x)) = fun x => ∑ i, ∑ j,
        pd j (fun y => Uc u i (t, y)) x * pd j (fun y => Uc u i (t, y)) x := by
      funext x
      refine sum_congr rfl fun i _ => sum_congr rfl fun j _ => ?_
      rw [dX_eq ((S.upto 0).jsU i) j ht x]
    rw [e0, coef_sum (fun i => SP.sum fun j => ((sp i).pd j).mul ((sp i).pd j))]
    exact sum_congr rfl fun i _ => coef_sum (fun j => ((sp i).pd j).mul ((sp i).pd j)) 0
  have re : ∀ i j x, (starRingEnd ℂ) (pd j (fun y => Uc u i (t, y)) x)
      = pd j (fun y => Uc u i (t, y)) x := by
    intro i j x
    have h : pd j (fun y => Uc u i (t, y)) x = ((pd j (fun y => u t y i) x : ℝ) : ℂ) :=
      pd_ofReal _ j x (((S.upto 0).sliceR ht i).differentiable (by simp) x)
    rw [h, Complex.conj_ofReal]
  rw [e]
  refine (hasSum_sum fun i _ => hasSum_sum fun j _ =>
    parseval ((sp i).pd j) (re i j)).congr_fun fun q => ?_
  have c : ∀ i j, ‖coef (pd j fun y => Uc u i (t, y)) q‖ ^ 2 = (q j : ℝ) ^ 2 * ‖am u t q i‖ ^ 2 := by
    intro i j
    rw [coef_pd (sp i), norm_mul, norm_mul, Complex.norm_I, one_mul, Complex.norm_intCast,
      mul_pow, sq_abs, am_apply]
  simp only [c, ← Complex.ofReal_sum]
  congr 1
  rw [klen_sq3, EuclideanSpace.norm_sq_eq, mul_sum]
  refine sum_congr rfl fun i _ => ?_
  simp only [Fin.sum_univ_three]
  ring

lemma diss_eq (S : IsSolution ν u0 u P) {t : ℝ} (ht : 0 ≤ t) :
    coef (fun x => Df u (t, x)) 0 = (diss u t : ℂ) := by
  have h := diss_hasSum S ht
  rw [diss, Complex.ofReal_tsum]
  exact h.tsum_eq.symm

lemma energy_eq (S : IsSolution ν u0 u P) {t : ℝ} (ht : 0 ≤ t) :
    coef (fun x => Ef u (t, x)) 0 = (energyF u t : ℂ) := by
  have h := energy_hasSum S ht
  rw [energyF, Complex.ofReal_tsum]
  exact h.tsum_eq.symm

lemma diss_summable (S : IsSolution ν u0 u P) {t : ℝ} (ht : 0 ≤ t) :
    Summable fun p => klen p ^ 2 * ‖am u t p‖ ^ 2 :=
  Complex.summable_ofReal.1 (diss_hasSum S ht).summable

/-- `d/dt ∫|u|² = -2ν ∫|∇u|²` at the level of the mean -/
lemma dT_energy (S : IsSolution ν u0 u P) {t : ℝ} (ht : 0 ≤ t) :
    coef (fun x => dT (Ef u) (t, x)) 0 = -(2 * ν : ℂ) * (diss u t : ℂ) := by
  have U := S.upto t
  set f : Fin 3 → R3 → ℂ := fun i x => Uc u i (t, x) with hf
  set p : R3 → ℂ := fun x => Qc P (t, x) with hp
  have sf : ∀ i, SP (f i) := fun i => (U.jsU i).slice ht
  have sp : SP p := U.jsP.slice ht
  set sq : R3 → ℂ := fun x => ∑ i, f i x * f i x with hsq
  have ssq : SP sq := SP.sum fun i => (sf i).mul (sf i)
  set A : Fin 3 → R3 → ℂ := fun j x => ∑ i, f i x * pd j (f i) x with hA
  have sA : ∀ j, SP (A j) := fun j => SP.sum fun i => (sf i).mul ((sf i).pd j)
  set G : Fin 3 → R3 → ℂ := fun j x =>
    (ν : ℂ) * A j x - f j x * p x - (1/2 : ℂ) * (f j x * sq x) with hG
  have sG : ∀ j, SP (G j) := fun j =>
    (((sA j).cmul _).sub ((sf j).mul sp)).sub (((sf j).mul ssq).cmul _)
  have dE : ∀ x, dT (Ef u) (t, x) = ∑ i, 2 * (f i x * dT (Uc u i) (t, x)) := by
    intro x
    have a := (dT_eq (jsE S) ht x).derivWithin (uniqueDiffOn_Ici 0 t ht)
    have b : HasDerivWithinAt (fun s => Ef u (s, x))
        (∑ i, (dT (Uc u i) (t, x) * f i x + f i x * dT (Uc u i) (t, x))) (Set.Ici 0) t :=
      HasDerivWithinAt.fun_sum fun i _ => (dT_eq (U.jsU i) ht x).mul (dT_eq (U.jsU i) ht x)
    rw [← a, b.derivWithin (uniqueDiffOn_Ici 0 t ht)]
    exact sum_congr rfl fun i _ => by ring
  have dive : ∀ x, ∑ j, pd j (f j) x = 0 := by
    intro x
    have e : ∀ i, pd i (f i) x = ((pd i (fun y => u t y i) x : ℝ) : ℂ) :=
      fun i => pd_ofReal _ i x ((U.sliceR ht i).differentiable (by simp) x)
    rw [sum_congr rfl fun i _ => e i, ← Complex.ofReal_sum, U.divfree t ht x, Complex.ofReal_zero]
  have key : ∀ x, dT (Ef u) (t, x)
      = -(2 * ν : ℂ) * Df u (t, x) + 2 * ∑ j, pd j (G j) x := by
    intro x
    have d := fun i => (sf i).diff x
    have dd := fun i j => ((sf i).pd j).diff x
    have dp := sp.diff x
    have pdsq : ∀ j, pd j sq x = 2 * ∑ i, f i x * pd j (f i) x := by
      intro j
      rw [hsq, pd_sum' (fun i x => f i x * f i x) j x fun i => (d i).mul (d i), mul_sum]
      refine sum_congr rfl fun i _ => ?_
      rw [pd_mul _ _ _ _ (d i) (d i)]; ring
    have pdA : ∀ j, pd j (A j) x = ∑ i, (f i x * pd j (pd j (f i)) x
        + pd j (f i) x * pd j (f i) x) := by
      intro j
      rw [hA, pd_sum' (fun i x => f i x * pd j (f i) x) j x fun i => (d i).mul (dd i j)]
      exact sum_congr rfl fun i _ => pd_mul _ _ _ _ (d i) (dd i j)
    have pdG : ∀ j, pd j (G j) x = (ν : ℂ) * pd j (A j) x - (f j x * pd j p x + pd j (f j) x * p x)
        - (1/2 : ℂ) * (f j x * pd j sq x + pd j (f j) x * sq x) := by
      intro j
      have d1 : DifferentiableAt ℝ (fun x => (ν : ℂ) * A j x) x := ((sA j).cmul _).diff x
      have d2 : DifferentiableAt ℝ (fun x => f j x * p x) x := ((sf j).mul sp).diff x
      have d3 : DifferentiableAt ℝ (fun x => (1/2 : ℂ) * (f j x * sq x)) x :=
        (((sf j).mul ssq).cmul _).diff x
      have d12 : DifferentiableAt ℝ (fun x => (ν : ℂ) * A j x - f j x * p x) x := d1.sub d2
      rw [hG]
      rw [pd_sub' _ _ j x d12 d3, pd_sub' _ _ j x d1 d2, pd_cmul _ _ j x ((sA j).diff x),
        pd_cmul _ _ j x (((sf j).mul ssq).diff x), pd_mul _ _ _ _ (d j) dp,
        pd_mul _ _ _ _ (d j) (ssq.diff x)]
    have mom : ∀ i, dT (Uc u i) (t, x) = (ν : ℂ) * (∑ j, pd j (pd j (f i)) x) - pd i p x
        - ∑ j, f j x * pd j (f i) x := fun i => U.momentumC ht le_rfl i x
    have D : Df u (t, x) = ∑ i, ∑ j, pd j (f i) x * pd j (f i) x :=
      sum_congr rfl fun i _ => sum_congr rfl fun j _ => by rw [dX_eq (U.jsU i) j ht x]
    have dv := dive x
    have sqx : sq x = ∑ i, f i x * f i x := rfl
    rw [dE x, D]
    simp only [pdG, pdA, pdsq, sqx, mom]
    simp only [Fin.sum_univ_three] at dv ⊢
    linear_combination (2 * p x + (f 0 x * f 0 x + f 1 x * f 1 x + f 2 x * f 2 x)) * dv
  have sD : SP fun x => Df u (t, x) := (jsD S).slice ht
  have sdG : SP fun x => ∑ j, pd j (G j) x := SP.sum fun j => (sG j).pd j
  have z : coef (fun x => ∑ j, pd j (G j) x) 0 = 0 := by
    rw [coef_sum (fun j => (sG j).pd j)]
    refine sum_eq_zero fun j _ => ?_
    rw [coef_pd (sG j)]; simp
  rw [funext key, coef_add (sD.cmul _) (sdG.cmul _), coef_cmul, coef_cmul, z, mul_zero, add_zero,
    diss_eq S ht]

lemma diss_cont (S : IsSolution ν u0 u P) : ContinuousOn (diss u) (Set.Ici 0) := by
  refine (Complex.continuous_re.comp_continuousOn (coef_time_cont (jsD S) 0)).congr fun t ht => ?_
  change diss u t = (coef (fun x => Df u (t, x)) 0).re
  rw [diss_eq S ht, Complex.ofReal_re]

/-- **Energy identity** for classical solutions. -/
theorem energy_identity_classical (S : IsSolution ν u0 u P) {t : ℝ} (ht : 0 ≤ t) :
    energyF u t + 2 * ν * (∫ s in (0:ℝ)..t, diss u s) = energyF u 0 := by
  have h := coef_ftc (jsE S) ht 0
  have i : (∫ s in (0:ℝ)..t, coef (fun x => dT (Ef u) (s, x)) 0)
      = ((∫ s in (0:ℝ)..t, -(2 * ν) * diss u s : ℝ) : ℂ) := by
    rw [← intervalIntegral.integral_ofReal]
    refine intervalIntegral.integral_congr fun s hs => ?_
    rw [Set.uIcc_of_le ht] at hs
    simp only [dT_energy S hs.1]
    push_cast; ring
  rw [i, energy_eq S ht, energy_eq S le_rfl, intervalIntegral.integral_const_mul] at h
  have := Complex.ofReal_injective (h.trans (Complex.ofReal_add _ _).symm)
  linarith

/-- the dissipation gets arbitrarily small -/
lemma diss_small (ν : ℝ) (hν : 0 < ν) (S : IsSolution ν u0 u P) (ε : ℝ) (hε : 0 < ε) :
    ∃ t, 0 ≤ t ∧ diss u t < ε := by
  by_contra h
  push Not at h
  have E0 : 0 ≤ energyF u 0 := tsum_nonneg fun _ => sq_nonneg _
  set T := (energyF u 0 + 1) / (2 * ν * ε) with hT
  have T0 : 0 ≤ T := div_nonneg (by linarith) (by positivity)
  have eT : 2 * ν * (T * ε) = energyF u 0 + 1 := by
    rw [hT]; field_simp
  have ci : IntervalIntegrable (diss u) volume 0 T := by
    refine ContinuousOn.intervalIntegrable ((diss_cont S).mono ?_)
    rw [Set.uIcc_of_le T0]; exact Icc_subset_Ici_self
  have low : T * ε ≤ ∫ s in (0:ℝ)..T, diss u s := by
    have := intervalIntegral.integral_mono_on T0 (intervalIntegrable_const (c := ε)) ci
      fun s hs => h s hs.1
    simpa using this
  have id := energy_identity_classical S T0
  have ET : 0 ≤ energyF u T := tsum_nonneg fun _ => sq_nonneg _
  have := mul_le_mul_of_nonneg_left low (by positivity : (0:ℝ) ≤ 2 * ν)
  linarith

end

/-! ### interpolation -/

lemma summ_four : Summable fun p : K => ((klen p ^ 2)⁻¹) ^ 2 := by
  set f : ℤ → ℝ := fun n => ((1 + |(n:ℝ)|) ^ ((4:ℝ)/3))⁻¹ with hf
  have f0 : ∀ n, 0 ≤ f n := fun n => by positivity
  have nat : Summable fun n : ℕ => ((1 + (n:ℝ)) ^ ((4:ℝ)/3))⁻¹ := by
    have h : Summable fun n : ℕ => (((n:ℝ)) ^ ((4:ℝ)/3))⁻¹ :=
      Real.summable_nat_rpow_inv.2 (by norm_num)
    refine ((summable_nat_add_iff 1).2 h).congr fun n => ?_
    rw [Nat.cast_add, Nat.cast_one, add_comm]
  have sf : Summable f := by
    refine Summable.of_nat_of_neg (nat.congr fun n => ?_) (nat.congr fun n => ?_)
    · simp [hf]
    · simp [hf]
  have Pr : Summable fun p : K => ∏ i, f (p i) := by
    refine summable_of_sum_le (c := (∑' n, f n) ^ 3) (fun p => prod_nonneg fun i _ => f0 _)
      fun Q => ?_
    set R : Finset ℤ := Q.biUnion fun p => Finset.univ.image p with hR
    have sub : Q ⊆ Fintype.piFinset fun _ : Fin 3 => R := fun p hp =>
      Fintype.mem_piFinset.2 fun i => mem_biUnion.2 ⟨p, hp, mem_image_of_mem _ (mem_univ _)⟩
    refine (sum_le_sum_of_subset_of_nonneg sub fun p _ _ =>
      prod_nonneg fun i _ => f0 _).trans ?_
    rw [← Finset.prod_univ_sum (fun _ : Fin 3 => R) (fun _ n => f n), prod_const, card_univ,
      Fintype.card_fin]
    exact pow_le_pow_left₀ (sum_nonneg fun n _ => f0 n) (sf.sum_le_tsum _ fun n _ => f0 n) 3
  refine Summable.of_nonneg_of_le (fun p => sq_nonneg _) (fun p => ?_) (Pr.mul_left 16)
  by_cases hp : p = 0
  · rw [hp, klen_zero]
    simp only [zero_pow two_ne_zero, inv_zero]
    exact mul_nonneg (by norm_num) (prod_nonneg fun i _ => f0 _)
  have k1 := one_le_klen hp
  have a : ((klen p ^ 2)⁻¹) ^ 2 ≤ 16 * (W p ^ 4)⁻¹ := by
    have w : W p ^ 4 ≤ (2 * klen p) ^ 4 :=
      pow_le_pow_left₀ (W_pos p).le (by unfold W; linarith) 4
    rw [inv_pow, ← pow_mul, ← div_eq_mul_inv, le_div_iff₀ (pow_pos (W_pos p) _),
      inv_mul_le_iff₀ (by positivity)]
    calc W p ^ 4 ≤ (2 * klen p) ^ 4 := w
      _ = klen p ^ (2 * 2) * 16 := by ring
  have b : (W p ^ 4)⁻¹ ≤ ∏ i, f (p i) := by
    have e : (W p ^ 4)⁻¹ = ∏ _i : Fin 3, (W p ^ ((4:ℝ)/3))⁻¹ := by
      rw [prod_const, card_univ, Fintype.card_fin, inv_pow, ← Real.rpow_natCast (W p ^ ((4:ℝ)/3)),
        ← Real.rpow_mul (W_pos p).le, ← Real.rpow_natCast (W p) 4]
      norm_num
    rw [e]
    refine prod_le_prod₀ (fun i _ => inv_nonneg.2 (Real.rpow_nonneg (W_pos p).le _)) fun i _ => ?_
    refine inv_anti₀ (Real.rpow_pos_of_pos (by positivity) _)
      (Real.rpow_le_rpow (by positivity) ?_ (by norm_num))
    exact add_le_add_right (abs_le_klen p i) 1
  exact a.trans (mul_le_mul_of_nonneg_left b (by norm_num))

/-- the constant in `‖u‖_{X⁻¹} ≤ √(K · D)` -/
def Kc : ℝ := ∑' p : K, ((klen p ^ 2)⁻¹) ^ 2

lemma Kc_nonneg : 0 ≤ Kc := tsum_nonneg fun _ => sq_nonneg _

lemma crit_le {ν : ℝ} {u0 : R3 → R3} {u : ℝ → R3 → R3} {P : ℝ → R3 → ℝ}
    (S : IsSolution ν u0 u P) {t : ℝ} (ht : 0 ≤ t) :
    critNorm (u t) ≤ Real.sqrt (diss u t * Kc) := by
  have D0 : 0 ≤ diss u t := tsum_nonneg fun _ => mul_nonneg (sq_nonneg _) (sq_nonneg _)
  refine Real.tsum_le_of_sum_le (fun p => div_nonneg (norm_nonneg _) (klen_nonneg _)) fun Q => ?_
  refine Real.le_sqrt_of_sq_le ?_
  have e : ∀ p, ‖uhat (u t) p‖ / klen p = (klen p * ‖am u t p‖) * (klen p ^ 2)⁻¹ := by
    intro p
    change ‖am u t p‖ / klen p = _
    by_cases h : klen p = 0
    · simp [h]
    field_simp
  rw [sum_congr rfl fun p _ => e p]
  refine (sum_mul_sq_le_sq_mul_sq Q _ _).trans (mul_le_mul ?_ ?_ (sum_nonneg fun _ _ => sq_nonneg _) D0)
  · simp only [mul_pow]
    exact (diss_summable S ht).sum_le_tsum Q fun _ _ => mul_nonneg (sq_nonneg _) (sq_nonneg _)
  · exact summ_four.sum_le_tsum Q fun _ _ => sq_nonneg _

/-- **Every global smooth solution eventually gets below the threshold.** -/
theorem global_reaches_small (ν : ℝ) (hν : 0 < ν) (u0 : R3 → R3) (u : ℝ → R3 → R3)
    (P : ℝ → R3 → ℝ) (S : IsSolution ν u0 u P) :
    ∃ T, 0 ≤ T ∧ 47 / 125 * critNorm (u T) < ν := by
  have K0 := Kc_nonneg
  set k := Real.sqrt Kc with hk
  have k0 : 0 ≤ k := Real.sqrt_nonneg _
  set e := ν / (k + 1) with he
  have e0 : 0 < e := div_pos hν (by linarith)
  obtain ⟨t, t0, ht⟩ := diss_small ν hν S (e ^ 2) (pow_pos e0 2)
  refine ⟨t, t0, ?_⟩
  have c : critNorm (u t) ≤ e * k := by
    refine (crit_le S t0).trans ?_
    refine (Real.sqrt_le_sqrt (mul_le_mul_of_nonneg_right ht.le K0)).trans (le_of_eq ?_)
    rw [Real.sqrt_mul (sq_nonneg _), Real.sqrt_sq e0.le]
  have ek : e * k < ν := by
    have : e * (k + 1) = ν := by rw [he]; field_simp
    nlinarith
  have c0 : 0 ≤ critNorm (u t) :=
    tsum_nonneg fun p => div_nonneg (norm_nonneg _) (klen_nonneg _)
  linarith

/-- **Global regularity is a finite-time property.**  A datum has a global smooth periodic
solution iff some smooth solution on a finite window gets below `(47/125)‖u(T)‖_{X⁻¹} < ν`. -/
theorem global_iff_reaches_small (ν : ℝ) (hν : 0 < ν) (u0 : R3 → R3) :
    (∃ u P, IsSolution ν u0 u P) ↔
      ∃ τ u P, IsSolutionOn ν u0 u P τ ∧ ∃ T, 0 ≤ T ∧ T < τ ∧ 47 / 125 * critNorm (u T) < ν := by
  constructor
  · rintro ⟨u, P, S⟩
    obtain ⟨T, T0, h⟩ := global_reaches_small ν hν u0 u P S
    exact ⟨T + 1, u, P, S.on _, T, T0, lt_add_one T, h⟩
  · rintro ⟨τ, u, P, S, T, T0, Tτ, h⟩
    exact continuation ν hν u0 u P τ S T T0 Tτ h

end

end NS

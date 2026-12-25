import NS.Galerkin

/-!
# Uniform-in-truncation a priori bounds
-/

namespace NS

open Complex Finset Set MeasureTheory
open scoped Topology

variable (S : Finset K) (ν : ℝ)

/-- `u` solves the Galerkin system on `[0,∞)` in the class of real solenoidal fields -/
structure Sol (u : ℝ → E S) : Prop where
  deriv : ∀ t, 0 ≤ t → HasDerivWithinAt u (Fv S ν (u t)) (Ici t) t
  field : ∀ t, 0 ≤ t → Field S (ext S (u t))
  cont : ContinuousOn u (Ici 0)

noncomputable def Xn (x : E S) : ℝ := ∑ p : S, ‖x p‖ / klen p
noncomputable def Yn (x : E S) : ℝ := ∑ p : S, ‖x p‖ * klen p
noncomputable def Dn (x : E S) : ℝ := ∑ p : S, klen p ^ 2 * ‖x p‖ ^ 2

lemma cont_comp {u : ℝ → E S} (h : ContinuousOn u (Ici 0)) (p : S) :
    ContinuousOn (fun t => u t p) (Ici 0) := (continuous_apply p).comp_continuousOn h

lemma cont_Yn {u : ℝ → E S} (h : ContinuousOn u (Ici 0)) : ContinuousOn (fun t => Yn S (u t)) (Ici 0) :=
  continuousOn_finsetSum _ fun p _ => (cont_comp S h p).norm.mul continuousOn_const

lemma cont_Dn {u : ℝ → E S} (h : ContinuousOn u (Ici 0)) : ContinuousOn (fun t => Dn S (u t)) (Ici 0) :=
  continuousOn_finsetSum _ fun p _ => continuousOn_const.mul ((cont_comp S h p).norm.pow 2)

/-- right derivative of a primitive -/
lemma hasDerivWithinAt_primitive {f : ℝ → ℝ} (hf : ContinuousOn f (Ici 0)) {t : ℝ} (ht : 0 ≤ t) :
    HasDerivWithinAt (fun s => ∫ x in (0:ℝ)..s, f x) (f t) (Ici t) t := by
  have hsub : uIcc 0 t ⊆ Ici (0:ℝ) := by
    rw [uIcc_of_le ht]; exact Icc_subset_Ici_self
  refine intervalIntegral.integral_hasDerivWithinAt_right
    ((hf.mono hsub).intervalIntegrable) (s := Ici t) (t := Ioi t) ?_ ?_
  · exact (hf.mono (show Ioi t ⊆ Ici (0:ℝ) from fun x (hx : t < x) => ht.trans hx.le)).stronglyMeasurableAtFilter_nhdsWithin measurableSet_Ioi t
  · exact (hf t ht).mono (show Ioi t ⊆ Ici (0:ℝ) from fun x (hx : t < x) => ht.trans hx.le)

lemma cont_primitive {f : ℝ → ℝ} (hf : ContinuousOn f (Ici 0)) (T : ℝ) (hT : 0 ≤ T) :
    ContinuousOn (fun s => ∫ x in (0:ℝ)..s, f x) (Icc 0 T) := by
  have := intervalIntegral.continuousOn_primitive_interval (a := 0) (b := T) (μ := volume)
    (f := f) ((hf.mono (by rw [uIcc_of_le hT]; exact Icc_subset_Ici_self)).integrableOn_compact
      isCompact_uIcc)
  rwa [uIcc_of_le hT] at this

/-- **Energy identity**. -/
theorem energy_identity (u : ℝ → E S) (H : Sol S ν u) (t : ℝ) (ht : 0 ≤ t) :
    energy S (u t) + 2 * ν * (∫ s in (0:ℝ)..t, Dn S (u s)) = energy S (u 0) := by
  set h : ℝ → ℝ := fun s => energy S (u s) + 2 * ν * ∫ x in (0:ℝ)..s, Dn S (u x) with hh
  have hc : ContinuousOn h (Icc 0 t) :=
    (continuousOn_finsetSum _ fun p _ =>
      (((cont_comp S H.cont p).mono Icc_subset_Ici_self).norm).pow 2).add
      (continuousOn_const.mul (cont_primitive (cont_Dn S H.cont) t ht))
  have hd : ∀ s ∈ Ico 0 t, HasDerivWithinAt h 0 (Ici s) s := by
    intro s hs
    have h1 : HasDerivWithinAt (fun s => energy S (u s))
        (∑ p : S, 2 * (inner ℂ (u s p) (Fv S ν (u s) p)).re) (Ici s) s := by
      unfold energy
      exact HasDerivWithinAt.fun_sum fun p _ =>
        hasDerivWithinAt_normSq (comp_apply' S (H.deriv s hs.1) p)
    have h2 := (hasDerivWithinAt_primitive (cont_Dn S H.cont) hs.1).const_mul (2 * ν)
    refine (h1.add h2).congr_deriv ?_
    have canc : ∑ p : S, inner ℂ (u s p) (Nl S (ext S (u s)) p) = 0 := by
      have h := energy_cancel S _ (H.field s hs.1)
      rw [← sum_coe_sort S] at h
      rw [← h]
      exact sum_congr rfl fun p _ => by rw [ext_mem S _ p.2]
    have e : ∀ p : S, 2 * (inner ℂ (u s p) (Fv S ν (u s) p)).re
        = -(2 * ν * (klen p ^ 2 * ‖u s p‖ ^ 2))
          - 2 * (I * inner ℂ (u s p) (Nl S (ext S (u s)) p)).re := by
      intro p
      have hn : (inner ℂ (u s p) (u s p)).re = ‖u s p‖ ^ 2 :=
        inner_self_eq_norm_sq (𝕜 := ℂ) (u s p)
      unfold Fv
      rw [inner_sub_right, inner_neg_right, ← Complex.coe_smul, inner_smul_right,
        inner_smul_right, Complex.sub_re, Complex.neg_re, Complex.re_ofReal_mul, hn]
      ring
    have z : ∑ p : S, 2 * (I * inner ℂ (u s p) (Nl S (ext S (u s)) p)).re = 0 := by
      rw [← mul_sum, ← Complex.re_sum, ← mul_sum, canc, mul_zero, Complex.zero_re, mul_zero]
    rw [sum_congr rfl fun p _ => e p, sum_sub_distrib, z, sub_zero, sum_neg_distrib, ← mul_sum]
    unfold Dn; ring
  have := constant_of_has_deriv_right_zero hc hd t ⟨ht, le_rfl⟩
  rw [hh] at this
  simpa using this

lemma deriv_bound (hν : 0 ≤ ν) (x : E S) (F : Field S (ext S x)) (ε : ℝ) (hε : 0 < ε) :
    ∑ p : S, (2 * (inner ℂ (x p) (Fv S ν x p)).re / (2 * Real.sqrt (‖x p‖ ^ 2 + ε ^ 2))) / klen p
      ≤ -(ν - 47 / 125 * Xn S x) * Yn S x + ν * ε * ∑ p : S, klen p := by
  have pt : ∀ p : S,
      (2 * (inner ℂ (x p) (Fv S ν x p)).re / (2 * Real.sqrt (‖x p‖ ^ 2 + ε ^ 2))) / klen p
        ≤ -(ν * (‖x p‖ * klen p)) + ν * ε * klen p + ‖Nl S (ext S x) p‖ / klen p := by
    intro p
    have hp0 : (p:K) ≠ 0 := fun h => F.zero (h ▸ p.2)
    have hk := klen_pos hp0
    set a := ‖x p‖ with ha
    set s := Real.sqrt (a ^ 2 + ε ^ 2) with hs
    set N := ‖Nl S (ext S x) p‖ with hN
    have a0 : 0 ≤ a := norm_nonneg _
    have N0 : 0 ≤ N := norm_nonneg _
    have s0 : 0 < s := Real.sqrt_pos.2 (by positivity)
    have as : a ≤ s := Real.le_sqrt_of_sq_le (by nlinarith)
    have sae : s ≤ a + ε := by
      rw [hs, Real.sqrt_le_left (by positivity)]; nlinarith [mul_nonneg a0 hε.le]
    have re : (inner ℂ (x p) (Fv S ν x p)).re ≤ -(ν * klen p ^ 2) * a ^ 2 + a * N := by
      have hn : (inner ℂ (x p) (x p)).re = a ^ 2 := inner_self_eq_norm_sq (𝕜 := ℂ) (x p)
      unfold Fv
      rw [inner_sub_right, inner_neg_right, ← Complex.coe_smul, inner_smul_right,
        Complex.sub_re, Complex.neg_re, Complex.re_ofReal_mul, hn]
      have : -(inner ℂ (x p) (I • Nl S (ext S x) p)).re ≤ a * N := by
        refine (neg_le_abs _).trans ((Complex.abs_re_le_norm _).trans ?_)
        refine (norm_inner_le_norm _ _).trans (le_of_eq ?_)
        rw [norm_smul, Complex.norm_I, one_mul]
      linarith
    have key : (inner ℂ (x p) (Fv S ν x p)).re / s ≤ -(ν * klen p ^ 2) * (a - ε) + N := by
      rw [div_le_iff₀ s0]
      have h1 : (a - ε) * s ≤ a ^ 2 := by
        rcases le_total a ε with h | h
        · exact (mul_nonpos_of_nonpos_of_nonneg (by linarith) s0.le).trans (sq_nonneg _)
        · calc (a - ε) * s ≤ (a - ε) * (a + ε) := mul_le_mul_of_nonneg_left sae (by linarith)
            _ ≤ a ^ 2 := by nlinarith
      have h2 := mul_le_mul_of_nonneg_left h1 (mul_nonneg hν (sq_nonneg (klen p)))
      have h3 := mul_le_mul_of_nonneg_right as N0
      nlinarith
    rw [mul_div_mul_left _ _ (two_ne_zero), div_le_iff₀ hk]
    refine key.trans (le_of_eq ?_)
    field_simp
    ring
  refine (sum_le_sum fun p _ => pt p).trans ?_
  rw [sum_add_distrib, sum_add_distrib, sum_neg_distrib, ← mul_sum, ← mul_sum]
  have nb := nonlinear_bound S S (ext S x) F
  rw [← sum_coe_sort S, ← sum_coe_sort S (fun p => ‖ext S x p‖ / klen p),
    ← sum_coe_sort S (fun p => ‖ext S x p‖ * klen p)] at nb
  simp only [ext_mem S x (Subtype.coe_prop _), Subtype.coe_eta] at nb
  unfold Xn Yn
  linarith

/-- **Uniform bound and dissipation** for data with `‖u₀‖_{X⁻¹} < (125/47) ν`. -/
theorem apriori (hν : 0 ≤ ν) (u : ℝ → E S) (H : Sol S ν u)
    (small : 47 / 125 * Xn S (u 0) < ν) (t : ℝ) (ht : 0 ≤ t) :
    Xn S (u t) + (ν - 47 / 125 * Xn S (u 0)) * (∫ s in (0:ℝ)..t, Yn S (u s)) ≤ Xn S (u 0) := by
  set X0 := Xn S (u 0) with hX0
  set C := ∑ p : S, klen p with hC
  set C' := ∑ p : S, (klen p)⁻¹ with hC'
  have C0 : 0 ≤ C := sum_nonneg fun _ _ => klen_nonneg _
  have C'0 : 0 ≤ C' := sum_nonneg fun _ _ => inv_nonneg.2 (klen_nonneg _)
  set g : ℝ → ℝ → ℝ := fun ε s => ∑ p : S, Real.sqrt (‖u s p‖ ^ 2 + ε ^ 2) / klen p with hg
  set g' : ℝ → ℝ → ℝ := fun ε s => ∑ p : S,
    (2 * (inner ℂ (u s p) (Fv S ν (u s) p)).re / (2 * Real.sqrt (‖u s p‖ ^ 2 + ε ^ 2))) / klen p
  have gd : ∀ ε, 0 < ε → ∀ s, 0 ≤ s → HasDerivWithinAt (g ε) (g' ε s) (Ici s) s := by
    intro ε hε s hs
    refine HasDerivWithinAt.fun_sum fun p _ => HasDerivWithinAt.div_const ?_ _
    refine HasDerivWithinAt.sqrt ?_ (by positivity)
    exact (hasDerivWithinAt_normSq (comp_apply' S (H.deriv s hs) p)).add_const _
  have gc : ∀ ε s', ContinuousOn (g ε) (Icc 0 s') := by
    intro ε s'
    refine continuousOn_finsetSum _ fun p _ => ContinuousOn.div_const ?_ _
    exact (((((cont_comp S H.cont p).mono Icc_subset_Ici_self).norm).pow 2).add
      continuousOn_const).sqrt
  have Xle : ∀ ε s, Xn S (u s) ≤ g ε s := by
    intro ε s
    refine sum_le_sum fun p _ => div_le_div_of_nonneg_right ?_ (klen_nonneg _)
    exact Real.le_sqrt_of_sq_le (by nlinarith [sq_nonneg ε])
  have g0 : ∀ ε, 0 ≤ ε → g ε 0 ≤ X0 + ε * C' := by
    intro ε hε
    rw [hX0, hC', Xn, mul_sum, ← sum_add_distrib]
    refine sum_le_sum fun p _ => ?_
    rw [← div_eq_mul_inv, ← add_div]
    refine div_le_div_of_nonneg_right ?_ (klen_nonneg _)
    rw [Real.sqrt_le_left (by positivity)]
    nlinarith [mul_nonneg (norm_nonneg (u 0 p)) hε]
  -- Step 1: the critical norm never exceeds its initial value
  have bound : ∀ s, 0 ≤ s → Xn S (u s) ≤ X0 := by
    intro s hs
    set M := C' + (ν * C + 1) * s with hM
    have M0 : 0 ≤ M := by positivity
    have hgap : 0 < ν - 47 / 125 * X0 := by linarith
    refine le_of_forall_pos_le_add fun δ hδ => ?_
    set ε := min (δ / (M + 1)) ((ν - 47 / 125 * X0) / (M + 1)) with hε'
    have hε : 0 < ε := lt_min (div_pos hδ (by linarith)) (div_pos hgap (by linarith))
    have εM : ε * M < δ ∧ ε * M < ν - 47 / 125 * X0 := by
      have : ∀ y, 0 < y → ε ≤ y / (M + 1) → ε * M < y := by
        intro y hy h
        rw [le_div_iff₀ (by linarith)] at h
        nlinarith
      exact ⟨this δ hδ (min_le_left _ _), this _ hgap (min_le_right _ _)⟩
    set B : ℝ → ℝ := fun r => g ε 0 + (ν * ε * C + ε) * r with hB
    have Bs : B s ≤ X0 + ε * M := by
      have := g0 ε hε.le
      simp only [hB, hM]; linarith
    have fence := image_le_of_deriv_right_lt_deriv_boundary' (a := 0) (b := s) (f := g ε)
      (f' := g' ε) (B := B) (B' := fun _ => ν * ε * C + ε) (gc ε s)
      (fun r hr => gd ε hε r hr.1) (by simp [hB])
      (by rw [hB]; fun_prop)
      (fun r _ => by
        have := ((hasDerivWithinAt_id r (Ici r)).const_mul (ν * ε * C + ε)).const_add (g ε 0)
        exact this.congr_deriv (mul_one _))
      (fun r hr heq => by
        have h1 := deriv_bound S ν hν (u r) (H.field r hr.1) ε hε
        have Br : B r ≤ B s := by
          simp only [hB]
          have : 0 ≤ ν * ε * C + ε := by positivity
          nlinarith [hr.2]
        have Xr : Xn S (u r) ≤ X0 + ε * M := (Xle ε r).trans (heq.le.trans (Br.trans Bs))
        have X00 : 0 ≤ Xn S (u r) := sum_nonneg fun _ _ => div_nonneg (norm_nonneg _) (klen_nonneg _)
        have pos : 0 ≤ ν - 47 / 125 * Xn S (u r) := by linarith [εM.2, mul_nonneg hε.le M0]
        have Y0 : 0 ≤ Yn S (u r) := sum_nonneg fun _ _ => mul_nonneg (norm_nonneg _) (klen_nonneg _)
        have := mul_nonneg pos Y0
        change g' ε r < _
        linarith)
    have := fence ⟨hs, le_rfl⟩
    linarith [Xle ε s, εM.1]
  -- Step 2: dissipation
  refine le_of_forall_pos_le_add fun δ hδ => ?_
  set M := C' + ν * C * t with hM
  have M0 : 0 ≤ M := by positivity
  set ε := δ / (M + 1) with hε'
  have hε : 0 < ε := div_pos hδ (by linarith)
  have εM : ε * M ≤ δ := by
    rw [hε', div_mul_eq_mul_div, div_le_iff₀ (by linarith)]; nlinarith
  set c := ν - 47 / 125 * X0 with hc
  have c0 : 0 ≤ c := by linarith
  set h : ℝ → ℝ := fun s => g ε s + c * ∫ x in (0:ℝ)..s, Yn S (u x) with hh
  have fence := image_le_of_deriv_right_le_deriv_boundary (a := 0) (b := t) (f := h)
    (f' := fun s => g' ε s + c * Yn S (u s)) (B := fun s => g ε 0 + ν * ε * C * s)
    (B' := fun _ => ν * ε * C)
    ((gc ε t).add (continuousOn_const.mul (cont_primitive (cont_Yn S H.cont) t ht)))
    (fun s hs => (gd ε hε s hs.1).add
      ((hasDerivWithinAt_primitive (cont_Yn S H.cont) hs.1).const_mul c))
    (by simp [hh]) (by fun_prop)
    (fun s _ => by
      have := ((hasDerivWithinAt_id s (Ici s)).const_mul (ν * ε * C)).const_add (g ε 0)
      exact this.congr_deriv (mul_one _))
    (fun s hs => by
      have h1 := deriv_bound S ν hν (u s) (H.field s hs.1) ε hε
      have Y0 : 0 ≤ Yn S (u s) := sum_nonneg fun _ _ => mul_nonneg (norm_nonneg _) (klen_nonneg _)
      have : c ≤ ν - 47 / 125 * Xn S (u s) := by linarith [bound s hs.1]
      have := mul_le_mul_of_nonneg_right this Y0
      change g' ε s + _ ≤ _
      linarith)
  have := fence ⟨ht, le_rfl⟩
  simp only [hh] at this
  have h3 := g0 ε hε.le
  have h4 : ε * C' + ν * ε * C * t = ε * M := by rw [hM]; ring
  linarith [Xle ε t]

end NS

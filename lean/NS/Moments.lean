import NS.Gevrey

/-!
# Time-independent weights: all moments of smooth data are bounded uniformly on `[0,∞)`
-/

namespace NS

open Complex Finset Set MeasureTheory

variable (S : Finset K) (ν : ℝ)

noncomputable def Xw (w : K → ℝ) (x : E S) : ℝ := ∑ p : S, w p * ‖x p‖ / klen p
noncomputable def Yw (w : K → ℝ) (x : E S) : ℝ := ∑ p : S, w p * ‖x p‖ * klen p

lemma deriv_bound_w (hν : 0 ≤ ν) (w : K → ℝ) (w0 : ∀ p, 0 ≤ w p) (ev : ∀ p, w (-p) = w p)
    (sub : ∀ p q, w (p + q) ≤ w p * w q) (x : E S) (F : Field S (ext S x)) (ε : ℝ) (hε : 0 < ε) :
    ∑ p : S, w p * ((2 * (inner ℂ (x p) (Fv S ν x p)).re / (2 * Real.sqrt (‖x p‖ ^ 2 + ε ^ 2))) / klen p)
      ≤ -(ν - 47 / 125 * Xw S w x) * Yw S w x + ν * ε * ∑ p : S, w p * klen p := by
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
  refine (sum_le_sum fun p _ => mul_le_mul_of_nonneg_left (pt p) (w0 p)).trans ?_
  have e : ∀ p : S, w p * (-(ν * (‖x p‖ * klen p)) + ν * ε * klen p + ‖Nl S (ext S x) p‖ / klen p)
      = -(ν * (w p * ‖x p‖ * klen p)) + ν * ε * (w p * klen p)
        + w p * (‖Nl S (ext S x) p‖ / klen p) := fun p => by ring
  rw [sum_congr rfl fun p _ => e p, sum_add_distrib, sum_add_distrib, sum_neg_distrib,
    ← mul_sum, ← mul_sum]
  have nb := weighted_bound S S (ext S x) F w w0 ev sub
  have n1 : ∀ p, ‖weight w (ext S x) p‖ = w p * ‖ext S x p‖ := fun p => by
    unfold weight; rw [norm_smul, Complex.norm_real, Real.norm_of_nonneg (w0 p)]
  simp only [n1] at nb
  rw [← sum_coe_sort S, ← sum_coe_sort S (fun p => w p * ‖ext S x p‖ / klen p),
    ← sum_coe_sort S (fun p => w p * ‖ext S x p‖ * klen p)] at nb
  simp only [ext_mem S x (Subtype.coe_prop _), Subtype.coe_eta] at nb
  unfold Xw Yw
  linarith

/-- the weighted critical norm never exceeds its initial value -/
theorem weighted_apriori (hν : 0 ≤ ν) (w : K → ℝ) (w0 : ∀ p, 0 ≤ w p) (ev : ∀ p, w (-p) = w p)
    (sub : ∀ p q, w (p + q) ≤ w p * w q) (u : ℝ → E S) (H : Sol S ν u)
    (X0 : ℝ) (hX : Xw S w (u 0) ≤ X0) (small : 47 / 125 * X0 < ν) (s : ℝ) (hs : 0 ≤ s) :
    Xw S w (u s) ≤ X0 := by
  set C := ∑ p : S, w p * klen p with hC
  set C' := ∑ p : S, w p * (klen p)⁻¹ with hC'
  have C0 : 0 ≤ C := sum_nonneg fun _ _ => mul_nonneg (w0 _) (klen_nonneg _)
  have C'0 : 0 ≤ C' := sum_nonneg fun _ _ => mul_nonneg (w0 _) (inv_nonneg.2 (klen_nonneg _))
  set g : ℝ → ℝ → ℝ := fun ε s => ∑ p : S, w p * (Real.sqrt (‖u s p‖ ^ 2 + ε ^ 2) / klen p) with hg
  set g' : ℝ → ℝ → ℝ := fun ε s => ∑ p : S,
    w p * ((2 * (inner ℂ (u s p) (Fv S ν (u s) p)).re / (2 * Real.sqrt (‖u s p‖ ^ 2 + ε ^ 2))) / klen p)
  have gd : ∀ ε, 0 < ε → ∀ s, 0 ≤ s → HasDerivWithinAt (g ε) (g' ε s) (Ici s) s := by
    intro ε hε s hs
    refine HasDerivWithinAt.fun_sum fun p _ => HasDerivWithinAt.const_mul _ (HasDerivWithinAt.div_const ?_ _)
    refine HasDerivWithinAt.sqrt ?_ (by positivity)
    exact (hasDerivWithinAt_normSq (comp_apply' S (H.deriv s hs) p)).add_const _
  have gc : ∀ ε s', ContinuousOn (g ε) (Icc 0 s') := by
    intro ε s'
    refine continuousOn_finsetSum _ fun p _ => ContinuousOn.mul continuousOn_const (ContinuousOn.div_const ?_ _)
    exact (((((cont_comp S H.cont p).mono Icc_subset_Ici_self).norm).pow 2).add
      continuousOn_const).sqrt
  have Xle : ∀ ε s, Xw S w (u s) ≤ g ε s := by
    intro ε s
    refine sum_le_sum fun p _ => ?_
    rw [mul_div_assoc]
    refine mul_le_mul_of_nonneg_left (div_le_div_of_nonneg_right ?_ (klen_nonneg _)) (w0 _)
    exact Real.le_sqrt_of_sq_le (by nlinarith [sq_nonneg ε])
  have g0 : ∀ ε, 0 ≤ ε → g ε 0 ≤ X0 + ε * C' := by
    intro ε hε
    refine le_trans ?_ (add_le_add_left hX _)
    rw [hC', Xw, mul_sum, ← sum_add_distrib]
    refine sum_le_sum fun p _ => ?_
    have h1 : Real.sqrt (‖u 0 p‖ ^ 2 + ε ^ 2) ≤ ‖u 0 p‖ + ε := by
      rw [Real.sqrt_le_left (by positivity)]
      nlinarith [mul_nonneg (norm_nonneg (u 0 p)) hε]
    refine (mul_le_mul_of_nonneg_left (div_le_div_of_nonneg_right h1 (klen_nonneg _))
      (w0 _)).trans (le_of_eq ?_)
    ring
  -- the fence argument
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
      have h1 := deriv_bound_w S ν hν w w0 ev sub (u r) (H.field r hr.1) ε hε
      have Br : B r ≤ B s := by
        simp only [hB]
        have : 0 ≤ ν * ε * C + ε := by positivity
        nlinarith [hr.2]
      have Xr : Xw S w (u r) ≤ X0 + ε * M := (Xle ε r).trans (heq.le.trans (Br.trans Bs))
      have X00 : 0 ≤ Xw S w (u r) := sum_nonneg fun _ _ =>
        div_nonneg (mul_nonneg (w0 _) (norm_nonneg _)) (klen_nonneg _)
      have pos : 0 ≤ ν - 47 / 125 * Xw S w (u r) := by linarith [εM.2, mul_nonneg hε.le M0]
      have Y0 : 0 ≤ Yw S w (u r) := sum_nonneg fun _ _ =>
        mul_nonneg (mul_nonneg (w0 _) (norm_nonneg _)) (klen_nonneg _)
      have := mul_nonneg pos Y0
      change g' ε r < _
      linarith)
  have := fence ⟨hs, le_rfl⟩
  linarith [Xle ε s, εM.1]

end NS

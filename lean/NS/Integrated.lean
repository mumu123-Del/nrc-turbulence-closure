import NS.Pair
import NS.Kernel

/-!
# The integrated nonlinear estimate with constant `47/125`
-/

namespace NS

open Complex Finset

/-- integer wave vectors on the torus `T³ = [0,2π]³` -/
abbrev K := Fin 3 → ℤ
def wv (k : K) : R3 := fun i => (k i : ℝ)
noncomputable def klen (k : K) : ℝ := len (wv k)

/-- Fourier coefficient at `k` of `P(u·∇v)` (without the factor `i`), modes restricted to `S`;
`(u_p·q) v_q = (u_p·k) v_q` when `p·u_p = 0` and `p+q=k`. -/
noncomputable def Nl (S : Finset K) (a : K → V) (k : K) : V :=
  ∑ p ∈ S, ∑ q ∈ S, if p + q = k then dot (wv k) (a p) • Pr (wv k) (a q) else 0

/-- the three hypotheses on a velocity field supported on `S` -/
structure Field (S : Finset K) (a : K → V) : Prop where
  zero : (0 : K) ∉ S
  neg : ∀ p ∈ S, -p ∈ S
  real : ∀ p ∈ S, a (-p) = cj (a p)
  div : ∀ p ∈ S, dot (wv p) (a p) = 0

lemma wv_add (p q : K) : wv (p + q) = wv p + wv q := by ext i; simp [wv]
lemma wv_sub (p q : K) : wv (p - q) = wv p - wv q := by ext i; simp [wv]
lemma wv_neg (p : K) : wv (-p) = -wv p := by ext i; simp [wv]

lemma rdot_wv_pos {p : K} (hp : p ≠ 0) : 0 < rdot (wv p) (wv p) := by
  refine lt_of_le_of_ne (rdot_self_nonneg _) fun h => hp ?_
  have := rdot_self_eq_zero h.symm
  funext i
  have := congrFun this i
  simpa [wv] using this

lemma klen_pos {p : K} (hp : p ≠ 0) : 0 < klen p := Real.sqrt_pos.2 (rdot_wv_pos hp)
lemma klen_nonneg (p : K) : 0 ≤ klen p := Real.sqrt_nonneg _
lemma klen_sq (p : K) : klen p ^ 2 = rdot (wv p) (wv p) := len_sq _

lemma sum_neg_reindex (S : Finset K) (h : ∀ p ∈ S, -p ∈ S) (f : K → ℝ) :
    ∑ q ∈ S, f (-q) = ∑ q ∈ S, f q :=
  Finset.sum_nbij' (fun q => -q) (fun q => -q) h h (by simp) (by simp) (by simp)

/-- `Nl` is the symmetrised multiplier -/
lemma Nl_symm (S : Finset K) (a : K → V) (k : K) :
    (2 : ℂ) • (((klen k : ℂ))⁻¹ • Nl S a k)
      = ∑ p ∈ S, ∑ q ∈ S, if p + q = k then T (wv k) (a p) (a q) else 0 := by
  have swap : Nl S a k
      = ∑ p ∈ S, ∑ q ∈ S, if p + q = k then dot (wv k) (a q) • Pr (wv k) (a p) else 0 := by
    unfold Nl; rw [Finset.sum_comm]; simp [add_comm]
  rw [two_smul]; nth_rewrite 2 [swap]; unfold Nl
  rw [← smul_add, ← Finset.sum_add_distrib, Finset.smul_sum]
  refine Finset.sum_congr rfl fun p _ => ?_
  rw [← Finset.sum_add_distrib, Finset.smul_sum]
  refine Finset.sum_congr rfl fun q _ => ?_
  split_ifs
  · rfl
  · simp

lemma norm_Nl_le (S : Finset K) (a : K → V) (k : K) :
    ‖Nl S a k‖ / klen k
      ≤ (∑ p ∈ S, ∑ q ∈ S, if p + q = k then ‖T (wv (p + q)) (a p) (a q)‖ else 0) / 2 := by
  have h := congrArg norm (Nl_symm S a k)
  rw [norm_smul, norm_smul, norm_inv, Complex.norm_real, Real.norm_of_nonneg (klen_nonneg k)] at h
  have h2 : ‖(2:ℂ)‖ = 2 := by simp
  rw [h2] at h
  have : ‖∑ p ∈ S, ∑ q ∈ S, if p + q = k then T (wv k) (a p) (a q) else 0‖
      ≤ ∑ p ∈ S, ∑ q ∈ S, if p + q = k then ‖T (wv (p + q)) (a p) (a q)‖ else 0 := by
    refine (norm_sum_le _ _).trans (sum_le_sum fun p _ => ?_)
    refine (norm_sum_le _ _).trans (sum_le_sum fun q _ => ?_)
    split_ifs with hpq
    · rw [hpq]
    · simp
  rw [div_eq_inv_mul]
  linarith

/-- the sharp pair kernel `max(r,s) / (2 √(r²+s²))` -/
noncomputable def kern (r s : ℝ) : ℝ := max r s / (2 * Real.sqrt (r ^ 2 + s ^ 2))

lemma pair_kern (p q : K) (hp : p ≠ 0) (hq : q ≠ 0) (a b : V) (ha : dot (wv p) a = 0)
    (hb : dot (wv q) b = 0) :
    ‖T (wv (p + q)) a b‖ + ‖T (wv (p - q)) a (cj b)‖
      ≤ 4 * (kern (klen p) (klen q) * (‖a‖ * ‖b‖)) := by
  have h := paired_sq (wv p) (wv q) a b ha hb (rdot_wv_pos hp) (rdot_wv_pos hq)
  rw [← wv_add, ← wv_sub, ← klen_sq, ← klen_sq] at h
  have hr := klen_pos hp
  have hs := klen_pos hq
  set r := klen p
  set s := klen q
  set x := ‖T (wv (p + q)) a b‖
  set y := ‖T (wv (p - q)) a (cj b)‖
  have hsq : Real.sqrt (r ^ 2 + s ^ 2) ^ 2 = r ^ 2 + s ^ 2 := Real.sq_sqrt (by positivity)
  have hsp : 0 < Real.sqrt (r ^ 2 + s ^ 2) := Real.sqrt_pos.2 (by positivity)
  have hmax : max (r ^ 2) (s ^ 2) = max r s ^ 2 := by
    rcases le_total r s with h | h
    · rw [max_eq_right h, max_eq_right (pow_le_pow_left₀ hr.le h 2)]
    · rw [max_eq_left h, max_eq_left (pow_le_pow_left₀ hs.le h 2)]
  rw [hmax] at h
  have hm : 0 ≤ max r s := le_trans hr.le (le_max_left _ _)
  have h4 : (x + y) ^ 2 ≤ (4 * (kern r s * (‖a‖ * ‖b‖))) ^ 2 := by
    have e : (4 * (kern r s * (‖a‖ * ‖b‖))) ^ 2
        = 2 * (2 * max r s ^ 2 / (r ^ 2 + s ^ 2) * (‖a‖ ^ 2 * ‖b‖ ^ 2)) := by
      unfold kern
      have hne : r ^ 2 + s ^ 2 ≠ 0 := by positivity
      simp only [mul_pow, div_pow]
      rw [hsq]
      field_simp
      ring
    rw [e]
    nlinarith [sq_nonneg (x - y)]
  have : 0 ≤ kern r s := div_nonneg hm (by positivity)
  exact (pow_le_pow_iff_left₀ (by positivity) (by positivity) two_ne_zero).1 h4

lemma tri_neg (x : ℝ) : tri (-x) = tri x := by
  have h := tri_series (-x)
  have h' := tri_series x
  refine h.unique (h'.congr_fun fun n => ?_)
  rw [mul_neg, Real.cos_neg]

lemma aw_abs (t : ℝ) : aw |t| = aw t := by
  rcases abs_cases t with ⟨h, _⟩ | ⟨h, _⟩
  · rw [h]
  · rw [h]; unfold aw; rw [neg_div, neg_div, tri_neg, tri_neg]

lemma kern_eq_G (r s : ℝ) (hr : 0 < r) (hs : 0 < s) :
    kern r s = G |Real.log r - Real.log s| := by
  have key : ∀ r s : ℝ, 0 < r → 0 < s → s ≤ r → kern r s = G |Real.log r - Real.log s| := by
    intro r s hr hs h
    have hlog : Real.log s ≤ Real.log r := Real.log_le_log hs h
    rw [abs_of_nonneg (by linarith)]
    unfold kern G
    have e : Real.exp (-2 * (Real.log r - Real.log s)) = (s / r) ^ 2 := by
      rw [show -2 * (Real.log r - Real.log s)
          = (Real.log s - Real.log r) + (Real.log s - Real.log r) by ring,
        Real.exp_add, Real.exp_sub, Real.exp_log hr, Real.exp_log hs, sq]
    have e2 : Real.sqrt (r ^ 2 + s ^ 2) = r * Real.sqrt (1 + (s / r) ^ 2) := by
      rw [show r ^ 2 + s ^ 2 = r ^ 2 * (1 + (s / r) ^ 2) by field_simp,
        Real.sqrt_mul (sq_nonneg _), Real.sqrt_sq hr.le]
    rw [max_eq_left h, e, e2]
    have : 0 < Real.sqrt (1 + (s / r) ^ 2) := Real.sqrt_pos.2 (by positivity)
    field_simp
  rcases le_total s r with h | h
  · exact key r s hr hs h
  · have := key s r hs hr h
    rw [abs_sub_comm]
    rw [← this]; unfold kern; rw [max_comm, add_comm]

/-- **Scalar kernel inequality** in terms of the two wave-lengths. -/
theorem kern_le (r s : ℝ) (hr : 0 < r) (hs : 0 < s) :
    kern r s + 2 / 125 * tri (Real.log r / (7/10) - Real.log s / (7/10))
      + 1 / 250 * tri (Real.log r / (7/20) - Real.log s / (7/20))
      ≤ 47 / 125 * ((r / s + s / r) / 2) := by
  have h := scalar |Real.log r - Real.log s| (abs_nonneg _)
  rw [← kern_eq_G r s hr hs, aw_abs, Real.cosh_abs] at h
  have e : Real.cosh (Real.log r - Real.log s) = (r / s + s / r) / 2 := by
    rw [← Real.log_div hr.ne' hs.ne', Real.cosh_log (div_pos hr hs), inv_div]
  rw [e] at h
  unfold aw at h
  rw [← sub_div, ← sub_div]
  linarith

/-- **Improved double-sum bound**: `Σ kern ≤ (47/125) · A · B`. -/
theorem sum_kern_le (S : Finset K) (h0 : (0:K) ∉ S) (f : K → ℝ) (hf : ∀ p ∈ S, 0 ≤ f p) :
    ∑ p ∈ S, ∑ q ∈ S, kern (klen p) (klen q) * (f p * f q)
      ≤ 47 / 125 * ((∑ p ∈ S, f p / klen p) * (∑ p ∈ S, f p * klen p)) := by
  have P1 := tri_posDef S f (fun p => Real.log (klen p) / (7/10))
  have P2 := tri_posDef S f (fun p => Real.log (klen p) / (7/20))
  have tot : ∑ p ∈ S, ∑ q ∈ S, (kern (klen p) (klen q) * (f p * f q)
        + 2 / 125 * (f p * f q * tri (Real.log (klen p) / (7/10) - Real.log (klen q) / (7/10)))
        + 1 / 250 * (f p * f q * tri (Real.log (klen p) / (7/20) - Real.log (klen q) / (7/20))))
      ≤ ∑ p ∈ S, ∑ q ∈ S, 47 / 125 * (((f p / klen p) * (f q * klen q)
          + (f p * klen p) * (f q / klen q)) / 2) := by
    refine sum_le_sum fun p hp => sum_le_sum fun q hq => ?_
    have hp0 : p ≠ 0 := fun h => h0 (h ▸ hp)
    have hq0 : q ≠ 0 := fun h => h0 (h ▸ hq)
    have hr := klen_pos hp0
    have hs := klen_pos hq0
    have := mul_le_mul_of_nonneg_left (kern_le _ _ hr hs) (mul_nonneg (hf p hp) (hf q hq))
    refine le_of_eq_of_le ?_ (this.trans (le_of_eq ?_))
    · ring
    · field_simp
      ring
  have rhs : ∑ p ∈ S, ∑ q ∈ S, 47 / 125 * (((f p / klen p) * (f q * klen q)
          + (f p * klen p) * (f q / klen q)) / 2)
      = 47 / 125 * ((∑ p ∈ S, f p / klen p) * (∑ p ∈ S, f p * klen p)) := by
    have h1 : (∑ p ∈ S, f p / klen p) * (∑ p ∈ S, f p * klen p)
        = ∑ p ∈ S, ∑ q ∈ S, (f p / klen p) * (f q * klen q) := Finset.sum_mul_sum _ _ _ _
    have h2 : (∑ p ∈ S, f p / klen p) * (∑ p ∈ S, f p * klen p)
        = ∑ p ∈ S, ∑ q ∈ S, (f p * klen p) * (f q / klen q) := by
      rw [mul_comm]; exact Finset.sum_mul_sum _ _ _ _
    simp only [← mul_sum, ← sum_div, sum_add_distrib]
    simp only [← mul_sum] at h1 h2 ⊢
    rw [← h1, ← h2]; ring
  rw [rhs] at tot
  simp only [sum_add_distrib, ← mul_sum] at tot P1 P2 ⊢
  linarith

/-- **Main estimate.** For every real solenoidal field supported on `S`, and every finite set
of output frequencies `M`: `‖P(u·∇u)‖_{X⁻¹} ≤ (47/125) ‖u‖_{X⁻¹} ‖u‖_{X¹}`. -/
theorem nonlinear_bound (S M : Finset K) (a : K → V) (F : Field S a) :
    ∑ k ∈ M, ‖Nl S a k‖ / klen k
      ≤ 47 / 125 * ((∑ p ∈ S, ‖a p‖ / klen p) * (∑ p ∈ S, ‖a p‖ * klen p)) := by
  set plus := ∑ p ∈ S, ∑ q ∈ S, ‖T (wv (p + q)) (a p) (a q)‖ with hplus
  have h1 : ∑ k ∈ M, ‖Nl S a k‖ / klen k ≤ plus / 2 := by
    refine (sum_le_sum fun k _ => norm_Nl_le S a k).trans ?_
    rw [← sum_div]
    gcongr
    rw [sum_comm]
    refine sum_le_sum fun p _ => ?_
    rw [sum_comm]
    refine sum_le_sum fun q _ => ?_
    rw [sum_ite_eq]
    split_ifs
    · exact le_rfl
    · exact norm_nonneg _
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
    exact pair_kern p q (fun h => F.zero (h ▸ hp)) (fun h => F.zero (h ▸ hq)) _ _
      (F.div p hp) (F.div q hq)
  simp only [← mul_sum] at h3
  have h4 := sum_kern_le S F.zero (fun p => ‖a p‖) (fun _ _ => norm_nonneg _)
  linarith

/-- the new constant is strictly below `2/(3√3)` -/
theorem const_lt : (47 : ℝ) / 125 < 2 / (3 * Real.sqrt 3) := by
  have h3 : Real.sqrt 3 ^ 2 = 3 := Real.sq_sqrt (by norm_num)
  have hp : 0 < Real.sqrt 3 := Real.sqrt_pos.2 (by norm_num)
  rw [div_lt_div_iff₀ (by norm_num) (by positivity)]
  nlinarith

end NS

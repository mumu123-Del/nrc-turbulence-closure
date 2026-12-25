import Mathlib

/-!
# Pairwise symbol estimates for the symmetrised Leray multiplier

`T k a b = |k|⁻¹ [ (k·a) P_k b + (k·b) P_k a ]` is (twice) the contribution of the
frequency pair `(a at p, b at k - p)` to `|k|⁻¹ (P(u·∇u))^(k)`.
-/

namespace NS

open Complex ComplexConjugate

/-- complex 3-vectors with the Euclidean norm -/
abbrev V := EuclideanSpace ℂ (Fin 3)
/-- real 3-vectors (wave vectors) -/
abbrev R3 := Fin 3 → ℝ

/-- bilinear (not sesquilinear) product of a real and a complex vector -/
def dot (k : R3) (a : V) : ℂ := (k 0 : ℂ) * a 0 + (k 1 : ℂ) * a 1 + (k 2 : ℂ) * a 2
def rdot (k l : R3) : ℝ := k 0 * l 0 + k 1 * l 1 + k 2 * l 2
def ofR (k : R3) : V := WithLp.toLp 2 (fun i => (k i : ℂ))
/-- Leray projection at wave vector `k` -/
noncomputable def Pr (k : R3) (a : V) : V := a - (dot k a / (rdot k k : ℂ)) • ofR k
/-- Euclidean length of a wave vector -/
noncomputable def len (k : R3) : ℝ := Real.sqrt (rdot k k)
noncomputable def T (k : R3) (a b : V) : V :=
  ((len k : ℂ))⁻¹ • (dot k a • Pr k b + dot k b • Pr k a)
def cj (a : V) : V := WithLp.toLp 2 (fun i => conj (a i))

@[simp] lemma cj_apply (a : V) (i) : cj a i = conj (a i) := rfl
@[simp] lemma ofR_apply (k : R3) (i) : ofR k i = (k i : ℂ) := rfl

lemma norm_sq3 (a : V) : ‖a‖ ^ 2 = normSq (a 0) + normSq (a 1) + normSq (a 2) := by
  rw [EuclideanSpace.norm_sq_eq, Fin.sum_univ_three]
  simp only [Complex.sq_norm]

lemma norm_cj (a : V) : ‖cj a‖ = ‖a‖ := by
  have : ‖cj a‖ ^ 2 = ‖a‖ ^ 2 := by simp [norm_sq3, normSq_conj]
  exact (sq_eq_sq₀ (norm_nonneg _) (norm_nonneg _)).1 this

lemma dot_cj (k : R3) (a : V) : dot k (cj a) = conj (dot k a) := by
  simp [dot]

lemma rdot_self_nonneg (k : R3) : 0 ≤ rdot k k := by
  unfold rdot; nlinarith [mul_self_nonneg (k 0), mul_self_nonneg (k 1), mul_self_nonneg (k 2)]

lemma len_sq (k : R3) : len k ^ 2 = rdot k k := Real.sq_sqrt (rdot_self_nonneg k)
lemma len_nonneg (k : R3) : 0 ≤ len k := Real.sqrt_nonneg _

lemma rdot_self_eq_zero {k : R3} (h : rdot k k = 0) : k = 0 := by
  unfold rdot at h
  have h0 : k 0 * k 0 = 0 := by
    nlinarith [mul_self_nonneg (k 0), mul_self_nonneg (k 1), mul_self_nonneg (k 2)]
  have h1 : k 1 * k 1 = 0 := by
    nlinarith [mul_self_nonneg (k 0), mul_self_nonneg (k 1), mul_self_nonneg (k 2)]
  have h2 : k 2 * k 2 = 0 := by
    nlinarith [mul_self_nonneg (k 0), mul_self_nonneg (k 1), mul_self_nonneg (k 2)]
  funext i; fin_cases i <;> simp_all

lemma inner_ofR (k : R3) (a : V) : inner ℂ (ofR k) a = dot k a := by
  simp [PiLp.inner_apply, Fin.sum_univ_three, dot, mul_comm]

lemma norm_ofR_sq (k : R3) : ‖ofR k‖ ^ 2 = rdot k k := by
  simp [norm_sq3, rdot, normSq_ofReal]

/-- Pythagoras for the Leray projection -/
lemma norm_Pr_sq {k : R3} (hk : rdot k k ≠ 0) (a : V) :
    ‖Pr k a‖ ^ 2 + normSq (dot k a) / rdot k k = ‖a‖ ^ 2 := by
  have h1 : inner ℂ a (ofR k) = conj (dot k a) := by
    rw [← inner_conj_symm, inner_ofR]
  have h2 : ‖dot k a / (rdot k k : ℂ)‖ ^ 2 = normSq (dot k a) / rdot k k ^ 2 := by
    rw [Complex.sq_norm, normSq_div, normSq_ofReal, sq]
  unfold Pr
  rw [@norm_sub_sq ℂ, inner_smul_right, h1, norm_smul, mul_pow, norm_ofR_sq, h2]
  have h3 : RCLike.re (dot k a / (rdot k k : ℂ) * conj (dot k a)) = normSq (dot k a) / rdot k k := by
    rw [div_mul_eq_mul_div, mul_conj, ← ofReal_div]
    exact Complex.ofReal_re _
  rw [h3]
  field_simp
  ring

/-- **Trivial symbol bound** `‖T‖ ≤ ‖a‖‖b‖` (no divergence condition needed). -/
theorem norm_T_le (k : R3) (a b : V) : ‖T k a b‖ ≤ ‖a‖ * ‖b‖ := by
  by_cases hk : rdot k k = 0
  · have : len k = 0 := by simp [len, hk]
    simp [T, this]
    positivity
  have hpos : 0 < rdot k k := lt_of_le_of_ne (rdot_self_nonneg k) (Ne.symm hk)
  have hl : 0 < len k := Real.sqrt_pos.2 hpos
  set x := ‖dot k a‖ / len k with hx
  set y := ‖dot k b‖ / len k with hy
  have hxa : ‖Pr k a‖ ^ 2 + x ^ 2 = ‖a‖ ^ 2 := by
    rw [← norm_Pr_sq hk a, hx, div_pow, len_sq, Complex.sq_norm]
  have hyb : ‖Pr k b‖ ^ 2 + y ^ 2 = ‖b‖ ^ 2 := by
    rw [← norm_Pr_sq hk b, hy, div_pow, len_sq, Complex.sq_norm]
  have h1 : ‖T k a b‖ ≤ x * ‖Pr k b‖ + y * ‖Pr k a‖ := by
    unfold T
    rw [norm_smul, norm_inv, Complex.norm_real, Real.norm_of_nonneg hl.le]
    calc _ ≤ (len k)⁻¹ * (‖dot k a‖ * ‖Pr k b‖ + ‖dot k b‖ * ‖Pr k a‖) := by
          gcongr
          refine (norm_add_le _ _).trans ?_
          rw [norm_smul, norm_smul]
      _ = _ := by rw [hx, hy]; ring
  refine h1.trans ?_
  have : (x * ‖Pr k b‖ + y * ‖Pr k a‖) ^ 2 ≤ (‖a‖ * ‖b‖) ^ 2 := by
    rw [mul_pow, ← hxa, ← hyb]
    nlinarith [sq_nonneg (x * y - ‖Pr k a‖ * ‖Pr k b‖)]
  exact (pow_le_pow_iff_left₀ (by positivity) (by positivity) two_ne_zero).1 this

def cross (p q : R3) : R3 :=
  ![p 1 * q 2 - p 2 * q 1, p 2 * q 0 - p 0 * q 2, p 0 * q 1 - p 1 * q 0]

/-- the real-variable core of the refined bound -/
lemma core (r2 s2 h2 x1 x2 y1 y2 : ℝ) (hs : 0 ≤ s2) (hrs : s2 ≤ r2) (hh : 0 < h2)
    (hd : r2 - s2 ≤ h2) (hx1 : 0 ≤ x1) (hx2 : 0 ≤ x2) (hy1 : 0 ≤ y1) (hy2 : 0 ≤ y2) :
    s2 * ((x1 * y1) ^ 2 * (r2 - s2) ^ 2 / h2 + (x1 * y2 + x2 * y1) ^ 2)
      ≤ (r2 * x1 ^ 2 + x2 ^ 2) * (s2 * y1 ^ 2 + y2 ^ 2) := by
  have h1 : (x1 * y1) ^ 2 * (r2 - s2) ^ 2 / h2 ≤ (x1 * y1) ^ 2 * (r2 - s2) := by
    rw [div_le_iff₀ hh, sq (r2 - s2), ← mul_assoc]
    exact mul_le_mul_of_nonneg_left hd (mul_nonneg (sq_nonneg _) (sub_nonneg.2 hrs))
  refine (mul_le_mul_of_nonneg_left (add_le_add_left h1 _) hs).trans ?_
  nlinarith [sq_nonneg (s2 * x1 * y1 - x2 * y2), mul_nonneg (sub_nonneg.2 hrs) (sq_nonneg (x1 * y2))]

/-- expansion of a solenoidal amplitude in the (non-normalised) frame `n × p`, `n` -/
lemma frame (p n : R3) (a : V) (hpn : rdot p n = 0) (hpa : dot p a = 0) (i : Fin 3) :
    (rdot n n : ℂ) * (rdot p p : ℂ) * a i
      = dot (cross n p) a * (cross n p i : ℂ) + (rdot p p : ℂ) * dot n a * (n i : ℂ) := by
  have hpn' : (p 0 : ℂ) * n 0 + p 1 * n 1 + p 2 * n 2 = 0 := by exact_mod_cast hpn
  unfold dot at hpa
  have e : ∀ i : Fin 3, (rdot n n : ℂ) * (rdot p p : ℂ) * a i
      - (dot (cross n p) a * (cross n p i : ℂ) + (rdot p p : ℂ) * dot n a * (n i : ℂ))
      = ((p 0 : ℂ) * n 0 + p 1 * n 1 + p 2 * n 2)
          * (((p 0 : ℂ) * n 0 + p 1 * n 1 + p 2 * n 2) * a i - dot n a * p i - dot p a * n i)
        + dot p a * (rdot n n : ℂ) * p i := by
    intro i
    fin_cases i <;> simp [cross, dot, rdot] <;> ring
  have := e i
  rw [hpn'] at this
  have hpa' : dot p a = 0 := hpa
  rw [hpa'] at this
  simp only [zero_mul, add_zero] at this
  exact sub_eq_zero.1 this

lemma norm_frame_sq (v n : R3) (hvn : rdot v n = 0) (c1 c2 : ℂ) :
    ‖c1 • ofR v + c2 • ofR n‖ ^ 2 = normSq c1 * rdot v v + normSq c2 * rdot n n := by
  have h : inner ℂ (c1 • ofR v) (c2 • ofR n) = 0 := by
    rw [inner_smul_left, inner_smul_right, inner_ofR]
    have : dot v (ofR n) = (rdot v n : ℂ) := by simp [dot, rdot]
    rw [this, hvn]; simp
  rw [@norm_add_sq ℂ, h, norm_smul, norm_smul, mul_pow, mul_pow, norm_ofR_sq, norm_ofR_sq,
    Complex.sq_norm, Complex.sq_norm]
  simp

lemma dot_neg (k : R3) (a : V) : dot (-k) a = -dot k a := by simp [dot]; ring
lemma rdot_neg (k : R3) : rdot (-k) (-k) = rdot k k := by simp [rdot]
lemma len_neg (k : R3) : len (-k) = len k := by simp [len, rdot_neg]
lemma ofR_neg (k : R3) : ofR (-k) = -ofR k := by ext i; simp
lemma Pr_neg (k : R3) (a : V) : Pr (-k) a = Pr k a := by
  simp [Pr, dot_neg, rdot_neg, ofR_neg, neg_div]
lemma T_neg (k : R3) (a b : V) : T (-k) a b = -T k a b := by
  unfold T; rw [len_neg, Pr_neg, Pr_neg, dot_neg, dot_neg, neg_smul, neg_smul, ← neg_add, smul_neg]
lemma T_comm (k : R3) (a b : V) : T k a b = T k b a := by unfold T; rw [add_comm]
lemma T_zero (a b : V) : T 0 a b = 0 := by simp [T, len, rdot]
lemma cj_cj (a : V) : cj (cj a) = a := by ext i; simp
lemma cj_add (a b : V) : cj (a + b) = cj a + cj b := by ext i; simp
lemma cj_smul (c : ℂ) (a : V) : cj (c • a) = conj c • cj a := by ext i; simp
lemma cj_ofR (k : R3) : cj (ofR k) = ofR k := by ext i; simp
lemma cj_Pr (k : R3) (a : V) : cj (Pr k a) = Pr k (cj a) := by
  have : cj (a - (dot k a / (rdot k k : ℂ)) • ofR k)
      = cj a - cj ((dot k a / (rdot k k : ℂ)) • ofR k) := by ext i; simp
  unfold Pr; rw [this, cj_smul, cj_ofR, dot_cj, map_div₀, conj_ofReal]
lemma cj_T (k : R3) (a b : V) : cj (T k a b) = T k (cj a) (cj b) := by
  unfold T; rw [cj_smul, cj_add, cj_smul, cj_smul, cj_Pr, cj_Pr, dot_cj, dot_cj, map_inv₀,
    conj_ofReal]

/-- **Lemma 2** (refined bound when the output frequency is not too short). -/
theorem norm_T_refined (p q : R3) (a b : V) (hpa : dot p a = 0) (hqb : dot q b = 0)
    (hs : 0 < rdot q q) (hrs : rdot q q ≤ rdot p p) (hh : 0 < rdot (p + q) (p + q))
    (hd : rdot p p - rdot q q ≤ rdot (p + q) (p + q)) :
    ‖T (p + q) a b‖ ^ 2 * rdot (p + q) (p + q) * rdot q q
      ≤ rdot (cross p q) (cross p q) * ‖a‖ ^ 2 * ‖b‖ ^ 2 := by
  have hr : 0 < rdot p p := lt_of_lt_of_le hs hrs
  set n := cross p q with hn
  by_cases hnn : rdot n n = 0
  · have h0 := rdot_self_eq_zero hnn
    have c0 : p 1 * q 2 - p 2 * q 1 = 0 := by simpa [hn, cross] using congrFun h0 0
    have c1 : p 2 * q 0 - p 0 * q 2 = 0 := by simpa [hn, cross] using congrFun h0 1
    have c2 : p 0 * q 1 - p 1 * q 0 = 0 := by simpa [hn, cross] using congrFun h0 2
    have z0 : (p 1 : ℂ) * q 2 - p 2 * q 1 = 0 := by exact_mod_cast c0
    have z1 : (p 2 : ℂ) * q 0 - p 0 * q 2 = 0 := by exact_mod_cast c1
    have z2 : (p 0 : ℂ) * q 1 - p 1 * q 0 = 0 := by exact_mod_cast c2
    have qa : (rdot p p : ℂ) * dot q a = (rdot p q : ℂ) * dot p a := by
      simp only [rdot, dot]; push_cast
      linear_combination ((p 0 : ℂ) * a 1 - p 1 * a 0) * z2 + ((p 1 : ℂ) * a 2 - p 2 * a 1) * z0
        + ((p 2 : ℂ) * a 0 - p 0 * a 2) * z1
    have pb : (rdot q q : ℂ) * dot p b = (rdot p q : ℂ) * dot q b := by
      simp only [rdot, dot]; push_cast
      linear_combination ((q 1 : ℂ) * b 0 - q 0 * b 1) * z2 + ((q 2 : ℂ) * b 1 - q 1 * b 2) * z0
        + ((q 0 : ℂ) * b 2 - q 2 * b 0) * z1
    rw [hpa, mul_zero] at qa; rw [hqb, mul_zero] at pb
    have qa0 : dot q a = 0 := (mul_eq_zero.1 qa).resolve_left (by exact_mod_cast hr.ne')
    have pb0 : dot p b = 0 := (mul_eq_zero.1 pb).resolve_left (by exact_mod_cast hs.ne')
    have add : ∀ x : V, dot (p + q) x = dot p x + dot q x := fun x => by
      simp [dot]; ring
    have : T (p + q) a b = 0 := by simp [T, add, hpa, hqb, qa0, pb0]
    simp [this, hnn]
  have hnpos : 0 < rdot n n := lt_of_le_of_ne (rdot_self_nonneg n) (Ne.symm hnn)
  have pn : rdot p n = 0 := by simp [hn, cross, rdot]; ring
  have qn : rdot q n = 0 := by simp [hn, cross, rdot]; ring
  set a1 : ℂ := dot (cross n p) a / (rdot n n * rdot p p) with ha1
  set a2 : ℂ := dot n a / rdot n n with ha2
  set b1 : ℂ := dot (cross n q) b / (rdot n n * rdot q q) with hb1
  set b2 : ℂ := dot n b / rdot n n with hb2
  have hnC : (rdot n n : ℂ) ≠ 0 := by exact_mod_cast hnn
  have hrC : (rdot p p : ℂ) ≠ 0 := by exact_mod_cast hr.ne'
  have hsC : (rdot q q : ℂ) ≠ 0 := by exact_mod_cast hs.ne'
  have ea : a = a1 • ofR (cross n p) + a2 • ofR n := by
    ext i
    have := frame p n a pn hpa i
    simp only [PiLp.add_apply, PiLp.smul_apply, ofR_apply, smul_eq_mul, ha1, ha2]
    field_simp
    linear_combination this
  have eb : b = b1 • ofR (cross n q) + b2 • ofR n := by
    ext i
    have := frame q n b qn hqb i
    simp only [PiLp.add_apply, PiLp.smul_apply, ofR_apply, smul_eq_mul, hb1, hb2]
    field_simp
    linear_combination this
  have o1 : rdot (cross n p) n = 0 := by simp [cross, rdot]; ring
  have o2 : rdot (cross n q) n = 0 := by simp [cross, rdot]; ring
  have l1 : rdot (cross n p) (cross n p) = rdot n n * rdot p p := by
    have : rdot (cross n p) (cross n p) = rdot n n * rdot p p - rdot p n ^ 2 := by
      simp [cross, rdot]; ring
    rw [this, pn]; ring
  have l2 : rdot (cross n q) (cross n q) = rdot n n * rdot q q := by
    have : rdot (cross n q) (cross n q) = rdot n n * rdot q q - rdot q n ^ 2 := by
      simp [cross, rdot]; ring
    rw [this, qn]; ring
  have na : ‖a‖ ^ 2 = rdot n n * (rdot p p * normSq a1 + normSq a2) := by
    conv_lhs => rw [ea]
    rw [norm_frame_sq _ _ o1, l1]; ring
  have nb : ‖b‖ ^ 2 = rdot n n * (rdot q q * normSq b1 + normSq b2) := by
    conv_lhs => rw [eb]
    rw [norm_frame_sq _ _ o2, l2]; ring
  set h2 := rdot (p + q) (p + q) with hh2
  have hC : (h2 : ℂ) ≠ 0 := by exact_mod_cast hh.ne'
  have ka : dot (p + q) a = a1 * rdot n n := by
    conv_lhs => rw [ea]
    simp [dot, rdot, cross, hn]; ring
  have kb : dot (p + q) b = -(b1 * rdot n n) := by
    conv_lhs => rw [eb]
    simp [dot, rdot, cross, hn]; ring
  set v : R3 := cross n q - cross n p + (2 * rdot n n / h2) • (p + q) with hv
  have vn : rdot v n = 0 := by
    have : rdot v n = (2 * rdot n n / h2) * (rdot p n + rdot q n) := by
      simp [hv, cross, rdot, Matrix.vecHead, Matrix.vecTail]; ring
    rw [this, pn, qn]; ring
  have vv : rdot v v = rdot n n * (rdot p p - rdot q q) ^ 2 / h2 := by
    have e1 : rdot v v = rdot (cross n q - cross n p) (cross n q - cross n p)
        + 2 * (2 * rdot n n / h2) * rdot (cross n q - cross n p) (p + q)
        + (2 * rdot n n / h2) ^ 2 * h2 := by
      simp [hv, hh2, rdot, Matrix.vecHead, Matrix.vecTail]; ring
    have e2 : rdot (cross n q - cross n p) (p + q) = -(2 * rdot n n) := by
      simp [hn, cross, rdot]; ring
    have e3 : rdot (cross n q - cross n p) (cross n q - cross n p) * h2
        = rdot n n * (rdot p p - rdot q q) ^ 2 + 4 * rdot n n ^ 2 := by
      simp [hh2, hn, cross, rdot]; ring
    rw [e1, e2]
    have hh' : h2 ≠ 0 := hh.ne'
    field_simp
    linear_combination e3
  have key : dot (p + q) a • Pr (p + q) b + dot (p + q) b • Pr (p + q) a
      = (rdot n n : ℂ) • ((a1 * b1) • ofR v + (a1 * b2 - b1 * a2) • ofR n) := by
    unfold Pr
    rw [ka, kb, ← hh2]
    conv_lhs => arg 1; arg 2; arg 1; rw [eb]
    conv_lhs => arg 2; arg 2; arg 1; rw [ea]
    ext i
    simp only [hv, PiLp.add_apply, PiLp.smul_apply, PiLp.sub_apply, ofR_apply, smul_eq_mul,
      Pi.add_apply, Pi.sub_apply, Pi.smul_apply]
    push_cast
    field_simp
    ring
  have nT : ‖T (p + q) a b‖ ^ 2 * h2 = rdot n n ^ 3 *
      (normSq (a1 * b1) * (rdot p p - rdot q q) ^ 2 / h2 + normSq (a1 * b2 - b1 * a2)) := by
    unfold T
    rw [key, norm_smul, norm_smul, mul_pow, mul_pow, norm_frame_sq _ _ vn, vv, norm_inv,
      Complex.norm_real, Complex.norm_real, Real.norm_of_nonneg (len_nonneg _),
      Real.norm_of_nonneg hnpos.le, inv_pow, len_sq, ← hh2]
    have hh' : h2 ≠ 0 := hh.ne'
    field_simp
  rw [nT, na, nb]
  have tri : normSq (a1 * b2 - b1 * a2) ≤ (‖a1‖ * ‖b2‖ + ‖a2‖ * ‖b1‖) ^ 2 := by
    rw [← Complex.sq_norm]
    refine pow_le_pow_left₀ (norm_nonneg _) ((norm_sub_le _ _).trans ?_) 2
    rw [norm_mul, norm_mul, mul_comm ‖b1‖]
  have hc := core (rdot p p) (rdot q q) h2 ‖a1‖ ‖a2‖ ‖b1‖ ‖b2‖ hs.le hrs hh hd
    (norm_nonneg _) (norm_nonneg _) (norm_nonneg _) (norm_nonneg _)
  simp only [normSq_mul, ← Complex.sq_norm a1, ← Complex.sq_norm a2, ← Complex.sq_norm b1,
    ← Complex.sq_norm b2]
  have step : rdot q q * ((‖a1‖ ^ 2 * ‖b1‖ ^ 2) * (rdot p p - rdot q q) ^ 2 / h2
        + normSq (a1 * b2 - b1 * a2))
      ≤ (rdot p p * ‖a1‖ ^ 2 + ‖a2‖ ^ 2) * (rdot q q * ‖b1‖ ^ 2 + ‖b2‖ ^ 2) := by
    refine le_trans ?_ hc
    rw [mul_pow]
    exact mul_le_mul_of_nonneg_left (add_le_add_right tri _) hs.le
  have := mul_le_mul_of_nonneg_left step (pow_nonneg hnpos.le 3)
  refine le_of_eq_of_le ?_ (this.trans (le_of_eq ?_)) <;> ring

/-- paired estimate, ordered and with `p·q ≥ 0` -/
lemma paired_aux (p q : R3) (a b : V) (hpa : dot p a = 0) (hqb : dot q b = 0)
    (hs : 0 < rdot q q) (hrs : rdot q q ≤ rdot p p) (hd : 0 ≤ rdot p q) :
    ‖T (p + q) a b‖ ^ 2 + ‖T (p - q) a (cj b)‖ ^ 2
      ≤ 2 * rdot p p / (rdot p p + rdot q q) * (‖a‖ ^ 2 * ‖b‖ ^ 2) := by
  set r2 := rdot p p with hr2
  set s2 := rdot q q with hs2
  set d := rdot p q with hdd
  have hr : 0 < r2 := lt_of_lt_of_le hs hrs
  have hN : 0 < r2 + s2 := by linarith
  have hplus : rdot (p + q) (p + q) = r2 + s2 + 2 * d := by
    simp [hr2, hs2, hdd, rdot]; ring
  have hminus : rdot (p + -q) (p + -q) = r2 + s2 - 2 * d := by
    simp [hr2, hs2, hdd, rdot]; ring
  have hcr : rdot (cross p q) (cross p q) = r2 * s2 - d ^ 2 := by
    simp [hr2, hs2, hdd, rdot, cross]; ring
  have hcr' : rdot (cross p (-q)) (cross p (-q)) = r2 * s2 - d ^ 2 := by
    simp [hr2, hs2, hdd, rdot, cross]; ring
  have hnn : 0 ≤ r2 * s2 - d ^ 2 := hcr ▸ rdot_self_nonneg _
  have hP : 0 < r2 + s2 + 2 * d := by linarith
  have h1 := norm_T_refined p q a b hpa hqb hs hrs (by rw [hplus]; exact hP)
    (by rw [hplus]; linarith)
  rw [hplus, hcr, ← hs2] at h1
  set X := ‖a‖ ^ 2 * ‖b‖ ^ 2 with hX
  have hX0 : 0 ≤ X := by positivity
  set x := ‖T (p + q) a b‖ ^ 2 with hx
  have h1' : x ≤ (r2 * s2 - d ^ 2) * X / ((r2 + s2 + 2 * d) * s2) := by
    rw [le_div_iff₀ (mul_pos hP hs), ← mul_assoc, hX, ← mul_assoc]; exact h1
  have hq' : dot (-q) (cj b) = 0 := by rw [dot_neg, dot_cj, hqb]; simp
  have hsub : p - q = p + -q := sub_eq_add_neg p q
  set y := ‖T (p - q) a (cj b)‖ ^ 2 with hy
  by_cases hsmall : d ≤ s2
  · by_cases hM : r2 + s2 - 2 * d = 0
    · have : p + -q = 0 := rdot_self_eq_zero (by rw [hminus]; exact hM)
      have y0 : y = 0 := by rw [hy, hsub, this, T_zero]; simp
      have e1 : d = s2 := by linarith
      have e2 : r2 = s2 := by linarith
      have : r2 * s2 - d ^ 2 = 0 := by rw [e1, e2]; ring
      rw [this] at h1'
      have : x ≤ 0 := by simpa using h1'
      have : 0 ≤ 2 * r2 / (r2 + s2) * X := by positivity
      linarith
    have hMpos : 0 < r2 + s2 - 2 * d :=
      lt_of_le_of_ne (hminus ▸ rdot_self_nonneg _) (Ne.symm hM)
    have h2 := norm_T_refined p (-q) a (cj b) hpa hq' (by rw [rdot_neg]; exact hs)
      (by rw [rdot_neg]; exact hrs) (by rw [hminus]; exact hMpos)
      (by rw [hminus, rdot_neg, ← hs2]; linarith)
    rw [hminus, hcr', rdot_neg, ← hs2, norm_cj, ← hsub] at h2
    have h2' : y ≤ (r2 * s2 - d ^ 2) * X / ((r2 + s2 - 2 * d) * s2) := by
      rw [le_div_iff₀ (mul_pos hMpos hs), ← mul_assoc, hX, ← mul_assoc]; exact h2
    refine (add_le_add h1' h2').trans ?_
    have hP' := hP.ne'
    have hM' := hMpos.ne'
    have hs' := hs.ne'
    rw [div_add_div _ _ (mul_ne_zero hP' hs') (mul_ne_zero hM' hs'), div_mul_eq_mul_div,
      div_le_div_iff₀ (by positivity) hN]
    have k : (r2 * s2 - d ^ 2) * (r2 + s2) ^ 2
        ≤ r2 * s2 * ((r2 + s2 + 2 * d) * (r2 + s2 - 2 * d)) := by
      nlinarith [mul_nonneg (sq_nonneg d) (sq_nonneg (r2 - s2))]
    have := mul_le_mul_of_nonneg_left k (by positivity : 0 ≤ 2 * X * s2)
    refine le_of_eq_of_le ?_ (this.trans (le_of_eq ?_)) <;> ring
  · push Not at hsmall
    have h2 : y ≤ X := by
      rw [hy, hX, ← mul_pow, ← norm_cj b]
      exact pow_le_pow_left₀ (norm_nonneg _) (norm_T_le _ _ _) 2
    have hx2 : x ≤ (r2 - s2) / (r2 + s2) * X := by
      refine h1'.trans ?_
      rw [div_mul_eq_mul_div, div_le_div_iff₀ (mul_pos hP hs) hN]
      have k : (r2 * s2 - d ^ 2) * (r2 + s2) ≤ (r2 - s2) * ((r2 + s2 + 2 * d) * s2) := by
        have a1 : (r2 * s2 - d ^ 2) * (r2 + s2) ≤ (r2 * s2 - s2 ^ 2) * (r2 + s2) :=
          mul_le_mul_of_nonneg_right (by nlinarith) hN.le
        have a2 : 0 ≤ (r2 - s2) * s2 * (2 * d) :=
          mul_nonneg (mul_nonneg (by linarith) hs.le) (by linarith)
        nlinarith [mul_nonneg (mul_nonneg (sub_nonneg.2 hrs) hs.le) hs.le]
      have := mul_le_mul_of_nonneg_left k hX0
      refine le_of_eq_of_le ?_ (this.trans (le_of_eq ?_)) <;> ring
    refine (add_le_add hx2 h2).trans (le_of_eq ?_)
    have := hN.ne'
    field_simp
    ring

/-- **Quadratic-mean paired estimate** for solenoidal amplitudes. -/
theorem paired_sq (p q : R3) (a b : V) (hpa : dot p a = 0) (hqb : dot q b = 0)
    (hp : 0 < rdot p p) (hq : 0 < rdot q q) :
    ‖T (p + q) a b‖ ^ 2 + ‖T (p - q) a (cj b)‖ ^ 2
      ≤ 2 * max (rdot p p) (rdot q q) / (rdot p p + rdot q q) * (‖a‖ ^ 2 * ‖b‖ ^ 2) := by
  -- reduce to `p·q ≥ 0`
  have sign : ∀ (p q : R3) (a b : V), dot p a = 0 → dot q b = 0 → 0 < rdot q q →
      rdot q q ≤ rdot p p →
      ‖T (p + q) a b‖ ^ 2 + ‖T (p - q) a (cj b)‖ ^ 2
        ≤ 2 * rdot p p / (rdot p p + rdot q q) * (‖a‖ ^ 2 * ‖b‖ ^ 2) := by
    intro p q a b hpa hqb hs hrs
    rcases le_total 0 (rdot p q) with h | h
    · exact paired_aux p q a b hpa hqb hs hrs h
    have := paired_aux p (-q) a (cj b) hpa (by rw [dot_neg, dot_cj, hqb]; simp)
      (by rw [rdot_neg]; exact hs) (by rw [rdot_neg]; exact hrs)
      (by have : rdot p (-q) = -rdot p q := by
            simp [rdot]; ring
          linarith)
    rw [rdot_neg, cj_cj, norm_cj, sub_neg_eq_add, ← sub_eq_add_neg] at this
    linarith
  rcases le_total (rdot q q) (rdot p p) with h | h
  · rw [max_eq_left h]; exact sign p q a b hpa hqb hq h
  · rw [max_eq_right h]
    have := sign q p b a hqb hpa hp h
    have e1 : ‖T (q + p) b a‖ = ‖T (p + q) a b‖ := by rw [add_comm, T_comm]
    have e2 : ‖T (q - p) b (cj a)‖ = ‖T (p - q) a (cj b)‖ := by
      rw [← neg_sub p q, T_neg, norm_neg, ← norm_cj, cj_T, cj_cj, T_comm]
    rw [e1, e2, add_comm (rdot q q), mul_comm (‖b‖ ^ 2)] at this
    exact this

end NS

import NS.Integrated

/-!
# Galerkin Navier–Stokes on `T³`: global solutions and uniform bounds
-/

namespace NS

open Complex Finset Set Metric
open scoped NNReal ComplexConjugate

variable (S : Finset K) (ν : ℝ)

abbrev E := S → V

def ext (x : E S) : K → V := fun p => if h : p ∈ S then x ⟨p, h⟩ else 0

lemma ext_mem (x : E S) {p : K} (h : p ∈ S) : ext S x p = x ⟨p, h⟩ := dif_pos h

/-- Galerkin vector field: `∂ₜ û_p = -ν|p|² û_p - i P_p (u·∇u)^(p)` -/
noncomputable def Fv (x : E S) : E S :=
  fun p => -((ν * klen p ^ 2 : ℝ) • x p) - I • Nl S (ext S x) p

/-! ### invariance identities -/

lemma dot_Pr_self {k : R3} (hk : rdot k k ≠ 0) (a : V) : dot k (Pr k a) = 0 := by
  have hk' : (rdot k k : ℂ) ≠ 0 := by exact_mod_cast hk
  have e : ∀ c : ℂ, dot k (a - c • ofR k) = dot k a - c * rdot k k := by
    intro c; simp [dot, rdot]; ring
  unfold Pr; rw [e]; field_simp; ring

lemma dot_sum (k : R3) {ι} (s : Finset ι) (f : ι → V) :
    dot k (∑ i ∈ s, f i) = ∑ i ∈ s, dot k (f i) := by
  simp only [← inner_ofR, inner_sum]

lemma dot_smul (k : R3) (c : ℂ) (a : V) : dot k (c • a) = c * dot k a := by
  simp only [← inner_ofR, inner_smul_right]

lemma dot_Nl {k : K} (hk : k ≠ 0) (a : K → V) : dot (wv k) (Nl S a k) = 0 := by
  unfold Nl
  rw [dot_sum]
  refine sum_eq_zero fun p _ => ?_
  rw [dot_sum]
  refine sum_eq_zero fun q _ => ?_
  split_ifs
  · rw [dot_smul, dot_Pr_self (rdot_wv_pos hk).ne', mul_zero]
  · simp [dot]

lemma sum_neg_reindex' {M : Type*} [AddCommMonoid M] (S : Finset K) (h : ∀ p ∈ S, -p ∈ S)
    (f : K → M) : ∑ q ∈ S, f (-q) = ∑ q ∈ S, f q :=
  Finset.sum_nbij' (fun q => -q) (fun q => -q) h h (by simp) (by simp) (by simp)

/-- bilinear product `Σ aᵢ bᵢ` -/
def bil (a b : V) : ℂ := a 0 * b 0 + a 1 * b 1 + a 2 * b 2
lemma bil_comm (a b : V) : bil a b = bil b a := by unfold bil; ring
lemma inner_eq_bil (a b : V) : inner ℂ a b = bil (cj a) b := by
  simp [PiLp.inner_apply, Fin.sum_univ_three, bil, mul_comm]

/-- **Energy cancellation**: the Galerkin nonlinearity does no work. -/
lemma energy_cancel (a : K → V) (F : Field S a) :
    ∑ k ∈ S, inner ℂ (a k) (Nl S a k) = 0 := by
  set T3 := ∑ p ∈ S, ∑ q ∈ S, ∑ r ∈ S,
    if p + q + r = 0 then dot (wv q) (a p) * bil (a q) (a r) else 0 with hT
  have step : ∀ k ∈ S, inner ℂ (a k) (Nl S a k)
      = ∑ p ∈ S, ∑ q ∈ S, if p + q = k then dot (wv k) (a p) * inner ℂ (a k) (a q) else 0 := by
    intro k hk
    have hk0 : k ≠ 0 := fun h => F.zero (h ▸ hk)
    unfold Nl
    rw [inner_sum]
    refine sum_congr rfl fun p _ => ?_
    rw [inner_sum]
    refine sum_congr rfl fun q _ => ?_
    split_ifs with h
    · rw [inner_smul_right]
      congr 1
      have z : inner ℂ (a k) (ofR (wv k)) = 0 := by
        rw [← inner_conj_symm, inner_ofR, F.div k hk, map_zero]
      unfold Pr
      rw [inner_sub_right, inner_smul_right, z, mul_zero, sub_zero]
    · simp
  have main : ∑ k ∈ S, inner ℂ (a k) (Nl S a k) = T3 := by
    rw [sum_congr rfl step, sum_comm, hT]
    refine sum_congr rfl fun p hp => ?_
    rw [sum_comm]
    refine sum_congr rfl fun q _ => ?_
    rw [← sum_neg_reindex' S F.neg]
    refine sum_congr rfl fun r hr => ?_
    have c : (p + q = -r) ↔ (p + q + r = 0) := eq_neg_iff_add_eq_zero
    by_cases h : p + q + r = 0
    · rw [ite_eq_left (c.2 h), ite_eq_left h]
      have e1 : dot (wv (-r)) (a p) = dot (wv q) (a p) := by
        have hr' : -r = p + q := (c.2 h).symm
        have d : dot (wv p + wv q) (a p) = dot (wv p) (a p) + dot (wv q) (a p) := by
          simp [dot]; ring
        rw [hr', wv_add, d, F.div p hp, zero_add]
      rw [e1, inner_eq_bil, F.real r hr, cj_cj, bil_comm (a r)]
    · rw [ite_eq_right (fun h' => h (c.1 h')), ite_eq_right h]
  have swap : T3 = -T3 := by
    have : T3 = ∑ p ∈ S, ∑ q ∈ S, ∑ r ∈ S,
        if p + q + r = 0 then dot (wv r) (a p) * bil (a q) (a r) else 0 := by
      rw [hT]
      refine sum_congr rfl fun p _ => ?_
      rw [sum_comm]
      refine sum_congr rfl fun q _ => sum_congr rfl fun r _ => ?_
      rw [add_right_comm, bil_comm]
    nth_rewrite 2 [this]
    rw [hT, ← sum_neg_distrib]
    refine sum_congr rfl fun p hp => ?_
    rw [← sum_neg_distrib]
    refine sum_congr rfl fun q _ => ?_
    rw [← sum_neg_distrib]
    refine sum_congr rfl fun r _ => ?_
    by_cases h : p + q + r = 0
    · rw [ite_eq_left h, ite_eq_left h]
      have hq : q = -p - r := by
        have : q = q - (p + q + r) := by rw [h, sub_zero]
        rw [this]; abel
      have e : dot (wv q) (a p) = -dot (wv r) (a p) := by
        have d : dot (-wv p - wv r) (a p) = -dot (wv p) (a p) - dot (wv r) (a p) := by
          simp [dot]; ring
        rw [hq, wv_sub, wv_neg, d, F.div p hp]; ring
      rw [e]; ring
    · simp [h]
  rw [main]
  linear_combination (1/2 : ℂ) * swap

lemma Fv_reflect (hneg : ∀ p ∈ S, -p ∈ S) (x : E S) :
    Fv S ν (fun p => cj (x ⟨-p.1, hneg _ p.2⟩))
      = fun p => cj (Fv S ν x ⟨-p.1, hneg _ p.2⟩) := by
  funext p
  set y : E S := fun p => cj (x ⟨-p.1, hneg _ p.2⟩) with hy
  have ey : ∀ q ∈ S, ext S y q = cj (ext S x (-q)) := fun q hq => by
    rw [ext_mem S y hq, ext_mem S x (hneg q hq)]
  have hN : Nl S (ext S y) p.1 = -cj (Nl S (ext S x) (-p.1)) := by
    have cjsum : ∀ (f : K → V), cj (∑ i ∈ S, f i) = ∑ i ∈ S, cj (f i) := fun f => by
      ext i; simp [map_sum]
    unfold Nl
    rw [cjsum, ← sum_neg_reindex' S hneg, ← sum_neg_distrib]
    refine sum_congr rfl fun a ha => ?_
    rw [cjsum, ← sum_neg_reindex' S hneg, ← sum_neg_distrib]
    refine sum_congr rfl fun b hb => ?_
    have c : (-a + -b = p.1) ↔ (a + b = -p.1) := by
      rw [← neg_add, neg_eq_iff_eq_neg]
    by_cases h : a + b = -p.1
    · rw [ite_eq_left (c.2 h), ite_eq_left h, ey _ (hneg a ha), ey _ (hneg b hb), neg_neg, neg_neg,
        cj_smul, cj_Pr, ← dot_cj, wv_neg, Pr_neg, dot_neg, neg_smul, neg_neg]
    · rw [ite_eq_right (fun h' => h (c.1 h')), ite_eq_right h]
      ext i; simp
  have hk : klen (-p.1) = klen p.1 := by unfold klen; rw [wv_neg, len_neg]
  unfold Fv
  rw [hN, hk]
  ext i
  simp [hy]

lemma contDiff_coord (p : K) (i : Fin 3) : ContDiff ℝ 1 (fun x : E S => ext S x p i) := by
  by_cases h : p ∈ S
  · let L : E S →L[ℝ] ℂ :=
      ((PiLp.proj (𝕜 := ℂ) 2 (fun _ : Fin 3 => ℂ) i).restrictScalars ℝ).comp
        (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : S => V) ⟨p, h⟩)
    have : (fun x : E S => ext S x p i) = L := by
      funext x; rw [ext_mem S x h]; rfl
    rw [this]; exact L.contDiff
  · have : (fun x : E S => ext S x p i) = fun _ => 0 := by
      funext x; simp [ext, h]
    rw [this]; exact contDiff_const

lemma contDiff_dot (w : R3) (q : K) : ContDiff ℝ 1 (fun x : E S => dot w (ext S x q)) := by
  unfold dot
  exact ((contDiff_const.mul (contDiff_coord S q 0)).add
    (contDiff_const.mul (contDiff_coord S q 1))).add (contDiff_const.mul (contDiff_coord S q 2))

lemma contDiff_Nl (p : K) (i : Fin 3) : ContDiff ℝ 1 (fun x : E S => Nl S (ext S x) p i) := by
  have e : (fun x : E S => Nl S (ext S x) p i) = fun x => ∑ a ∈ S, ∑ b ∈ S,
      if a + b = p then dot (wv p) (ext S x a) * (ext S x b i
        - dot (wv p) (ext S x b) / (rdot (wv p) (wv p) : ℂ) * (wv p i : ℂ)) else 0 := by
    funext x
    simp only [Nl, WithLp.ofLp_sum, Finset.sum_apply]
    refine sum_congr rfl fun a _ => sum_congr rfl fun b _ => ?_
    split_ifs <;> simp [Pr]
  rw [e]
  refine ContDiff.sum fun a _ => ContDiff.sum fun b _ => ?_
  split_ifs
  · exact (contDiff_dot S _ a).mul ((contDiff_coord S b i).sub
      (((contDiff_dot S _ b).div_const _).mul contDiff_const))
  · exact contDiff_const

lemma contDiff_Fv : ContDiff ℝ 1 (Fv S ν) := by
  refine contDiff_pi.2 fun p => ?_
  have h1 : ContDiff ℝ 1 (fun x : E S => Nl S (ext S x) p) :=
    (contDiff_piLp 2).2 fun i => contDiff_Nl S p i
  unfold Fv
  have h2 : ContDiff ℝ 1 (fun x : E S => x p) :=
    (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : S => V) p).contDiff
  have h3 : ContDiff ℝ 1 (fun x : E S => I • Nl S (ext S x) p) := h1.const_smul I
  have h4 : ContDiff ℝ 1 (fun x : E S => (ν * klen (p:K) ^ 2) • x p) := h2.const_smul _
  exact h4.neg.sub h3

/-! ### global existence -/

/-- radial retraction onto the ball of radius `R` -/
noncomputable def rad {F : Type*} [NormedAddCommGroup F] [NormedSpace ℝ F] (R : ℝ) (x : F) : F :=
  (R / max R ‖x‖) • x

section rad
variable {F : Type*} [NormedAddCommGroup F] [NormedSpace ℝ F] {R : ℝ}

lemma rad_norm_le (hR : 0 < R) (x : F) : ‖rad R x‖ ≤ R := by
  have hm : 0 < max R ‖x‖ := lt_of_lt_of_le hR (le_max_left _ _)
  rw [rad, norm_smul, Real.norm_of_nonneg (div_nonneg hR.le hm.le), div_mul_eq_mul_div,
    div_le_iff₀ hm]
  exact mul_le_mul_of_nonneg_left (le_max_right _ _) hR.le

lemma rad_eq (hR : 0 < R) {x : F} (h : ‖x‖ ≤ R) : rad R x = x := by
  rw [rad, max_eq_left h, div_self hR.ne', one_smul]

lemma rad_lip (hR : 0 < R) : LipschitzWith 2 (rad R : F → F) := by
  refine LipschitzWith.of_dist_le_mul fun x y => ?_
  rw [dist_eq_norm, dist_eq_norm, NNReal.coe_ofNat]
  set mx := max R ‖x‖ with hmx
  set my := max R ‖y‖ with hmy
  have px : 0 < mx := lt_of_lt_of_le hR (le_max_left _ _)
  have py : 0 < my := lt_of_lt_of_le hR (le_max_left _ _)
  have e : rad R x - rad R y = (R / mx) • (x - y) + (R / mx - R / my) • y := by
    unfold rad; rw [← hmx, ← hmy, smul_sub, sub_smul]; abel
  have h1 : ‖(R / mx) • (x - y)‖ ≤ ‖x - y‖ := by
    rw [norm_smul, Real.norm_of_nonneg (div_nonneg hR.le px.le)]
    exact mul_le_of_le_one_left (norm_nonneg _) ((div_le_one px).2 (le_max_left _ _))
  have h2 : ‖(R / mx - R / my) • y‖ ≤ ‖x - y‖ := by
    rw [norm_smul, Real.norm_eq_abs, div_sub_div _ _ px.ne' py.ne', abs_div,
      abs_of_pos (mul_pos px py)]
    have a1 : |R * my - mx * R| ≤ R * ‖x - y‖ := by
      rw [mul_comm mx, ← mul_sub, abs_mul, abs_of_pos hR]
      refine mul_le_mul_of_nonneg_left ?_ hR.le
      refine (abs_max_sub_max_le_abs ‖y‖ ‖x‖ R |>.trans' (le_of_eq ?_)).trans ?_
      · rw [hmx, hmy, max_comm R, max_comm R]
      · rw [norm_sub_rev]; exact abs_norm_sub_norm_le y x
    have a2 : ‖y‖ ≤ my := le_max_right _ _
    rw [div_mul_eq_mul_div, div_le_iff₀ (mul_pos px py)]
    calc |R * my - mx * R| * ‖y‖ ≤ (R * ‖x - y‖) * my :=
          mul_le_mul a1 a2 (norm_nonneg _) (mul_nonneg hR.le (norm_nonneg _))
      _ ≤ (mx * ‖x - y‖) * my := by
          refine mul_le_mul_of_nonneg_right ?_ py.le
          exact mul_le_mul_of_nonneg_right (le_max_left _ _) (norm_nonneg _)
      _ = ‖x - y‖ * (mx * my) := by ring
  rw [e]
  exact (norm_add_le _ _).trans (by linarith)

/-- A globally Lipschitz bounded autonomous field has a global forward solution. -/
lemma global_of_lipschitz [CompleteSpace F] (G : F → F) (Kc L : ℝ≥0) (hK : LipschitzWith Kc G)
    (hL : ∀ x, ‖G x‖ ≤ L) (x0 : F) :
    ∃ u : ℝ → F, u 0 = x0 ∧ ContinuousOn u (Ici 0) ∧
      ∀ t, 0 ≤ t → HasDerivWithinAt u (G (u t)) (Ici t) t := by
  have loc : ∀ n : ℕ, ∃ α : ℝ → F, α 0 = x0 ∧
      ∀ t ∈ Icc (0:ℝ) n, HasDerivWithinAt α (G (α t)) (Icc (0:ℝ) n) t := by
    intro n
    have hn : (0:ℝ) ∈ Icc (0:ℝ) n := ⟨le_rfl, Nat.cast_nonneg n⟩
    have P : IsPicardLindelof (fun _ : ℝ => G) (⟨0, hn⟩ : Icc (0:ℝ) n) x0 (L * n) 0 L Kc :=
      { lipschitzOnWith := fun _ _ => hK.lipschitzOnWith
        continuousOn := fun _ _ => continuousOn_const
        norm_le := fun _ _ x _ => hL x
        mul_max_le := by simp }
    exact P.exists_eq_forall_mem_Icc_hasDerivWithinAt₀
  choose α h0 hd using loc
  have right : ∀ (n : ℕ) t, t ∈ Ico (0:ℝ) n → HasDerivWithinAt (α n) (G (α n t)) (Ici t) t := by
    intro n t ht
    exact (hd n t ⟨ht.1, ht.2.le⟩).mono_of_mem_nhdsWithin
      (Filter.mem_of_superset (Icc_mem_nhdsGE ht.2) (Icc_subset_Icc_left ht.1))
  have agree : ∀ n m : ℕ, n ≤ m → EqOn (α n) (α m) (Icc (0:ℝ) n) := by
    intro n m h
    have hsub : Icc (0:ℝ) n ⊆ Icc (0:ℝ) m := Icc_subset_Icc_right (by exact_mod_cast h)
    refine ODE_solution_unique (v := fun _ => G) (fun _ => hK)
      (fun t ht => (hd n t ht).continuousWithinAt) (right n)
      (fun t ht => ((hd m t (hsub ht)).continuousWithinAt).mono hsub) (fun t ht => ?_) ?_
    · exact right m t ⟨ht.1, lt_of_lt_of_le ht.2 (by exact_mod_cast h)⟩
    · rw [h0, h0]
  have glue : ∀ (N : ℕ) (s : ℝ), 0 ≤ s → s < (N:ℝ) → α (⌊s⌋₊ + 1) s = α N s := by
    intro N s hs0 hsN
    have hle : ⌊s⌋₊ + 1 ≤ N := Nat.succ_le_of_lt ((Nat.floor_lt hs0).2 hsN)
    exact agree _ _ hle ⟨hs0, by push_cast; exact (Nat.lt_floor_add_one s).le⟩
  have bnd : ∀ t : ℝ, t < ((⌊t⌋₊ + 1 : ℕ) : ℝ) := fun t => by
    push_cast; exact Nat.lt_floor_add_one t
  refine ⟨fun t => α (⌊t⌋₊ + 1) t, h0 _, fun t ht => ?_, fun t ht => ?_⟩
  · set N := ⌊t⌋₊ + 1 with hN
    have htN : t < N := bnd t
    have c1 : ContinuousWithinAt (α N) (Ici 0) t :=
      ((hd N t ⟨ht, htN.le⟩).continuousWithinAt).mono_of_mem_nhdsWithin
        (by
          have : Iio (N:ℝ) ∈ nhdsWithin t (Ici 0) := nhdsWithin_le_nhds (Iio_mem_nhds htN)
          filter_upwards [this, self_mem_nhdsWithin] with s h1 h2 using ⟨h2, h1.le⟩)
    refine c1.congr_of_eventuallyEq ?_ (glue N t ht htN)
    have : Iio (N:ℝ) ∈ nhdsWithin t (Ici 0) := nhdsWithin_le_nhds (Iio_mem_nhds htN)
    filter_upwards [this, self_mem_nhdsWithin] with s h1 h2 using glue N s h2 h1
  · set N := ⌊t⌋₊ + 1 with hN
    have htN : t < N := bnd t
    refine (right N t ⟨ht, htN⟩).congr_of_eventuallyEq ?_ (glue N t ht htN)
    have : Ico t N ∈ nhdsWithin t (Ici t) := Ico_mem_nhdsGE htN
    refine Filter.mem_of_superset this fun s hs => ?_
    exact glue N s (ht.trans hs.1) hs.2

end rad

/-- total (twice kinetic) energy `Σ |û_p|²` -/
noncomputable def energy (x : E S) : ℝ := ∑ p : S, ‖x p‖ ^ 2

lemma norm_le_of_energy (x : E S) (c : ℝ) (hc : 0 ≤ c) (h : energy S x ≤ c ^ 2) : ‖x‖ ≤ c := by
  refine (pi_norm_le_iff_of_nonneg hc).2 fun p => ?_
  have : ‖x p‖ ^ 2 ≤ c ^ 2 :=
    (single_le_sum (fun i _ => sq_nonneg ‖x i‖) (mem_univ p)).trans h
  exact (pow_le_pow_iff_left₀ (norm_nonneg _) hc two_ne_zero).1 this

lemma sum_coe (f : K → ℝ) : ∑ p : S, f p = ∑ p ∈ S, f p := sum_coe_sort S f

/-- derivative of `‖f‖²` -/
lemma hasDerivWithinAt_normSq {f : ℝ → V} {f' : V} {s : Set ℝ} {t : ℝ}
    (h : HasDerivWithinAt f f' s t) :
    HasDerivWithinAt (fun t => ‖f t‖ ^ 2) (2 * (inner ℂ (f t) f').re) s t := by
  have h2 := h.inner ℂ h
  have h3 := Complex.reCLM.hasFDerivAt.comp_hasDerivWithinAt t h2
  have e1 : (fun t => ‖f t‖ ^ 2) = Complex.reCLM ∘ fun t => inner ℂ (f t) (f t) := by
    funext s; exact (inner_self_eq_norm_sq (𝕜 := ℂ) (f s)).symm
  rw [e1]
  refine h3.congr_deriv ?_
  have : (inner ℂ f' (f t)).re = (inner ℂ (f t) f').re := inner_re_symm (𝕜 := ℂ) f' (f t)
  simp [this]; ring

lemma comp_apply' {u : ℝ → E S} {u' : E S} {s : Set ℝ} {t : ℝ} (h : HasDerivWithinAt u u' s t)
    (p : S) : HasDerivWithinAt (fun t => u t p) (u' p) s t :=
  (hasDerivWithinAt_pi.1 h) p

/-- **Global existence for the Galerkin system**, with reality, incompressibility and the
energy inequality. -/
theorem galerkin_exists (hν : 0 ≤ ν) (a0 : K → V) (F0 : Field S a0) :
    ∃ u : ℝ → E S, (∀ p ∈ S, ext S (u 0) p = a0 p) ∧
      (∀ t, 0 ≤ t → HasDerivWithinAt u (Fv S ν (u t)) (Ici t) t) ∧
      (∀ t, 0 ≤ t → Field S (ext S (u t))) ∧ ContinuousOn u (Ici 0) := by
  set x0 : E S := fun p => a0 p with hx0
  set R : ℝ := Real.sqrt (energy S x0) + 1 with hRdef
  have hR : 0 < R := by positivity
  obtain ⟨Kc, hKc⟩ : ∃ Kc, LipschitzOnWith Kc (Fv S ν) (closedBall 0 R) :=
    LocallyLipschitzOn.exists_lipschitzOnWith_of_compact (isCompact_closedBall _ _)
      (contDiff_Fv S ν).locallyLipschitz.locallyLipschitzOn
  set G : E S → E S := fun x => Fv S ν (rad R x) with hG
  have mem : ∀ x : E S, rad R x ∈ closedBall (0 : E S) R := fun x => by
    simpa using rad_norm_le hR x
  have Glip : LipschitzWith (Kc * 2) G := by
    refine LipschitzWith.of_dist_le_mul fun x y => ?_
    refine (hKc.dist_le_mul _ (mem x) _ (mem y)).trans ?_
    rw [NNReal.coe_mul, mul_assoc]
    exact mul_le_mul_of_nonneg_left ((rad_lip hR).dist_le_mul x y) Kc.2
  obtain ⟨C, hC⟩ := (isCompact_closedBall (0 : E S) R).exists_bound_of_continuousOn
    (contDiff_Fv S ν).continuous.continuousOn
  have Gbd : ∀ x, ‖G x‖ ≤ (C.toNNReal : ℝ) := fun x =>
    (hC _ (mem x)).trans (Real.le_coe_toNNReal C)
  obtain ⟨u, u0, ucont, hu⟩ := global_of_lipschitz G (Kc * 2) C.toNNReal Glip Gbd x0
  have cont : ∀ T : ℝ, ContinuousOn u (Icc 0 T) := fun T => ucont.mono Icc_subset_Ici_self
  set θ : E S → ℝ := fun x => R / max R ‖x‖ with hθ
  have θ0 : ∀ x, 0 ≤ θ x := fun x => div_nonneg hR.le (le_trans hR.le (le_max_left _ _))
  have Gform : ∀ (x : E S) (p : S), G x p
      = -((ν * klen p ^ 2 * θ x : ℝ) • x p) - (I * (θ x : ℂ) ^ 2) • Nl S (ext S x) p := by
    intro x p
    have hext : ∀ q, ext S (rad R x) q = (θ x : ℂ) • ext S x q := by
      intro q
      by_cases h : q ∈ S
      · rw [ext_mem S _ h, ext_mem S _ h]
        simp only [rad, hθ]
        rw [Complex.coe_smul]
        rfl
      · simp [ext, h]
    have hN : Nl S (ext S (rad R x)) p = (θ x : ℂ) ^ 2 • Nl S (ext S x) p := by
      unfold Nl
      rw [smul_sum]; refine sum_congr rfl fun a _ => ?_
      rw [smul_sum]; refine sum_congr rfl fun b _ => ?_
      split_ifs
      · have hPr : ∀ (c : ℂ) (v : V), Pr (wv p) (c • v) = c • Pr (wv p) v := by
          intro c v; unfold Pr; rw [dot_smul, smul_sub, smul_smul, mul_div_assoc]
        rw [hext, hext, dot_smul, hPr, smul_smul, smul_smul]; ring_nf
      · rw [smul_zero]
    have hx : rad R x p = θ x • x p := rfl
    simp only [hG, Fv]
    rw [hN, hx, smul_smul, smul_smul]
  -- reality is preserved
  set σ : E S → E S := fun x p => cj (x ⟨-p.1, F0.neg _ p.2⟩) with hσ
  have σnorm : ∀ x, ‖σ x‖ = ‖x‖ := by
    have le : ∀ x, ‖σ x‖ ≤ ‖x‖ := fun x =>
      (pi_norm_le_iff_of_nonneg (norm_nonneg _)).2 fun p => by
        simp only [hσ, norm_cj]; exact norm_le_pi_norm x _
    have invol : ∀ x, σ (σ x) = x := fun x => by
      funext p; simp [hσ, cj_cj]
    intro x
    refine le_antisymm (le x) ?_
    simpa [invol] using le (σ x)
  have σrad : ∀ x, rad R (σ x) = σ (rad R x) := by
    intro x
    funext p
    have h1 : rad R (σ x) p = θ x • cj (x ⟨-p.1, F0.neg _ p.2⟩) := by
      unfold rad; rw [σnorm]; rfl
    have h2 : σ (rad R x) p = cj (θ x • x ⟨-p.1, F0.neg _ p.2⟩) := rfl
    rw [h1, h2]; ext i; simp
  have σG : ∀ x, G (σ x) = σ (G x) := by
    intro x
    simp only [hG]
    rw [σrad]
    exact Fv_reflect S ν F0.neg (rad R x)
  have real : ∀ t, 0 ≤ t → σ (u t) = u t := by
    intro t ht
    have key : EqOn u (fun s => σ (u s)) (Icc 0 t) := by
      have σlip : LipschitzWith 1 σ := by
        refine LipschitzWith.of_dist_le_mul fun x y => ?_
        have : σ x - σ y = σ (x - y) := by
          funext p; ext i; simp [hσ]
        rw [dist_eq_norm, dist_eq_norm, this, σnorm]; simp
      refine ODE_solution_unique (v := fun _ => G) (fun _ => Glip) (cont t)
        (fun s hs => hu s hs.1) (σlip.continuous.comp_continuousOn (cont t))
        (fun s hs => ?_) ?_
      · rw [σG]
        refine hasDerivWithinAt_pi.2 fun p => ?_
        have h := comp_apply' S (hu s hs.1) ⟨-p.1, F0.neg _ p.2⟩
        let C' : V →L[ℝ] V := LinearMap.toContinuousLinearMap
          { toFun := cj, map_add' := fun a b => cj_add a b,
            map_smul' := fun c a => by ext i; simp }
        exact C'.hasFDerivAt.comp_hasDerivWithinAt s h
      · rw [u0]; funext p
        simp only [hσ, hx0]
        rw [F0.real p.1 p.2, cj_cj]
    exact (key ⟨ht, le_rfl⟩).symm
  -- incompressibility is preserved
  have div : ∀ t, 0 ≤ t → ∀ p : S, dot (wv p) (u t p) = 0 := by
    intro t ht p
    have hp0 : (p:K) ≠ 0 := fun h => F0.zero (h ▸ p.2)
    let D : V →L[ℝ] V := LinearMap.toContinuousLinearMap
      { toFun := fun a => dot (wv p) a • ofR (wv p)
        map_add' := fun a b => by
          have : dot (wv p) (a + b) = dot (wv p) a + dot (wv p) b := by
            simp [dot]; ring
          rw [this, add_smul]
        map_smul' := fun c a => by
          have : dot (wv p) (c • a) = (c:ℂ) * dot (wv p) a := by
            rw [← dot_smul, Complex.coe_smul]
          rw [this, RingHom.id_apply, ← smul_smul, Complex.coe_smul] }
    set d : ℝ → V := fun s => D (u s p) with hd
    have hd' : ∀ s, 0 ≤ s → HasDerivWithinAt d (-(ν * klen p ^ 2 * θ (u s)) • d s) (Ici s) s := by
      intro s hs
      have h := D.hasFDerivAt.comp_hasDerivWithinAt s (comp_apply' S (hu s hs) p)
      refine h.congr_deriv ?_
      have h0 : D (Nl S (ext S (u s)) p) = 0 := by
        change dot (wv p) (Nl S (ext S (u s)) p) • ofR (wv p) = 0
        rw [dot_Nl S hp0, zero_smul]
      have h1 : D ((I * (θ (u s) : ℂ) ^ 2) • Nl S (ext S (u s)) p) = 0 := by
        change dot (wv p) ((I * (θ (u s) : ℂ) ^ 2) • Nl S (ext S (u s)) p) • ofR (wv p) = 0
        rw [dot_smul, dot_Nl S hp0, mul_zero, zero_smul]
      rw [Gform, map_sub, map_neg, map_smul, h1, sub_zero, neg_smul]
    have key := image_le_of_deriv_right_le_deriv_boundary (f := fun s => ‖d s‖ ^ 2)
      (f' := fun s => 2 * (inner ℂ (d s) (-(ν * klen p ^ 2 * θ (u s)) • d s)).re)
      (a := 0) (b := t) (B := fun _ => 0) (B' := fun _ => 0)
      (((D.continuous.comp_continuousOn ((continuous_apply p).comp_continuousOn (cont t))).norm).pow 2)
      (fun s hs => hasDerivWithinAt_normSq (hd' s hs.1))
      (by
        have : d 0 = 0 := by
          change dot (wv p) (u 0 p) • ofR (wv p) = 0
          rw [u0, hx0]
          simp [F0.div p.1 p.2]
        simp [this])
      continuousOn_const (fun _ _ => hasDerivWithinAt_const _ _ _)
      (fun s _ => by
        have : (inner ℂ (d s) (-(ν * klen p ^ 2 * θ (u s)) • d s)).re
            = -(ν * klen p ^ 2 * θ (u s)) * ‖d s‖ ^ 2 := by
          rw [← Complex.coe_smul, inner_smul_right, Complex.re_ofReal_mul]
          congr 1
          exact inner_self_eq_norm_sq (𝕜 := ℂ) (d s)
        rw [this]
        have : 0 ≤ ν * klen p ^ 2 * θ (u s) * ‖d s‖ ^ 2 :=
          mul_nonneg (mul_nonneg (mul_nonneg hν (sq_nonneg _)) (θ0 _)) (sq_nonneg _)
        linarith)
    have hz : ‖d t‖ ^ 2 ≤ 0 := key ⟨ht, le_rfl⟩
    have : d t = 0 := by
      have : ‖d t‖ = 0 := by
        have := le_antisymm hz (sq_nonneg _)
        exact pow_eq_zero_iff two_ne_zero |>.1 this
      exact norm_eq_zero.1 this
    have : dot (wv p) (u t p) • ofR (wv p) = 0 := this
    rcases smul_eq_zero.1 this with h | h
    · exact h
    · have : ‖ofR (wv p)‖ ^ 2 = 0 := by rw [h]; simp
      rw [norm_ofR_sq] at this
      exact absurd this (rdot_wv_pos hp0).ne'
  have field : ∀ t, 0 ≤ t → Field S (ext S (u t)) := by
    intro t ht
    refine ⟨F0.zero, F0.neg, fun p hp => ?_, fun p hp => ?_⟩
    · have := congrFun (real t ht) ⟨-p, F0.neg p hp⟩
      rw [ext_mem S _ (F0.neg p hp), ext_mem S _ hp, ← this]
      simp [hσ]
    · rw [ext_mem S _ hp]; exact div t ht ⟨p, hp⟩
  -- energy is nonincreasing, so the cut-off is never active
  have en : ∀ t, 0 ≤ t → energy S (u t) ≤ energy S x0 := by
    intro t ht
    have hder : ∀ s, 0 ≤ s → HasDerivWithinAt (fun s => energy S (u s))
        (∑ p : S, 2 * (inner ℂ (u s p) (G (u s) p)).re) (Ici s) s := by
      intro s hs
      unfold energy
      exact HasDerivWithinAt.fun_sum fun p _ => hasDerivWithinAt_normSq (comp_apply' S (hu s hs) p)
    have neg : ∀ s, 0 ≤ s → (∑ p : S, 2 * (inner ℂ (u s p) (G (u s) p)).re) ≤ 0 := by
      intro s hs
      have canc : ∑ p : S, inner ℂ (u s p) (Nl S (ext S (u s)) p) = 0 := by
        have h := energy_cancel S _ (field s hs)
        rw [← sum_coe_sort S] at h
        rw [← h]
        exact sum_congr rfl fun p _ => by rw [ext_mem S _ p.2]
      have e : ∀ p : S, (inner ℂ (u s p) (G (u s) p)).re
          = -(ν * klen p ^ 2 * θ (u s) * ‖u s p‖ ^ 2)
            - (I * (θ (u s) : ℂ) ^ 2 * inner ℂ (u s p) (Nl S (ext S (u s)) p)).re := by
        intro p
        have hn : (inner ℂ (u s p) (u s p)).re = ‖u s p‖ ^ 2 :=
          inner_self_eq_norm_sq (𝕜 := ℂ) (u s p)
        rw [Gform, inner_sub_right, inner_neg_right, ← Complex.coe_smul, inner_smul_right,
          inner_smul_right, Complex.sub_re, Complex.neg_re, Complex.re_ofReal_mul, hn]
      have z : ∑ p : S, (I * (θ (u s) : ℂ) ^ 2
          * inner ℂ (u s p) (Nl S (ext S (u s)) p)).re = 0 := by
        rw [← Complex.re_sum, ← mul_sum, canc, mul_zero, Complex.zero_re]
      rw [← mul_sum, sum_congr rfl fun p _ => e p, sum_sub_distrib, z, sub_zero, sum_neg_distrib]
      have : 0 ≤ ∑ p : S, ν * klen p ^ 2 * θ (u s) * ‖u s p‖ ^ 2 := sum_nonneg fun p _ =>
        mul_nonneg (mul_nonneg (mul_nonneg hν (sq_nonneg _)) (θ0 _)) (sq_nonneg _)
      linarith
    have := image_le_of_deriv_right_le_deriv_boundary (a := 0) (b := t)
      (B := fun _ => energy S x0) (B' := fun _ => 0)
      (f := fun s => energy S (u s))
      (continuousOn_finsetSum _ fun p _ =>
        (((continuous_apply p).comp_continuousOn (cont t)).norm).pow 2)
      (fun s hs => hder s hs.1) (by rw [u0]) continuousOn_const
      (fun _ _ => hasDerivWithinAt_const _ _ _) (fun s hs => neg s hs.1)
    exact this ⟨ht, le_rfl⟩
  refine ⟨u, fun p hp => ?_, fun t ht => ?_, field, ucont⟩
  · rw [u0, ext_mem S _ hp]
  have hn : ‖u t‖ ≤ R := by
    have h0 : 0 ≤ energy S x0 := sum_nonneg fun _ _ => sq_nonneg _
    have := norm_le_of_energy S (u t) (Real.sqrt (energy S x0)) (Real.sqrt_nonneg _)
      (by rw [Real.sq_sqrt h0]; exact en t ht)
    exact this.trans (by rw [hRdef]; linarith)
  have := hu t ht
  simp only [hG, rad_eq hR hn] at this
  exact this

end NS

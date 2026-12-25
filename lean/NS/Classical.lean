import NS.Regularity

/-!
# From Fourier modes to a classical solution

The solution of `global_solution` for rapidly decaying data is assembled into functions on
`[0,∞) × ℝ³` which are jointly `C^∞` up to `t = 0` and satisfy Navier–Stokes pointwise.
-/

namespace NS

open Complex Finset Set Filter MeasureTheory
open scoped Topology ContDiff

/-- the weight `1 + |p|` -/
noncomputable def W (p : K) : ℝ := 1 + klen p

lemma W_one (p : K) : 1 ≤ W p := le_add_of_nonneg_right (klen_nonneg _)
lemma W_pos (p : K) : 0 < W p := one_pos.trans_le (W_one p)

lemma abs_le_klen (p : K) (i : Fin 3) : |(p i : ℝ)| ≤ klen p := by
  refine Real.le_sqrt_of_sq_le ?_
  rw [sq_abs]
  unfold rdot wv
  fin_cases i <;> simp <;>
    nlinarith [mul_self_nonneg (p 0 : ℝ), mul_self_nonneg (p 1 : ℝ), mul_self_nonneg (p 2 : ℝ)]

lemma summable_int_sq : Summable fun n : ℤ => ((1 + |(n:ℝ)|) ^ 2)⁻¹ := by
  have h1 : Summable fun n : ℤ => 1 / (n:ℝ) ^ 2 := Real.summable_one_div_int_pow.2 one_lt_two
  have h2 : Summable fun n : ℤ => if n = 0 then (1:ℝ) else 0 :=
    summable_of_ne_finset_zero (s := {0}) fun n hn => by simp at hn; simp [hn]
  refine Summable.of_nonneg_of_le (fun n => by positivity) (fun n => ?_) (h2.add h1)
  by_cases hn : n = 0
  · simp [hn]
  have : (0:ℝ) < |(n:ℝ)| := abs_pos.2 (Int.cast_ne_zero.2 hn)
  rw [ite_eq_right hn, zero_add, one_div, ← sq_abs (n:ℝ)]
  exact inv_anti₀ (by positivity) (pow_le_pow_left₀ this.le (by linarith) 2)

/-- `∑_{p ∈ ℤ³} (1+|p|)^{-6}` converges -/
lemma summW : Summable fun p : K => (W p ^ 6)⁻¹ := by
  set f : ℤ → ℝ := fun n => ((1 + |(n:ℝ)|) ^ 2)⁻¹ with hf
  have f0 : ∀ n, 0 ≤ f n := fun n => by positivity
  have P : Summable fun p : K => ∏ i, f (p i) := by
    refine summable_of_sum_le (c := (∑' n, f n) ^ 3) (fun p => prod_nonneg fun i _ => f0 _)
      fun Q => ?_
    set R : Finset ℤ := Q.biUnion fun p => Finset.univ.image p with hR
    have sub : Q ⊆ Fintype.piFinset fun _ : Fin 3 => R := fun p hp =>
      Fintype.mem_piFinset.2 fun i => mem_biUnion.2 ⟨p, hp, mem_image_of_mem _ (mem_univ _)⟩
    refine (sum_le_sum_of_subset_of_nonneg sub fun p _ _ =>
      prod_nonneg fun i _ => f0 _).trans ?_
    rw [← Finset.prod_univ_sum (fun _ : Fin 3 => R) (fun _ n => f n), prod_const, card_univ,
      Fintype.card_fin]
    exact pow_le_pow_left₀ (sum_nonneg fun n _ => f0 n)
      (summable_int_sq.sum_le_tsum _ fun n _ => f0 n) 3
  refine Summable.of_nonneg_of_le (fun p => inv_nonneg.2 (pow_nonneg (W_pos p).le _))
    (fun p => ?_) P
  have e : (W p ^ 6)⁻¹ = ∏ _i : Fin 3, (W p ^ 2)⁻¹ := by
    rw [prod_const, card_univ, Fintype.card_fin, inv_pow, ← pow_mul]
  rw [e]
  have h : ∀ i, (W p ^ 2)⁻¹ ≤ f (p i) := fun i =>
    inv_anti₀ (by positivity) (pow_le_pow_left₀ (by positivity)
      (add_le_add_right (abs_le_klen p i) 1) 2)
  have w0 : 0 ≤ (W p ^ 2)⁻¹ := by positivity
  simp only [Fin.prod_univ_three]
  exact mul_le_mul (mul_le_mul (h 0) (h 1) w0 (f0 _)) (h 2) w0 (mul_nonneg (f0 _) (f0 _))

/-! ### families of Fourier coefficients -/

abbrev Fam := ℝ → K → ℂ

/-- rapid decay, uniformly in `t ≥ 0` -/
def Rap (c : Fam) : Prop := ∀ n : ℕ, ∃ C, 0 ≤ C ∧ ∀ t, 0 ≤ t → ∀ p, ‖c t p‖ * W p ^ n ≤ C
def Cont (c : Fam) : Prop := ∀ p, ContinuousOn (fun t => c t p) (Set.Ici 0)
def Der (c c' : Fam) : Prop :=
  ∀ p t, 0 ≤ t → HasDerivWithinAt (fun s => c s p) (c' t p) (Set.Ici 0) t

/-- `k` time derivatives, all rapidly decaying -/
def Sm : ℕ → Fam → Prop
  | 0, c => Rap c ∧ Cont c
  | k+1, c => Rap c ∧ ∃ c', Der c c' ∧ Sm k c'

lemma Sm.rap {k} {c : Fam} (h : Sm k c) : Rap c := by cases k <;> exact h.1

lemma Sm.cont {k} {c : Fam} (h : Sm k c) : Cont c := by
  cases k with
  | zero => exact h.2
  | succ k =>
    obtain ⟨_, c', d, _⟩ := h
    exact fun p t ht => (d p t ht).continuousWithinAt

lemma Sm.pred {k} : ∀ {c : Fam}, Sm (k+1) c → Sm k c := by
  induction k with
  | zero => exact fun h => ⟨h.rap, h.cont⟩
  | succ k ih =>
    rintro c ⟨r, c', d, s⟩
    exact ⟨r, c', d, ih s⟩

lemma Rap.bound6 {c : Fam} (h : Rap c) : ∃ C, 0 ≤ C ∧ ∀ t, 0 ≤ t → ∀ p, ‖c t p‖ ≤ C * (W p ^ 6)⁻¹ := by
  obtain ⟨C, C0, h⟩ := h 6
  refine ⟨C, C0, fun t ht p => ?_⟩
  rw [← div_eq_mul_inv, le_div_iff₀ (pow_pos (W_pos p) _)]
  exact h t ht p

lemma Rap.summable {c : Fam} (h : Rap c) {t : ℝ} (ht : 0 ≤ t) : Summable fun p => ‖c t p‖ := by
  obtain ⟨C, _, h⟩ := h.bound6
  exact Summable.of_nonneg_of_le (fun _ => norm_nonneg _) (h t ht) (summW.mul_left C)

lemma Rap.add {a b : Fam} (ha : Rap a) (hb : Rap b) : Rap fun t p => a t p + b t p := by
  intro n
  obtain ⟨A, A0, ha⟩ := ha n
  obtain ⟨B, B0, hb⟩ := hb n
  refine ⟨A + B, add_nonneg A0 B0, fun t ht p => ?_⟩
  refine (mul_le_mul_of_nonneg_right (norm_add_le _ _) (pow_nonneg (W_pos p).le _)).trans ?_
  rw [add_mul]
  exact add_le_add (ha t ht p) (hb t ht p)

lemma Rap.mul {c : Fam} (h : Rap c) (m : K → ℂ) (d : ℕ) (hm : ∀ p, ‖m p‖ ≤ W p ^ d) :
    Rap fun t p => m p * c t p := by
  intro n
  obtain ⟨C, C0, h⟩ := h (n + d)
  refine ⟨C, C0, fun t ht p => le_trans ?_ (h t ht p)⟩
  rw [norm_mul, pow_add]
  refine le_trans (mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_right (hm p)
    (norm_nonneg _)) (pow_nonneg (W_pos p).le _)) (le_of_eq (by ring))

lemma Sm.add {k} : ∀ {a b : Fam}, Sm k a → Sm k b → Sm k fun t p => a t p + b t p := by
  induction k with
  | zero =>
    exact fun ha hb => ⟨ha.rap.add hb.rap, fun p => (ha.cont p).add (hb.cont p)⟩
  | succ k ih =>
    rintro a b ⟨ra, a', da, sa⟩ ⟨rb, b', db, sb⟩
    exact ⟨ra.add rb, _, fun p t ht => (da p t ht).add (db p t ht), ih sa sb⟩

lemma Sm.mul {k} (m : K → ℂ) (d : ℕ) (hm : ∀ p, ‖m p‖ ≤ W p ^ d) :
    ∀ {c : Fam}, Sm k c → Sm k fun t p => m p * c t p := by
  induction k with
  | zero =>
    exact fun h => ⟨h.rap.mul m d hm, fun p => continuousOn_const.mul (h.cont p)⟩
  | succ k ih =>
    rintro c ⟨r, c', dc, s⟩
    exact ⟨r.mul m d hm, _, fun p t ht => (dc p t ht).const_mul (m p), ih s⟩

lemma Sm.smul {k} (a : ℂ) : ∀ {c : Fam}, Sm k c → Sm k fun t p => a * c t p := by
  have R : ∀ {c : Fam}, Rap c → Rap fun t p => a * c t p := by
    intro c h n
    obtain ⟨C, C0, h⟩ := h n
    refine ⟨‖a‖ * C, mul_nonneg (norm_nonneg _) C0, fun t ht p => ?_⟩
    rw [norm_mul, mul_assoc]
    exact mul_le_mul_of_nonneg_left (h t ht p) (norm_nonneg _)
  induction k with
  | zero => exact fun h => ⟨R h.rap, fun p => continuousOn_const.mul (h.cont p)⟩
  | succ k ih =>
    rintro c ⟨r, c', dc, s⟩
    exact ⟨R r, _, fun p t ht => (dc p t ht).const_mul a, ih s⟩

lemma Sm.zero (k) : Sm k fun _ _ => (0:ℂ) := by
  have r : Rap fun _ _ => (0:ℂ) := fun n => ⟨0, le_rfl, fun _ _ _ => by simp⟩
  induction k with
  | zero => exact ⟨r, fun _ => continuousOn_const⟩
  | succ k ih => exact ⟨r, _, fun p t _ => hasDerivWithinAt_const t (Set.Ici (0:ℝ)) (0:ℂ), ih⟩

lemma Sm.sum {k} {ι} (s : Finset ι) (f : ι → Fam) (h : ∀ j ∈ s, Sm k (f j)) :
    Sm k fun t p => ∑ j ∈ s, f j t p := by
  classical
  induction s using Finset.induction with
  | empty => simpa using Sm.zero k
  | insert a s ha ih =>
    simp only [sum_insert ha]
    exact (h a (mem_insert_self _ _)).add (ih fun j hj => h j (mem_insert_of_mem hj))

/-! ### convolution -/

noncomputable def conv (a b : Fam) : Fam := fun t p => ∑' q, a t q * b t (p - q)

lemma W_peetre (p q : K) : W p ≤ W q * W (p - q) := by
  have h := klen_add_le q (p - q)
  rw [add_sub_cancel] at h
  unfold W
  nlinarith [mul_nonneg (klen_nonneg q) (klen_nonneg (p - q))]

lemma conv_bound {a b : Fam} (ha : Rap a) (hb : Rap b) (n : ℕ) :
    ∃ C, 0 ≤ C ∧ ∀ t, 0 ≤ t → ∀ p q, ‖a t q * b t (p - q)‖ * W p ^ n ≤ C * (W q ^ 6)⁻¹ := by
  obtain ⟨A, A0, ha⟩ := ha (n + 6)
  obtain ⟨B, B0, hb⟩ := hb n
  refine ⟨A * B, mul_nonneg A0 B0, fun t ht p q => ?_⟩
  rw [← div_eq_mul_inv, le_div_iff₀ (pow_pos (W_pos q) _), norm_mul]
  have h1 : W p ^ n ≤ W q ^ n * W (p - q) ^ n := by
    rw [← mul_pow]; exact pow_le_pow_left₀ (W_pos p).le (W_peetre p q) n
  refine le_trans (mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left h1
    (mul_nonneg (norm_nonneg _) (norm_nonneg _))) (pow_nonneg (W_pos q).le _)) ?_
  refine le_trans (le_of_eq ?_) (mul_le_mul (ha t ht q) (hb t ht (p - q))
    (mul_nonneg (norm_nonneg _) (pow_nonneg (W_pos _).le _)) A0)
  rw [pow_add]; ring

lemma conv_bound0 {a b : Fam} (ha : Rap a) (hb : Rap b) :
    ∃ C, 0 ≤ C ∧ ∀ t, 0 ≤ t → ∀ p q, ‖a t q * b t (p - q)‖ ≤ C * (W q ^ 6)⁻¹ := by
  obtain ⟨C, C0, h⟩ := conv_bound ha hb 0
  exact ⟨C, C0, fun t ht p q => by simpa using h t ht p q⟩

lemma conv_summable {a b : Fam} (ha : Rap a) (hb : Rap b) {t : ℝ} (ht : 0 ≤ t) (p : K) :
    Summable fun q => a t q * b t (p - q) := by
  obtain ⟨C, _, h⟩ := conv_bound0 ha hb
  exact Summable.of_norm_bounded (summW.mul_left C) (h t ht p)

lemma Rap.conv {a b : Fam} (ha : Rap a) (hb : Rap b) : Rap (conv a b) := by
  intro n
  obtain ⟨C, C0, h⟩ := conv_bound ha hb n
  refine ⟨C * ∑' q, (W q ^ 6)⁻¹,
    mul_nonneg C0 (tsum_nonneg fun q => inv_nonneg.2 (pow_nonneg (W_pos q).le _)),
    fun t ht p => ?_⟩
  have wp := pow_pos (W_pos p) n
  rw [← le_div_iff₀ wp]
  refine (norm_tsum_le_tsum_norm (conv_summable ha hb ht p).norm).trans ?_
  rw [le_div_iff₀ wp, ← tsum_mul_right, ← tsum_mul_left]
  exact Summable.tsum_le_tsum (h t ht p) ((conv_summable ha hb ht p).norm.mul_right _)
    (summW.mul_left C)

lemma Cont.conv {a b : Fam} (ha : Rap a) (hb : Rap b) (ca : Cont a) (cb : Cont b) :
    Cont (conv a b) := by
  intro p
  obtain ⟨C, _, h⟩ := conv_bound0 ha hb
  exact continuousOn_tsum (fun q => (ca q).mul (cb (p - q))) (summW.mul_left C)
    fun q t ht => h t ht p q

lemma Der.conv {a a' b b' : Fam} (ra : Rap a) (ra' : Rap a') (rb : Rap b) (rb' : Rap b')
    (ca' : Cont a') (cb' : Cont b') (ca : Cont a) (cb : Cont b) (da : Der a a') (db : Der b b') :
    Der (conv a b) fun t p => NS.conv a' b t p + NS.conv a b' t p := by
  intro p
  obtain ⟨C1, _, h1⟩ := conv_bound0 ra' rb
  obtain ⟨C2, _, h2⟩ := conv_bound0 ra rb'
  set f : ℝ → ℂ := fun s => NS.conv a b s p with hf
  set f' : ℝ → ℂ := fun s => NS.conv a' b s p + NS.conv a b' s p with hf'
  have at_pos : ∀ t, 0 < t → HasDerivAt f (f' t) t := by
    intro t ht
    have dat : ∀ {c c' : Fam}, Der c c' → ∀ q s, 0 < s → HasDerivAt (fun r => c r q) (c' s q) s :=
      fun d q s hs => (d q s hs.le).hasDerivAt (Ici_mem_nhds hs)
    have h := hasDerivAt_tsum_of_isPreconnected
      (g := fun q s => a s q * b s (p - q))
      (g' := fun q s => a' s q * b s (p - q) + a s q * b' s (p - q))
      (u := fun q => C1 * (W q ^ 6)⁻¹ + C2 * (W q ^ 6)⁻¹) (t := Set.Ioi 0) (y₀ := t)
      ((summW.mul_left C1).add (summW.mul_left C2)) isOpen_Ioi (convex_Ioi 0).isPreconnected
      (fun q s hs => (dat da q s hs).mul (dat db (p - q) s hs))
      (fun q s hs => (norm_add_le _ _).trans
        (add_le_add (h1 s (le_of_lt hs) p q) (h2 s (le_of_lt hs) p q)))
      ht (conv_summable ra rb ht.le p) ht
    refine h.congr_deriv ?_
    exact Summable.tsum_add (conv_summable ra' rb ht.le p) (conv_summable ra rb' ht.le p)
  intro t ht
  rcases ht.lt_or_eq with h | h
  · exact (at_pos t h).hasDerivWithinAt
  subst h
  have fc : ContinuousOn f (Set.Ici 0) := Cont.conv ra rb ca cb p
  have f'c : ContinuousOn f' (Set.Ici 0) := (Cont.conv ra' rb ca' cb p).add (Cont.conv ra rb' ca cb' p)
  refine hasDerivWithinAt_Ici_of_tendsto_deriv (s := Set.Ioi 0)
    (fun s hs => (at_pos s hs).differentiableAt.differentiableWithinAt)
    ((fc 0 Set.self_mem_Ici).mono Ioi_subset_Ici_self) self_mem_nhdsWithin ?_
  have : Tendsto f' (𝓝[>] 0) (𝓝 (f' 0)) := (f'c 0 Set.self_mem_Ici).mono Ioi_subset_Ici_self
  refine this.congr' ?_
  filter_upwards [self_mem_nhdsWithin] with s hs
  exact (at_pos s hs).deriv.symm

lemma Sm.conv {k} : ∀ {a b : Fam}, Sm k a → Sm k b → Sm k (NS.conv a b) := by
  induction k with
  | zero =>
    exact fun ha hb => ⟨ha.rap.conv hb.rap, Cont.conv ha.rap hb.rap ha.cont hb.cont⟩
  | succ k ih =>
    intro a b ha hb
    have a0 := ha.pred
    have b0 := hb.pred
    obtain ⟨ra, a', da, sa⟩ := ha
    obtain ⟨rb, b', db, sb⟩ := hb
    exact ⟨ra.conv rb, _, Der.conv ra sa.rap rb sb.rap sa.cont sb.cont a0.cont b0.cont da db,
      (ih sa b0).add (ih a0 sb)⟩

/-! ### synthesis on `[0,∞) × ℝ³` -/

/-- the character `e^{ip·x}` -/
noncomputable def ec (p : K) (x : R3) : ℂ := Complex.exp (((∑ i, (p i : ℝ) * x i : ℝ) : ℂ) * I)

lemma norm_ec (p : K) (x : R3) : ‖ec p x‖ = 1 := Complex.norm_exp_ofReal_mul_I _

lemma ec_cont (p : K) : Continuous (ec p) := by unfold ec; fun_prop

attribute [local irreducible] ec klen

noncomputable def Φ (c : Fam) (z : ℝ × R3) : ℂ := ∑' p, c z.1 p * ec p z.2

def half : Set (ℝ × R3) := Set.Ici 0 ×ˢ Set.univ

lemma mem_half {z : ℝ × R3} : z ∈ half ↔ 0 ≤ z.1 := by simp [half]

lemma Φ_summable {c : Fam} (h : Rap c) {t : ℝ} (ht : 0 ≤ t) (x : R3) :
    Summable fun p => c t p * ec p x :=
  Summable.of_norm <| (h.summable ht).congr fun p => by rw [norm_mul, norm_ec, mul_one]

lemma Φ_cont {c : Fam} (h : Rap c) (hc : Cont c) : ContinuousOn (Φ c) half := by
  obtain ⟨C, _, hC⟩ := h.bound6
  refine continuousOn_tsum (fun p => ?_) (summW.mul_left C) fun p z hz => ?_
  · exact ((hc p).comp continuousOn_fst fun z hz => mem_half.1 hz).mul
      ((ec_cont p).comp continuous_snd).continuousOn
  · rw [norm_mul, norm_ec, mul_one]; exact hC _ (mem_half.1 hz) p

/-- coefficients of the `j`-th space derivative -/
def dx (j : Fin 3) (c : Fam) : Fam := fun t p => (I * (p j : ℂ)) * c t p

lemma norm_dx_symbol (j : Fin 3) (p : K) : ‖I * (p j : ℂ)‖ ≤ W p ^ 1 := by
  rw [norm_mul, Complex.norm_I, one_mul, Complex.norm_intCast, pow_one]
  exact (abs_le_klen p j).trans (le_add_of_nonneg_left zero_le_one)

lemma Sm.dx {k} {c : Fam} (h : Sm k c) (j : Fin 3) : Sm k (NS.dx j c) :=
  h.mul (fun p => I * (p j : ℂ)) 1 (norm_dx_symbol j)

noncomputable def πt : ℝ × R3 →L[ℝ] ℝ := ContinuousLinearMap.fst ℝ ℝ R3
noncomputable def πx (j : Fin 3) : ℝ × R3 →L[ℝ] ℝ :=
  (ContinuousLinearMap.proj j).comp (ContinuousLinearMap.snd ℝ ℝ R3)

/-- `z ↦ L(·) z` -/
noncomputable def sr (L : ℝ × R3 →L[ℝ] ℝ) : ℂ →L[ℝ] (ℝ × R3 →L[ℝ] ℂ) :=
  LinearMap.mkContinuous
    { toFun := fun z => L.smulRight z
      map_add' := fun a b => by
        refine ContinuousLinearMap.ext fun v => ?_
        simp [smul_add]
      map_smul' := fun r a => by
        refine ContinuousLinearMap.ext fun v => ?_
        simp [mul_left_comm] }
    ‖L‖ fun z => le_of_eq (ContinuousLinearMap.norm_smulRight_apply L z)

lemma sr_apply (L : ℝ × R3 →L[ℝ] ℝ) (z : ℂ) : sr L z = L.smulRight z := rfl

noncomputable def DΦ (c c' : Fam) (z : ℝ × R3) : ℝ × R3 →L[ℝ] ℂ :=
  πt.smulRight (Φ c' z) + ∑ j, (πx j).smulRight (Φ (dx j c) z)

lemma norm_πt : ‖πt‖ ≤ 1 := ContinuousLinearMap.norm_fst_le ℝ ℝ R3

lemma norm_πx (j : Fin 3) : ‖πx j‖ ≤ 1 := by
  refine ContinuousLinearMap.opNorm_le_bound _ zero_le_one fun v => ?_
  rw [one_mul]
  exact (norm_le_pi_norm v.2 j).trans (norm_snd_le v)

set_option maxHeartbeats 1000000 in
lemma Φ_hasFDerivAt {c c' : Fam} (rc : Rap c) (rc' : Rap c') (d : Der c c') {z : ℝ × R3}
    (hz : 0 < z.1) : HasFDerivAt (Φ c) (DΦ c c' z) z := by
  set g' : K → ℝ × R3 → (ℝ × R3 →L[ℝ] ℂ) := fun p y =>
    πt.smulRight (c' y.1 p * ec p y.2) + ∑ j, (πx j).smulRight (dx j c y.1 p * ec p y.2) with hg'
  have rd : ∀ j, Rap (dx j c) := fun j => rc.mul _ 1 (norm_dx_symbol j)
  obtain ⟨C, _, hC⟩ := rc'.bound6
  choose D _ hD using fun j => (rd j).bound6
  set s : Set (ℝ × R3) := Set.Ioi 0 ×ˢ Set.univ with hs
  have so : IsOpen s := isOpen_Ioi.prod isOpen_univ
  have sc : IsPreconnected s := ((convex_Ioi (0:ℝ)).prod convex_univ).isPreconnected
  have mem : ∀ {y : ℝ × R3}, y ∈ s → 0 < y.1 := fun h => h.1
  have zs : z ∈ s := ⟨hz, Set.mem_univ _⟩
  have der : ∀ p y, y ∈ s → HasFDerivAt (fun y : ℝ × R3 => c y.1 p * ec p y.2) (g' p y) y := by
    intro p y hy
    have h1 : HasDerivAt (fun r => c r p) (c' y.1 p) y.1 :=
      (d p y.1 (mem hy).le).hasDerivAt (Ici_mem_nhds (mem hy))
    have h2 := h1.hasFDerivAt.comp y (πt.hasFDerivAt (x := y))
    set L : ℝ × R3 →L[ℝ] ℝ := ∑ j, (p j : ℝ) • πx j with hL
    have h3 := ((Complex.ofRealCLM.comp L).hasFDerivAt (x := y)).mul_const I
    have e : (fun y : ℝ × R3 => ec p y.2) = fun y => Complex.exp ((Complex.ofRealCLM.comp L) y * I) := by
      funext y
      simp [ec, hL, πx]
    have h4 := h3.cexp
    rw [← e] at h4
    have h5 := h2.mul h4
    refine h5.congr_fderiv ?_
    have ey : Complex.exp ((Complex.ofRealCLM.comp L) y * I) = ec p y.2 := (congrFun e y).symm
    refine ContinuousLinearMap.ext fun v => ?_
    rw [ey]
    simp [hg', πt, πx, hL, dx, Fin.sum_univ_three]
    ring
  have bd : ∀ p y, y ∈ s → ‖g' p y‖ ≤ C * (W p ^ 6)⁻¹ + ∑ j, D j * (W p ^ 6)⁻¹ := by
    intro p y hy
    have key : ∀ (L : ℝ × R3 →L[ℝ] ℝ), ‖L‖ ≤ 1 → ∀ (a : ℂ) (B : ℝ), ‖a‖ ≤ B →
        ‖L.smulRight (a * ec p y.2)‖ ≤ B := by
      intro L hL a B ha
      rw [ContinuousLinearMap.norm_smulRight_apply, norm_mul, norm_ec, mul_one]
      exact (mul_le_of_le_one_left (norm_nonneg _) hL).trans ha
    refine (norm_add_le _ _).trans (add_le_add (key _ norm_πt _ _ (hC _ (mem hy).le p)) ?_)
    exact (norm_sum_le _ _).trans (sum_le_sum fun j _ => key _ (norm_πx j) _ _ (hD j _ (mem hy).le p))
  have su : Summable fun p => C * (W p ^ 6)⁻¹ + ∑ j, D j * (W p ^ 6)⁻¹ :=
    (summW.mul_left C).add (summable_sum fun j _ => summW.mul_left (D j))
  set f : K → ℝ × R3 → ℂ := fun p y => c y.1 p * ec p y.2 with hf
  have f0 : Summable fun p => f p z := Φ_summable rc hz.le z.2
  have dr : ∀ p y, y ∈ s → HasFDerivAt (f p) (g' p y) y := der
  clear_value f g'
  have h : HasFDerivAt (fun y => ∑' p, f p y) (∑' p, g' p z) z :=
    hasFDerivAt_tsum_of_isPreconnected (𝕜 := ℝ) (α := K) (E := ℝ × R3) (F := ℂ)
      (u := fun p => C * (W p ^ 6)⁻¹ + ∑ j, D j * (W p ^ 6)⁻¹) (f := f) (f' := g') (s := s)
      (x₀ := z) (x := z) su so sc dr bd zs f0 zs
  subst hf hg'
  refine h.congr_fderiv ?_
  have hs1 : HasSum (fun p => πt.smulRight (c' z.1 p * ec p z.2)) (πt.smulRight (Φ c' z)) :=
    (Φ_summable rc' hz.le z.2).hasSum.mapL (sr πt)
  have hs2 : ∀ j, HasSum (fun p => (πx j).smulRight (dx j c z.1 p * ec p z.2))
      ((πx j).smulRight (Φ (dx j c) z)) := fun j =>
    (Φ_summable (rd j) hz.le z.2).hasSum.mapL (sr (πx j))
  exact (hs1.add (hasSum_sum (s := Finset.univ) fun j _ => hs2 j)).tsum_eq

lemma DΦ_cont {c c' : Fam} (rc : Rap c) (cc : Cont c) (rc' : Rap c') (cc' : Cont c') :
    ContinuousOn (DΦ c c') half := by
  refine ContinuousOn.add ?_ (continuousOn_finsetSum _ fun j _ => ?_)
  · exact (sr πt).continuous.comp_continuousOn
      (Φ_cont rc' cc')
  · exact (sr (πx j)).continuous.comp_continuousOn
      (Φ_cont (rc.mul _ 1 (norm_dx_symbol j)) fun p => continuousOn_const.mul (cc p))

/-- the derivative formula holds up to the boundary `t = 0` -/
lemma Φ_hasFDerivWithinAt {c c' : Fam} (rc : Rap c) (cc : Cont c) (rc' : Rap c') (cc' : Cont c')
    (d : Der c c') {z : ℝ × R3} (hz : z ∈ half) :
    HasFDerivWithinAt (Φ c) (DΦ c c' z) half z := by
  set s : Set (ℝ × R3) := Set.Ioi 0 ×ˢ Set.univ with hs
  have cl : closure s = half := by
    rw [hs, closure_prod_eq, closure_Ioi, closure_univ]; rfl
  have sub : s ⊆ half := prod_mono Ioi_subset_Ici_self Subset.rfl
  have so : IsOpen s := isOpen_Ioi.prod isOpen_univ
  rw [← cl]
  refine hasFDerivWithinAt_closure_of_tendsto_fderiv
    (fun y hy => (Φ_hasFDerivAt rc rc' d hy.1).differentiableAt.differentiableWithinAt)
    ((convex_Ioi (0:ℝ)).prod convex_univ) so
    (fun y hy => ((Φ_cont rc cc) y (cl ▸ hy)).mono sub) ?_
  have : Tendsto (DΦ c c') (𝓝[s] z) (𝓝 (DΦ c c' z)) := ((DΦ_cont rc cc rc' cc') z hz).mono sub
  refine this.congr' ?_
  filter_upwards [self_mem_nhdsWithin] with y hy
  exact (Φ_hasFDerivAt rc rc' d hy.1).fderiv.symm

lemma uniq_half : UniqueDiffOn ℝ half := (uniqueDiffOn_Ici 0).prod uniqueDiffOn_univ

lemma Φ_contDiffOn (k : ℕ) : ∀ c : Fam, Sm k c → ContDiffOn ℝ k (Φ c) half := by
  induction k with
  | zero => exact fun c h => contDiffOn_zero.2 (Φ_cont h.rap h.cont)
  | succ k ih =>
    intro c h
    have h0 := h.pred
    obtain ⟨rc, c', d, s⟩ := h
    have F : ∀ z ∈ half, HasFDerivWithinAt (Φ c) (DΦ c c' z) half z := fun z hz =>
      Φ_hasFDerivWithinAt rc h0.cont s.rap s.cont d hz
    rw [Nat.cast_add_one, contDiffOn_succ_iff_fderivWithin uniq_half]
    refine ⟨fun z hz => (F z hz).differentiableWithinAt, fun hk => by simp at hk, ?_⟩
    have D : ContDiffOn ℝ k (DΦ c c') half := by
      refine ContDiffOn.add ?_ (ContDiffOn.sum fun j _ => ?_)
      · exact (sr πt).contDiff.comp_contDiffOn (ih c' s)
      · exact (sr (πx j)).contDiff.comp_contDiffOn
          (ih _ (h0.dx j))
    exact D.congr fun z hz => (F z hz).fderivWithin (uniq_half z hz)

lemma Φ_smooth {c : Fam} (h : ∀ k, Sm k c) : ContDiffOn ℝ ∞ (Φ c) half :=
  contDiffOn_infty.2 fun k => Φ_contDiffOn k c (h k)

/-! ### pointwise calculus -/

lemma Φ_dt {c c' : Fam} (rc : Rap c) (rc' : Rap c') (cc' : Cont c') (d : Der c c')
    {t : ℝ} (ht : 0 ≤ t) (x : R3) :
    HasDerivWithinAt (fun s => Φ c (s, x)) (Φ c' (t, x)) (Set.Ici 0) t := by
  have cc : Cont c := fun p s hs => (d p s hs).continuousWithinAt
  have h := Φ_hasFDerivWithinAt rc cc rc' cc' d (z := (t, x)) (mem_half.2 ht)
  have g : HasDerivWithinAt (fun s : ℝ => (s, x)) ((1:ℝ), (0:R3)) (Set.Ici 0) t :=
    (hasDerivWithinAt_id t _).prodMk (hasDerivWithinAt_const t _ x)
  refine (h.comp_hasDerivWithinAt t g fun s hs => mem_half.2 hs).congr_deriv ?_
  simp [DΦ, πt, πx]

/-- `j`-th partial derivative on `ℝ³` -/
noncomputable def pd {F : Type*} [NormedAddCommGroup F] [NormedSpace ℝ F] (j : Fin 3)
    (f : R3 → F) (x : R3) : F := fderiv ℝ f x (Pi.single j 1)

lemma Φ_dx_hasFDerivAt {c : Fam} (h : Sm 1 c) {t : ℝ} (ht : 0 ≤ t) (x : R3) :
    ∃ L : R3 →L[ℝ] ℂ, HasFDerivAt (fun y => Φ c (t, y)) L x ∧
      ∀ j, L (Pi.single j 1) = Φ (dx j c) (t, x) := by
  have h0 := h.pred
  obtain ⟨rc, c', d, s⟩ := h
  have F := Φ_hasFDerivWithinAt rc h0.cont s.rap s.cont d (z := (t, x)) (mem_half.2 ht)
  have g : HasFDerivWithinAt (fun y : R3 => (t, y)) (ContinuousLinearMap.inr ℝ ℝ R3) univ x :=
    ((hasFDerivAt_const t x).prodMk (hasFDerivAt_id x)).hasFDerivWithinAt
  have := F.comp x g fun y _ => mem_half.2 ht
  rw [hasFDerivWithinAt_univ] at this
  refine ⟨_, this, fun j => ?_⟩
  simp [DΦ, πt, πx, Pi.single_apply]

lemma pd_Φ {c : Fam} (h : Sm 1 c) {t : ℝ} (ht : 0 ≤ t) (j : Fin 3) :
    pd j (fun y => Φ c (t, y)) = fun y => Φ (dx j c) (t, y) := by
  funext x
  obtain ⟨L, hL, e⟩ := Φ_dx_hasFDerivAt h ht x
  rw [pd, hL.fderiv, e]

lemma pd_re {f : R3 → ℂ} {x : R3} (h : DifferentiableAt ℝ f x) (j : Fin 3) :
    pd j (fun y => (f y).re) x = (pd j f x).re := by
  have := Complex.reCLM.hasFDerivAt.comp x h.hasFDerivAt
  unfold pd
  rw [show (fun y => (f y).re) = Complex.reCLM ∘ f from rfl, this.fderiv]
  rfl

lemma pd_re_Φ {c : Fam} (h : Sm 1 c) {t : ℝ} (ht : 0 ≤ t) (j : Fin 3) :
    pd j (fun y => (Φ c (t, y)).re) = fun y => (Φ (dx j c) (t, y)).re := by
  funext x
  obtain ⟨L, hL, _⟩ := Φ_dx_hasFDerivAt h ht x
  rw [pd_re hL.differentiableAt, pd_Φ h ht]

/-! ### algebra of `Φ` -/

lemma tsum_char_mul (f g e : K → ℂ) (he : ∀ q r, e q * e r = e (q + r))
    (na : Summable fun p => ‖f p * e p‖) (nb : Summable fun p => ‖g p * e p‖) :
    (∑' p, f p * e p) * (∑' p, g p * e p) = ∑' p, (∑' q, f q * g (p - q)) * e p := by
  rw [tsum_mul_tsum_of_summable_norm (f := fun p => f p * e p) (g := fun p => g p * e p) na nb]
  have S : Summable fun z : K × K => (f z.1 * e z.1) * (g z.2 * e z.2) :=
    summable_mul_of_summable_norm (f := fun p => f p * e p) (g := fun p => g p * e p) na nb
  let σ : K × K ≃ K × K :=
    { toFun := fun z => (z.2, z.1 - z.2)
      invFun := fun z => (z.1 + z.2, z.1)
      left_inv := fun z => by simp
      right_inv := fun z => by simp }
  have Se : Summable fun z : K × K => (f z.2 * e z.2) * (g (z.1 - z.2) * e (z.1 - z.2)) :=
    σ.summable_iff.2 S
  have h1 : ∑' z : K × K, (f z.2 * e z.2) * (g (z.1 - z.2) * e (z.1 - z.2))
      = ∑' z : K × K, (f z.1 * e z.1) * (g z.2 * e z.2) :=
    σ.tsum_eq fun z : K × K => (f z.1 * e z.1) * (g z.2 * e z.2)
  rw [← h1, Se.tsum_prod]
  refine tsum_congr fun p => ?_
  rw [← tsum_mul_right]
  refine tsum_congr fun q => ?_
  have ee : e q * e (p - q) = e p := by rw [he, add_sub_cancel]
  change (f q * e q) * (g (p - q) * e (p - q)) = _
  rw [← ee]; ring

lemma ec_mul (q r : K) (x : R3) : ec q x * ec r x = ec (q + r) x := by
  unfold ec
  rw [← Complex.exp_add, ← add_mul, ← Complex.ofReal_add, ← sum_add_distrib]
  congr 3
  refine sum_congr rfl fun i _ => ?_
  simp only [Pi.add_apply, Int.cast_add]; ring

lemma Φ_mul {a b : Fam} (ha : Rap a) (hb : Rap b) {t : ℝ} (ht : 0 ≤ t) (x : R3) :
    Φ a (t, x) * Φ b (t, x) = Φ (conv a b) (t, x) := by
  have na : Summable fun p => ‖a t p * ec p x‖ :=
    (ha.summable ht).congr fun p => by rw [norm_mul, norm_ec, mul_one]
  have nb : Summable fun p => ‖b t p * ec p x‖ :=
    (hb.summable ht).congr fun p => by rw [norm_mul, norm_ec, mul_one]
  have h := tsum_char_mul (a t) (b t) (fun p => ec p x) (fun q r => ec_mul q r x) na nb
  unfold Φ conv
  exact h

lemma Φ_add {a b : Fam} (ha : Rap a) (hb : Rap b) {t : ℝ} (ht : 0 ≤ t) (x : R3) :
    Φ (fun s p => a s p + b s p) (t, x) = Φ a (t, x) + Φ b (t, x) := by
  unfold Φ
  rw [← Summable.tsum_add (Φ_summable ha ht x) (Φ_summable hb ht x)]
  exact tsum_congr fun p => add_mul _ _ _

lemma Φ_sum {ι} (s : Finset ι) (f : ι → Fam) (h : ∀ j ∈ s, Rap (f j)) {t : ℝ} (ht : 0 ≤ t)
    (x : R3) : Φ (fun r p => ∑ j ∈ s, f j r p) (t, x) = ∑ j ∈ s, Φ (f j) (t, x) := by
  unfold Φ
  rw [← Summable.tsum_finsetSum fun j hj => Φ_summable (h j hj) ht x]
  exact tsum_congr fun p => sum_mul _ _ _

/-! ### the Navier–Stokes coefficients -/

lemma rdot_wv (p : K) : rdot (wv p) (wv p) = klen p ^ 2 := by
  unfold klen; rw [len_sq]

lemma klen_sq3 (p : K) : klen p ^ 2 = (p 0 : ℝ) ^ 2 + (p 1 : ℝ) ^ 2 + (p 2 : ℝ) ^ 2 := by
  rw [← rdot_wv]; unfold rdot wv; ring

/-- symbol `p_j p_l / |p|²` -/
noncomputable def mq (j l : Fin 3) (p : K) : ℂ := (p j : ℂ) * (p l : ℂ) / ((klen p ^ 2 : ℝ) : ℂ)

lemma norm_mq (j l : Fin 3) (p : K) : ‖mq j l p‖ ≤ 1 := by
  unfold mq
  rw [norm_div, norm_mul, Complex.norm_intCast, Complex.norm_intCast, Complex.norm_real,
    Real.norm_of_nonneg (sq_nonneg _)]
  refine div_le_one_of_le₀ ?_ (sq_nonneg _)
  rw [sq]
  exact mul_le_mul (abs_le_klen p j) (abs_le_klen p l) (abs_nonneg _) (klen_nonneg _)

/-- pressure coefficients -/
noncomputable def Pc (c : Fin 3 → Fam) : Fam := fun t p =>
  ∑ j, ∑ l, (-mq j l p) * conv (c j) (c l) t p

/-- coefficients of `(u·∇)u + ∇P` -/
noncomputable def Nc (c : Fin 3 → Fam) (i : Fin 3) : Fam := fun t p =>
  (∑ j, (p j : ℂ) * conv (c j) (c i) t p)
    + ∑ j, ∑ l, (-((p i : ℂ) * mq j l p)) * conv (c j) (c l) t p

/-- right hand side of the equation for mode `p`, component `i` -/
noncomputable def Fc (ν : ℝ) (c : Fin 3 → Fam) (i : Fin 3) : Fam := fun t p =>
  (-((ν * klen p ^ 2 : ℝ) : ℂ)) * c i t p + (-I) * Nc c i t p

lemma norm_int_le (p : K) (j : Fin 3) : ‖(p j : ℂ)‖ ≤ W p ^ 1 := by
  rw [Complex.norm_intCast, pow_one]
  exact (abs_le_klen p j).trans (le_add_of_nonneg_left zero_le_one)

lemma Sm_Pc {k} {c : Fin 3 → Fam} (h : ∀ j, Sm k (c j)) : Sm k (Pc c) := by
  refine Sm.sum _ _ fun j _ => Sm.sum _ _ fun l _ => ?_
  exact ((h j).conv (h l)).mul (fun p => -mq j l p) 0 fun p => by
    rw [norm_neg, pow_zero]; exact norm_mq _ _ _

lemma Sm_Fc {k} (ν : ℝ) {c : Fin 3 → Fam} (h : ∀ j, Sm k (c j)) (i : Fin 3) :
    Sm k (Fc ν c i) := by
  have N : Sm k (Nc c i) := by
    refine Sm.add (Sm.sum _ _ fun j _ => ?_) (Sm.sum _ _ fun j _ => Sm.sum _ _ fun l _ => ?_)
    · exact ((h j).conv (h i)).mul (fun p => (p j : ℂ)) 1 fun p => norm_int_le p j
    · refine ((h j).conv (h l)).mul (fun p => -((p i : ℂ) * mq j l p)) 1 fun p => ?_
      rw [norm_neg, norm_mul]
      exact (mul_le_of_le_one_right (norm_nonneg _) (norm_mq _ _ _)).trans (norm_int_le p i)
  -- the viscous multiplier grows like `|p|²`
  have L : Sm k fun t p => (-((klen p ^ 2 : ℝ) : ℂ)) * c i t p := by
    refine (h i).mul _ 2 fun p => ?_
    rw [norm_neg, Complex.norm_real, Real.norm_of_nonneg (sq_nonneg _)]
    exact pow_le_pow_left₀ (klen_nonneg _) (le_add_of_nonneg_left zero_le_one) 2
  have e : (fun t p => (ν:ℂ) * ((-((klen p ^ 2 : ℝ) : ℂ)) * c i t p))
      = fun t p => (-((ν * klen p ^ 2 : ℝ) : ℂ)) * c i t p := by
    funext t p; push_cast; ring
  have L' := L.smul (ν:ℂ)
  rw [e] at L'
  refine Sm.add L' (N.mul (fun _ => -I) 0 fun p => by simp)

end NS

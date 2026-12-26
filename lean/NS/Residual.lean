import NS.Stab

/-!
# A posteriori `L²` error bound

`v` is any smooth periodic divergence-free field with a pressure `Q` (an approximate solution, e.g.
a numerical one); `Res` is its Navier–Stokes residual.  Every classical solution `u` stays within an
explicit distance of `v`.  This assumes `u` exists; it is **not** an existence theorem.
-/

namespace NS.Phys

open Set MeasureTheory
open scoped ContDiff

/-- residual `∂ₜv + (v·∇)v − νΔv + ∇Q` -/
noncomputable def Res (B : Fin 3 → PS → ℝ) (Q : PS → ℝ) (ν : ℝ) (i : Fin 3) : PS → ℝ := fun p =>
  Dt (B i) p + (B 0 p * Ds 0 (B i) p + B 1 p * Ds 1 (B i) p + B 2 p * Ds 2 (B i) p)
    - ν * (Ds 0 (Ds 0 (B i)) p + Ds 1 (Ds 1 (B i)) p + Ds 2 (Ds 2 (B i)) p) + Ds i Q p

lemma sq3_nonneg (w : Fin 3 → PS → ℝ) (p : PS) : 0 ≤ sq3 w p := by
  unfold sq3
  nlinarith [mul_self_nonneg (w 0 p), mul_self_nonneg (w 1 p), mul_self_nonneg (w 2 p)]

lemma continuousOn_res {B : Fin 3 → PS → ℝ} {Q : PS → ℝ} (hB : ∀ i, ContDiffOn ℝ 3 (B i) S3)
    (hQ : ContDiffOn ℝ 3 Q S3) (ν : ℝ) : ContinuousOn (sq3 (Res B Q ν)) S3 := by
  have c0 : ∀ i, ContinuousOn (B i) S3 := fun i => (hB i).continuousOn
  have c1 : ∀ i k, ContinuousOn (D k (B i)) S3 := fun i k =>
    (smD (m := 0) (hB i) (by norm_num) k).continuousOn
  have c2 : ∀ i k m, ContinuousOn (D m (D k (B i))) S3 := fun i k m =>
    (smD (m := 0) (smD (m := 1) (hB i) (by norm_num) k) (by norm_num) m).continuousOn
  have cQ : ∀ k, ContinuousOn (D k Q) S3 := fun k =>
    (smD (m := 0) hQ (by norm_num) k).continuousOn
  have c : ∀ i, ContinuousOn (Res B Q ν i) S3 := fun i =>
    (((c1 i 0).add ((((c0 0).mul (c1 i _)).add ((c0 1).mul (c1 i _))).add
      ((c0 2).mul (c1 i _)))).sub
      (continuousOn_const.mul (((c2 i _ _).add (c2 i _ _)).add (c2 i _ _)))).add (cQ _)
  exact (((c 0).mul (c 0)).add ((c 1).mul (c 1))).add ((c 2).mul (c 2))

/-- smooth periodic divergence-free field with pressure: no equation is assumed -/
structure Approx1 (v : ℝ → (Fin 3 → ℝ) → (Fin 3 → ℝ)) (Q : ℝ → (Fin 3 → ℝ) → ℝ) : Prop where
  smooth_u : ContDiffOn ℝ ∞ (fun z : ℝ × (Fin 3 → ℝ) => v z.1 z.2) (Set.Ici 0 ×ˢ Set.univ)
  smooth_P : ContDiffOn ℝ ∞ (fun z : ℝ × (Fin 3 → ℝ) => Q z.1 z.2) (Set.Ici 0 ×ˢ Set.univ)
  periodic_u : ∀ t, 0 ≤ t → ∀ x (j : Fin 3), v t (x + Pi.single j 1) = v t x
  periodic_P : ∀ t, 0 ≤ t → ∀ x (j : Fin 3), Q t (x + Pi.single j 1) = Q t x
  divfree : ∀ t, 0 ≤ t → ∀ x, ∑ i, pdd i (fun y => v t y i) x = 0

section
variable {ν : ℝ} {u : ℝ → (Fin 3 → ℝ) → (Fin 3 → ℝ)} {P : ℝ → (Fin 3 → ℝ) → ℝ}
lemma Approx1.cdA (h : Approx1 u P) (i : Fin 3) : ContDiffOn ℝ 3 (Ac u i) S3 :=
  (contDiffOn_pi.1 h.smooth_u i).of_le three_le_inf
end

section
variable {ν : ℝ} {u : ℝ → (Fin 3 → ℝ) → (Fin 3 → ℝ)} {P : ℝ → (Fin 3 → ℝ) → ℝ}
lemma Approx1.cdP (h : Approx1 u P) : ContDiffOn ℝ 3 (Pc P) S3 :=
  h.smooth_P.of_le three_le_inf
end

section
variable {ν : ℝ} {u : ℝ → (Fin 3 → ℝ) → (Fin 3 → ℝ)} {P : ℝ → (Fin 3 → ℝ) → ℝ}
lemma Approx1.perA (h : Approx1 u P) (i : Fin 3) : Per (Ac u i) := by
  intro p hp m
  have := h.periodic_u p.1 (mem_S3.1 hp) p.2 m
  simp [Ac, tr, this]
end

section
variable {ν : ℝ} {u : ℝ → (Fin 3 → ℝ) → (Fin 3 → ℝ)} {P : ℝ → (Fin 3 → ℝ) → ℝ}
lemma Approx1.perP (h : Approx1 u P) : Per (Pc P) := by
  intro p hp m
  have := h.periodic_P p.1 (mem_S3.1 hp) p.2 m
  simp [Pc, tr, this]
end

section
variable {ν : ℝ} {u : ℝ → (Fin 3 → ℝ) → (Fin 3 → ℝ)} {P : ℝ → (Fin 3 → ℝ) → ℝ}
lemma Approx1.div (h : Approx1 u P) {p : PS} (hp : p ∈ S3) :
    Ds 0 (Ac u 0) p + Ds 1 (Ac u 1) p + Ds 2 (Ac u 2) p = 0 := by
  obtain ⟨t, x⟩ := p
  have ht : 0 ≤ t := mem_S3.1 hp
  have := h.divfree t ht x
  simp only [Fin.sum_univ_three] at this
  have e : ∀ i : Fin 3, pdd i (fun y => u t y i) x = Ds i (Ac u i) (t, x) := fun i =>
    pd_D ht (dwa (h.cdA i) (by norm_num) hp) i
  rw [e, e, e] at this
  exact this
end

section Point
variable (A B : Fin 3 → PS → ℝ) (Pp Q : PS → ℝ) (ν K : ℝ) {p : PS}

theorem div_le_res (hp : p ∈ S3) (hν : 0 ≤ ν)
    (hA : ∀ i, ContDiffOn ℝ 3 (A i) S3) (hB : ∀ i, ContDiffOn ℝ 3 (B i) S3)
    (hP : ContDiffOn ℝ 3 Pp S3) (hQ : ContDiffOn ℝ 3 Q S3)
    (dA : Ds 0 (A 0) p + Ds 1 (A 1) p + Ds 2 (A 2) p = 0)
    (dB : Ds 0 (B 0) p + Ds 1 (B 1) p + Ds 2 (B 2) p = 0)
    (mA : ∀ i, Dt (A i) p + (A 0 p * Ds 0 (A i) p + A 1 p * Ds 1 (A i) p + A 2 p * Ds 2 (A i) p)
      = ν * (Ds 0 (Ds 0 (A i)) p + Ds 1 (Ds 1 (A i)) p + Ds 2 (Ds 2 (A i)) p) - Ds i Pp p)
    (hM : ∀ i j, |Ds j (B i) p| ≤ K / 3) :
    ∑ k : Fin 4, D k (Fld A B Pp Q ν (K + 1/2) k) p
      ≤ Ee (K + 1/2) p * sq3 (Res B Q ν) p := by
  have mB : ∀ i, Dt (B i) p + (B 0 p * Ds 0 (B i) p + B 1 p * Ds 1 (B i) p + B 2 p * Ds 2 (B i) p)
      = ν * (Ds 0 (Ds 0 (B i)) p + Ds 1 (Ds 1 (B i)) p + Ds 2 (Ds 2 (B i)) p) - Ds i Q p
        + Res B Q ν i p := fun i => by unfold Res; ring
  have hA2 : ∀ i, ContDiffOn ℝ 2 (A i) S3 := fun i => (hA i).of_le (by norm_num)
  have hB2 : ∀ i, ContDiffOn ℝ 2 (B i) S3 := fun i => (hB i).of_le (by norm_num)
  have hW : ∀ i, ContDiffOn ℝ 2 (Wf A B i) S3 := fun i => (hA2 i).sub (hB2 i)
  have hPi : ContDiffOn ℝ 2 (Pif Pp Q) S3 :=
    (hP.of_le (by norm_num)).sub (hQ.of_le (by norm_num))
  -- differentiability facts
  have dwA : ∀ q ∈ S3, ∀ i, DifferentiableWithinAt ℝ (A i) S3 q := fun q hq i =>
    dwa (hA i) (by norm_num) hq
  have dwB : ∀ q ∈ S3, ∀ i, DifferentiableWithinAt ℝ (B i) S3 q := fun q hq i =>
    dwa (hB i) (by norm_num) hq
  have dDA : ∀ q ∈ S3, ∀ i k, DifferentiableWithinAt ℝ (D k (A i)) S3 q := fun q hq i k =>
    dwa (smD (m := 2) (hA i) (by norm_num) k) (by norm_num) hq
  have dDB : ∀ q ∈ S3, ∀ i k, DifferentiableWithinAt ℝ (D k (B i)) S3 q := fun q hq i k =>
    dwa (smD (m := 2) (hB i) (by norm_num) k) (by norm_num) hq
  -- derivatives of `W`
  have dW1 : ∀ q ∈ S3, ∀ k i, D k (Wf A B i) q = D k (A i) q - D k (B i) q := fun q hq k i =>
    D_sub hq (dwA q hq i) (dwB q hq i)
  have dW2 : ∀ k m i, D m (D k (Wf A B i)) p = D m (D k (A i)) p - D m (D k (B i)) p := by
    intro k m i
    rw [D_congr (g := fun q => D k (A i) q - D k (B i) q) (fun q hq => dW1 q hq k i) hp]
    exact D_sub hp (dDA p hp i k) (dDB p hp i k)
  have dPi : ∀ k, D k (Pif Pp Q) p = D k Pp p - D k Q p := fun k =>
    D_sub hp (dwa hP (by norm_num) hp) (dwa hQ (by norm_num) hp)
  have hE0 : D 0 (Ee (K + 1/2)) p = -2 * (K + 1/2) * Ee (K + 1/2) p := by
    unfold Ee; rw [D_expt hp]; simp
  have hEs : ∀ j : Fin 3, D j.succ (Ee (K + 1/2)) p = 0 := fun j => by
    unfold Ee; rw [D_expt hp]; simp
  have dE : DifferentiableWithinAt ℝ (Ee (K + 1/2)) S3 p := by
    unfold Ee
    have : Differentiable ℝ (fun q : PS => Real.exp (-2 * (K + 1/2) * q.1)) := by fun_prop
    exact (this p).differentiableWithinAt
  have hq2 : ContDiffOn ℝ 2 (sq3 (Wf A B)) S3 := contDiffOn_sq3 hW
  have dq : DifferentiableWithinAt ℝ (sq3 (Wf A B)) S3 p := dwa hq2 (by norm_num) hp
  have dr : ∀ j : Fin 3, DifferentiableWithinAt ℝ (D j.succ (sq3 (Wf A B))) S3 p := fun j =>
    dwa (smD (m := 1) hq2 (by norm_num) _) (by norm_num) hp
  have dwW : ∀ i, DifferentiableWithinAt ℝ (Wf A B i) S3 p := fun i => dwa (hW i) (by norm_num) hp
  have dpi : DifferentiableWithinAt ℝ (Pif Pp Q) S3 p := dwa hPi (by norm_num) hp
  have flux : ∀ j : Fin 3, D j.succ (fun x => Ee (K + 1/2) x * (A j x * sq3 (Wf A B) x
      - ν * D j.succ (sq3 (Wf A B)) x + 2 * Wf A B j x * Pif Pp Q x)) p =
      Ee (K + 1/2) p * (D j.succ (A j) p * sq3 (Wf A B) p + A j p * D j.succ (sq3 (Wf A B)) p
        - ν * D j.succ (D j.succ (sq3 (Wf A B))) p
        + 2 * (D j.succ (Wf A B j) p * Pif Pp Q p + Wf A B j p * D j.succ (Pif Pp Q) p)) :=
    fun j => D_flux hp ν (hEs j) dE (dwA p hp j) dq (dr j) (dwW j) dpi
  have time : D 0 (fun x => Ee (K + 1/2) x * sq3 (Wf A B) x) p =
      Ee (K + 1/2) p * D 0 (sq3 (Wf A B)) p + sq3 (Wf A B) p * (-2 * (K + 1/2) * Ee (K + 1/2) p) := by
    rw [D_mul hp dE dq, hE0]
  rw [Fin.sum_univ_succ]
  simp only [Fld, Fin.cases_zero, Fin.cases_succ]
  rw [Fin.sum_univ_three]
  rw [time, flux 0, flux 1, flux 2]
  simp only [D_sq3 hW hp, D_D_sq3 hW hp, dW1 p hp, dW2, dPi]
  simp only [sq3, Wf, Pif]
  simp only [Ds_eq, Dt_eq] at dA dB mA mB hM
  have hG : 0 ≤ ∑ i : Fin 3, ∑ j : Fin 3, (D j.succ (A i) p - D j.succ (B i) p) ^ 2 :=
    Finset.sum_nonneg fun i _ => Finset.sum_nonneg fun j _ => sq_nonneg _
  have hpb := fun i j => pair_bound (A i p - B i p) (A j p - B j p) (D j.succ (B i) p) (K / 3)
    (hM i j)
  have hE : 0 ≤ Ee (K + 1/2) p := (Real.exp_pos _).le
  have key : -2 * (K + 1/2) * (∑ i : Fin 3, (A i p - B i p) ^ 2)
      - 2 * ν * (∑ i : Fin 3, ∑ j : Fin 3, (D j.succ (A i) p - D j.succ (B i) p) ^ 2)
      - 2 * (∑ i : Fin 3, ∑ j : Fin 3, (A i p - B i p) * (A j p - B j p) * D j.succ (B i) p)
      - 2 * (∑ i : Fin 3, (A i p - B i p) * Res B Q ν i p)
      ≤ sq3 (Res B Q ν) p := by
    have hνG := mul_nonneg hν hG
    simp only [Fin.sum_univ_three, sq3] at hνG ⊢
    have := hpb 0 0; have := hpb 0 1; have := hpb 0 2
    have := hpb 1 0; have := hpb 1 1; have := hpb 1 2
    have := hpb 2 0; have := hpb 2 1; have := hpb 2 2
    nlinarith [sq_nonneg (A 0 p - B 0 p + Res B Q ν 0 p), sq_nonneg (A 1 p - B 1 p + Res B Q ν 1 p),
      sq_nonneg (A 2 p - B 2 p + Res B Q ν 2 p)]
  refine le_of_eq_of_le (b := Ee (K + 1/2) p * (-2 * (K + 1/2) * (∑ i : Fin 3, (A i p - B i p) ^ 2)
      - 2 * ν * (∑ i : Fin 3, ∑ j : Fin 3, (D j.succ (A i) p - D j.succ (B i) p) ^ 2)
      - 2 * (∑ i : Fin 3, ∑ j : Fin 3, (A i p - B i p) * (A j p - B j p) * D j.succ (B i) p)
      - 2 * (∑ i : Fin 3, (A i p - B i p) * Res B Q ν i p)))
    ?_ (mul_le_mul_of_nonneg_left key hE)
  simp only [Fin.sum_univ_three]
  have a0 := mA 0; have a1 := mA 1; have a2 := mA 2
  have b0 := mB 0; have b1 := mB 1; have b2 := mB 2
  linear_combination (Ee (K + 1/2) p * ((A 0 p - B 0 p) ^ 2 + (A 1 p - B 1 p) ^ 2 + (A 2 p - B 2 p) ^ 2)) * dA
    + (2 * Ee (K + 1/2) p * (Pp p - Q p)) * dA - (2 * Ee (K + 1/2) p * (Pp p - Q p)) * dB
    + (2 * Ee (K + 1/2) p * (A 0 p - B 0 p)) * (a0 - b0) + (2 * Ee (K + 1/2) p * (A 1 p - B 1 p)) * (a1 - b1)
    + (2 * Ee (K + 1/2) p * (A 2 p - B 2 p)) * (a2 - b2)

end Point

theorem residual_ineq_explicit {ν : ℝ} (hν : 0 ≤ ν)
    {u v : ℝ → (Fin 3 → ℝ) → (Fin 3 → ℝ)} {P Q : ℝ → (Fin 3 → ℝ) → ℝ}
    (hu : Sol1 ν u P) (hv : Approx1 v Q) {T : ℝ} (hT : 0 < T) {K : ℝ} (hK0 : 0 ≤ K)
    (hMK : ∀ p ∈ Icc (0 : ℝ) T ×ˢ Icc (0 : Fin 3 → ℝ) 1, ∀ i j, |Ds j (Ac v i) p| ≤ K / 3) :
    Real.exp (-2 * (K + 1/2) * T) * (∫ x in Icc (0 : Fin 3 → ℝ) 1, sq3 (Wf (Ac u) (Ac v)) (T, x))
      ≤ (∫ x in Icc (0 : Fin 3 → ℝ) 1, sq3 (Wf (Ac u) (Ac v)) (0, x))
        + ∫ z in Icc (0 : Fin 4 → ℝ) (bx T), sq3 (Res (Ac v) (Pc Q) ν) (toPL z) := by
  have cdA := hu.cdA
  have cdB := hv.cdA
  have cdP := hu.cdP
  have cdQ := hv.cdP
  have cdF : ∀ k, ContDiffOn ℝ 1 (Fld (Ac u) (Ac v) (Pc P) (Pc Q) ν (K + 1/2) k) S3 :=
    fld_cd _ _ _ _ ν (K + 1/2) cdA cdB cdP cdQ
  have pF : ∀ k, Per (Fld (Ac u) (Ac v) (Pc P) (Pc Q) ν (K + 1/2) k) :=
    fld_per _ _ _ _ ν (K + 1/2) cdA cdB hu.perA hv.perA hu.perP hv.perP
  set Fl := Fld (Ac u) (Ac v) (Pc P) (Pc Q) ν (K + 1/2) with hFl
  have Hc : ∀ k, ContinuousOn (fun z => Fl k (toPL z)) (Icc 0 (bx T)) := fun k =>
    ((cdF k).continuousOn).comp toPL.continuous.continuousOn (fun z hz => mem_S3.2 (hz.1 0))
  have Hd : ∀ z ∈ (pi univ fun i => Ioo ((0 : Fin 4 → ℝ) i) (bx T i)), ∀ k,
      HasFDerivAt (fun z => Fl k (toPL z)) ((fderivWithin ℝ (Fl k) S3 (toPL z)).comp toPL) z := by
    intro z hz k
    have h0 : 0 < z 0 := (hz 0 (mem_univ 0)).1
    have hp : toPL z ∈ S3 := mem_S3.2 h0.le
    have hn : S3 ∈ nhds (toPL z) := prod_mem_nhds (Ici_mem_nhds h0) Filter.univ_mem
    exact ((dwa (cdF k) (by norm_num) hp).hasFDerivWithinAt.hasFDerivAt hn).comp z
      toPL.hasFDerivAt
  have hint : ∀ z, ∑ i, ((fderivWithin ℝ (Fl i) S3 (toPL z)).comp toPL) (Pi.single i 1)
      = ∑ k, D k (Fl k) (toPL z) := fun z => by simp [toPL_single, D]
  have Hi : IntegrableOn (fun z => ∑ i,
      ((fderivWithin ℝ (Fl i) S3 (toPL z)).comp toPL) (Pi.single i 1)) (Icc 0 (bx T)) := by
    have hcont : ContinuousOn (fun z => ∑ k, D k (Fl k) (toPL z)) (Icc 0 (bx T)) :=
      continuousOn_finsetSum _ fun k _ =>
        ((smD (m := 0) (cdF k) (by norm_num) k).continuousOn).comp toPL.continuous.continuousOn
          (fun z hz => mem_S3.2 (hz.1 0))
    exact hcont.integrableOn_Icc.congr_fun (fun z _ => (hint z).symm) measurableSet_Icc
  have per : ∀ k (z : Fin 4 → ℝ), 0 ≤ z 0 → ∀ j : Fin 3,
      Fl k (toPL (z + Pi.single j.succ 1)) = Fl k (toPL z) := by
    intro k z hz j
    rw [toPL_add_single]
    exact pF k _ (mem_S3.2 hz) j
  have hb : (∫ z in Icc (0 : Fin 4 → ℝ) (bx T), ∑ i,
      ((fderivWithin ℝ (Fl i) S3 (toPL z)).comp toPL) (Pi.single i 1)) =
      (∫ x in Icc (0 : Fin 3 → ℝ) 1, Fl 0 (toPL (Fin.insertNth 0 T x))) -
        ∫ x in Icc (0 : Fin 3 → ℝ) 1, Fl 0 (toPL (Fin.insertNth 0 0 x)) :=
    box_div T hT.le (fun k z => Fl k (toPL z))
      (fun k z => (fderivWithin ℝ (Fl k) S3 (toPL z)).comp toPL) Hc Hd Hi per
  have hR : ContinuousOn (fun z => sq3 (Res (Ac v) (Pc Q) ν) (toPL z)) (Icc 0 (bx T)) :=
    (continuousOn_res hv.cdA hv.cdP ν).comp toPL.continuous.continuousOn
      (fun z hz => mem_S3.2 (hz.1 0))
  have hle : (∫ z in Icc (0 : Fin 4 → ℝ) (bx T), ∑ i,
      ((fderivWithin ℝ (Fl i) S3 (toPL z)).comp toPL) (Pi.single i 1))
      ≤ ∫ z in Icc (0 : Fin 4 → ℝ) (bx T), sq3 (Res (Ac v) (Pc Q) ν) (toPL z) := by
    have hae := (Measure.univ_pi_Ioo_ae_eq_Icc (μ := fun _ : Fin 4 => (volume : Measure ℝ))
      (f := (0 : Fin 4 → ℝ)) (g := bx T))
    rw [volume_pi, ← setIntegral_congr_set hae, ← setIntegral_congr_set hae]
    have sub : (Set.univ.pi fun i => Ioo ((0 : Fin 4 → ℝ) i) (bx T i)) ⊆ Icc 0 (bx T) :=
      fun z hz => ⟨fun i => (hz i (mem_univ _)).1.le, fun i => (hz i (mem_univ _)).2.le⟩
    refine setIntegral_mono_on (Hi.mono_set sub) (hR.integrableOn_Icc.mono_set sub)
      (MeasurableSet.univ_pi fun i => measurableSet_Ioo) fun z hz => ?_
    rw [hint z]
    have h0 : 0 < z 0 := (hz 0 (mem_univ 0)).1
    have hp : toPL z ∈ S3 := mem_S3.2 h0.le
    have hbox : toPL z ∈ Icc (0 : ℝ) T ×ˢ Icc (0 : Fin 3 → ℝ) 1 := by
      refine ⟨⟨h0.le, ?_⟩, ⟨fun i => ?_, fun i => ?_⟩⟩
      · have := (hz 0 (mem_univ 0)).2
        show z 0 ≤ T
        simpa [bx] using this.le
      · exact (hz i.succ (mem_univ _)).1.le
      · have := (hz i.succ (mem_univ _)).2.le
        show z i.succ ≤ 1
        simpa [bx] using this
    have hb1 := div_le_res (Ac u) (Ac v) (Pc P) (Pc Q) ν K hp hν cdA cdB cdP cdQ (hu.div hp)
      (hv.div hp) (hu.mom hp) (hMK _ hbox)
    refine hb1.trans (mul_le_of_le_one_left (sq3_nonneg _ _) ?_)
    unfold Ee
    refine Real.exp_le_one_iff.2 ?_
    have : 0 ≤ (toPL z).1 := mem_S3.1 hp
    nlinarith [mul_nonneg hK0 this]
  have e1 : (∫ x in Icc (0 : Fin 3 → ℝ) 1, Fl 0 (toPL (Fin.insertNth 0 T x))) =
      Real.exp (-2 * (K + 1/2) * T) * ∫ x in Icc (0 : Fin 3 → ℝ) 1, sq3 (Wf (Ac u) (Ac v)) (T, x) := by
    simp only [toPL_insertNth, hFl, Fld, Fin.cases_zero, Ee]
    rw [integral_const_mul]
  have e0 : (∫ x in Icc (0 : Fin 3 → ℝ) 1, Fl 0 (toPL (Fin.insertNth 0 0 x))) =
      ∫ x in Icc (0 : Fin 3 → ℝ) 1, sq3 (Wf (Ac u) (Ac v)) (0, x) := by
    simp only [toPL_insertNth, hFl, Fld, Fin.cases_zero, Ee]
    simp
  rw [hb, e1, e0] at hle
  linarith

theorem residual_ineq {ν : ℝ} (hν : 0 ≤ ν)
    {u v : ℝ → (Fin 3 → ℝ) → (Fin 3 → ℝ)} {P Q : ℝ → (Fin 3 → ℝ) → ℝ}
    (hu : Sol1 ν u P) (hv : Approx1 v Q) {T : ℝ} (hT : 0 < T) :
    ∃ K : ℝ, 0 ≤ K ∧
      Real.exp (-2 * (K + 1/2) * T) * (∫ x in Icc (0 : Fin 3 → ℝ) 1, sq3 (Wf (Ac u) (Ac v)) (T, x))
        ≤ (∫ x in Icc (0 : Fin 3 → ℝ) 1, sq3 (Wf (Ac u) (Ac v)) (0, x))
          + ∫ z in Icc (0 : Fin 4 → ℝ) (bx T), sq3 (Res (Ac v) (Pc Q) ν) (toPL z) := by
  -- the constant `K`
  have hDc : ∀ i j : Fin 3, ContinuousOn (Ds j (Ac v i)) S3 := fun i j =>
    (smD (m := 0) (hv.cdA i) (by norm_num) _).continuousOn
  have hsub : Icc (0 : ℝ) T ×ˢ Icc (0 : Fin 3 → ℝ) 1 ⊆ S3 := fun p hp => mem_S3.2 hp.1.1
  have hc : ContinuousOn (fun p => ∑ i : Fin 3, ∑ j : Fin 3, |Ds j (Ac v i) p|)
      (Icc (0 : ℝ) T ×ˢ Icc (0 : Fin 3 → ℝ) 1) :=
    continuousOn_finsetSum _ fun i _ => continuousOn_finsetSum _ fun j _ =>
      ((hDc i j).mono hsub).abs
  obtain ⟨M, hM⟩ := (isCompact_Icc.prod isCompact_Icc).exists_bound_of_continuousOn hc
  refine ⟨3 * max M 0, mul_nonneg (by norm_num) (le_max_right _ _),
    residual_ineq_explicit hν hu hv hT (mul_nonneg (by norm_num) (le_max_right _ _)) ?_⟩
  intro p hp i j
  have h1 : |Ds j (Ac v i) p| ≤ ∑ j' : Fin 3, |Ds j' (Ac v i) p| :=
    Finset.single_le_sum (f := fun j' => |Ds j' (Ac v i) p|) (fun _ _ => abs_nonneg _)
      (Finset.mem_univ j)
  have h2 : ∑ j' : Fin 3, |Ds j' (Ac v i) p| ≤
      ∑ i' : Fin 3, ∑ j' : Fin 3, |Ds j' (Ac v i') p| :=
    Finset.single_le_sum (f := fun i' => ∑ j' : Fin 3, |Ds j' (Ac v i') p|)
      (fun _ _ => Finset.sum_nonneg fun _ _ => abs_nonneg _) (Finset.mem_univ i)
  have h3 := (Real.le_norm_self _).trans (hM p hp)
  have h4 : M ≤ max M 0 := le_max_left _ _
  linarith

/-- **A posteriori error bound** in terms of sums of squares. -/
theorem aposteriori_L2 {ν : ℝ} (hν : 0 ≤ ν)
    {u v : ℝ → (Fin 3 → ℝ) → (Fin 3 → ℝ)} {P Q : ℝ → (Fin 3 → ℝ) → ℝ}
    (hu : Sol1 ν u P) (hv : Approx1 v Q) {T : ℝ} (hT : 0 < T) :
    ∃ K : ℝ, 0 ≤ K ∧
      Real.exp (-2 * (K + 1/2) * T)
          * (∫ x in Icc (0 : Fin 3 → ℝ) 1, ∑ i : Fin 3, (u T x i - v T x i) ^ 2)
        ≤ (∫ x in Icc (0 : Fin 3 → ℝ) 1, ∑ i : Fin 3, (u 0 x i - v 0 x i) ^ 2)
          + ∫ z in Icc (0 : Fin 4 → ℝ) (bx T), sq3 (Res (Ac v) (Pc Q) ν) (toPL z) := by
  obtain ⟨K, hK, h⟩ := residual_ineq hν hu hv hT
  refine ⟨K, hK, ?_⟩
  have e : ∀ t x, sq3 (Wf (Ac u) (Ac v)) (t, x) = ∑ i : Fin 3, (u t x i - v t x i) ^ 2 :=
    fun t x => by simp only [sq3, Wf, Ac, Fin.sum_univ_three]; ring
  simpa only [e] using h

/-- **A posteriori error bound with an explicit constant**: it suffices that
`|∂ⱼvᵢ| ≤ K/3` on `[0,T] × [0,1]³`.  All quantities on the right involve only `v`, `Q` and `u(0)`. -/
theorem aposteriori_L2_explicit {ν : ℝ} (hν : 0 ≤ ν)
    {u v : ℝ → (Fin 3 → ℝ) → (Fin 3 → ℝ)} {P Q : ℝ → (Fin 3 → ℝ) → ℝ}
    (hu : Sol1 ν u P) (hv : Approx1 v Q) {T : ℝ} (hT : 0 < T) {K : ℝ} (hK0 : 0 ≤ K)
    (hMK : ∀ p ∈ Icc (0 : ℝ) T ×ˢ Icc (0 : Fin 3 → ℝ) 1, ∀ i j, |Ds j (Ac v i) p| ≤ K / 3) :
    (∫ x in Icc (0 : Fin 3 → ℝ) 1, ∑ i : Fin 3, (u T x i - v T x i) ^ 2)
      ≤ Real.exp ((2 * K + 1) * T)
        * ((∫ x in Icc (0 : Fin 3 → ℝ) 1, ∑ i : Fin 3, (u 0 x i - v 0 x i) ^ 2)
          + ∫ z in Icc (0 : Fin 4 → ℝ) (bx T), sq3 (Res (Ac v) (Pc Q) ν) (toPL z)) := by
  have h := residual_ineq_explicit hν hu hv hT hK0 hMK
  have e : ∀ t x, sq3 (Wf (Ac u) (Ac v)) (t, x) = ∑ i : Fin 3, (u t x i - v t x i) ^ 2 :=
    fun t x => by simp only [sq3, Wf, Ac, Fin.sum_univ_three]; ring
  simp only [e] at h
  have m := mul_le_mul_of_nonneg_left h (Real.exp_pos ((2 * K + 1) * T)).le
  rwa [← mul_assoc, ← Real.exp_add, show (2 * K + 1) * T + -2 * (K + 1/2) * T = 0 by ring,
    Real.exp_zero, one_mul] at m

end NS.Phys

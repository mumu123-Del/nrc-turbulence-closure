import NS.Calc
import NS.Box

/-!
# Physical-space energy argument: translation of derivatives, periodicity
-/

namespace NS.Phys

open Set MeasureTheory
open scoped ContDiff

section Trans
variable {G : PS → ℝ}

lemma pd_D {t : ℝ} (ht : 0 ≤ t) {x : Fin 3 → ℝ} (hG : DifferentiableWithinAt ℝ G S3 (t, x))
    (j : Fin 3) :
    fderiv ℝ (fun y => G (t, y)) x (Pi.single j 1) = D j.succ G (t, x) := by
  have g : HasFDerivWithinAt (fun y : Fin 3 → ℝ => (t, y))
      (ContinuousLinearMap.inr ℝ ℝ (Fin 3 → ℝ)) univ x :=
    ((hasFDerivAt_const t x).prodMk (hasFDerivAt_id x)).hasFDerivWithinAt
  have h := hG.hasFDerivWithinAt.comp x g (fun y _ => mem_S3.2 ht)
  rw [hasFDerivWithinAt_univ] at h
  have h' : HasFDerivAt (fun y => G (t, y)) _ x := h
  rw [h'.fderiv]
  simp [D]

lemma derivWithin_D {t : ℝ} (ht : 0 ≤ t) {x : Fin 3 → ℝ}
    (hG : DifferentiableWithinAt ℝ G S3 (t, x)) :
    derivWithin (fun s => G (s, x)) (Ici 0) t = D 0 G (t, x) := by
  have g : HasDerivWithinAt (fun s : ℝ => (s, x)) ((1 : ℝ), (0 : Fin 3 → ℝ)) (Ici 0) t :=
    (hasDerivWithinAt_id t _).prodMk (hasDerivWithinAt_const t _ x)
  have h := hG.hasFDerivWithinAt.comp_hasDerivWithinAt t g (fun s hs => mem_S3.2 hs)
  have h' : HasDerivWithinAt (fun s : ℝ => G (s, x)) _ (Ici 0) t := h
  rw [h'.derivWithin ((uniqueDiffOn_Ici 0) t ht)]
  simp [D]

lemma pd_pd_D {t : ℝ} (ht : 0 ≤ t) {x : Fin 3 → ℝ} (j : Fin 3)
    (hG : ∀ q ∈ S3, DifferentiableWithinAt ℝ G S3 q)
    (hG' : DifferentiableWithinAt ℝ (D j.succ G) S3 (t, x)) :
    fderiv ℝ (fun y => fderiv ℝ (fun y' => G (t, y')) y (Pi.single j 1)) x (Pi.single j 1) =
      D j.succ (D j.succ G) (t, x) := by
  have e : (fun y => fderiv ℝ (fun y' => G (t, y')) y (Pi.single j 1)) =
      fun y => D j.succ G (t, y) :=
    funext fun y => pd_D ht (hG (t, y) (mem_S3.2 ht)) j
  rw [e]
  exact pd_D ht hG' j

end Trans

/-! ## Periodicity -/

def tr (m : Fin 3) : PS := ((0 : ℝ), (Pi.single m 1 : Fin 3 → ℝ))

def Per (f : PS → ℝ) : Prop := ∀ p ∈ S3, ∀ m : Fin 3, f (p + tr m) = f p

lemma S3_tr {p : PS} (hp : p ∈ S3) (m : Fin 3) : p + tr m ∈ S3 := by
  simpa [mem_S3, tr] using hp

lemma Per.D {f : PS → ℝ} (hf : Per f) (hd : ∀ q ∈ S3, DifferentiableWithinAt ℝ f S3 q) (k : Fin 4) :
    Per (D k f) := by
  intro p hp m
  have h := (hd (p + tr m) (S3_tr hp m)).hasFDerivWithinAt
  have g : HasFDerivWithinAt (fun x : PS => x + tr m) (ContinuousLinearMap.id ℝ PS) S3 p :=
    (hasFDerivWithinAt_id p S3).add_const (tr m)
  have h2 := h.comp p g (fun x hx => S3_tr hx m)
  have h3 : HasFDerivWithinAt f
      ((fderivWithin ℝ f S3 (p + tr m)).comp (ContinuousLinearMap.id ℝ PS)) S3 p :=
    h2.congr (fun x hx => (hf x hx m).symm) (hf p hp m).symm
  show fderivWithin ℝ f S3 (p + tr m) (dirv k) = fderivWithin ℝ f S3 p (dirv k)
  rw [h3.fderivWithin (uniq_S3 p hp)]
  simp

lemma Per.add {f g : PS → ℝ} (hf : Per f) (hg : Per g) : Per (fun q => f q + g q) := by
  intro p hp m; simp only [hf p hp m, hg p hp m]
lemma Per.sub {f g : PS → ℝ} (hf : Per f) (hg : Per g) : Per (fun q => f q - g q) := by
  intro p hp m; simp only [hf p hp m, hg p hp m]
lemma Per.mul {f g : PS → ℝ} (hf : Per f) (hg : Per g) : Per (fun q => f q * g q) := by
  intro p hp m; simp only [hf p hp m, hg p hp m]
lemma Per.cmul {f : PS → ℝ} (c : ℝ) (hf : Per f) : Per (fun q => c * f q) := by
  intro p hp m; simp only [hf p hp m]

lemma per_Ee (K : ℝ) : Per (Ee K) := by
  intro p hp m; simp [Ee, tr]

lemma per_sq3 {w : Fin 3 → PS → ℝ} (hw : ∀ i, Per (w i)) : Per (sq3 w) := by
  intro p hp m; simp only [sq3, hw _ p hp m]

/-! ## Classical solutions, as in `NS.IsSolution1` (period 1, no initial condition field) -/

/-- `∂_j f`, as in `NS.pd` -/
noncomputable def pdd (j : Fin 3) (f : (Fin 3 → ℝ) → ℝ) (x : Fin 3 → ℝ) : ℝ :=
  fderiv ℝ f x (Pi.single j 1)

structure Sol1 (ν : ℝ) (u : ℝ → (Fin 3 → ℝ) → (Fin 3 → ℝ)) (P : ℝ → (Fin 3 → ℝ) → ℝ) : Prop where
  smooth_u : ContDiffOn ℝ ∞ (fun z : ℝ × (Fin 3 → ℝ) => u z.1 z.2) (Set.Ici 0 ×ˢ Set.univ)
  smooth_P : ContDiffOn ℝ ∞ (fun z : ℝ × (Fin 3 → ℝ) => P z.1 z.2) (Set.Ici 0 ×ˢ Set.univ)
  periodic_u : ∀ t, 0 ≤ t → ∀ x (j : Fin 3), u t (x + Pi.single j 1) = u t x
  periodic_P : ∀ t, 0 ≤ t → ∀ x (j : Fin 3), P t (x + Pi.single j 1) = P t x
  divfree : ∀ t, 0 ≤ t → ∀ x, ∑ i, pdd i (fun y => u t y i) x = 0
  momentum : ∀ t, 0 ≤ t → ∀ x i,
    derivWithin (fun s => u s x i) (Set.Ici 0) t + ∑ j, u t x j * pdd j (fun y => u t y i) x
      = ν * ∑ j, pdd j (pdd j (fun y => u t y i)) x - pdd i (P t) x

lemma three_le_inf : (3 : WithTop ℕ∞) ≤ ∞ := WithTop.coe_le_coe.2 le_top

def Ac (u : ℝ → (Fin 3 → ℝ) → (Fin 3 → ℝ)) (i : Fin 3) : PS → ℝ := fun p => u p.1 p.2 i
def Pc (P : ℝ → (Fin 3 → ℝ) → ℝ) : PS → ℝ := fun p => P p.1 p.2

section SolFacts
variable {ν : ℝ} {u : ℝ → (Fin 3 → ℝ) → (Fin 3 → ℝ)} {P : ℝ → (Fin 3 → ℝ) → ℝ}

lemma Sol1.cdA (h : Sol1 ν u P) (i : Fin 3) : ContDiffOn ℝ 3 (Ac u i) S3 :=
  (contDiffOn_pi.1 h.smooth_u i).of_le three_le_inf

lemma Sol1.cdP (h : Sol1 ν u P) : ContDiffOn ℝ 3 (Pc P) S3 :=
  h.smooth_P.of_le three_le_inf

lemma Sol1.perA (h : Sol1 ν u P) (i : Fin 3) : Per (Ac u i) := by
  intro p hp m
  have := h.periodic_u p.1 (mem_S3.1 hp) p.2 m
  simp [Ac, tr, this]

lemma Sol1.perP (h : Sol1 ν u P) : Per (Pc P) := by
  intro p hp m
  have := h.periodic_P p.1 (mem_S3.1 hp) p.2 m
  simp [Pc, tr, this]

lemma Sol1.div (h : Sol1 ν u P) {p : PS} (hp : p ∈ S3) :
    Ds 0 (Ac u 0) p + Ds 1 (Ac u 1) p + Ds 2 (Ac u 2) p = 0 := by
  obtain ⟨t, x⟩ := p
  have ht : 0 ≤ t := mem_S3.1 hp
  have := h.divfree t ht x
  simp only [Fin.sum_univ_three] at this
  have e : ∀ i : Fin 3, pdd i (fun y => u t y i) x = Ds i (Ac u i) (t, x) := fun i =>
    pd_D ht (dwa (h.cdA i) (by norm_num) hp) i
  rw [e, e, e] at this
  exact this

lemma Sol1.mom (h : Sol1 ν u P) {p : PS} (hp : p ∈ S3) (i : Fin 3) :
    Dt (Ac u i) p + (Ac u 0 p * Ds 0 (Ac u i) p + Ac u 1 p * Ds 1 (Ac u i) p
      + Ac u 2 p * Ds 2 (Ac u i) p)
      = ν * (Ds 0 (Ds 0 (Ac u i)) p + Ds 1 (Ds 1 (Ac u i)) p + Ds 2 (Ds 2 (Ac u i)) p)
        - Ds i (Pc P) p := by
  obtain ⟨t, x⟩ := p
  have ht : 0 ≤ t := mem_S3.1 hp
  have mom := h.momentum t ht x i
  simp only [Fin.sum_univ_three] at mom
  have dA : ∀ k, DifferentiableWithinAt ℝ (Ac u k) S3 (t, x) := fun k =>
    dwa (h.cdA k) (by norm_num) hp
  have dAll : ∀ q ∈ S3, DifferentiableWithinAt ℝ (Ac u i) S3 q := fun q hq =>
    dwa (h.cdA i) (by norm_num) hq
  have dD : ∀ j : Fin 3, DifferentiableWithinAt ℝ (D j.succ (Ac u i)) S3 (t, x) := fun j =>
    dwa (smD (m := 2) (h.cdA i) (by norm_num) _) (by norm_num) hp
  have e1 : derivWithin (fun s => u s x i) (Set.Ici 0) t = Dt (Ac u i) (t, x) :=
    derivWithin_D ht (dA i)
  have e2 : ∀ j : Fin 3, pdd j (fun y => u t y i) x = Ds j (Ac u i) (t, x) := fun j =>
    pd_D ht (dA i) j
  have e3 : ∀ j : Fin 3, pdd j (pdd j (fun y => u t y i)) x = Ds j (Ds j (Ac u i)) (t, x) :=
    fun j => pd_pd_D ht j dAll (dD j)
  have e4 : pdd i (P t) x = Ds i (Pc P) (t, x) :=
    pd_D ht (dwa h.cdP (by norm_num) hp) i
  rw [e1, e2, e2, e2, e3, e3, e3, e4] at mom
  exact mom

end SolFacts

/-! ## Assembly -/

noncomputable def toPL : (Fin 4 → ℝ) →L[ℝ] PS :=
  (ContinuousLinearMap.proj 0).prod
    (ContinuousLinearMap.pi fun i : Fin 3 => ContinuousLinearMap.proj i.succ)

lemma toPL_apply (z : Fin 4 → ℝ) : toPL z = (z 0, fun i => z i.succ) := rfl

lemma toPL_single (k : Fin 4) : toPL (Pi.single k 1) = dirv k := by
  refine Fin.cases ?_ (fun j => ?_) k
  · ext <;> simp [toPL_apply]
  · ext <;> simp [toPL_apply, Pi.single_apply]

lemma toPL_add_single (z : Fin 4 → ℝ) (j : Fin 3) :
    toPL (z + Pi.single j.succ 1) = toPL z + tr j := by
  ext <;> simp [toPL_apply, tr, Pi.single_apply]

lemma toPL_insertNth (c : ℝ) (x : Fin 3 → ℝ) :
    toPL (Fin.insertNth 0 c x : Fin 4 → ℝ) = (c, x) := by
  ext <;> simp [toPL_apply]

section Fields
variable (A B : Fin 3 → PS → ℝ) (Pp Q : PS → ℝ) (ν K : ℝ)

lemma fld_cd (hA : ∀ i, ContDiffOn ℝ 3 (A i) S3) (hB : ∀ i, ContDiffOn ℝ 3 (B i) S3)
    (hP : ContDiffOn ℝ 3 Pp S3) (hQ : ContDiffOn ℝ 3 Q S3) (k : Fin 4) :
    ContDiffOn ℝ 1 (Fld A B Pp Q ν K k) S3 := by
  have hW : ∀ i, ContDiffOn ℝ 2 (Wf A B i) S3 := fun i =>
    ((hA i).of_le (by norm_num)).sub ((hB i).of_le (by norm_num))
  have hq2 : ContDiffOn ℝ 2 (sq3 (Wf A B)) S3 := contDiffOn_sq3 hW
  have hq1 : ContDiffOn ℝ 1 (sq3 (Wf A B)) S3 := hq2.of_le (by norm_num)
  have hE : ContDiffOn ℝ 1 (Ee K) S3 := by
    have : ContDiff ℝ 1 (fun q : PS => Real.exp (-2 * K * q.1)) := by fun_prop
    exact this.contDiffOn
  refine Fin.cases ?_ (fun j => ?_) k
  · simp only [Fld, Fin.cases_zero]
    exact hE.mul hq1
  · simp only [Fld, Fin.cases_succ]
    have hr : ContDiffOn ℝ 1 (D j.succ (sq3 (Wf A B))) S3 := smD (m := 1) hq2 (by norm_num) _
    have hPi : ContDiffOn ℝ 1 (Pif Pp Q) S3 :=
      (hP.of_le (by norm_num)).sub (hQ.of_le (by norm_num))
    have hWj : ContDiffOn ℝ 1 (Wf A B j) S3 := (hW j).of_le (by norm_num)
    have h1 : ContDiffOn ℝ 1 (fun q => A j q * sq3 (Wf A B) q
        - ν * D j.succ (sq3 (Wf A B)) q) S3 :=
      (((hA j).of_le (by norm_num)).mul hq1).sub (contDiffOn_const.mul hr)
    have h2 : ContDiffOn ℝ 1 (fun q => 2 * Wf A B j q * Pif Pp Q q) S3 :=
      (contDiffOn_const.mul hWj).mul hPi
    exact hE.mul (h1.add h2)

lemma fld_per (hA : ∀ i, ContDiffOn ℝ 3 (A i) S3) (hB : ∀ i, ContDiffOn ℝ 3 (B i) S3)
    (pA : ∀ i, Per (A i)) (pB : ∀ i, Per (B i)) (pP : Per Pp) (pQ : Per Q) (k : Fin 4) :
    Per (Fld A B Pp Q ν K k) := by
  have hW : ∀ i, ContDiffOn ℝ 2 (Wf A B i) S3 := fun i =>
    ((hA i).of_le (by norm_num)).sub ((hB i).of_le (by norm_num))
  have hq2 : ContDiffOn ℝ 2 (sq3 (Wf A B)) S3 := contDiffOn_sq3 hW
  have pW : ∀ i, Per (Wf A B i) := fun i => (pA i).sub (pB i)
  have pq : Per (sq3 (Wf A B)) := per_sq3 pW
  refine Fin.cases ?_ (fun j => ?_) k
  · simp only [Fld, Fin.cases_zero]
    exact (per_Ee K).mul pq
  · simp only [Fld, Fin.cases_succ]
    have pr : Per (D j.succ (sq3 (Wf A B))) :=
      pq.D (fun q hq => dwa hq2 (by norm_num) hq) _
    have pPi : Per (Pif Pp Q) := pP.sub pQ
    exact (per_Ee K).mul ((((pA j).mul pq).sub (pr.cmul ν)).add (((pW j).cmul 2).mul pPi))

end Fields

/-- **Weighted energy inequality.**  For two classical solutions `u`, `v` (same viscosity) there is
`K ≥ 0` (depending on `v` and `T` only) with
`e^{-2KT} ∫_{[0,1]³} |u(T)-v(T)|² ≤ ∫_{[0,1]³} |u(0)-v(0)|²`. -/
theorem energy_ineq {ν : ℝ} (hν : 0 ≤ ν)
    {u v : ℝ → (Fin 3 → ℝ) → (Fin 3 → ℝ)} {P Q : ℝ → (Fin 3 → ℝ) → ℝ}
    (hu : Sol1 ν u P) (hv : Sol1 ν v Q) {T : ℝ} (hT : 0 < T) :
    ∃ K : ℝ, 0 ≤ K ∧
      Real.exp (-2 * K * T) * (∫ x in Icc (0 : Fin 3 → ℝ) 1, sq3 (Wf (Ac u) (Ac v)) (T, x))
        ≤ ∫ x in Icc (0 : Fin 3 → ℝ) 1, sq3 (Wf (Ac u) (Ac v)) (0, x) := by
  -- the constant `K`
  have hDc : ∀ i j : Fin 3, ContinuousOn (Ds j (Ac v i)) S3 := fun i j =>
    (smD (m := 0) (hv.cdA i) (by norm_num) _).continuousOn
  have hsub : Icc (0 : ℝ) T ×ˢ Icc (0 : Fin 3 → ℝ) 1 ⊆ S3 := fun p hp => mem_S3.2 hp.1.1
  have hc : ContinuousOn (fun p => ∑ i : Fin 3, ∑ j : Fin 3, |Ds j (Ac v i) p|)
      (Icc (0 : ℝ) T ×ˢ Icc (0 : Fin 3 → ℝ) 1) :=
    continuousOn_finsetSum _ fun i _ => continuousOn_finsetSum _ fun j _ =>
      ((hDc i j).mono hsub).abs
  obtain ⟨M, hM⟩ := (isCompact_Icc.prod isCompact_Icc).exists_bound_of_continuousOn hc
  refine ⟨3 * max M 0, mul_nonneg (by norm_num) (le_max_right _ _), ?_⟩
  have hMK : ∀ p ∈ Icc (0 : ℝ) T ×ˢ Icc (0 : Fin 3 → ℝ) 1, ∀ i j,
      |Ds j (Ac v i) p| ≤ 3 * max M 0 / 3 := by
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
  generalize 3 * max M 0 = K at hMK ⊢
  have cdA := hu.cdA
  have cdB := hv.cdA
  have cdP := hu.cdP
  have cdQ := hv.cdP
  have cdF : ∀ k, ContDiffOn ℝ 1 (Fld (Ac u) (Ac v) (Pc P) (Pc Q) ν K k) S3 :=
    fld_cd _ _ _ _ ν K cdA cdB cdP cdQ
  have pF : ∀ k, Per (Fld (Ac u) (Ac v) (Pc P) (Pc Q) ν K k) :=
    fld_per _ _ _ _ ν K cdA cdB hu.perA hv.perA hu.perP hv.perP
  set Fl := Fld (Ac u) (Ac v) (Pc P) (Pc Q) ν K with hFl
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
  have hle : (∫ z in Icc (0 : Fin 4 → ℝ) (bx T), ∑ i,
      ((fderivWithin ℝ (Fl i) S3 (toPL z)).comp toPL) (Pi.single i 1)) ≤ 0 := by
    rw [volume_pi, ← setIntegral_congr_set
      (Measure.univ_pi_Ioo_ae_eq_Icc (f := (0 : Fin 4 → ℝ)) (g := bx T))]
    refine setIntegral_nonpos (MeasurableSet.univ_pi fun i => measurableSet_Ioo) fun z hz => ?_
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
    exact div_le (Ac u) (Ac v) (Pc P) (Pc Q) ν K hp hν cdA cdB cdP cdQ (hu.div hp) (hv.div hp)
      (hu.mom hp) (hv.mom hp) (hMK _ hbox)
  have e1 : (∫ x in Icc (0 : Fin 3 → ℝ) 1, Fl 0 (toPL (Fin.insertNth 0 T x))) =
      Real.exp (-2 * K * T) * ∫ x in Icc (0 : Fin 3 → ℝ) 1, sq3 (Wf (Ac u) (Ac v)) (T, x) := by
    simp only [toPL_insertNth, hFl, Fld, Fin.cases_zero, Ee]
    rw [integral_const_mul]
  have e0 : (∫ x in Icc (0 : Fin 3 → ℝ) 1, Fl 0 (toPL (Fin.insertNth 0 0 x))) =
      ∫ x in Icc (0 : Fin 3 → ℝ) 1, sq3 (Wf (Ac u) (Ac v)) (0, x) := by
    simp only [toPL_insertNth, hFl, Fld, Fin.cases_zero, Ee]
    simp
  rw [hb, e1, e0] at hle
  linarith

/-- **`L²` stability** of classical periodic solutions: for any two solutions with the same
viscosity there is `K ≥ 0` (depending on `v` and `T`) such that
`∫_{[0,1]³} |u(T)-v(T)|² ≤ e^{2KT} ∫_{[0,1]³} |u(0)-v(0)|²`. -/
theorem stability {ν : ℝ} (hν : 0 ≤ ν)
    {u v : ℝ → (Fin 3 → ℝ) → (Fin 3 → ℝ)} {P Q : ℝ → (Fin 3 → ℝ) → ℝ}
    (hu : Sol1 ν u P) (hv : Sol1 ν v Q) {T : ℝ} (hT : 0 < T) :
    ∃ K : ℝ, 0 ≤ K ∧
      (∫ x in Icc (0 : Fin 3 → ℝ) 1, ∑ i : Fin 3, (u T x i - v T x i) ^ 2) ≤
        Real.exp (2 * K * T) *
          ∫ x in Icc (0 : Fin 3 → ℝ) 1, ∑ i : Fin 3, (u 0 x i - v 0 x i) ^ 2 := by
  obtain ⟨K, hK, h⟩ := energy_ineq hν hu hv hT
  refine ⟨K, hK, ?_⟩
  have e : ∀ t x, sq3 (Wf (Ac u) (Ac v)) (t, x) = ∑ i : Fin 3, (u t x i - v t x i) ^ 2 := by
    intro t x
    simp [sq3, Wf, Ac, Fin.sum_univ_three]
    ring
  simp only [e] at h
  have h2 := mul_le_mul_of_nonneg_left h (Real.exp_pos (2 * K * T)).le
  have h3 : Real.exp (2 * K * T) * (Real.exp (-2 * K * T) *
      ∫ x in Icc (0 : Fin 3 → ℝ) 1, ∑ i : Fin 3, (u T x i - v T x i) ^ 2) =
      ∫ x in Icc (0 : Fin 3 → ℝ) 1, ∑ i : Fin 3, (u T x i - v T x i) ^ 2 := by
    rw [← mul_assoc, ← Real.exp_add]
    have : 2 * K * T + -2 * K * T = 0 := by ring
    rw [this, Real.exp_zero, one_mul]
  rw [h3] at h2
  exact h2

end NS.Phys

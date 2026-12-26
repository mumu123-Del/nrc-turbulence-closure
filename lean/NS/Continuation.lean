import NS.PhysicalUnique

/-!
# Reduction of global regularity to a finite-time statement

`global_iff_reaches_small`: a datum has a global smooth periodic solution **iff** some smooth
solution on a finite time window reaches `(47/125)‖u(T)‖_{X⁻¹} < ν`.

This is the classical continuation argument.  It does **not** show that the right hand side holds
for every datum; that is exactly the open problem.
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

/-- a smooth periodic solution on the closed time window `[0, τ]` -/
structure IsSolutionOn (ν : ℝ) (u0 : R3 → R3) (u : ℝ → R3 → R3) (P : ℝ → R3 → ℝ) (τ : ℝ) :
    Prop where
  smooth_u : ContDiffOn ℝ ∞ (fun z : ℝ × R3 => u z.1 z.2) (Set.Icc 0 τ ×ˢ Set.univ)
  smooth_P : ContDiffOn ℝ ∞ (fun z : ℝ × R3 => P z.1 z.2) (Set.Icc 0 τ ×ˢ Set.univ)
  periodic_u : ∀ t ∈ Icc 0 τ, ∀ x j, u t (x + Pi.single j (2 * Real.pi)) = u t x
  periodic_P : ∀ t ∈ Icc 0 τ, ∀ x j, P t (x + Pi.single j (2 * Real.pi)) = P t x
  init : ∀ x, u 0 x = u0 x
  divfree : ∀ t ∈ Icc 0 τ, ∀ x, ∑ i, pd i (fun y => u t y i) x = 0
  momentum : ∀ t, 0 ≤ t → t < τ → ∀ x i,
    derivWithin (fun s => u s x i) (Set.Ici 0) t + ∑ j, u t x j * pd j (fun y => u t y i) x
      = ν * ∑ j, pd j (pd j (fun y => u t y i)) x - pd i (P t) x

lemma IsSolution.on {ν : ℝ} {u0 : R3 → R3} {u : ℝ → R3 → R3} {P : ℝ → R3 → ℝ}
    (S : IsSolution ν u0 u P) (τ : ℝ) : IsSolutionOn ν u0 u P τ := by
  have sub : (Set.Icc 0 τ ×ˢ Set.univ : Set (ℝ × R3)) ⊆ Set.Ici 0 ×ˢ Set.univ :=
    Set.prod_mono Icc_subset_Ici_self Subset.rfl
  exact ⟨S.smooth_u.mono sub, S.smooth_P.mono sub, fun t ht => S.periodic_u t ht.1,
    fun t ht => S.periodic_P t ht.1, S.init, fun t ht => S.divfree t ht.1,
    fun t ht _ => S.momentum t ht⟩

/-! ### smooth reparametrisation of time -/

def phi (c δ t : ℝ) : ℝ := t - (t - c) * Real.smoothTransition ((t - c) / δ)

lemma phi_smooth (c δ : ℝ) : ContDiff ℝ ∞ (phi c δ) := by
  have h : ContDiff ℝ ∞ fun t : ℝ => Real.smoothTransition ((t - c) / δ) :=
    Real.smoothTransition.contDiff.comp ((contDiff_id.sub contDiff_const).div_const δ)
  exact contDiff_id.sub ((contDiff_id.sub contDiff_const).mul h)

lemma phi_id {c δ t : ℝ} (hδ : 0 < δ) (h : t ≤ c) : phi c δ t = t := by
  unfold phi
  rw [Real.smoothTransition.zero_of_nonpos (div_nonpos_of_nonpos_of_nonneg (by linarith) hδ.le),
    mul_zero, sub_zero]

lemma phi_mem {c δ t : ℝ} (hδ : 0 < δ) (hc : 0 ≤ c) (ht : 0 ≤ t) : phi c δ t ∈ Icc 0 (c + δ) := by
  rcases le_total t c with h | h
  · rw [phi_id hδ h]; exact ⟨ht, by linarith⟩
  have s0 := Real.smoothTransition.nonneg ((t - c) / δ)
  have s1 := Real.smoothTransition.le_one ((t - c) / δ)
  unfold phi
  rcases le_total t (c + δ) with h2 | h2
  · have a := mul_le_of_le_one_right (by linarith : 0 ≤ t - c) s1
    have b := mul_nonneg (by linarith : 0 ≤ t - c) s0
    exact ⟨by linarith, by linarith⟩
  · rw [Real.smoothTransition.one_of_one_le ((one_le_div hδ).2 (by linarith)), mul_one]
    exact ⟨by linarith, by linarith⟩

lemma IsSolutionOn.upto {ν τ : ℝ} {u0 : R3 → R3} {u : ℝ → R3 → R3} {P : ℝ → R3 → ℝ}
    (S : IsSolutionOn ν u0 u P τ) {σ : ℝ} (σ0 : 0 ≤ σ) (στ : σ < τ) :
    ∃ v Q, IsSolUpto ν u0 v Q σ ∧ (∀ t ≤ σ, v t = u t) ∧ (∀ t ≤ σ, Q t = P t) := by
  set δ := (τ - σ) / 3 with hδ
  have d0 : 0 < δ := by rw [hδ]; linarith
  set c := σ + δ with hc
  have c0 : 0 ≤ c := by linarith
  have mem : ∀ t, 0 ≤ t → phi c δ t ∈ Icc 0 τ := fun t ht => by
    have h := phi_mem d0 c0 ht
    exact ⟨h.1, h.2.trans (by rw [hc, hδ]; linarith)⟩
  have eqt : ∀ t ≤ c, phi c δ t = t := fun t ht => phi_id d0 ht
  set A : ℝ × R3 → ℝ × R3 := fun z => (phi c δ z.1, z.2) with hA
  have As : ContDiff ℝ ∞ A := ((phi_smooth c δ).comp contDiff_fst).prodMk contDiff_snd
  have maps : Set.MapsTo A (Set.Ici 0 ×ˢ Set.univ) (Set.Icc 0 τ ×ˢ Set.univ) := fun z hz =>
    ⟨mem _ hz.1, Set.mem_univ _⟩
  have le : ∀ t ≤ σ, phi c δ t = t := fun t ht => eqt t (by linarith)
  refine ⟨fun t => u (phi c δ t), fun t => P (phi c δ t),
    ⟨S.smooth_u.comp As.contDiffOn maps, S.smooth_P.comp As.contDiffOn maps,
      fun t ht => S.periodic_u _ (mem t ht), fun t ht => S.periodic_P _ (mem t ht),
      fun x => by rw [eqt 0 c0, S.init],
      fun t ht => S.divfree _ (mem t ht), fun t ht htσ x i => ?_⟩,
    fun t ht => by simp only [le t ht], fun t ht => by simp only [le t ht]⟩
  have M := S.momentum t ht (lt_of_le_of_lt htσ στ) x i
  have d : derivWithin (fun s => u (phi c δ s) x i) (Set.Ici 0) t
      = derivWithin (fun s => u s x i) (Set.Ici 0) t := by
    refine Filter.EventuallyEq.derivWithin_eq ?_ (by rw [le t htσ])
    have : Iio c ∈ 𝓝[Set.Ici 0] t := mem_nhdsWithin_of_mem_nhds (Iio_mem_nhds (by linarith))
    filter_upwards [this] with s (hs : s < c)
    rw [eqt s hs.le]
  change derivWithin (fun s => u (phi c δ s) x i) (Set.Ici 0) t
    + ∑ j, u (phi c δ t) x j * pd j (fun y => u (phi c δ t) y i) x
    = ν * ∑ j, pd j (pd j fun y => u (phi c δ t) y i) x - pd i (P (phi c δ t)) x
  rw [d, le t htσ]
  exact M

/-- uniqueness for solutions on a finite window -/
theorem uniqueness_window (ν : ℝ) (hν : 0 < ν) (τ : ℝ) (u0 : R3 → R3) (u v : ℝ → R3 → R3)
    (P Q : ℝ → R3 → ℝ) (S : IsSolutionOn ν u0 u P τ) (S' : IsSolutionOn ν u0 v Q τ) :
    ∀ t, 0 ≤ t → t < τ → u t = v t := by
  intro t ht htτ
  obtain ⟨u1, P1, A, e1, _⟩ := S.upto ht htτ
  obtain ⟨v1, Q1, B, e2, _⟩ := S'.upto ht htτ
  rw [← e1 t le_rfl, ← e2 t le_rfl]
  exact uniqueness_upto ν hν t u0 u1 v1 P1 Q1 A B t ht le_rfl

/-! ### gluing -/

lemma IsSolutionOn.cd_u {ν τ : ℝ} {u0 : R3 → R3} {u : ℝ → R3 → R3} {P : ℝ → R3 → ℝ}
    (S : IsSolutionOn ν u0 u P τ) {t : ℝ} (ht : t ∈ Icc 0 τ) : ContDiff ℝ ∞ fun y => u t y := by
  rw [← contDiffOn_univ]
  exact S.smooth_u.comp (contDiff_const.prodMk contDiff_id).contDiffOn
    fun y _ => ⟨ht, Set.mem_univ _⟩

lemma IsSolutionOn.cd_P {ν τ : ℝ} {u0 : R3 → R3} {u : ℝ → R3 → R3} {P : ℝ → R3 → ℝ}
    (S : IsSolutionOn ν u0 u P τ) {t : ℝ} (ht : t ∈ Icc 0 τ) : ContDiff ℝ ∞ fun y => P t y := by
  rw [← contDiffOn_univ]
  exact S.smooth_P.comp (contDiff_const.prodMk contDiff_id).contDiffOn
    fun y _ => ⟨ht, Set.mem_univ _⟩

lemma IsSolutionOn.diff_t {ν τ : ℝ} {u0 : R3 → R3} {u : ℝ → R3 → R3} {P : ℝ → R3 → ℝ}
    (S : IsSolutionOn ν u0 u P τ) {t : ℝ} (ht : 0 ≤ t) (htτ : t < τ) (x : R3) (i : Fin 3) :
    DifferentiableWithinAt ℝ (fun s => u s x i) (Set.Ici 0) t := by
  have g : HasDerivWithinAt (fun s : ℝ => (s, x)) ((1:ℝ), (0:R3)) (Set.Icc 0 τ) t :=
    (hasDerivWithinAt_id t _).prodMk (hasDerivWithinAt_const t _ x)
  have cu : ContDiffOn ℝ ∞ (fun z : ℝ × R3 => u z.1 z.2 i) (Set.Icc 0 τ ×ˢ Set.univ) :=
    contDiffOn_pi.1 S.smooth_u i
  have m : ((t, x) : ℝ × R3) ∈ Set.Icc 0 τ ×ˢ (Set.univ : Set R3) :=
    ⟨⟨ht, htτ.le⟩, Set.mem_univ _⟩
  have F := ((cu.differentiableOn (by simp)) _ m).hasFDerivWithinAt
  have h := (F.comp_hasDerivWithinAt t g fun s (hs : s ∈ Set.Icc 0 τ) => Set.mk_mem_prod hs (Set.mem_univ x)).differentiableWithinAt
  refine h.mono_of_mem_nhdsWithin ?_
  rw [mem_nhdsWithin_iff_exists_mem_nhds_inter]
  exact ⟨Iio τ, Iio_mem_nhds htτ, fun s hs => ⟨hs.2, hs.1.le⟩⟩

/-- time translation -/
lemma IsSolutionOn.shift {ν τ : ℝ} {u0 : R3 → R3} {u : ℝ → R3 → R3} {P : ℝ → R3 → ℝ}
    (S : IsSolutionOn ν u0 u P τ) {T : ℝ} (T0 : 0 ≤ T) :
    IsSolutionOn ν (u T) (fun s => u (T + s)) (fun s => P (T + s)) (τ - T) := by
  set A : ℝ × R3 → ℝ × R3 := fun z => (T + z.1, z.2) with hA
  have As : ContDiff ℝ ∞ A := (contDiff_const.add contDiff_fst).prodMk contDiff_snd
  have mem : ∀ s ∈ Icc 0 (τ - T), T + s ∈ Icc 0 τ := fun s hs =>
    ⟨by linarith [hs.1], by linarith [hs.2]⟩
  have maps : Set.MapsTo A (Set.Icc 0 (τ - T) ×ˢ Set.univ) (Set.Icc 0 τ ×ˢ Set.univ) :=
    fun z hz => ⟨mem _ hz.1, Set.mem_univ _⟩
  refine ⟨S.smooth_u.comp As.contDiffOn maps, S.smooth_P.comp As.contDiffOn maps,
    fun s hs => S.periodic_u _ (mem s hs), fun s hs => S.periodic_P _ (mem s hs),
    fun x => by simp only [add_zero], fun s hs => S.divfree _ (mem s hs), fun s hs hsτ x i => ?_⟩
  have M := S.momentum (T + s) (by linarith) (by linarith) x i
  have inner : HasDerivWithinAt (fun r : ℝ => T + r) 1 (Set.Ici 0) s :=
    (hasDerivWithinAt_id s (Set.Ici 0)).const_add T
  have c := (S.diff_t (t := T + s) (by linarith) (by linarith) x i).hasDerivWithinAt.comp s inner
    fun r (hr : 0 ≤ r) => show (0:ℝ) ≤ T + r by linarith
  have d : derivWithin (fun r => u (T + r) x i) (Set.Ici 0) s
      = derivWithin (fun r => u r x i) (Set.Ici 0) (T + s) := by
    refine (c.derivWithin (uniqueDiffOn_Ici 0 s hs)).trans ?_
    rw [mul_one]
  rw [d]
  exact M

lemma pd_sub_const (f : R3 → ℝ) (c : ℝ) (i : Fin 3) (x : R3) :
    pd i (fun y => f y - c) x = pd i f x := by
  unfold pd; rw [fderiv_sub_const]

lemma eq_of_pd (f g : R3 → ℝ) (hf : Differentiable ℝ f) (hg : Differentiable ℝ g)
    (h : ∀ x i, pd i f x = pd i g x) (x : R3) : f x - f 0 = g x - g 0 := by
  have z : ∀ y, fderiv ℝ (f - g) y = 0 := by
    intro y
    have e : fderiv ℝ f y = fderiv ℝ g y := by
      refine ContinuousLinearMap.coe_injective ((Pi.basisFun ℝ (Fin 3)).ext fun i => ?_)
      simp only [Pi.basisFun_apply]
      exact h y i
    rw [fderiv_sub (hf y) (hg y), e, sub_self]
  have := is_const_of_fderiv_eq_zero (hf.sub hg) z x 0
  simp only [Pi.sub_apply] at this
  linarith

/-- **Continuation.** A solution on a finite window which gets below the threshold extends to a
global smooth solution. -/
theorem continuation (ν : ℝ) (hν : 0 < ν) (u0 : R3 → R3) (u : ℝ → R3 → R3) (P : ℝ → R3 → ℝ)
    (τ : ℝ) (S : IsSolutionOn ν u0 u P τ) (T : ℝ) (T0 : 0 ≤ T) (Tτ : T < τ)
    (small : 47 / 125 * critNorm (u T) < ν) : ∃ w R, IsSolution ν u0 w R := by
  have Tm : T ∈ Icc 0 τ := ⟨T0, Tτ.le⟩
  have D : SmoothDatum (u T) := ⟨S.cd_u Tm, S.periodic_u T Tm, S.divfree T Tm⟩
  obtain ⟨v, Q, V⟩ := navierStokes_small ν hν (u T) D small
  have sh := S.shift T0
  -- agreement on the overlap
  have uv : ∀ s, 0 ≤ s → s < τ - T → u (T + s) = v s := fun s hs hsτ =>
    uniqueness_window ν hν (τ - T) (u T) _ v _ Q sh (V.on _) s hs hsτ
  have vslice : ∀ s, 0 ≤ s → ∀ i, ContDiff ℝ ∞ fun y => v s y i := fun s hs i =>
    contDiff_pi.1 ((V.on s).cd_u ⟨hs, le_rfl⟩) i
  have Qslice : ∀ s, 0 ≤ s → ContDiff ℝ ∞ fun y => Q s y := fun s hs =>
    (V.on s).cd_P ⟨hs, le_rfl⟩
  have PQ : ∀ s, 0 ≤ s → s < τ - T → ∀ x, P (T + s) x - P (T + s) 0 = Q s x - Q s 0 := by
    intro s hs hsτ x
    have m : T + s ∈ Icc 0 τ := ⟨by linarith, by linarith⟩
    refine eq_of_pd (P (T + s)) (Q s) ((S.cd_P m).differentiable (by simp))
      ((Qslice s hs).differentiable (by simp)) (fun y i => ?_) x
    have d : derivWithin (fun r => u (T + r) y i) (Set.Ici 0) s
        = derivWithin (fun r => v r y i) (Set.Ici 0) s := by
      refine Filter.EventuallyEq.derivWithin_eq ?_ (by rw [uv s hs hsτ])
      have : Iio (τ - T) ∈ 𝓝[Set.Ici 0] s := mem_nhdsWithin_of_mem_nhds (Iio_mem_nhds hsτ)
      filter_upwards [this, self_mem_nhdsWithin] with r (hr : r < τ - T) (hr0 : 0 ≤ r)
      rw [uv r hr0 hr]
    have a := sh.momentum s hs hsτ y i
    have b := V.momentum s hs y i
    rw [d, uv s hs hsτ] at a
    linarith
  set w : ℝ → R3 → R3 := fun t => if t ≤ T then u t else v (t - T) with hw
  set R : ℝ → R3 → ℝ := fun t x =>
    if t ≤ T then P t x - P t 0 else Q (t - T) x - Q (t - T) 0 with hR
  have wU : ∀ t, 0 ≤ t → t < τ → w t = u t ∧ R t = fun x => P t x - P t 0 := by
    intro t ht htτ
    by_cases h : t ≤ T
    · exact ⟨by simp only [hw, ite_eq_left h], by funext x; simp only [hR, ite_eq_left h]⟩
    have a : 0 ≤ t - T := by linarith
    have b : t - T < τ - T := by linarith
    have e : T + (t - T) = t := by ring
    refine ⟨?_, funext fun x => ?_⟩
    · simp only [hw, ite_eq_right h]
      rw [← uv _ a b, e]
    · simp only [hR, ite_eq_right h]
      rw [← PQ _ a b x, e]
  have wV : ∀ t, T ≤ t → w t = v (t - T) ∧ R t = fun x => Q (t - T) x - Q (t - T) 0 := by
    intro t ht
    rcases ht.lt_or_eq with h | h
    · exact ⟨by simp only [hw, ite_eq_right (not_le.2 h)],
        by funext x; simp only [hR, ite_eq_right (not_le.2 h)]⟩
    subst h
    have v0 : v 0 = u T := funext V.init
    refine ⟨by simp only [hw, ite_eq_left le_rfl, sub_self, v0], funext fun x => ?_⟩
    have := PQ 0 le_rfl (by linarith) x
    rw [add_zero] at this
    simp only [hR, ite_eq_left le_rfl, sub_self, this]
  -- smoothness of a glued field
  have glue : ∀ {E : Type} [NormedAddCommGroup E] [NormedSpace ℝ E] (W f g : ℝ × R3 → E),
      ContDiffOn ℝ ∞ f (Set.Icc 0 τ ×ˢ Set.univ) → ContDiffOn ℝ ∞ g (Set.Ici 0 ×ˢ Set.univ) →
      (∀ z : ℝ × R3, 0 ≤ z.1 → z.1 < τ → W z = f z) →
      (∀ z : ℝ × R3, T ≤ z.1 → W z = g (z.1 - T, z.2)) →
      ContDiffOn ℝ ∞ W (Set.Ici 0 ×ˢ Set.univ) := by
    intro E _ _ W f g cf cg ef eg z hz
    have z0 : 0 ≤ z.1 := hz.1
    by_cases h : z.1 ≤ T
    · have zτ : z.1 < τ := lt_of_le_of_lt h Tτ
      have nb : {y : ℝ × R3 | y.1 < τ} ∈ 𝓝 z :=
        (isOpen_lt continuous_fst continuous_const).mem_nhds zτ
      have m : Set.Icc 0 τ ×ˢ Set.univ ∈ 𝓝[Set.Ici 0 ×ˢ (Set.univ : Set R3)] z := by
        rw [mem_nhdsWithin_iff_exists_mem_nhds_inter]
        exact ⟨_, nb, fun y hy => ⟨⟨hy.2.1, le_of_lt hy.1⟩, Set.mem_univ _⟩⟩
      have c : ContDiffWithinAt ℝ ∞ f (Set.Ici 0 ×ˢ Set.univ) z :=
        (cf z ⟨⟨z0, zτ.le⟩, Set.mem_univ _⟩).mono_of_mem_nhdsWithin m
      refine c.congr_of_eventuallyEq ?_ (ef z z0 zτ)
      filter_upwards [mem_nhdsWithin_of_mem_nhds nb, self_mem_nhdsWithin] with y hy hy0
      exact ef y hy0.1 hy
    · have zT : T < z.1 := not_le.1 h
      have nb : {y : ℝ × R3 | T < y.1} ∈ 𝓝 z :=
        (isOpen_lt continuous_const continuous_fst).mem_nhds zT
      have nb' : (Set.Ici T ×ˢ Set.univ : Set (ℝ × R3)) ∈ 𝓝 z :=
        Filter.mem_of_superset nb fun y (hy : T < y.1) => ⟨le_of_lt hy, Set.mem_univ _⟩
      set B : ℝ × R3 → ℝ × R3 := fun y => (y.1 - T, y.2) with hB
      have Bs : ContDiff ℝ ∞ B := (contDiff_fst.sub contDiff_const).prodMk contDiff_snd
      have c : ContDiffOn ℝ ∞ (g ∘ B) (Set.Ici T ×ˢ Set.univ) :=
        cg.comp Bs.contDiffOn fun y hy =>
          ⟨show (0:ℝ) ≤ y.1 - T from sub_nonneg.2 hy.1, Set.mem_univ _⟩
      have ca := (c.contDiffAt nb').contDiffWithinAt (s := Set.Ici 0 ×ˢ (Set.univ : Set R3))
      refine ca.congr_of_eventuallyEq ?_ (eg z zT.le)
      filter_upwards [mem_nhdsWithin_of_mem_nhds nb] with y hy
      exact eg y (le_of_lt hy)
  have su : ContDiffOn ℝ ∞ (fun z : ℝ × R3 => w z.1 z.2) (Set.Ici 0 ×ˢ Set.univ) :=
    glue _ (fun z => u z.1 z.2) (fun z => v z.1 z.2) S.smooth_u V.smooth_u
      (fun z z0 zτ => by rw [(wU z.1 z0 zτ).1]) (fun z zT => by rw [(wV z.1 zT).1])
  have sP : ContDiffOn ℝ ∞ (fun z : ℝ × R3 => R z.1 z.2) (Set.Ici 0 ×ˢ Set.univ) := by
    have p0 : ContDiffOn ℝ ∞ (fun z : ℝ × R3 => P z.1 z.2 - P z.1 0) (Set.Icc 0 τ ×ˢ Set.univ) :=
      S.smooth_P.sub (S.smooth_P.comp (contDiff_fst.prodMk contDiff_const).contDiffOn
        fun z hz => ⟨hz.1, Set.mem_univ _⟩)
    have q0 : ContDiffOn ℝ ∞ (fun z : ℝ × R3 => Q z.1 z.2 - Q z.1 0) (Set.Ici 0 ×ˢ Set.univ) :=
      V.smooth_P.sub (V.smooth_P.comp (contDiff_fst.prodMk contDiff_const).contDiffOn
        fun z hz => ⟨hz.1, Set.mem_univ _⟩)
    exact glue _ _ _ p0 q0 (fun z z0 zτ => by rw [(wU z.1 z0 zτ).2])
      (fun z zT => by rw [(wV z.1 zT).2])
  refine ⟨w, R, ⟨su, sP, ?_, ?_, ?_, ?_, ?_⟩⟩
  · intro t ht x j
    by_cases h : t < τ
    · rw [(wU t ht h).1]; exact S.periodic_u t ⟨ht, h.le⟩ x j
    · have a : T ≤ t := by linarith [not_lt.1 h]
      rw [(wV t a).1]; exact V.periodic_u _ (sub_nonneg.2 a) x j
  · intro t ht x j
    by_cases h : t < τ
    · rw [(wU t ht h).2]
      simp only [S.periodic_P t ⟨ht, h.le⟩ x j]
    · have a : T ≤ t := by linarith [not_lt.1 h]
      rw [(wV t a).2]
      simp only [V.periodic_P _ (sub_nonneg.2 a) x j]
  · intro x
    rw [(wU 0 le_rfl (lt_of_le_of_lt T0 Tτ)).1, S.init]
  · intro t ht x
    by_cases h : t < τ
    · rw [(wU t ht h).1]; exact S.divfree t ⟨ht, h.le⟩ x
    · have a : T ≤ t := by linarith [not_lt.1 h]
      rw [(wV t a).1]; exact V.divfree _ (sub_nonneg.2 a) x
  · intro t ht x i
    by_cases h : t < τ
    · have d : derivWithin (fun s => w s x i) (Set.Ici 0) t
          = derivWithin (fun s => u s x i) (Set.Ici 0) t := by
        refine Filter.EventuallyEq.derivWithin_eq ?_ (by rw [(wU t ht h).1])
        have : Iio τ ∈ 𝓝[Set.Ici 0] t := mem_nhdsWithin_of_mem_nhds (Iio_mem_nhds h)
        filter_upwards [this, self_mem_nhdsWithin] with s (hs : s < τ) (hs0 : 0 ≤ s)
        rw [(wU s hs0 hs).1]
      rw [d, (wU t ht h).1, (wU t ht h).2, pd_sub_const]
      exact S.momentum t ht h x i
    · have a : T < t := lt_of_lt_of_le Tτ (not_lt.1 h)
      have s0 : 0 < t - T := sub_pos.2 a
      have t0 : 0 < t := lt_of_le_of_lt T0 a
      have d : derivWithin (fun s => w s x i) (Set.Ici 0) t
          = derivWithin (fun s => v s x i) (Set.Ici 0) (t - T) := by
        rw [derivWithin_of_mem_nhds (Ici_mem_nhds t0), derivWithin_of_mem_nhds (Ici_mem_nhds s0),
          ← deriv_comp_sub_const (f := fun s => v s x i)]
        refine Filter.EventuallyEq.deriv_eq ?_
        filter_upwards [Ioi_mem_nhds a] with s (hs : T < s)
        rw [(wV s hs.le).1]
      rw [d, (wV t a.le).1, (wV t a.le).2, pd_sub_const]
      exact V.momentum _ s0.le x i

end

end NS

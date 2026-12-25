import NS.Physical

/-!
# Statement (B) with period `1`, exactly as in Fefferman's problem description

The scaling `u(t,x) = λ v(λ²t, λx)`, `P(t,x) = λ² Q(λ²t, λx)` keeps the viscosity and turns
period `2π` into period `1` when `λ = 2π`.
-/

namespace NS

open Finset
open scoped ContDiff

noncomputable section

structure SmoothDatum1 (u0 : R3 → R3) : Prop where
  smooth : ContDiff ℝ ∞ u0
  periodic : ∀ x j, u0 (x + Pi.single j 1) = u0 x
  divfree : ∀ x, ∑ i, pd i (fun y => u0 y i) x = 0

structure IsSolution1 (ν : ℝ) (u0 : R3 → R3) (u : ℝ → R3 → R3) (P : ℝ → R3 → ℝ) : Prop where
  smooth_u : ContDiffOn ℝ ∞ (fun z : ℝ × R3 => u z.1 z.2) (Set.Ici 0 ×ˢ Set.univ)
  smooth_P : ContDiffOn ℝ ∞ (fun z : ℝ × R3 => P z.1 z.2) (Set.Ici 0 ×ˢ Set.univ)
  periodic_u : ∀ t, 0 ≤ t → ∀ x j, u t (x + Pi.single j 1) = u t x
  periodic_P : ∀ t, 0 ≤ t → ∀ x j, P t (x + Pi.single j 1) = P t x
  init : ∀ x, u 0 x = u0 x
  divfree : ∀ t, 0 ≤ t → ∀ x, ∑ i, pd i (fun y => u t y i) x = 0
  momentum : ∀ t, 0 ≤ t → ∀ x i,
    derivWithin (fun s => u s x i) (Set.Ici 0) t + ∑ j, u t x j * pd j (fun y => u t y i) x
      = ν * ∑ j, pd j (pd j (fun y => u t y i)) x - pd i (P t) x

/-- **Clay statement (B)** (period `1`, zero force). Open; not proved in this repository. -/
def FeffermanB1 : Prop :=
  ∀ ν : ℝ, 0 < ν → ∀ u0 : R3 → R3, SmoothDatum1 u0 → ∃ u P, IsSolution1 ν u0 u P

lemma pd_scale (f : R3 → ℝ) (c l : ℝ) (j : Fin 3) (x : R3) (hf : Differentiable ℝ f) :
    pd j (fun y => c * f (l • y)) x = c * l * pd j f (l • x) := by
  unfold pd
  have h : HasFDerivAt (fun y => c * f (l • y))
      (c • (fderiv ℝ f (l • x)).comp (l • ContinuousLinearMap.id ℝ R3)) x :=
    (((hf (l • x)).hasFDerivAt).comp x ((hasFDerivAt_id x).const_smul l)).const_mul c
  rw [h.fderiv]
  simp [mul_assoc]

lemma smul_single (l : ℝ) (x : R3) (j : Fin 3) (a : ℝ) :
    l • (x + Pi.single j a) = l • x + Pi.single j (l * a) := by
  rw [smul_add, ← Pi.single_smul]; rfl

def v2pi (u0 : R3 → R3) : R3 → R3 := fun x => (2 * Real.pi)⁻¹ • u0 ((2 * Real.pi)⁻¹ • x)

lemma v2pi_datum {u0 : R3 → R3} (h : SmoothDatum1 u0) : SmoothDatum (v2pi u0) := by
  set l := 2 * Real.pi with hl
  have l0 : l ≠ 0 := by positivity
  have d : ∀ i, Differentiable ℝ fun y => u0 y i := fun i =>
    (contDiff_pi.1 h.smooth i).differentiable (by simp)
  refine ⟨(h.smooth.comp (contDiff_const_smul l⁻¹)).const_smul l⁻¹, fun x j => ?_, fun x => ?_⟩
  · unfold v2pi
    rw [← hl, smul_single, inv_mul_cancel₀ l0, h.periodic]
  · have e : ∀ i, pd i (fun y => v2pi u0 y i) x
        = l⁻¹ * l⁻¹ * pd i (fun y => u0 y i) (l⁻¹ • x) := fun i =>
      pd_scale (fun y => u0 y i) l⁻¹ l⁻¹ i x (d i)
    simp only [e, ← mul_sum, h.divfree, mul_zero]

lemma derivWithin_scale (g : ℝ → ℝ) (a k t : ℝ) (hk : 0 ≤ k) (ht : 0 ≤ t)
    (hg : DifferentiableWithinAt ℝ g (Set.Ici 0) (k * t)) :
    derivWithin (fun r => a * g (k * r)) (Set.Ici 0) t = a * k * derivWithin g (Set.Ici 0) (k * t) := by
  have inner : HasDerivWithinAt (fun r : ℝ => k * r) k (Set.Ici 0) t := by
    simpa using (hasDerivWithinAt_id t (Set.Ici 0)).const_mul k
  have c := (hg.hasDerivWithinAt.comp t inner fun r hr => mul_nonneg hk hr).const_mul a
  refine (c.derivWithin (uniqueDiffOn_Ici 0 t ht)).trans ?_
  ring

attribute [local irreducible] pd

/-- rescaling a `2π`-periodic solution to a `1`-periodic one, same viscosity -/
lemma IsSolution.rescale {ν : ℝ} {u0 : R3 → R3} (h0 : SmoothDatum1 u0) {v : ℝ → R3 → R3}
    {Q : ℝ → R3 → ℝ} (S : IsSolution ν (v2pi u0) v Q) :
    ∃ u P, IsSolution1 ν u0 u P := by
  obtain ⟨l, hl⟩ : ∃ l : ℝ, l = 2 * Real.pi := ⟨_, rfl⟩
  have lp : 0 < l := hl ▸ by positivity
  have l0 : l ≠ 0 := lp.ne'
  set A : ℝ × R3 → ℝ × R3 := fun z => (l ^ 2 * z.1, l • z.2) with hA
  have As : ContDiff ℝ ∞ A := (contDiff_const.mul contDiff_fst).prodMk (contDiff_snd.const_smul l)
  have maps : Set.MapsTo A (Set.Ici 0 ×ˢ Set.univ) (Set.Ici 0 ×ˢ Set.univ) := fun z hz =>
    ⟨mul_nonneg (sq_nonneg l) hz.1, Set.mem_univ _⟩
  have tl : ∀ t : ℝ, 0 ≤ t → 0 ≤ l ^ 2 * t := fun t ht => mul_nonneg (sq_nonneg l) ht
  have mem : ∀ t, 0 ≤ t → ∀ y : R3, ((t, y) : ℝ × R3) ∈ Set.Ici (0:ℝ) ×ˢ (Set.univ : Set R3) :=
    fun t ht y => ⟨ht, Set.mem_univ _⟩
  have sl : ∀ t, 0 ≤ t → ContDiff ℝ ∞ fun y => v t y := by
    intro t ht
    rw [← contDiffOn_univ]
    exact S.smooth_u.comp (contDiff_const.prodMk contDiff_id).contDiffOn fun y _ => mem t ht y
  have slP : ∀ t, 0 ≤ t → ContDiff ℝ ∞ fun y => Q t y := by
    intro t ht
    rw [← contDiffOn_univ]
    exact S.smooth_P.comp (contDiff_const.prodMk contDiff_id).contDiffOn fun y _ => mem t ht y
  have d1 : ∀ t, 0 ≤ t → ∀ i, ContDiff ℝ ∞ fun y => v t y i := fun t ht i =>
    contDiff_pi.1 (sl t ht) i
  have d2 : ∀ t, 0 ≤ t → ∀ i j, Differentiable ℝ (pd j fun y => v t y i) := by
    intro t ht i j
    have : ContDiff ℝ ∞ (pd j fun y => v t y i) := by
      unfold pd
      exact ((d1 t ht i).fderiv_right (m := ∞) (by simp)).clm_apply contDiff_const
    exact this.differentiable (by simp)
  have p1 : ∀ t, 0 ≤ t → ∀ i j x, pd j (fun y => l * v t (l • y) i) x
      = l * l * pd j (fun y => v t y i) (l • x) := fun t ht i j x =>
    pd_scale (fun y => v t y i) l l j x ((d1 t ht i).differentiable (by simp))
  refine ⟨fun t x => l • v (l ^ 2 * t) (l • x), fun t x => l ^ 2 * Q (l ^ 2 * t) (l • x),
    ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · exact (S.smooth_u.comp As.contDiffOn maps).const_smul l
  · exact contDiffOn_const.mul (S.smooth_P.comp As.contDiffOn maps)
  · intro t ht x j
    have h := S.periodic_u _ (tl t ht) (l • x) j
    rw [← hl] at h
    simp only [smul_single, mul_one, h]
  · intro t ht x j
    have h := S.periodic_P _ (tl t ht) (l • x) j
    rw [← hl] at h
    simp only [smul_single, mul_one, h]
  · intro x
    simp only [mul_zero, S.init, v2pi, ← hl]
    rw [smul_smul, inv_smul_smul₀ l0, mul_inv_cancel₀ l0, one_smul]
  · intro t ht x
    simp only [Pi.smul_apply, smul_eq_mul, p1 _ (tl t ht), ← mul_sum,
      S.divfree _ (tl t ht), mul_zero]
  · intro t ht x i
    have T := tl t ht
    obtain ⟨s, hs⟩ : ∃ s, s = l ^ 2 * t := ⟨_, rfl⟩
    obtain ⟨y, hy⟩ : ∃ y : R3, y = l • x := ⟨_, rfl⟩
    rw [← hs] at T
    simp only [Pi.smul_apply, smul_eq_mul, ← hs, ← hy]
    have dt : derivWithin (fun r => l * v (l ^ 2 * r) y i) (Set.Ici 0) t
        = l * l ^ 2 * derivWithin (fun r => v r y i) (Set.Ici 0) s := by
      have dG : DifferentiableOn ℝ (fun z : ℝ × R3 => v z.1 z.2 i) (Set.Ici 0 ×ˢ Set.univ) :=
        (contDiffOn_pi.1 S.smooth_u i).differentiableOn (by simp)
      have dr : DifferentiableWithinAt ℝ (fun r => v r y i) (Set.Ici 0) s := by
        refine DifferentiableWithinAt.comp (g := fun z : ℝ × R3 => v z.1 z.2 i)
          (f := fun r : ℝ => (r, y)) s (dG _ (mem s T y)) ?_ fun r hr => mem r hr y
        exact differentiableWithinAt_id.prodMk (differentiableWithinAt_const y)
      rw [hs] at dr ⊢
      exact derivWithin_scale (fun r => v r y i) l (l ^ 2) t (sq_nonneg l) ht dr
    have lap : ∀ j, pd j (pd j fun z => l * v s (l • z) i) x
        = l * l * l * pd j (pd j fun z => v s z i) y := by
      intro j
      have e : pd j (fun z => l * v s (l • z) i)
          = fun z => (l * l) * pd j (fun w => v s w i) (l • z) := funext fun z => p1 s T i j z
      rw [e, hy]
      exact pd_scale _ (l * l) l j x (d2 s T i j)
    have gP : pd i (fun z => l ^ 2 * Q s (l • z)) x = l ^ 2 * l * pd i (Q s) y :=
      hy ▸ pd_scale (Q s) (l ^ 2) l i x ((slP s T).differentiable (by simp))
    have adv : ∑ j, l * v s y j * (l * l * pd j (fun w => v s w i) y)
        = l ^ 3 * ∑ j, v s y j * pd j (fun w => v s w i) y := by
      rw [mul_sum]; exact sum_congr rfl fun j _ => by ring
    simp only [dt, p1 s T, lap, gP, ← hy, ← mul_sum]
    rw [adv]
    have M := S.momentum s T y i
    linear_combination l ^ 3 * M

/-- **Statement (B), period `1`, for all data below the threshold.** -/
theorem feffermanB_small (ν : ℝ) (hν : 0 < ν) (u0 : R3 → R3) (h : SmoothDatum1 u0)
    (small : 47 / 125 * critNorm (v2pi u0) < ν) : ∃ u P, IsSolution1 ν u0 u P := by
  obtain ⟨v, Q, S⟩ := navierStokes_small ν hν (v2pi u0) (v2pi_datum h) small
  exact S.rescale h

/-! ## The hypotheses are satisfied by non-zero data -/

/-- the shear flow `u₀ = (0, sin 2πx₁, 0)` -/
def shear1 : R3 → R3 := fun x => Pi.single 1 (Real.sin (2 * Real.pi * x 0))

lemma shear1_datum : SmoothDatum1 shear1 := by
  have e : ∀ i, (fun y => shear1 y i)
      = fun y => if i = 1 then Real.sin (2 * Real.pi * y 0) else 0 := fun i => by
    funext y; simp [shear1, Pi.single_apply]
  have c : ContDiff ℝ ∞ fun y : R3 => Real.sin (2 * Real.pi * y 0) :=
    (contDiff_const.mul (contDiff_pi.1 contDiff_id (0 : Fin 3))).sin
  refine ⟨contDiff_pi.2 fun i => ?_, fun x j => ?_, fun x => ?_⟩
  · rw [e]; split_ifs
    · exact c
    · exact contDiff_const
  · have : Real.sin (2 * Real.pi * (x + Pi.single j 1 : R3) 0) = Real.sin (2 * Real.pi * x 0) := by
      by_cases hj : j = 0
      · subst hj
        rw [Pi.add_apply, Pi.single_eq_same, mul_add, mul_one, Real.sin_add_two_pi]
      · rw [Pi.add_apply, Pi.single_eq_of_ne (Ne.symm hj), add_zero]
    unfold shear1; rw [this]
  · have h1 : pd (1 : Fin 3) (fun y : R3 => Real.sin (2 * Real.pi * y 0)) x = 0 := by
      have h := (((hasFDerivAt_apply (0 : Fin 3) x).const_mul (2 * Real.pi)).sin :
        HasFDerivAt (fun y : R3 => Real.sin (2 * Real.pi * y 0)) _ x)
      unfold pd
      rw [h.fderiv]
      simp
    simp only [Fin.sum_univ_three, e]
    simp [h1]
    simp [pd]

lemma shear1_ne_zero : shear1 ≠ 0 := by
  intro h
  have := congrFun (congrFun h (Pi.single 0 (1/4))) 1
  have a : 2 * Real.pi * (1/4) = Real.pi / 2 := by ring
  simp only [shear1, Pi.single_eq_same, a, Real.sin_pi_div_two, Pi.zero_apply] at this
  exact one_ne_zero this

/-- statement (B) holds for the shear flow whenever the viscosity is large enough -/
example : ∃ ν0 : ℝ, ∀ ν, ν0 < ν → ∃ u P, IsSolution1 ν shear1 u P := by
  have c : 0 ≤ critNorm (v2pi shear1) :=
    tsum_nonneg fun p => div_nonneg (norm_nonneg _) (klen_nonneg _)
  refine ⟨47 / 125 * critNorm (v2pi shear1), fun ν hν => ?_⟩
  exact feffermanB_small ν (lt_of_le_of_lt (mul_nonneg (by norm_num) c) hν) _ shear1_datum hν

end

end NS

import NS.Energy

/-!
# Clay statement (B) as a finite-time statement

`feffermanB1_iff`: `FeffermanB1` (periodic Navier–Stokes, period `1`, zero force) holds **iff**
every smooth datum has a finite-window solution which gets below the `X⁻¹` threshold.
Neither side is proved here.
-/

namespace NS

open Finset
open scoped ContDiff

noncomputable section

attribute [local irreducible] pd

/-- rescaling a `1`-periodic solution to a `2π`-periodic one, same viscosity -/
lemma IsSolution1.unscale {ν : ℝ} {u0 : R3 → R3} {v : ℝ → R3 → R3}
    {Q : ℝ → R3 → ℝ} (S : IsSolution1 ν u0 v Q) :
    ∃ u P, IsSolution ν (v2pi u0) u P := by
  obtain ⟨l, hl⟩ : ∃ l : ℝ, l = (2 * Real.pi)⁻¹ := ⟨_, rfl⟩
  have lp : 0 < l := hl ▸ by positivity
  have l2 : l * (2 * Real.pi) = 1 := by rw [hl]; exact inv_mul_cancel₀ (by positivity)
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
    simp only [smul_single, l2, h]
  · intro t ht x j
    have h := S.periodic_P _ (tl t ht) (l • x) j
    simp only [smul_single, l2, h]
  · intro x
    simp only [mul_zero, S.init, v2pi, ← hl]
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

/-- the finite-time property of one datum -/
def ReachesSmall (ν : ℝ) (u0 : R3 → R3) : Prop :=
  ∃ τ u P, IsSolutionOn ν u0 u P τ ∧ ∃ T, 0 ≤ T ∧ T < τ ∧ 47 / 125 * critNorm (u T) < ν

/-- **Clay (B) is equivalent to a finite-time statement.** -/
theorem feffermanB1_iff : FeffermanB1 ↔
    ∀ ν : ℝ, 0 < ν → ∀ u0 : R3 → R3, SmoothDatum1 u0 → ReachesSmall ν (v2pi u0) := by
  constructor
  · intro H ν hν u0 h0
    obtain ⟨u, P, S⟩ := H ν hν u0 h0
    obtain ⟨v, Q, V⟩ := S.unscale
    exact (global_iff_reaches_small ν hν (v2pi u0)).1 ⟨v, Q, V⟩
  · intro H ν hν u0 h0
    obtain ⟨u, P, S⟩ := (global_iff_reaches_small ν hν (v2pi u0)).2 (H ν hν u0 h0)
    exact IsSolution.rescale h0 S

end

end NS

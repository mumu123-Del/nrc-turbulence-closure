import NS.ClayReduction

/-!
# Bridge: an unforced periodic breakdown refutes this repository's `FeffermanB1`

The definitions in namespace `Breakdown` are transcribed from `lean/Challenge.lean` of
<https://github.com/tristanbuckmaster/navier-stokes> (commit `ad53419`, L. Alpöge and
T. Buckmaster).  Their theorem `breakdown_on_torus` derives `BreakdownOnTorus` from the existence
of a self-similar profile.  **Neither that theorem nor the existence of a profile is checked here.**
`BreakdownOnTorus` appears below only as a hypothesis.

What is proved here:
* `not_feffermanB1_of_torus_breakdown` : `BreakdownOnTorus → ¬ NS.FeffermanB1`;
* `no_solution_imp_large` : a datum without a global solution is above the small-data threshold;
* `stays_large` : no finite-window solution from such a datum ever drops below the threshold.
-/

open scoped ContDiff

noncomputable section

namespace Breakdown

abbrev Space := EuclideanSpace ℝ (Fin 3)

def unitVector (i : Fin 3) : Space := EuclideanSpace.single i 1

def divergenceAt (v : Space → Space) (x : Space) : ℝ :=
  ∑ i : Fin 3, (fderiv ℝ v x (unitVector i)) i

def sumSecondPartialsAt (v : Space → Space) (x : Space) : Space :=
  ∑ i : Fin 3, iteratedFDeriv ℝ 2 v x ![unitVector i, unitVector i]

def gradientAt (p : Space → ℝ) (x : Space) : Space :=
  ∑ i : Fin 3, fderiv ℝ p x (unitVector i) • unitVector i

def advectionAt (v : Space → Space) (x : Space) : Space :=
  fderiv ℝ v x (v x)

structure IsSmoothSolution (ν : ℝ) (u₀ : Space → Space)
    (u : ℝ → Space → Space) (p : ℝ → Space → ℝ) : Prop where
  smooth_velocity :
    ContDiffOn ℝ ∞ (fun z : ℝ × Space => u z.1 z.2) (Set.Ici 0 ×ˢ Set.univ)
  smooth_pressure : ContDiffOn ℝ ∞ (fun z : ℝ × Space => p z.1 z.2) (Set.Ici 0 ×ˢ Set.univ)
  initial : ∀ x, u 0 x = u₀ x
  momentum : ∀ t > 0, ∀ x,
    deriv (fun τ => u τ x) t + advectionAt (u t) x
      = ν • sumSecondPartialsAt (u t) x - gradientAt (p t) x
  incompressible : ∀ t > 0, ∀ x, divergenceAt (u t) x = 0

def BreakdownOnTorus : Prop :=
  ∀ ν > 0, ∃ u₀ : Space → Space, ContDiff ℝ ∞ u₀ ∧
    (∀ i x, u₀ (x + unitVector i) = u₀ x) ∧ (∀ x, divergenceAt u₀ x = 0) ∧
    ¬ ∃ (u : ℝ → Space → Space) (p : ℝ → Space → ℝ), IsSmoothSolution ν u₀ u p ∧
      ∀ t ≥ 0, ∀ i x, u t (x + unitVector i) = u t x

end Breakdown

namespace NS.Bridge

open Breakdown Finset

/-- the identification of `EuclideanSpace ℝ (Fin 3)` with `Fin 3 → ℝ` -/
def e : Space ≃L[ℝ] R3 := EuclideanSpace.equiv (Fin 3) ℝ

lemma e_apply (x : Space) (i : Fin 3) : e x i = x i := rfl

lemma e_symm_apply (y : R3) (i : Fin 3) : (e.symm y) i = y i := rfl

lemma e_unit (i : Fin 3) : e (unitVector i) = Pi.single i 1 := by
  funext j
  rw [e_apply]
  simp [unitVector, Pi.single_apply]

/-- transport a field on `ℝ³` to the Euclidean space -/
def pull (w : R3 → R3) : Space → Space := fun x => e.symm (w (e x))

lemma contDiff_pull {w : R3 → R3} (hw : ContDiff ℝ ∞ w) : ContDiff ℝ ∞ (pull w) :=
  e.symm.contDiff.comp (hw.comp e.contDiff)

lemma fderiv_pull (w : R3 → R3) (hw : Differentiable ℝ w) (x v : Space) (i : Fin 3) :
    (fderiv ℝ (pull w) x v) i = fderiv ℝ (fun y => w y i) (e x) (e v) := by
  have h : HasFDerivAt (pull w)
      ((e.symm : R3 →L[ℝ] Space).comp ((fderiv ℝ w (e x)).comp (e : Space →L[ℝ] R3))) x :=
    (e.symm : R3 →L[ℝ] Space).hasFDerivAt.comp x
      ((hw (e x)).hasFDerivAt.comp x (e : Space →L[ℝ] R3).hasFDerivAt)
  have hi : HasFDerivAt (fun y => w y i)
      ((ContinuousLinearMap.proj i).comp (fderiv ℝ w (e x))) (e x) :=
    (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 3 => ℝ) i).hasFDerivAt.comp (e x)
      (hw (e x)).hasFDerivAt
  rw [h.fderiv, hi.fderiv]
  rfl

lemma fderiv_pull_unit (w : R3 → R3) (hw : Differentiable ℝ w) (x : Space) (i j : Fin 3) :
    (fderiv ℝ (pull w) x (unitVector j)) i = pd j (fun y => w y i) (e x) := by
  rw [fderiv_pull w hw, e_unit]; rfl

lemma div_pull (w : R3 → R3) (hw : Differentiable ℝ w) (x : Space) :
    divergenceAt (pull w) x = ∑ i, pd i (fun y => w y i) (e x) := by
  unfold divergenceAt
  exact sum_congr rfl fun i _ => fderiv_pull_unit w hw x i i

lemma adv_pull (w : R3 → R3) (hw : Differentiable ℝ w) (x : Space) (i : Fin 3) :
    (advectionAt (pull w) x) i = ∑ j, w (e x) j * pd j (fun y => w y i) (e x) := by
  unfold advectionAt
  rw [fderiv_pull w hw]
  have h : e (pull w x) = ∑ j, w (e x) j • (Pi.single j 1 : R3) := by
    unfold pull
    rw [e.apply_symm_apply]
    funext k
    simp [Finset.sum_apply, Pi.single_apply]
  rw [h, map_sum]
  refine sum_congr rfl fun j _ => ?_
  rw [map_smul, smul_eq_mul]
  rfl

/-- the `j`-th partial derivative of the pulled-back field is the pull-back of the partials -/
lemma fderiv_pull_dir (w : R3 → R3) (hw : Differentiable ℝ w) (j : Fin 3) :
    (fun x => fderiv ℝ (pull w) x (unitVector j))
      = pull (fun y i => pd j (fun z => w z i) y) := by
  funext x
  ext i
  rw [fderiv_pull_unit w hw]
  rfl

lemma contDiff_pd {f : R3 → ℝ} (hf : ContDiff ℝ ∞ f) (j : Fin 3) :
    ContDiff ℝ ∞ (fun x => pd j f x) := by
  unfold pd
  exact (hf.fderiv_right (m := ∞) (by simp)).clm_apply contDiff_const

lemma lap_pull (w : R3 → R3) (hw : ContDiff ℝ ∞ w) (x : Space) (i : Fin 3) :
    (sumSecondPartialsAt (pull w) x) i
      = ∑ j, pd j (pd j (fun y => w y i)) (e x) := by
  have dw : Differentiable ℝ w := hw.differentiable (by simp)
  have key : ∀ j, iteratedFDeriv ℝ 2 (pull w) x ![unitVector j, unitVector j]
      = fderiv ℝ (pull (fun y i => pd j (fun z => w z i) y)) x (unitVector j) := by
    intro j
    rw [iteratedFDeriv_two_apply, ← fderiv_pull_dir w dw j]
    have d2 : DifferentiableAt ℝ (fderiv ℝ (pull w)) x :=
      (((contDiff_pull hw).fderiv_right (m := ∞) (by simp)).differentiable (by simp)) x
    rw [fderiv_clm_apply d2 (differentiableAt_const _)]
    simp
  have dp : ∀ j, Differentiable ℝ (fun y (i : Fin 3) => pd j (fun z => w z i) y) := fun j =>
    (contDiff_pi.2 fun i => contDiff_pd (contDiff_pi.1 hw i) j).differentiable (by simp)
  have : (sumSecondPartialsAt (pull w) x) i
      = ∑ j, (iteratedFDeriv ℝ 2 (pull w) x ![unitVector j, unitVector j]) i := by
    unfold sumSecondPartialsAt
    simp
  rw [this]
  refine sum_congr rfl fun j _ => ?_
  rw [key j, fderiv_pull_unit _ (dp j)]

lemma grad_apply (q : R3 → ℝ) (hq : Differentiable ℝ q) (x : Space) (i : Fin 3) :
    (gradientAt (fun y => q (e y)) x) i = pd i q (e x) := by
  have h : HasFDerivAt (fun y => q (e y)) ((fderiv ℝ q (e x)).comp (e : Space →L[ℝ] R3)) x :=
    (hq (e x)).hasFDerivAt.comp x (e : Space →L[ℝ] R3).hasFDerivAt
  have hc : ∀ j, fderiv ℝ (fun y => q (e y)) x (unitVector j) = pd j q (e x) := by
    intro j
    rw [h.fderiv]
    show fderiv ℝ q (e x) (e (unitVector j)) = _
    rw [e_unit]; rfl
  unfold gradientAt
  simp only [hc]
  simp [unitVector, Pi.single_apply]

/-- If every smooth datum has a solution at viscosity `ν`, then every admissible Euclidean datum
has a smooth periodic solution in the sense of the external statement file. -/
lemma solution_of_B (ν : ℝ) (u0 : Space → Space) (hsm : ContDiff ℝ ∞ u0)
    (hper : ∀ i x, u0 (x + unitVector i) = u0 x) (hdiv : ∀ x, divergenceAt u0 x = 0)
    (B : ∀ v0 : R3 → R3, SmoothDatum1 v0 → ∃ u P, IsSolution1 ν v0 u P) :
    ∃ (u : ℝ → Space → Space) (p : ℝ → Space → ℝ), IsSmoothSolution ν u0 u p ∧
      ∀ t ≥ 0, ∀ i x, u t (x + unitVector i) = u t x := by
  set v0 : R3 → R3 := fun y => e (u0 (e.symm y)) with hv0
  have hp : pull v0 = u0 := by
    funext x
    simp [pull, hv0]
  have sm0 : ContDiff ℝ ∞ v0 := e.contDiff.comp (hsm.comp e.symm.contDiff)
  have esym : ∀ (y : R3) (j : Fin 3), e.symm (y + Pi.single j 1) = e.symm y + unitVector j := by
    intro y j
    rw [map_add, ← e_unit, e.symm_apply_apply]
  have D : SmoothDatum1 v0 := by
    refine ⟨sm0, fun y j => ?_, fun y => ?_⟩
    · simp only [hv0, esym, hper]
    · have h := div_pull v0 (sm0.differentiable (by simp)) (e.symm y)
      rw [hp, hdiv, e.apply_symm_apply] at h
      exact h.symm
  obtain ⟨u, P, S⟩ := B v0 D
  refine ⟨fun t => pull (u t), fun t x => P t (e x), ?_, ?_⟩
  swap
  · intro t ht i x
    have : e (x + unitVector i) = e x + Pi.single i 1 := by rw [map_add, e_unit]
    simp only [pull, this, S.periodic_u t ht]
  have A : ContDiff ℝ ∞ (fun z : ℝ × Space => (z.1, e z.2)) :=
    contDiff_fst.prodMk (e.contDiff.comp contDiff_snd)
  have maps : Set.MapsTo (fun z : ℝ × Space => (z.1, e z.2))
      (Set.Ici 0 ×ˢ Set.univ) (Set.Ici 0 ×ˢ Set.univ) := fun z hz => ⟨hz.1, Set.mem_univ _⟩
  have mem : ∀ t, 0 ≤ t → ∀ y : R3, ((t, y) : ℝ × R3) ∈ Set.Ici (0:ℝ) ×ˢ (Set.univ : Set R3) :=
    fun t ht y => ⟨ht, Set.mem_univ _⟩
  have su : ∀ t, 0 ≤ t → ContDiff ℝ ∞ (u t) := fun t ht => by
    rw [← contDiffOn_univ]
    exact S.smooth_u.comp (contDiff_const.prodMk contDiff_id).contDiffOn fun y _ => mem t ht y
  have sP : ∀ t, 0 ≤ t → ContDiff ℝ ∞ (P t) := fun t ht => by
    rw [← contDiffOn_univ]
    exact S.smooth_P.comp (contDiff_const.prodMk contDiff_id).contDiffOn fun y _ => mem t ht y
  refine ⟨?_, ?_, ?_, ?_, ?_⟩
  · exact e.symm.contDiff.comp_contDiffOn (S.smooth_u.comp A.contDiffOn maps)
  · exact S.smooth_P.comp A.contDiffOn maps
  · intro x
    simp [pull, S.init, hv0]
  · intro t ht x
    have du : Differentiable ℝ (u t) := (su t ht.le).differentiable (by simp)
    have dP : Differentiable ℝ (P t) := (sP t ht.le).differentiable (by simp)
    -- time derivative
    have dt : HasDerivAt (fun τ => u τ (e x))
        (derivWithin (fun τ => u τ (e x)) (Set.Ici 0) t) t := by
      have line : ContDiffOn ℝ ∞ (fun τ => u τ (e x)) (Set.Ici 0) :=
        S.smooth_u.comp (contDiff_id.prodMk contDiff_const).contDiffOn
          fun τ hτ => mem τ hτ (e x)
      have hd := (line.differentiableOn (by simp)) t ht.le
      exact hd.hasDerivWithinAt.hasDerivAt (Ici_mem_nhds ht)
    have dU : deriv (fun τ => pull (u τ) x) t
        = e.symm (derivWithin (fun τ => u τ (e x)) (Set.Ici 0) t) :=
      ((e.symm : R3 →L[ℝ] Space).hasFDerivAt.comp_hasDerivAt t dt).deriv
    ext i
    have ci : (derivWithin (fun τ => u τ (e x)) (Set.Ici 0) t) i
        = derivWithin (fun τ => u τ (e x) i) (Set.Ici 0) t := by
      have hi : HasDerivAt (fun τ => u τ (e x) i)
          ((derivWithin (fun τ => u τ (e x)) (Set.Ici 0) t) i) t := (hasDerivAt_pi.1 dt) i
      exact (hi.hasDerivWithinAt.derivWithin (uniqueDiffOn_Ici 0 t ht.le)).symm
    have m := S.momentum t ht.le (e x) i
    rw [dU]
    simp only [PiLp.add_apply, PiLp.sub_apply, PiLp.smul_apply, smul_eq_mul]
    rw [adv_pull _ du, lap_pull _ (su t ht.le), grad_apply _ dP, e_symm_apply, ci]
    exact m
  · intro t ht x
    rw [div_pull _ ((su t ht.le).differentiable (by simp))]
    exact S.divfree t ht.le (e x)

/-- **The bridge.** An unforced breakdown on the unit torus, in the sense of Alpöge–Buckmaster's
statement file, refutes this repository's formulation of Clay statement (B). -/
theorem not_feffermanB1_of_torus_breakdown (H : BreakdownOnTorus) : ¬ FeffermanB1 := by
  intro B
  obtain ⟨u0, hsm, hper, hdiv, hno⟩ := H 1 one_pos
  exact hno (solution_of_B 1 u0 hsm hper hdiv (B 1 one_pos))

/-- Contrapositive: a proof of (B) would rule out their periodic breakdown. -/
theorem not_torus_breakdown_of_feffermanB1 (B : FeffermanB1) : ¬ BreakdownOnTorus :=
  fun H => not_feffermanB1_of_torus_breakdown H B

/-- Unconditional: a datum with no global solution is at least at the small-data threshold. -/
theorem no_solution_imp_large (ν : ℝ) (hν : 0 < ν) (u0 : R3 → R3) (h : SmoothDatum1 u0)
    (no : ¬ ∃ u P, IsSolution1 ν u0 u P) : ν ≤ 47 / 125 * critNorm (v2pi u0) :=
  not_lt.1 fun small => no (feffermanB_small ν hν u0 h small)

/-- Unconditional: from a datum with no global solution, a finite-window smooth solution (period
`2π` frame) stays at or above the threshold at every time before the end of the window. -/
theorem stays_large (ν : ℝ) (hν : 0 < ν) (u0 : R3 → R3) (h : SmoothDatum1 u0)
    (no : ¬ ∃ u P, IsSolution1 ν u0 u P)
    (u : ℝ → R3 → R3) (P : ℝ → R3 → ℝ) (τ : ℝ) (S : IsSolutionOn ν (v2pi u0) u P τ)
    (T : ℝ) (T0 : 0 ≤ T) (Tτ : T < τ) : ν ≤ 47 / 125 * critNorm (u T) := by
  refine not_lt.1 fun small => no ?_
  obtain ⟨w, R, W⟩ := continuation ν hν (v2pi u0) u P τ S T T0 Tτ small
  exact IsSolution.rescale h W

/-- If their periodic breakdown holds, then for every viscosity there is a smooth datum without a
global solution, and it is necessarily large. -/
theorem breakdown_datum_large (H : BreakdownOnTorus) (ν : ℝ) (hν : 0 < ν) :
    ∃ u0 : R3 → R3, SmoothDatum1 u0 ∧ (¬ ∃ u P, IsSolution1 ν u0 u P) ∧
      ν ≤ 47 / 125 * critNorm (v2pi u0) := by
  by_contra hc
  push Not at hc
  have B : ∀ u0 : R3 → R3, SmoothDatum1 u0 → ∃ u P, IsSolution1 ν u0 u P := by
    intro u0 h
    by_contra no
    exact absurd (no_solution_imp_large ν hν u0 h no) (not_le.2 (hc u0 h fun u P S => no ⟨u, P, S⟩))
  obtain ⟨w0, hsm, hper, hdiv, hno⟩ := H ν hν
  -- reuse the bridge at this viscosity
  exact hno (solution_of_B ν w0 hsm hper hdiv B)

end NS.Bridge

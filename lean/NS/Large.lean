import NS.Beltrami

/-!
# Pointwise uniqueness (period 1, `ν ≥ 0`) and consequences for curl eigenfields
-/

namespace NS.Phys

open Set MeasureTheory

/-- a function periodic in each coordinate is determined by its values on `[0,1]³` -/
lemma eq_of_eqOn_cube {α : Type*} {f g : V3 → α}
    (pf : ∀ x j, f (x + Pi.single j 1) = f x) (pg : ∀ x j, g (x + Pi.single j 1) = g x)
    (h : EqOn f g (Icc (0 : V3) 1)) : f = g := by
  funext x
  have key : ∀ (F : V3 → α), (∀ x j, F (x + Pi.single j 1) = F x) →
      F x = F (fun i => Int.fract (x i)) := by
    intro F pF
    have P : ∀ j : Fin 3, Function.Periodic F (Pi.single j 1) := fun j y => pF y j
    have Q := (((P 0).int_mul ⌊x 0⌋).add_period ((P 1).int_mul ⌊x 1⌋)).add_period
      ((P 2).int_mul ⌊x 2⌋)
    have e : (fun i => Int.fract (x i)) + ((⌊x 0⌋ : V3) * Pi.single 0 1
        + (⌊x 1⌋ : V3) * Pi.single 1 1 + (⌊x 2⌋ : V3) * Pi.single 2 1) = x := by
      funext i
      fin_cases i <;> simp [Int.fract_add_floor]
    conv_lhs => rw [← e]
    exact Q _
  rw [key f pf, key g pg]
  exact h ⟨fun i => Int.fract_nonneg _, fun i => (Int.fract_lt_one _).le⟩

/-- **Uniqueness of classical periodic solutions**, data of any size, every `ν ≥ 0`
(so it includes smooth Euler solutions). -/
theorem classical_unique1 {ν : ℝ} (hν : 0 ≤ ν) {u v : ℝ → V3 → V3}
    {P Q : ℝ → V3 → ℝ} (hu : Sol1 ν u P) (hv : Sol1 ν v Q) (h0 : u 0 = v 0) :
    ∀ t, 0 ≤ t → u t = v t := by
  intro t ht
  rcases ht.eq_or_lt with rfl | tpos
  · exact h0
  have slice : ∀ {w : ℝ → V3 → V3},
      ContDiffOn ℝ (⊤ : ℕ∞) (fun z : ℝ × V3 => w z.1 z.2) (Set.Ici 0 ×ˢ Set.univ) →
      Continuous (w t) := by
    intro w hw
    rw [← continuousOn_univ]
    exact hw.continuousOn.comp (continuous_const.prodMk continuous_id).continuousOn
      fun x _ => ⟨ht, mem_univ x⟩
  have cu := slice hu.smooth_u
  have cv := slice hv.smooth_u
  set f : V3 → ℝ := fun x => ∑ i : Fin 3, (u t x i - v t x i) ^ 2 with hf
  have cf : Continuous f := by
    refine continuous_finsetSum _ fun i _ => ?_
    exact (((continuous_apply i).comp cu).sub ((continuous_apply i).comp cv)).pow 2
  have f0 : ∀ x, 0 ≤ f x := fun x => Finset.sum_nonneg fun i _ => sq_nonneg _
  have I : (∫ x in Icc (0 : V3) 1, f x) = 0 := by
    obtain ⟨K, -, h⟩ := stability hν hu hv tpos
    have e : ∀ s x, sq3 (Wf (Ac u) (Ac v)) (s, x) = ∑ i : Fin 3, (u s x i - v s x i) ^ 2 :=
      fun s x => by simp only [sq3, Wf, Ac, Fin.sum_univ_three]; ring
    have h' : (∫ x in Icc (0 : V3) 1, f x)
        ≤ Real.exp (2 * K * t) * ∫ x in Icc (0 : V3) 1, ∑ i : Fin 3, (u 0 x i - v 0 x i) ^ 2 := by
      simpa only [e] using h
    have z : ∫ x in Icc (0 : V3) 1, ∑ i : Fin 3, (u 0 x i - v 0 x i) ^ 2 = 0 := by
      simp [h0]
    rw [z, mul_zero] at h'
    exact le_antisymm h' (setIntegral_nonneg measurableSet_Icc fun x _ => f0 x)
  have ae : f =ᵐ[volume.restrict (Icc (0 : V3) 1)] 0 :=
    (setIntegral_eq_zero_iff_of_nonneg_ae (Filter.Eventually.of_forall f0)
      cf.integrableOn_Icc).1 I
  have dense : Icc (0 : V3) 1 ⊆ closure (interior (Icc (0 : V3) 1)) := by
    rw [← pi_univ_Icc, interior_pi_set finite_univ, closure_pi_set]
    refine pi_mono fun i _ => ?_
    simp only [Pi.zero_apply, Pi.one_apply, interior_Icc, closure_Ioo (zero_ne_one' ℝ)]
    exact subset_rfl
  have eo : EqOn f 0 (Icc (0 : V3) 1) :=
    Measure.eqOn_of_ae_eq ae cf.continuousOn continuousOn_const dense
  refine eq_of_eqOn_cube (hu.periodic_u t ht) (hv.periodic_u t ht) fun x hx => ?_
  have z : f x = 0 := eo hx
  funext i
  have := (Finset.sum_eq_zero_iff_of_nonneg (fun i _ => sq_nonneg (u t x i - v t x i))).1 z i
    (Finset.mem_univ i)
  exact sub_eq_zero.1 (sq_eq_zero_iff.1 this)

/-- every classical solution starting from a curl eigenfield is the explicit decaying one -/
theorem beltrami_unique {ν κ : ℝ} (hν : 0 ≤ ν) {u0 : V3 → V3} (h : Datum1 u0)
    (hc : CurlEigen κ u0) {u : ℝ → V3 → V3} {P : ℝ → V3 → ℝ} (S : Sol1 ν u P) (i0 : u 0 = u0) :
    ∀ t, 0 ≤ t → u t = belU ν κ u0 t :=
  classical_unique1 hν S (beltrami_solution ν κ h hc) (by rw [i0, belU_zero])

end NS.Phys

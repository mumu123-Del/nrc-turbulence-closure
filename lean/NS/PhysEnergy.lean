import NS.Clay
import NS.Stab

/-!
# `L²` stability of classical periodic solutions (energy method)

`NS.Phys.stability` (in `Stab.lean`) is stated for the structure `Phys.Sol1`, which copies the fields
of `IsSolution1` without the initial condition.  Here it is connected to `IsSolution1`.
This is a *continuous dependence* statement for solutions that are assumed to exist; it says
nothing about existence, hence nothing about the Millennium problem.
-/

namespace NS

open Set MeasureTheory

theorem IsSolution1.toSol1 {ν : ℝ} {u0 : R3 → R3} {u : ℝ → R3 → R3} {P : ℝ → R3 → ℝ}
    (h : IsSolution1 ν u0 u P) : Phys.Sol1 ν u P :=
  ⟨h.smooth_u, h.smooth_P, h.periodic_u, h.periodic_P, h.divfree, h.momentum⟩

/-- **Stability in `L²(T³)`.**  Two smooth periodic solutions (period 1, same viscosity) satisfy
`‖u(T) - v(T)‖² ≤ e^{2KT} ‖u₀ - v₀‖²`, with `K` depending only on `v` and `T`. -/
theorem stability_L2 {ν : ℝ} (hν : 0 ≤ ν) {u0 v0 : R3 → R3} {u v : ℝ → R3 → R3}
    {P Q : ℝ → R3 → ℝ} (hu : IsSolution1 ν u0 u P) (hv : IsSolution1 ν v0 v Q) {T : ℝ}
    (hT : 0 < T) :
    ∃ K : ℝ, 0 ≤ K ∧
      (∫ x in Icc (0 : R3) 1, ∑ i : Fin 3, (u T x i - v T x i) ^ 2) ≤
        Real.exp (2 * K * T) * ∫ x in Icc (0 : R3) 1, ∑ i : Fin 3, (u0 x i - v0 x i) ^ 2 := by
  obtain ⟨K, hK, h⟩ := Phys.stability hν hu.toSol1 hv.toSol1 hT
  refine ⟨K, hK, ?_⟩
  simpa only [hu.init, hv.init] using h

/-- Same data ⇒ the difference has zero `L²` norm at every positive time. -/
theorem same_data_L2 {ν : ℝ} (hν : 0 ≤ ν) {u0 : R3 → R3} {u v : ℝ → R3 → R3}
    {P Q : ℝ → R3 → ℝ} (hu : IsSolution1 ν u0 u P) (hv : IsSolution1 ν u0 v Q) {T : ℝ}
    (hT : 0 < T) :
    (∫ x in Icc (0 : R3) 1, ∑ i : Fin 3, (u T x i - v T x i) ^ 2) = 0 := by
  obtain ⟨K, -, h⟩ := stability_L2 hν hu hv hT
  simp at h
  refine le_antisymm h ?_
  exact setIntegral_nonneg measurableSet_Icc fun x _ =>
    Finset.sum_nonneg fun i _ => sq_nonneg _

end NS

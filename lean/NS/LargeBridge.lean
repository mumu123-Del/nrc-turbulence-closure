import NS.Clay
import NS.Large

/-!
# The explicit large solutions in the vocabulary of Clay statement (B) (`IsSolution1`)
-/

namespace NS

/-- statement (B), period `1`, holds for every smooth curl eigenfield, of any size -/
theorem feffermanB1_curlEigen (ν κ : ℝ) {u0 : R3 → R3} (h : SmoothDatum1 u0)
    (hc : Phys.CurlEigen κ u0) : ∃ u P, IsSolution1 ν u0 u P := by
  have S := Phys.beltrami_solution ν κ (u0 := u0) ⟨h.smooth, h.periodic, h.divfree⟩ hc
  refine ⟨Phys.belU ν κ u0, Phys.belP ν κ u0, S.smooth_u, S.smooth_P, S.periodic_u,
    S.periodic_P, fun x => ?_, S.divfree, S.momentum⟩
  rw [Phys.belU_zero]

/-- statement (B), period `1`, holds for every ABC flow with arbitrary amplitudes -/
theorem feffermanB1_abc (ν A B C : ℝ) : ∃ u P, IsSolution1 ν (Phys.abc A B C) u P :=
  have d := Phys.abc_datum A B C
  feffermanB1_curlEigen ν (2 * Real.pi) ⟨d.smooth, d.periodic, d.divfree⟩ (Phys.abc_curl A B C)

end NS

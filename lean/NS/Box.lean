import NS.Imports

/-!
# Periodic divergence theorem on `[0,T] × [0,1]³`

A specialisation of Mathlib's divergence theorem on boxes in `Fin 4 → ℝ`.  Coordinate `0` is time,
coordinates `1,2,3` are space.  If the fields are `1`-periodic in space, the lateral faces cancel and
only the two time slices survive.  Used for the energy argument in `NS/PhysUnique.lean`.
-/

namespace NS.Phys

open MeasureTheory Set Finset

/-- the corner `(T,1,1,1)` of the box -/
def bx (T : ℝ) : Fin 4 → ℝ := Fin.cons T (fun _ => (1 : ℝ))

lemma succAbove_zero_bx (T : ℝ) : bx T ∘ Fin.succAbove (0 : Fin 4) = (1 : Fin 3 → ℝ) := by
  funext j
  simp [bx, Fin.succAbove_zero]

lemma zero_succAbove_zero : (0 : Fin 4 → ℝ) ∘ Fin.succAbove (0 : Fin 4) = (0 : Fin 3 → ℝ) := by
  funext j; simp

lemma insertNth_add_single (j : Fin 3) (c : ℝ) (x : Fin 3 → ℝ) :
    (Fin.insertNth (α := fun _ => ℝ) j.succ (c + 1) x : Fin 4 → ℝ) =
      (Fin.insertNth (α := fun _ => ℝ) j.succ c x : Fin 4 → ℝ) + Pi.single j.succ 1 := by
  funext m
  by_cases h : m = j.succ
  · subst h; simp
  · obtain ⟨n, rfl⟩ := Fin.exists_succAbove_eq h
    simp [Pi.single_apply, Fin.succAbove_ne]

theorem box_div (T : ℝ) (hT : 0 ≤ T) (F : Fin 4 → (Fin 4 → ℝ) → ℝ)
    (F' : Fin 4 → (Fin 4 → ℝ) → (Fin 4 → ℝ) →L[ℝ] ℝ)
    (Hc : ∀ k, ContinuousOn (F k) (Icc 0 (bx T)))
    (Hd : ∀ z ∈ (pi univ fun i => Ioo ((0 : Fin 4 → ℝ) i) (bx T i)), ∀ k, HasFDerivAt (F k) (F' k z) z)
    (Hi : IntegrableOn (fun z => ∑ i, F' i z (Pi.single i 1)) (Icc 0 (bx T)))
    (per : ∀ k (z : Fin 4 → ℝ), 0 ≤ z 0 → ∀ j : Fin 3, F k (z + Pi.single j.succ 1) = F k z) :
    (∫ z in Icc (0 : Fin 4 → ℝ) (bx T), ∑ i, F' i z (Pi.single i 1)) =
      (∫ x in Icc (0 : Fin 3 → ℝ) 1, F 0 (Fin.insertNth 0 T x)) -
        ∫ x in Icc (0 : Fin 3 → ℝ) 1, F 0 (Fin.insertNth 0 0 x) := by
  have hle : (0 : Fin 4 → ℝ) ≤ bx T := by
    intro i
    refine Fin.cases ?_ (fun j => ?_) i
    · simpa [bx] using hT
    · simp [bx]
  have h := integral_divergence_of_hasFDerivAt_off_countable' (0 : Fin 4 → ℝ) (bx T) hle F F' ∅
    countable_empty Hc (fun z hz i => Hd z (by simpa using hz) i) Hi
  rw [h, Fin.sum_univ_succ]
  have hlat : ∀ j : Fin 3,
      ((∫ x in Icc ((0 : Fin 4 → ℝ) ∘ Fin.succAbove j.succ) (bx T ∘ Fin.succAbove j.succ),
          F j.succ (Fin.insertNth j.succ (bx T j.succ) x)) -
        ∫ x in Icc ((0 : Fin 4 → ℝ) ∘ Fin.succAbove j.succ) (bx T ∘ Fin.succAbove j.succ),
          F j.succ (Fin.insertNth j.succ ((0 : Fin 4 → ℝ) j.succ) x)) = 0 := by
    intro j
    rw [sub_eq_zero]
    refine setIntegral_congr_fun measurableSet_Icc fun x hx => ?_
    have h1 : bx T j.succ = 0 + 1 := by simp [bx]
    rw [h1]
    have h0 : (0 : Fin 4 → ℝ) j.succ = 0 := rfl
    rw [h0, insertNth_add_single]
    refine per _ _ ?_ j
    obtain ⟨m, hm⟩ := Fin.exists_succAbove_eq (x := (0 : Fin 4)) (y := j.succ)
      (Fin.succ_ne_zero j).symm
    have h2 := hx.1 m
    simp only [Function.comp_apply, Pi.zero_apply] at h2
    rw [← hm]
    rw [Fin.insertNth_apply_succAbove]
    exact h2
  have hsum : ∑ j : Fin 3, ((∫ x in Icc ((0 : Fin 4 → ℝ) ∘ Fin.succAbove j.succ)
      (bx T ∘ Fin.succAbove j.succ), F j.succ (Fin.insertNth j.succ (bx T j.succ) x)) -
      ∫ x in Icc ((0 : Fin 4 → ℝ) ∘ Fin.succAbove j.succ) (bx T ∘ Fin.succAbove j.succ),
        F j.succ (Fin.insertNth j.succ ((0 : Fin 4 → ℝ) j.succ) x)) = 0 :=
    Finset.sum_eq_zero fun j _ => hlat j
  rw [hsum, add_zero, succAbove_zero_bx, zero_succAbove_zero]
  simp [bx]

end NS.Phys

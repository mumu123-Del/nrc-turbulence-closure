import NS.Regularity

/-!
# The hypotheses of `global_solution` are satisfiable by non-zero data
-/

namespace NS

open Complex Finset

def e1 : K := ![1, 0, 0]
noncomputable def shear (c : ℝ) : K → V :=
  fun p => if p = e1 ∨ p = -e1 then (c : ℂ) • ofR ![0, 1, 0] else 0

lemma shear_support (c : ℝ) : ∀ p ∉ ({e1, -e1} : Finset K), shear c p = 0 := by
  intro p hp
  simp only [mem_insert, mem_singleton] at hp
  simp [shear, hp]

lemma shear_datum (c : ℝ) : Datum (shear c) where
  zero := by
    have : ¬((0:K) = e1 ∨ (0:K) = -e1) := by decide
    unfold shear; rw [ite_eq_right this]
  real p := by
    have h : (-p = e1 ∨ -p = -e1) ↔ (p = e1 ∨ p = -e1) := by
      rw [neg_eq_iff_eq_neg, neg_inj, or_comm]
    unfold shear
    by_cases hp : p = e1 ∨ p = -e1
    · rw [ite_eq_left (h.2 hp), ite_eq_left hp]
      rw [cj_smul, cj_ofR, conj_ofReal]
    · rw [ite_eq_right (fun x => hp (h.1 x)), ite_eq_right hp]
      ext i; simp
  div p := by
    unfold shear
    split_ifs with h
    · rcases h with h | h <;> simp [h, dot, wv, e1]
    · simp [dot]
  energy := summable_of_ne_finset_zero (s := {e1, -e1}) fun p hp => by
    simp [shear_support c p hp]
  crit := summable_of_ne_finset_zero (s := {e1, -e1}) fun p hp => by
    simp [shear_support c p hp]

lemma shear_norm (c : ℝ) (hc : 0 ≤ c) : ∑' p, ‖shear c p‖ / klen p = 2 * c := by
  rw [tsum_eq_sum (s := {e1, -e1}) fun p hp => by simp [shear_support c p hp]]
  have hne : e1 ≠ -e1 := by decide
  have n1 : ‖ofR ![0, 1, 0]‖ = 1 := by
    have : ‖ofR ![0, 1, 0]‖ ^ 2 = 1 := by rw [norm_ofR_sq]; simp [rdot]
    exact (pow_eq_one_iff_of_nonneg (norm_nonneg _) two_ne_zero).1 this
  have k1 : klen e1 = 1 := by simp [klen, len, rdot, wv, e1]
  have k2 : klen (-e1) = 1 := by rw [← k1]; unfold klen; rw [wv_neg, len_neg]
  rw [sum_pair hne, k1, k2]
  have s1 : shear c e1 = (c : ℂ) • ofR ![0, 1, 0] := ite_eq_left (Or.inl rfl)
  have s2 : shear c (-e1) = (c : ℂ) • ofR ![0, 1, 0] := ite_eq_left (Or.inr rfl)
  rw [s1, s2, norm_smul, n1, Complex.norm_real, Real.norm_of_nonneg hc]
  ring

/-- a non-zero datum of size `‖u₀‖_{X⁻¹} = 2.6 ν`, beyond the classical threshold `ν` -/
example : Datum (shear 1.3) ∧ 47 / 125 * ∑' p, ‖shear 1.3 p‖ / klen p < 1 ∧
    1 < ∑' p, ‖shear 1.3 p‖ / klen p := by
  rw [shear_norm _ (by norm_num)]
  exact ⟨shear_datum _, by norm_num, by norm_num⟩

/-- the full regularity theorem applies to this datum at `ν = 1` -/
example : ∃ u : ℝ → K → V, Mild 1 (shear 1.3) u ∧
    ∀ t, 0 < t → ∀ n : ℕ, Summable fun p => klen p ^ n * ‖u t p‖ := by
  obtain ⟨u, h1, _, _, _, h5⟩ := global_regularity 1 one_pos (shear 1.3) (shear_datum _)
    (by rw [shear_norm _ (by norm_num)]; norm_num)
  exact ⟨u, h1, h5⟩

end NS

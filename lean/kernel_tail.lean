
lemma aw_le (t : ℝ) : aw t ≤ 1 / 50 := by
  unfold aw
  linarith [tri_le_one (t / (7/10)), tri_le_one (t / (7/20))]

lemma far (t : ℝ) (ht : 1 ≤ t) : G t + aw t ≤ 47 / 125 * cosh t := by
  have h1 : G t ≤ 1 / 2 := by
    refine G_le t _ (by norm_num) ?_
    nlinarith [exp_pos (-2 * t)]
  have h2 : (37:ℝ) / 24 ≤ cosh t := by
    refine le_trans ?_ (cosh_ge4 t)
    have a : 1 ≤ t ^ 2 := one_le_pow₀ ht
    have b : 1 ≤ t ^ 4 := one_le_pow₀ ht
    linarith
  linarith [aw_le t]

theorem scalar (t : ℝ) (ht : 0 ≤ t) : G t + aw t ≤ 47 / 125 * cosh t := by
  SPLIT
  exact far t (by linarith)

end NS

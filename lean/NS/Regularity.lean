import NS.Unique

/-!
# Global well-posedness and smoothness for `‖u₀‖_{X⁻¹} < (125/47) ν` on `T³`
-/

namespace NS

open Complex Finset Set Filter MeasureTheory

/-- an exponential weight dominates every power of the wave number -/
lemma summable_moments (a : K → V) (a0 : a 0 = 0) (r B : ℝ) (hr : 0 < r)
    (h : ∀ Q : Finset K, ∑ p ∈ Q, Real.exp (r * klen p) * ‖a p‖ / klen p ≤ B) (n : ℕ) :
    Summable fun p => klen p ^ n * ‖a p‖ := by
  have nn : ∀ p, 0 ≤ Real.exp (r * klen p) * ‖a p‖ / klen p := fun p =>
    div_nonneg (mul_nonneg (Real.exp_pos _).le (norm_nonneg _)) (klen_nonneg _)
  have S := summable_of_sum_le nn h
  refine Summable.of_nonneg_of_le (fun p => mul_nonneg (pow_nonneg (klen_nonneg _) _)
    (norm_nonneg _)) (fun p => ?_) (S.mul_left (((n+1).factorial : ℝ) / r ^ (n+1)))
  by_cases hp : p = 0
  · simp [hp, a0]
  have k0 := klen_pos hp
  have h1 := Real.pow_div_factorial_le_exp (x := r * klen p) (mul_nonneg hr.le k0.le) (n+1)
  rw [div_le_iff₀ (by positivity)] at h1
  have h2 : klen p ^ (n+1)
      ≤ ((n+1).factorial : ℝ) / r ^ (n+1) * Real.exp (r * klen p) := by
    rw [div_mul_eq_mul_div, le_div_iff₀ (pow_pos hr _), ← mul_pow, mul_comm (klen p),
      mul_comm ((n+1).factorial : ℝ)]
    exact h1
  have h3 := mul_le_mul_of_nonneg_right h2 (div_nonneg (norm_nonneg (a p)) k0.le)
  refine le_of_eq_of_le ?_ (h3.trans (le_of_eq (by ring)))
  rw [pow_succ]; field_simp

/-- **Global regularity on `T³` for `‖u₀‖_{X⁻¹} < (125/47) ν`.**
Existence, uniqueness, explicit analyticity radius and smoothness of every positive time. -/
theorem global_regularity (ν : ℝ) (hν : 0 < ν) (a0 : K → V) (D : Datum a0)
    (small : 47 / 125 * ∑' p, ‖a0 p‖ / klen p < ν) :
    ∃ u : ℝ → K → V,
      -- a solution of the class, starting at `a0`
      Mild ν a0 u ∧
      -- real and divergence free
      (∀ t, 0 ≤ t → (∀ p, u t (-p) = cj (u t p)) ∧ (∀ p, dot (wv p) (u t p) = 0)) ∧
      -- the only one
      (∀ v, Mild ν a0 v → ∀ t, 0 ≤ t → ∀ p, v t p = u t p) ∧
      -- analytic with radius `(d / 2√ν) √t`, where `d = ν - (47/125)‖u₀‖`
      (∀ t, 0 < t → ∀ Q : Finset K,
        ∑ p ∈ Q, Real.exp ((ν - 47 / 125 * ∑' p, ‖a0 p‖ / klen p) / (2 * Real.sqrt ν)
              * Real.sqrt t * klen p) * ‖u t p‖ / klen p
          ≤ (∑' p, ‖a0 p‖ / klen p)
              * Real.exp ((ν - 47 / 125 * ∑' p, ‖a0 p‖ / klen p) / (8 * ν))) ∧
      -- smooth: every derivative has an absolutely convergent Fourier series
      (∀ t, 0 < t → ∀ n : ℕ, Summable fun p => klen p ^ n * ‖u t p‖) := by
  obtain ⟨u, h0, hc, hs, hX, hE, hY, heq, hG, _⟩ := global_solution ν hν a0 D small
  have gap : 0 < ν - 47 / 125 * ∑' p, ‖a0 p‖ / klen p := by linarith
  have M : Mild ν a0 u := by
    refine ⟨h0, hc, fun t ht => (hs t ht).1, ⟨∑' p, ‖a0 p‖ ^ 2, fun t ht Q => ?_⟩,
      ⟨∑' p, ‖a0 p‖ / klen p, fun t ht Q => ?_⟩, fun t ht => ?_, fun t ht p => (heq t ht p).2⟩
    · exact ((hE t ht).1.sum_le_tsum Q fun _ _ => sq_nonneg _).trans (hE t ht).2
    · exact ((hX t ht).1.sum_le_tsum Q fun _ _ =>
        div_nonneg (norm_nonneg _) (klen_nonneg _)).trans (hX t ht).2
    · refine ⟨(∑' p, ‖a0 p‖ / klen p) / (ν - 47 / 125 * ∑' p, ‖a0 p‖ / klen p), fun Q => ?_⟩
      rw [le_div_iff₀ gap, mul_comm]
      exact hY t ht Q
  refine ⟨u, M, fun t ht => ⟨(hs t ht).2.1, (hs t ht).2.2⟩,
    fun v hv t ht p => uniqueness ν hν a0 v u hv M t ht p, hG, fun t ht n => ?_⟩
  refine summable_moments (u t) (hs t ht.le).1 _ _ ?_ (hG t ht) n
  exact mul_pos (div_pos gap (mul_pos two_pos (Real.sqrt_pos.2 hν))) (Real.sqrt_pos.2 ht)

end NS

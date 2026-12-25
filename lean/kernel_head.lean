import Mathlib

/-!
# The one-variable inequality behind the integrated constant `47/125`

`tri` is the period-1 triangle wave.  It is positive definite (its Fourier coefficients
are nonnegative), and
`max r s / (2√(r²+s²)) + (2/125) tri(log(r/s)/0.7) + (1/250) tri(log(r/s)/0.35)
   ≤ (47/125) (r/s + s/r)/2`.
-/

namespace NS

open Real

noncomputable def tri (x : ℝ) : ℝ := 1 - 4 * |x - round x|

/-- Fourier coefficients of the triangle wave -/
noncomputable def w (n : ℕ) : ℝ := if Odd n then 8 / (π ^ 2 * n ^ 2) else 0

lemma w_nonneg (n : ℕ) : 0 ≤ w n := by
  unfold w; split_ifs <;> positivity

lemma bern2 (y : ℝ) (hy : y ∈ Set.Icc (0:ℝ) 1) :
    HasSum (fun n : ℕ => 1 / (n:ℝ) ^ 2 * cos (2 * π * n * y)) (π ^ 2 * (y ^ 2 - y + 1 / 6)) := by
  have h := hasSum_one_div_nat_pow_mul_cos (k := 1) one_ne_zero hy
  have hb : (Polynomial.map (algebraMap ℚ ℝ) (Polynomial.bernoulli 2)).eval y
      = y ^ 2 - y + 1 / 6 := by
    have : Polynomial.bernoulli 2 = Polynomial.X ^ 2 - Polynomial.X + Polynomial.C (1/6 : ℚ) := by
      rw [Polynomial.bernoulli]
      simp [Finset.sum_range_succ, bernoulli_one, bernoulli_two, ← Polynomial.C_mul_X_pow_eq_monomial,
        Nat.choose]
      have c2 : Polynomial.C (1/2 : ℚ) * 2 = 1 := by
        rw [show (2 : Polynomial ℚ) = Polynomial.C 2 from (map_ofNat Polynomial.C 2).symm, ← map_mul]
        norm_num
      ring_nf
      rw [mul_assoc, c2]; ring
    rw [this]; simp
  convert h using 1
  rw [show 2 * 1 = 2 from rfl, hb]
  norm_num [Nat.factorial]
  exact Or.inl (by ring)

lemma tri_series_half (y : ℝ) (h0 : 0 ≤ y) (h1 : y ≤ 1 / 2) :
    HasSum (fun n : ℕ => w n * cos (2 * π * n * y)) (1 - 4 * y) := by
  set f : ℕ → ℝ := fun n => 1 / (n:ℝ) ^ 2 * cos (2 * π * n * y) with hf
  have all : HasSum f (π ^ 2 * (y ^ 2 - y + 1 / 6)) := bern2 y ⟨h0, by linarith⟩
  have inj : Function.Injective (fun m : ℕ => 2 * m) := fun a b h => by simpa using h
  have ev : HasSum (Set.indicator (Set.range fun m : ℕ => 2 * m) f)
      (1 / 4 * (π ^ 2 * ((2 * y) ^ 2 - 2 * y + 1 / 6))) := by
    refine (inj.hasSum_iff (fun x hx => Set.indicator_of_notMem hx _)).1 ?_
    have := (bern2 (2 * y) ⟨by linarith, by linarith⟩).mul_left (1 / 4)
    refine this.congr_fun fun m => ?_
    simp only [Function.comp, Set.indicator_of_mem (Set.mem_range_self m), hf]
    push_cast
    rw [show 2 * π * (2 * (m:ℝ)) * y = 2 * π * m * (2 * y) by ring]
    ring
  have := (all.sub ev).mul_left (8 / π ^ 2)
  have hπ : π ≠ 0 := pi_ne_zero
  have val : 8 / π ^ 2 * (π ^ 2 * (y ^ 2 - y + 1 / 6)
      - 1 / 4 * (π ^ 2 * ((2 * y) ^ 2 - 2 * y + 1 / 6))) = 1 - 4 * y := by
    field_simp; ring
  rw [val] at this
  refine this.congr_fun fun n => ?_
  have mem : n ∈ Set.range (fun m : ℕ => 2 * m) ↔ Even n := by
    simp [even_iff_exists_two_mul, eq_comm]
  by_cases h : Odd n
  · have : n ∉ Set.range (fun m : ℕ => 2 * m) := by rw [mem]; exact Nat.not_even_iff_odd.2 h
    rw [Set.indicator_of_notMem this]
    simp only [w, ite_eq_left h, hf]
    ring
  · have : n ∈ Set.range (fun m : ℕ => 2 * m) := by rw [mem]; exact Nat.not_odd_iff_even.1 h
    rw [Set.indicator_of_mem this]
    simp [w, h]

lemma cos_shift (n : ℕ) (x : ℝ) : cos (2 * π * n * x) = cos (2 * π * n * |x - round x|) := by
  have h1 : cos (2 * π * n * |x - round x|) = cos (2 * π * n * (x - round x)) := by
    rcases abs_cases (x - round x) with ⟨h, _⟩ | ⟨h, _⟩
    · rw [h]
    · rw [h, mul_neg, cos_neg]
  rw [h1, show 2 * π * n * (x - round x) = 2 * π * n * x - ((n * round x : ℤ) : ℝ) * (2 * π) by
    push_cast; ring, cos_sub_int_mul_two_pi]

lemma tri_series (x : ℝ) : HasSum (fun n : ℕ => w n * cos (2 * π * n * x)) (tri x) := by
  refine (tri_series_half |x - round x| (abs_nonneg _) (abs_sub_round x)).congr_fun fun n => ?_
  rw [cos_shift]

/-- **Positive definiteness** of the triangle wave. -/
theorem tri_posDef {ι : Type*} (S : Finset ι) (f x : ι → ℝ) :
    0 ≤ ∑ i ∈ S, ∑ j ∈ S, f i * f j * tri (x i - x j) := by
  have h : HasSum (fun n : ℕ => ∑ i ∈ S, ∑ j ∈ S, f i * f j * (w n * cos (2 * π * n * (x i - x j))))
      (∑ i ∈ S, ∑ j ∈ S, f i * f j * tri (x i - x j)) :=
    hasSum_sum fun i _ => hasSum_sum fun j _ => (tri_series _).mul_left _
  refine h.nonneg fun n => ?_
  have : ∑ i ∈ S, ∑ j ∈ S, f i * f j * (w n * cos (2 * π * n * (x i - x j)))
      = w n * ((∑ i ∈ S, f i * cos (2 * π * n * x i)) ^ 2
        + (∑ i ∈ S, f i * sin (2 * π * n * x i)) ^ 2) := by
    rw [sq, sq, Finset.sum_mul_sum, Finset.sum_mul_sum, ← Finset.sum_add_distrib, Finset.mul_sum]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [← Finset.sum_add_distrib, Finset.mul_sum]
    refine Finset.sum_congr rfl fun j _ => ?_
    rw [mul_sub, cos_sub]; ring
  rw [this]
  exact mul_nonneg (w_nonneg n) (by positivity)

lemma tri_le_one (x : ℝ) : tri x ≤ 1 := by
  unfold tri; linarith [abs_nonneg (x - round x)]

lemma tri_up (k : ℤ) (x : ℝ) (h0 : (k:ℝ) ≤ x) (h1 : x ≤ k + 1 / 2) : tri x = 1 - 4 * (x - k) := by
  have hf : Int.fract x = x - k := by
    rw [Int.fract, Int.floor_eq_iff.2 ⟨h0, by linarith⟩]
  unfold tri
  rw [abs_sub_round_eq_min, hf, min_eq_left (by linarith)]

lemma tri_down (k : ℤ) (x : ℝ) (h0 : (k:ℝ) + 1 / 2 ≤ x) (h1 : x ≤ k + 1) :
    tri x = 1 - 4 * (k + 1 - x) := by
  rcases h1.lt_or_eq with h | h
  · have hf : Int.fract x = x - k := by
      rw [Int.fract, Int.floor_eq_iff.2 ⟨by linarith, h⟩]
    unfold tri
    rw [abs_sub_round_eq_min, hf, min_eq_right (by linarith)]; ring
  · have : x = ((k + 1 : ℤ) : ℝ) := by push_cast; exact h
    unfold tri
    rw [this, round_intCast]; push_cast; norm_num

noncomputable def G (t : ℝ) : ℝ := 1 / (2 * sqrt (1 + exp (-2 * t)))
noncomputable def aw (t : ℝ) : ℝ := 2 / 125 * tri (t / (7/10)) + 1 / 250 * tri (t / (7/20))

lemma cosh_ge4 (t : ℝ) : 1 + t ^ 2 / 2 + t ^ 4 / 24 ≤ cosh t := by
  have h := sum_le_hasSum (Finset.range 3)
    (fun n _ => div_nonneg (by rw [pow_mul]; positivity) (by positivity)) (hasSum_cosh t)
  simpa [Finset.sum_range_succ, Nat.factorial] using h

/-- tangent line of the quartic lower bound of `cosh` -/
lemma cosh_tangent (m t : ℝ) (hm : 0 ≤ m) (ht : 0 ≤ t) :
    1 + m ^ 2 / 2 + m ^ 4 / 24 + (m + m ^ 3 / 6) * (t - m) ≤ cosh t := by
  refine le_trans ?_ (cosh_ge4 t)
  nlinarith [sq_nonneg (t - m), mul_nonneg (sq_nonneg (t - m))
    (add_nonneg (add_nonneg (sq_nonneg (t + m)) (mul_nonneg hm hm)) (mul_nonneg hm hm))]

lemma exp_lower (r E : ℝ) (hr0 : 0 ≤ r) (hr1 : r ≤ 1) (hE : 0 ≤ E)
    (h : E * (∑ m ∈ Finset.range 8, r ^ m / m.factorial + r ^ 8 * (8 + 1) / ((Nat.factorial 8) * 8)) ^ 2 ≤ 1) :
    E ≤ exp (-2 * r) := by
  have hb := exp_bound' hr0 hr1 (n := 8) (by norm_num)
  have h2 : E * exp r ^ 2 ≤ 1 :=
    le_trans (mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (exp_pos _).le (by exact_mod_cast hb) 2) hE) h
  have h3 : exp r ^ 2 * exp (-2 * r) = 1 := by
    rw [sq, ← exp_add, ← exp_add, show r + r + -2 * r = 0 by ring, exp_zero]
  calc E = E * exp r ^ 2 * exp (-2 * r) := by rw [mul_assoc, h3, mul_one]
    _ ≤ 1 * exp (-2 * r) := mul_le_mul_of_nonneg_right h2 (exp_pos _).le
    _ = _ := one_mul _

lemma G_le (t R : ℝ) (hR : 0 < R) (h : 1 ≤ 4 * R ^ 2 * (1 + exp (-2 * t))) : G t ≤ R := by
  have hs : 0 < sqrt (1 + exp (-2 * t)) := sqrt_pos.2 (by positivity)
  unfold G
  rw [div_le_iff₀ (by positivity)]
  have : (1:ℝ) ^ 2 ≤ (R * (2 * sqrt (1 + exp (-2 * t)))) ^ 2 := by
    rw [mul_pow, mul_pow, sq_sqrt (by positivity)]; linarith
  exact (pow_le_pow_iff_left₀ zero_le_one (by positivity) two_ne_zero).1 this

lemma piece (t r E L B : ℝ) (hE0 : 0 ≤ E) (hr : t ≤ r) (hE : E ≤ exp (-2 * r)) (hL : 0 < L)
    (h : 1 ≤ 4 * L ^ 2 * (1 + E * (1 + 2 * (r - t) + 2 * (r - t) ^ 2)))
    (hB : L + aw t ≤ B) : G t + aw t ≤ B := by
  have h1 : E * (1 + 2 * (r - t) + 2 * (r - t) ^ 2) ≤ exp (-2 * t) := by
    have q := quadratic_le_exp_of_nonneg (x := 2 * (r - t)) (by linarith)
    have e : exp (-2 * t) = exp (-2 * r) * exp (2 * (r - t)) := by
      rw [← exp_add]; ring_nf
    rw [e]
    refine mul_le_mul hE (le_trans (le_of_eq (by ring)) q) ?_ (exp_pos _).le
    have : 0 ≤ r - t := by linarith
    positivity
  have := G_le t L hL (h.trans (mul_le_mul_of_nonneg_left (by linarith) (by positivity)))
  linarith


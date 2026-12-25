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

lemma piece0 (t : ℝ) (hl : (0/1 : ℝ) ≤ t) (hr : t ≤ (7/80 : ℝ)) : G t + aw t ≤ (47/125 : ℝ) * Real.cosh t := by
  have h1 : tri (t / (7/10 : ℝ)) = (1/1 : ℝ) + (-40/7 : ℝ) * t := by
    rw [tri_up (0) (t / (7/10 : ℝ)) (by push_cast; rw [le_div_iff₀ (by norm_num)]; linarith) (by push_cast; rw [div_le_iff₀ (by norm_num)]; linarith)]
    push_cast; ring
  have h2 : tri (t / (7/20 : ℝ)) = (1/1 : ℝ) + (-80/7 : ℝ) * t := by
    rw [tri_up (0) (t / (7/20 : ℝ)) (by push_cast; rw [le_div_iff₀ (by norm_num)]; linarith) (by push_cast; rw [div_le_iff₀ (by norm_num)]; linarith)]
    push_cast; ring
  have hE : (26233/31250 : ℝ) ≤ Real.exp (-2 * (7/80 : ℝ)) := by
    refine exp_lower (7/80 : ℝ) (26233/31250 : ℝ) (by norm_num) (by norm_num) (by norm_num) ?_
    norm_num [Finset.sum_range_succ, Nat.factorial]
  refine piece t (7/80 : ℝ) (26233/31250 : ℝ) ((233072219953/655360000000 : ℝ) + (3302973647/21504000000 : ℝ) * t) _ (by norm_num) hr hE (by linarith) ?_ ?_
  · have u0 : 0 ≤ t - (0/1 : ℝ) := by linarith
    have u1 : 0 ≤ (7/80 : ℝ) - t := by linarith
    nlinarith [mul_nonneg (mul_nonneg u0 u0) (mul_nonneg u0 u0), mul_nonneg (mul_nonneg u0 u0) (mul_nonneg u0 u1),
      mul_nonneg (mul_nonneg u0 u0) (mul_nonneg u1 u1), mul_nonneg (mul_nonneg u0 u1) (mul_nonneg u1 u1),
      mul_nonneg (mul_nonneg u1 u1) (mul_nonneg u1 u1)]
  · have c1 := cosh_tangent (7/160 : ℝ) t (by norm_num) (by linarith)
    unfold aw
    rw [h1, h2]
    linarith

lemma piece1 (t : ℝ) (hl : (7/80 : ℝ) ≤ t) (hr : t ≤ (7/40 : ℝ)) : G t + aw t ≤ (47/125 : ℝ) * Real.cosh t := by
  have h1 : tri (t / (7/10 : ℝ)) = (1/1 : ℝ) + (-40/7 : ℝ) * t := by
    rw [tri_up (0) (t / (7/10 : ℝ)) (by push_cast; rw [le_div_iff₀ (by norm_num)]; linarith) (by push_cast; rw [div_le_iff₀ (by norm_num)]; linarith)]
    push_cast; ring
  have h2 : tri (t / (7/20 : ℝ)) = (1/1 : ℝ) + (-80/7 : ℝ) * t := by
    rw [tri_up (0) (t / (7/20 : ℝ)) (by push_cast; rw [le_div_iff₀ (by norm_num)]; linarith) (by push_cast; rw [div_le_iff₀ (by norm_num)]; linarith)]
    push_cast; ring
  have hE : (704687/1000000 : ℝ) ≤ Real.exp (-2 * (7/40 : ℝ)) := by
    refine exp_lower (7/40 : ℝ) (704687/1000000 : ℝ) (by norm_num) (by norm_num) (by norm_num) ?_
    norm_num [Finset.sum_range_succ, Nat.factorial]
  refine piece t (7/40 : ℝ) (704687/1000000 : ℝ) ((231176574593/655360000000 : ℝ) + (1337796423/7168000000 : ℝ) * t) _ (by norm_num) hr hE (by linarith) ?_ ?_
  · have u0 : 0 ≤ t - (7/80 : ℝ) := by linarith
    have u1 : 0 ≤ (7/40 : ℝ) - t := by linarith
    nlinarith [mul_nonneg (mul_nonneg u0 u0) (mul_nonneg u0 u0), mul_nonneg (mul_nonneg u0 u0) (mul_nonneg u0 u1),
      mul_nonneg (mul_nonneg u0 u0) (mul_nonneg u1 u1), mul_nonneg (mul_nonneg u0 u1) (mul_nonneg u1 u1),
      mul_nonneg (mul_nonneg u1 u1) (mul_nonneg u1 u1)]
  · have c1 := cosh_tangent (21/160 : ℝ) t (by norm_num) (by linarith)
    unfold aw
    rw [h1, h2]
    linarith

lemma piece2 (t : ℝ) (hl : (7/40 : ℝ) ≤ t) (hr : t ≤ (21/80 : ℝ)) : G t + aw t ≤ (47/125 : ℝ) * Real.cosh t := by
  have h1 : tri (t / (7/10 : ℝ)) = (1/1 : ℝ) + (-40/7 : ℝ) * t := by
    rw [tri_up (0) (t / (7/10 : ℝ)) (by push_cast; rw [le_div_iff₀ (by norm_num)]; linarith) (by push_cast; rw [div_le_iff₀ (by norm_num)]; linarith)]
    push_cast; ring
  have h2 : tri (t / (7/20 : ℝ)) = (-3/1 : ℝ) + (80/7 : ℝ) * t := by
    rw [tri_down (0) (t / (7/20 : ℝ)) (by push_cast; rw [le_div_iff₀ (by norm_num)]; linarith) (by push_cast; rw [div_le_iff₀ (by norm_num)]; linarith)]
    push_cast; ring
  have hE : (295777/500000 : ℝ) ≤ Real.exp (-2 * (21/80 : ℝ)) := by
    refine exp_lower (21/80 : ℝ) (295777/500000 : ℝ) (by norm_num) (by norm_num) (by norm_num) ?_
    norm_num [Finset.sum_range_succ, Nat.factorial]
  refine piece t (21/80 : ℝ) (295777/500000 : ℝ) ((380524337/1048576000 : ℝ) + (22126799/172032000 : ℝ) * t) _ (by norm_num) hr hE (by linarith) ?_ ?_
  · have u0 : 0 ≤ t - (7/40 : ℝ) := by linarith
    have u1 : 0 ≤ (21/80 : ℝ) - t := by linarith
    nlinarith [mul_nonneg (mul_nonneg u0 u0) (mul_nonneg u0 u0), mul_nonneg (mul_nonneg u0 u0) (mul_nonneg u0 u1),
      mul_nonneg (mul_nonneg u0 u0) (mul_nonneg u1 u1), mul_nonneg (mul_nonneg u0 u1) (mul_nonneg u1 u1),
      mul_nonneg (mul_nonneg u1 u1) (mul_nonneg u1 u1)]
  · have c1 := cosh_tangent (7/32 : ℝ) t (by norm_num) (by linarith)
    unfold aw
    rw [h1, h2]
    linarith

lemma piece3 (t : ℝ) (hl : (21/80 : ℝ) ≤ t) (hr : t ≤ (7/20 : ℝ)) : G t + aw t ≤ (47/125 : ℝ) * Real.cosh t := by
  have h1 : tri (t / (7/10 : ℝ)) = (1/1 : ℝ) + (-40/7 : ℝ) * t := by
    rw [tri_up (0) (t / (7/10 : ℝ)) (by push_cast; rw [le_div_iff₀ (by norm_num)]; linarith) (by push_cast; rw [div_le_iff₀ (by norm_num)]; linarith)]
    push_cast; ring
  have h2 : tri (t / (7/20 : ℝ)) = (-3/1 : ℝ) + (80/7 : ℝ) * t := by
    rw [tri_down (0) (t / (7/20 : ℝ)) (by push_cast; rw [le_div_iff₀ (by norm_num)]; linarith) (by push_cast; rw [div_le_iff₀ (by norm_num)]; linarith)]
    push_cast; ring
  have hE : (62073/125000 : ℝ) ≤ Real.exp (-2 * (7/20 : ℝ)) := by
    refine exp_lower (7/20 : ℝ) (62073/125000 : ℝ) (by norm_num) (by norm_num) (by norm_num) ?_
    norm_num [Finset.sum_range_succ, Nat.factorial]
  refine piece t (7/20 : ℝ) (62073/125000 : ℝ) ((231967441553/655360000000 : ℝ) + (3497932121/21504000000 : ℝ) * t) _ (by norm_num) hr hE (by linarith) ?_ ?_
  · have u0 : 0 ≤ t - (21/80 : ℝ) := by linarith
    have u1 : 0 ≤ (7/20 : ℝ) - t := by linarith
    nlinarith [mul_nonneg (mul_nonneg u0 u0) (mul_nonneg u0 u0), mul_nonneg (mul_nonneg u0 u0) (mul_nonneg u0 u1),
      mul_nonneg (mul_nonneg u0 u0) (mul_nonneg u1 u1), mul_nonneg (mul_nonneg u0 u1) (mul_nonneg u1 u1),
      mul_nonneg (mul_nonneg u1 u1) (mul_nonneg u1 u1)]
  · have c1 := cosh_tangent (49/160 : ℝ) t (by norm_num) (by linarith)
    unfold aw
    rw [h1, h2]
    linarith

lemma piece4 (t : ℝ) (hl : (7/20 : ℝ) ≤ t) (hr : t ≤ (7/16 : ℝ)) : G t + aw t ≤ (47/125 : ℝ) * Real.cosh t := by
  have h1 : tri (t / (7/10 : ℝ)) = (-3/1 : ℝ) + (40/7 : ℝ) * t := by
    rw [tri_down (0) (t / (7/10 : ℝ)) (by push_cast; rw [le_div_iff₀ (by norm_num)]; linarith) (by push_cast; rw [div_le_iff₀ (by norm_num)]; linarith)]
    push_cast; ring
  have h2 : tri (t / (7/20 : ℝ)) = (5/1 : ℝ) + (-80/7 : ℝ) * t := by
    rw [tri_up (1) (t / (7/20 : ℝ)) (by push_cast; rw [le_div_iff₀ (by norm_num)]; linarith) (by push_cast; rw [div_le_iff₀ (by norm_num)]; linarith)]
    push_cast; ring
  have hE : (416861/1000000 : ℝ) ≤ Real.exp (-2 * (7/16 : ℝ)) := by
    refine exp_lower (7/16 : ℝ) (416861/1000000 : ℝ) (by norm_num) (by norm_num) (by norm_num) ?_
    norm_num [Finset.sum_range_succ, Nat.factorial]
  refine piece t (7/16 : ℝ) (416861/1000000 : ℝ) ((244923047633/655360000000 : ℝ) + (760964221/7168000000 : ℝ) * t) _ (by norm_num) hr hE (by linarith) ?_ ?_
  · have u0 : 0 ≤ t - (7/20 : ℝ) := by linarith
    have u1 : 0 ≤ (7/16 : ℝ) - t := by linarith
    nlinarith [mul_nonneg (mul_nonneg u0 u0) (mul_nonneg u0 u0), mul_nonneg (mul_nonneg u0 u0) (mul_nonneg u0 u1),
      mul_nonneg (mul_nonneg u0 u0) (mul_nonneg u1 u1), mul_nonneg (mul_nonneg u0 u1) (mul_nonneg u1 u1),
      mul_nonneg (mul_nonneg u1 u1) (mul_nonneg u1 u1)]
  · have c1 := cosh_tangent (63/160 : ℝ) t (by norm_num) (by linarith)
    unfold aw
    rw [h1, h2]
    linarith

lemma piece5 (t : ℝ) (hl : (7/16 : ℝ) ≤ t) (hr : t ≤ (21/40 : ℝ)) : G t + aw t ≤ (47/125 : ℝ) * Real.cosh t := by
  have h1 : tri (t / (7/10 : ℝ)) = (-3/1 : ℝ) + (40/7 : ℝ) * t := by
    rw [tri_down (0) (t / (7/10 : ℝ)) (by push_cast; rw [le_div_iff₀ (by norm_num)]; linarith) (by push_cast; rw [div_le_iff₀ (by norm_num)]; linarith)]
    push_cast; ring
  have h2 : tri (t / (7/20 : ℝ)) = (5/1 : ℝ) + (-80/7 : ℝ) * t := by
    rw [tri_up (1) (t / (7/20 : ℝ)) (by push_cast; rw [le_div_iff₀ (by norm_num)]; linarith) (by push_cast; rw [div_le_iff₀ (by norm_num)]; linarith)]
    push_cast; ring
  have hE : (21871/62500 : ℝ) ≤ Real.exp (-2 * (21/40 : ℝ)) := by
    refine exp_lower (21/40 : ℝ) (21871/62500 : ℝ) (by norm_num) (by norm_num) (by norm_num) ?_
    norm_num [Finset.sum_range_succ, Nat.factorial]
  refine piece t (21/40 : ℝ) (21871/62500 : ℝ) ((234578155873/655360000000 : ℝ) + (3058308157/21504000000 : ℝ) * t) _ (by norm_num) hr hE (by linarith) ?_ ?_
  · have u0 : 0 ≤ t - (7/16 : ℝ) := by linarith
    have u1 : 0 ≤ (21/40 : ℝ) - t := by linarith
    nlinarith [mul_nonneg (mul_nonneg u0 u0) (mul_nonneg u0 u0), mul_nonneg (mul_nonneg u0 u0) (mul_nonneg u0 u1),
      mul_nonneg (mul_nonneg u0 u0) (mul_nonneg u1 u1), mul_nonneg (mul_nonneg u0 u1) (mul_nonneg u1 u1),
      mul_nonneg (mul_nonneg u1 u1) (mul_nonneg u1 u1)]
  · have c1 := cosh_tangent (77/160 : ℝ) t (by norm_num) (by linarith)
    unfold aw
    rw [h1, h2]
    linarith

lemma piece6 (t : ℝ) (hl : (21/40 : ℝ) ≤ t) (hr : t ≤ (49/80 : ℝ)) : G t + aw t ≤ (47/125 : ℝ) * Real.cosh t := by
  have h1 : tri (t / (7/10 : ℝ)) = (-3/1 : ℝ) + (40/7 : ℝ) * t := by
    rw [tri_down (0) (t / (7/10 : ℝ)) (by push_cast; rw [le_div_iff₀ (by norm_num)]; linarith) (by push_cast; rw [div_le_iff₀ (by norm_num)]; linarith)]
    push_cast; ring
  have h2 : tri (t / (7/20 : ℝ)) = (-7/1 : ℝ) + (80/7 : ℝ) * t := by
    rw [tri_down (1) (t / (7/20 : ℝ)) (by push_cast; rw [le_div_iff₀ (by norm_num)]; linarith) (by push_cast; rw [div_le_iff₀ (by norm_num)]; linarith)]
    push_cast; ring
  have hE : (73439/250000 : ℝ) ≤ Real.exp (-2 * (49/80 : ℝ)) := by
    refine exp_lower (49/80 : ℝ) (73439/250000 : ℝ) (by norm_num) (by norm_num) (by norm_num) ?_
    norm_num [Finset.sum_range_succ, Nat.factorial]
  refine piece t (49/80 : ℝ) (73439/250000 : ℝ) ((253144900033/655360000000 : ℝ) + (1897435259/21504000000 : ℝ) * t) _ (by norm_num) hr hE (by linarith) ?_ ?_
  · have u0 : 0 ≤ t - (21/40 : ℝ) := by linarith
    have u1 : 0 ≤ (49/80 : ℝ) - t := by linarith
    nlinarith [mul_nonneg (mul_nonneg u0 u0) (mul_nonneg u0 u0), mul_nonneg (mul_nonneg u0 u0) (mul_nonneg u0 u1),
      mul_nonneg (mul_nonneg u0 u0) (mul_nonneg u1 u1), mul_nonneg (mul_nonneg u0 u1) (mul_nonneg u1 u1),
      mul_nonneg (mul_nonneg u1 u1) (mul_nonneg u1 u1)]
  · have c1 := cosh_tangent (91/160 : ℝ) t (by norm_num) (by linarith)
    unfold aw
    rw [h1, h2]
    linarith

lemma piece7 (t : ℝ) (hl : (49/80 : ℝ) ≤ t) (hr : t ≤ (7/10 : ℝ)) : G t + aw t ≤ (47/125 : ℝ) * Real.cosh t := by
  have h1 : tri (t / (7/10 : ℝ)) = (-3/1 : ℝ) + (40/7 : ℝ) * t := by
    rw [tri_down (0) (t / (7/10 : ℝ)) (by push_cast; rw [le_div_iff₀ (by norm_num)]; linarith) (by push_cast; rw [div_le_iff₀ (by norm_num)]; linarith)]
    push_cast; ring
  have h2 : tri (t / (7/20 : ℝ)) = (-7/1 : ℝ) + (80/7 : ℝ) * t := by
    rw [tri_down (1) (t / (7/20 : ℝ)) (by push_cast; rw [le_div_iff₀ (by norm_num)]; linarith) (by push_cast; rw [div_le_iff₀ (by norm_num)]; linarith)]
    push_cast; ring
  have hE : (49319/200000 : ℝ) ≤ Real.exp (-2 * (7/10 : ℝ)) := by
    refine exp_lower (7/10 : ℝ) (49319/200000 : ℝ) (by norm_num) (by norm_num) (by norm_num) ?_
    norm_num [Finset.sum_range_succ, Nat.factorial]
  refine piece t (7/10 : ℝ) (49319/200000 : ℝ) ((379917953/1048576000 : ℝ) + (1460187/11468800 : ℝ) * t) _ (by norm_num) hr hE (by linarith) ?_ ?_
  · have u0 : 0 ≤ t - (49/80 : ℝ) := by linarith
    have u1 : 0 ≤ (7/10 : ℝ) - t := by linarith
    nlinarith [mul_nonneg (mul_nonneg u0 u0) (mul_nonneg u0 u0), mul_nonneg (mul_nonneg u0 u0) (mul_nonneg u0 u1),
      mul_nonneg (mul_nonneg u0 u0) (mul_nonneg u1 u1), mul_nonneg (mul_nonneg u0 u1) (mul_nonneg u1 u1),
      mul_nonneg (mul_nonneg u1 u1) (mul_nonneg u1 u1)]
  · have c1 := cosh_tangent (21/32 : ℝ) t (by norm_num) (by linarith)
    unfold aw
    rw [h1, h2]
    linarith

lemma piece8 (t : ℝ) (hl : (7/10 : ℝ) ≤ t) (hr : t ≤ (63/80 : ℝ)) : G t + aw t ≤ (47/125 : ℝ) * Real.cosh t := by
  have h1 : tri (t / (7/10 : ℝ)) = (5/1 : ℝ) + (-40/7 : ℝ) * t := by
    rw [tri_up (1) (t / (7/10 : ℝ)) (by push_cast; rw [le_div_iff₀ (by norm_num)]; linarith) (by push_cast; rw [div_le_iff₀ (by norm_num)]; linarith)]
    push_cast; ring
  have h2 : tri (t / (7/20 : ℝ)) = (9/1 : ℝ) + (-80/7 : ℝ) * t := by
    rw [tri_up (2) (t / (7/20 : ℝ)) (by push_cast; rw [le_div_iff₀ (by norm_num)]; linarith) (by push_cast; rw [div_le_iff₀ (by norm_num)]; linarith)]
    push_cast; ring
  have hE : (103503/500000 : ℝ) ≤ Real.exp (-2 * (63/80 : ℝ)) := by
    refine exp_lower (63/80 : ℝ) (103503/500000 : ℝ) (by norm_num) (by norm_num) (by norm_num) ?_
    norm_num [Finset.sum_range_succ, Nat.factorial]
  refine piece t (63/80 : ℝ) (103503/500000 : ℝ) ((92814444913/655360000000 : ℝ) + (9517130911/21504000000 : ℝ) * t) _ (by norm_num) hr hE (by linarith) ?_ ?_
  · have u0 : 0 ≤ t - (7/10 : ℝ) := by linarith
    have u1 : 0 ≤ (63/80 : ℝ) - t := by linarith
    nlinarith [mul_nonneg (mul_nonneg u0 u0) (mul_nonneg u0 u0), mul_nonneg (mul_nonneg u0 u0) (mul_nonneg u0 u1),
      mul_nonneg (mul_nonneg u0 u0) (mul_nonneg u1 u1), mul_nonneg (mul_nonneg u0 u1) (mul_nonneg u1 u1),
      mul_nonneg (mul_nonneg u1 u1) (mul_nonneg u1 u1)]
  · have c1 := cosh_tangent (119/160 : ℝ) t (by norm_num) (by linarith)
    unfold aw
    rw [h1, h2]
    linarith

lemma piece9 (t : ℝ) (hl : (63/80 : ℝ) ≤ t) (hr : t ≤ (7/8 : ℝ)) : G t + aw t ≤ (47/125 : ℝ) * Real.cosh t := by
  have h1 : tri (t / (7/10 : ℝ)) = (5/1 : ℝ) + (-40/7 : ℝ) * t := by
    rw [tri_up (1) (t / (7/10 : ℝ)) (by push_cast; rw [le_div_iff₀ (by norm_num)]; linarith) (by push_cast; rw [div_le_iff₀ (by norm_num)]; linarith)]
    push_cast; ring
  have h2 : tri (t / (7/20 : ℝ)) = (9/1 : ℝ) + (-80/7 : ℝ) * t := by
    rw [tri_up (2) (t / (7/20 : ℝ)) (by push_cast; rw [le_div_iff₀ (by norm_num)]; linarith) (by push_cast; rw [div_le_iff₀ (by norm_num)]; linarith)]
    push_cast; ring
  have hE : (43443/250000 : ℝ) ≤ Real.exp (-2 * (7/8 : ℝ)) := by
    refine exp_lower (7/8 : ℝ) (43443/250000 : ℝ) (by norm_num) (by norm_num) (by norm_num) ?_
    norm_num [Finset.sum_range_succ, Nat.factorial]
  refine piece t (7/8 : ℝ) (43443/250000 : ℝ) ((70553646913/655360000000 : ℝ) + (10444212773/21504000000 : ℝ) * t) _ (by norm_num) hr hE (by linarith) ?_ ?_
  · have u0 : 0 ≤ t - (63/80 : ℝ) := by linarith
    have u1 : 0 ≤ (7/8 : ℝ) - t := by linarith
    nlinarith [mul_nonneg (mul_nonneg u0 u0) (mul_nonneg u0 u0), mul_nonneg (mul_nonneg u0 u0) (mul_nonneg u0 u1),
      mul_nonneg (mul_nonneg u0 u0) (mul_nonneg u1 u1), mul_nonneg (mul_nonneg u0 u1) (mul_nonneg u1 u1),
      mul_nonneg (mul_nonneg u1 u1) (mul_nonneg u1 u1)]
  · have c1 := cosh_tangent (133/160 : ℝ) t (by norm_num) (by linarith)
    unfold aw
    rw [h1, h2]
    linarith

lemma piece10 (t : ℝ) (hl : (7/8 : ℝ) ≤ t) (hr : t ≤ (15/16 : ℝ)) : G t + aw t ≤ (47/125 : ℝ) * Real.cosh t := by
  have h1 : tri (t / (7/10 : ℝ)) = (5/1 : ℝ) + (-40/7 : ℝ) * t := by
    rw [tri_up (1) (t / (7/10 : ℝ)) (by push_cast; rw [le_div_iff₀ (by norm_num)]; linarith) (by push_cast; rw [div_le_iff₀ (by norm_num)]; linarith)]
    push_cast; ring
  have h2 : tri (t / (7/20 : ℝ)) = (-11/1 : ℝ) + (80/7 : ℝ) * t := by
    rw [tri_down (2) (t / (7/20 : ℝ)) (by push_cast; rw [le_div_iff₀ (by norm_num)]; linarith) (by push_cast; rw [div_le_iff₀ (by norm_num)]; linarith)]
    push_cast; ring
  have hE : (153353/1000000 : ℝ) ≤ Real.exp (-2 * (15/16 : ℝ)) := by
    refine exp_lower (15/16 : ℝ) (153353/1000000 : ℝ) (by norm_num) (by norm_num) (by norm_num) ?_
    norm_num [Finset.sum_range_succ, Nat.factorial]
  refine piece t (15/16 : ℝ) (153353/1000000 : ℝ) ((161371041/1048576000 : ℝ) + (14901641/34406400 : ℝ) * t) _ (by norm_num) hr hE (by linarith) ?_ ?_
  · have u0 : 0 ≤ t - (7/8 : ℝ) := by linarith
    have u1 : 0 ≤ (15/16 : ℝ) - t := by linarith
    nlinarith [mul_nonneg (mul_nonneg u0 u0) (mul_nonneg u0 u0), mul_nonneg (mul_nonneg u0 u0) (mul_nonneg u0 u1),
      mul_nonneg (mul_nonneg u0 u0) (mul_nonneg u1 u1), mul_nonneg (mul_nonneg u0 u1) (mul_nonneg u1 u1),
      mul_nonneg (mul_nonneg u1 u1) (mul_nonneg u1 u1)]
  · have c1 := cosh_tangent (29/32 : ℝ) t (by norm_num) (by linarith)
    unfold aw
    rw [h1, h2]
    linarith

lemma piece11 (t : ℝ) (hl : (15/16 : ℝ) ≤ t) (hr : t ≤ (1/1 : ℝ)) : G t + aw t ≤ (47/125 : ℝ) * Real.cosh t := by
  have h1 : tri (t / (7/10 : ℝ)) = (5/1 : ℝ) + (-40/7 : ℝ) * t := by
    rw [tri_up (1) (t / (7/10 : ℝ)) (by push_cast; rw [le_div_iff₀ (by norm_num)]; linarith) (by push_cast; rw [div_le_iff₀ (by norm_num)]; linarith)]
    push_cast; ring
  have h2 : tri (t / (7/20 : ℝ)) = (-11/1 : ℝ) + (80/7 : ℝ) * t := by
    rw [tri_down (2) (t / (7/20 : ℝ)) (by push_cast; rw [le_div_iff₀ (by norm_num)]; linarith) (by push_cast; rw [div_le_iff₀ (by norm_num)]; linarith)]
    push_cast; ring
  have hE : (67667/500000 : ℝ) ≤ Real.exp (-2 * (1/1 : ℝ)) := by
    refine exp_lower (1/1 : ℝ) (67667/500000 : ℝ) (by norm_num) (by norm_num) (by norm_num) ?_
    norm_num [Finset.sum_range_succ, Nat.factorial]
  refine piece t (1/1 : ℝ) (67667/500000 : ℝ) ((128106321/1048576000 : ℝ) + (16065643/34406400 : ℝ) * t) _ (by norm_num) hr hE (by linarith) ?_ ?_
  · have u0 : 0 ≤ t - (15/16 : ℝ) := by linarith
    have u1 : 0 ≤ (1/1 : ℝ) - t := by linarith
    nlinarith [mul_nonneg (mul_nonneg u0 u0) (mul_nonneg u0 u0), mul_nonneg (mul_nonneg u0 u0) (mul_nonneg u0 u1),
      mul_nonneg (mul_nonneg u0 u0) (mul_nonneg u1 u1), mul_nonneg (mul_nonneg u0 u1) (mul_nonneg u1 u1),
      mul_nonneg (mul_nonneg u1 u1) (mul_nonneg u1 u1)]
  · have c1 := cosh_tangent (31/32 : ℝ) t (by norm_num) (by linarith)
    unfold aw
    rw [h1, h2]
    linarith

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
  rcases le_total t (7/80 : ℝ) with h0 | h0
  · exact piece0 t (by linarith) h0
  rcases le_total t (7/40 : ℝ) with h1 | h1
  · exact piece1 t (by linarith) h1
  rcases le_total t (21/80 : ℝ) with h2 | h2
  · exact piece2 t (by linarith) h2
  rcases le_total t (7/20 : ℝ) with h3 | h3
  · exact piece3 t (by linarith) h3
  rcases le_total t (7/16 : ℝ) with h4 | h4
  · exact piece4 t (by linarith) h4
  rcases le_total t (21/40 : ℝ) with h5 | h5
  · exact piece5 t (by linarith) h5
  rcases le_total t (49/80 : ℝ) with h6 | h6
  · exact piece6 t (by linarith) h6
  rcases le_total t (7/10 : ℝ) with h7 | h7
  · exact piece7 t (by linarith) h7
  rcases le_total t (63/80 : ℝ) with h8 | h8
  · exact piece8 t (by linarith) h8
  rcases le_total t (7/8 : ℝ) with h9 | h9
  · exact piece9 t (by linarith) h9
  rcases le_total t (15/16 : ℝ) with h10 | h10
  · exact piece10 t (by linarith) h10
  rcases le_total t (1/1 : ℝ) with h11 | h11
  · exact piece11 t (by linarith) h11
  exact far t (by linarith)

end NS

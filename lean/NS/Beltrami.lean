import NS.Stab

/-!
# Explicit global solutions with data of arbitrary size: curl eigenfields (Beltrami / ABC flows)

If `u₀` is smooth, `1`-periodic, divergence free and `curl u₀ = κ u₀`, then
`u(t,x) = e^{-νκ²t} u₀(x)`, `P(t,x) = -e^{-2νκ²t} |u₀(x)|²/2` is a classical solution, whatever the
size of `u₀`.  This is classical mathematics; it says nothing about general data.
-/

namespace NS.Phys

open Finset Set
open scoped ContDiff

noncomputable section

abbrev V3 := Fin 3 → ℝ

/-- smooth, `1`-periodic, divergence-free initial field (the fields of `NS.SmoothDatum1`) -/
structure Datum1 (u0 : V3 → V3) : Prop where
  smooth : ContDiff ℝ ∞ u0
  periodic : ∀ x j, u0 (x + Pi.single j 1) = u0 x
  divfree : ∀ x, ∑ i, pdd i (fun y => u0 y i) x = 0

/-- `curl u₀ = κ u₀`, written out in components -/
structure CurlEigen (κ : ℝ) (u0 : V3 → V3) : Prop where
  c0 : ∀ x, pdd 1 (fun y => u0 y 2) x - pdd 2 (fun y => u0 y 1) x = κ * u0 x 0
  c1 : ∀ x, pdd 2 (fun y => u0 y 0) x - pdd 0 (fun y => u0 y 2) x = κ * u0 x 1
  c2 : ∀ x, pdd 0 (fun y => u0 y 1) x - pdd 1 (fun y => u0 y 0) x = κ * u0 x 2

def belU (ν κ : ℝ) (u0 : V3 → V3) : ℝ → V3 → V3 :=
  fun t x i => Real.exp (-(ν * κ ^ 2) * t) * u0 x i

def belP (ν κ : ℝ) (u0 : V3 → V3) : ℝ → V3 → ℝ :=
  fun t x => -(Real.exp (-(ν * κ ^ 2) * t) ^ 2 / 2) * (u0 x 0 ^ 2 + u0 x 1 ^ 2 + u0 x 2 ^ 2)

section calc_lemmas

lemma pd_contDiff {f : V3 → ℝ} (hf : ContDiff ℝ ∞ f) (j : Fin 3) : ContDiff ℝ ∞ (pdd j f) := by
  unfold pdd
  exact (hf.fderiv_right (m := ∞) (by simp)).clm_apply contDiff_const

lemma sdiff {f : V3 → ℝ} (hf : ContDiff ℝ ∞ f) : Differentiable ℝ f :=
  hf.differentiable (by simp)

lemma pd_cmul (c : ℝ) {f : V3 → ℝ} (hf : Differentiable ℝ f) (j : Fin 3) (x : V3) :
    pdd j (fun y => c * f y) x = c * pdd j f x := by
  unfold pdd
  rw [((hf x).hasFDerivAt.const_mul c).fderiv]
  simp

lemma pd_sub' {f g : V3 → ℝ} (hf : Differentiable ℝ f) (hg : Differentiable ℝ g) (j : Fin 3)
    (x : V3) : pdd j (fun y => f y - g y) x = pdd j f x - pdd j g x := by
  unfold pdd
  have h : HasFDerivAt (fun y => f y - g y) _ x := (hf x).hasFDerivAt.sub (hg x).hasFDerivAt
  rw [h.fderiv]
  simp

lemma pd_add' {f g : V3 → ℝ} (hf : Differentiable ℝ f) (hg : Differentiable ℝ g) (j : Fin 3)
    (x : V3) : pdd j (fun y => f y + g y) x = pdd j f x + pdd j g x := by
  unfold pdd
  have h : HasFDerivAt (fun y => f y + g y) _ x := (hf x).hasFDerivAt.add (hg x).hasFDerivAt
  rw [h.fderiv]
  simp

lemma pd_sq {f : V3 → ℝ} (hf : Differentiable ℝ f) (j : Fin 3) (x : V3) :
    pdd j (fun y => f y ^ 2) x = 2 * f x * pdd j f x := by
  unfold pdd
  rw [((hf x).hasFDerivAt.pow 2).fderiv]
  simp

lemma pd_comm {f : V3 → ℝ} (hf : ContDiff ℝ ∞ f) (i j : Fin 3) (x : V3) :
    pdd i (pdd j f) x = pdd j (pdd i f) x := by
  have h2 : ContDiffAt ℝ 2 f x := (hf.of_le (WithTop.coe_le_coe.2 le_top)).contDiffAt
  have sym : IsSymmSndFDerivAt ℝ f x := h2.isSymmSndFDerivAt (by simp)
  have hd : DifferentiableAt ℝ (fderiv ℝ f) x :=
    (hf.fderiv_right (m := ∞) (by simp)).differentiable (by simp) x
  have e : ∀ a b : Fin 3, pdd a (pdd b f) x
      = fderiv ℝ (fderiv ℝ f) x (Pi.single a 1) (Pi.single b 1) := by
    intro a b
    unfold pdd
    rw [fderiv_clm_apply hd (differentiableAt_const _)]
    simp
  rw [e, e]
  exact sym _ _

end calc_lemmas

/-- a divergence-free curl eigenfield satisfies `Δu = -κ² u` -/
lemma lap_eigen {κ : ℝ} {u0 : V3 → V3} (h : Datum1 u0) (hc : CurlEigen κ u0)
    (i : Fin 3) (x : V3) :
    ∑ j, pdd j (pdd j (fun y => u0 y i)) x = -κ ^ 2 * u0 x i := by
  have s : ∀ i, ContDiff ℝ ∞ fun y => u0 y i := fun i => contDiff_pi.1 h.smooth i
  have dp : ∀ i j, Differentiable ℝ (pdd j fun y => u0 y i) := fun i j =>
    sdiff (pd_contDiff (s i) j)
  -- derivatives of the three curl identities
  have C0 : ∀ j, pdd j (pdd 1 fun y => u0 y 2) x - pdd j (pdd 2 fun y => u0 y 1) x
      = κ * pdd j (fun y => u0 y 0) x := by
    intro j
    rw [← pd_sub' (dp 2 1) (dp 1 2), ← pd_cmul κ (sdiff (s 0))]
    exact congrArg (fun f => pdd j f x) (funext hc.c0)
  have C1 : ∀ j, pdd j (pdd 2 fun y => u0 y 0) x - pdd j (pdd 0 fun y => u0 y 2) x
      = κ * pdd j (fun y => u0 y 1) x := by
    intro j
    rw [← pd_sub' (dp 0 2) (dp 2 0), ← pd_cmul κ (sdiff (s 1))]
    exact congrArg (fun f => pdd j f x) (funext hc.c1)
  have C2 : ∀ j, pdd j (pdd 0 fun y => u0 y 1) x - pdd j (pdd 1 fun y => u0 y 0) x
      = κ * pdd j (fun y => u0 y 2) x := by
    intro j
    rw [← pd_sub' (dp 1 0) (dp 0 1), ← pd_cmul κ (sdiff (s 2))]
    exact congrArg (fun f => pdd j f x) (funext hc.c2)
  -- derivatives of the divergence
  have Dv : ∀ j, pdd j (pdd 0 fun y => u0 y 0) x + pdd j (pdd 1 fun y => u0 y 1) x
      + pdd j (pdd 2 fun y => u0 y 2) x = 0 := by
    intro j
    rw [← pd_add' (dp 0 0) (dp 1 1)]
    rw [← pd_add' (f := fun y => pdd 0 (fun y => u0 y 0) y + pdd 1 (fun y => u0 y 1) y)
      ((dp 0 0).add (dp 1 1)) (dp 2 2)]
    have z : (fun y => pdd 0 (fun y => u0 y 0) y + pdd 1 (fun y => u0 y 1) y
        + pdd 2 (fun y => u0 y 2) y) = fun _ => (0 : ℝ) := by
      funext y
      have := h.divfree y
      simpa only [Fin.sum_univ_three] using this
    rw [z]
    simp [pdd]
  have c0 := hc.c0 x
  have c1 := hc.c1 x
  have c2 := hc.c2 x
  rw [Fin.sum_univ_three]
  fin_cases i <;> simp only [Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk]
  · have a := C2 1
    have b := C1 2
    have d := Dv 0
    rw [pd_comm (s 1) 1 0] at a
    rw [pd_comm (s 2) 2 0] at b
    linear_combination d - a + b - κ * c0
  · have a := C0 2
    have b := C2 0
    have d := Dv 1
    rw [pd_comm (s 2) 2 1] at a
    rw [pd_comm (s 0) 0 1] at b
    linear_combination d - a + b - κ * c1
  · have a := C1 0
    have b := C0 1
    have d := Dv 2
    rw [pd_comm (s 0) 0 2] at a
    rw [pd_comm (s 1) 1 2] at b
    linear_combination d - a + b - κ * c2

/-- **Global classical solution for every curl eigenfield, of any size.** -/
theorem beltrami_solution (ν κ : ℝ) {u0 : V3 → V3} (h : Datum1 u0) (hc : CurlEigen κ u0) :
    Sol1 ν (belU ν κ u0) (belP ν κ u0) := by
  have s : ∀ i, ContDiff ℝ ∞ fun y => u0 y i := fun i => contDiff_pi.1 h.smooth i
  have d : ∀ i, Differentiable ℝ fun y => u0 y i := fun i => sdiff (s i)
  have se : ContDiff ℝ ∞ fun z : ℝ × V3 => Real.exp (-(ν * κ ^ 2) * z.1) :=
    (contDiff_const.mul contDiff_fst).exp
  have s2 : ∀ i, ContDiff ℝ ∞ fun z : ℝ × V3 => u0 z.2 i := fun i => (s i).comp contDiff_snd
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩
  · exact (contDiff_pi.2 fun i => se.mul (s2 i)).contDiffOn
  · exact ((((se.pow 2).div_const 2).neg).mul
      ((((s2 0).pow 2).add ((s2 1).pow 2)).add ((s2 2).pow 2))).contDiffOn
  · intro t _ x j
    funext i
    simp only [belU, h.periodic]
  · intro t _ x j
    simp only [belP, h.periodic]
  · intro t _ x
    simp only [belU, pd_cmul _ (d _), ← mul_sum, h.divfree, mul_zero]
  · intro t ht x i
    set c := ν * κ ^ 2 with hcdef
    set e := Real.exp (-c * t) with he
    have dt : derivWithin (fun r => belU ν κ u0 r x i) (Set.Ici 0) t = -c * e * u0 x i := by
      have H : HasDerivAt (fun r => Real.exp (-c * r) * u0 x i)
          (Real.exp (-c * t) * -c * u0 x i) t := by
        have := (((hasDerivAt_id t).const_mul (-c)).exp).mul_const (u0 x i)
        simpa using this
      unfold belU
      rw [← hcdef, H.hasDerivWithinAt.derivWithin (uniqueDiffOn_Ici 0 t ht), ← he]
      ring
    have p1 : ∀ j k, pdd j (fun y => belU ν κ u0 t y k) x = e * pdd j (fun y => u0 y k) x :=
      fun j k => pd_cmul _ (d k) j x
    have p2 : ∀ j, pdd j (pdd j (fun y => belU ν κ u0 t y i)) x
        = e * pdd j (pdd j (fun y => u0 y i)) x := by
      intro j
      have z : pdd j (fun y => belU ν κ u0 t y i) = fun y => e * pdd j (fun w => u0 w i) y :=
        funext fun y => pd_cmul _ (d i) j y
      rw [z]
      exact pd_cmul _ (sdiff (pd_contDiff (s i) j)) j x
    have gP : pdd i (belP ν κ u0 t) x = -(e ^ 2) *
        (u0 x 0 * pdd i (fun y => u0 y 0) x + u0 x 1 * pdd i (fun y => u0 y 1) x
          + u0 x 2 * pdd i (fun y => u0 y 2) x) := by
      have q : ∀ k, Differentiable ℝ fun y => u0 y k ^ 2 := fun k => (d k).pow 2
      have q01 : Differentiable ℝ fun y => u0 y 0 ^ 2 + u0 y 1 ^ 2 := (q 0).add (q 1)
      have qs : Differentiable ℝ fun y => u0 y 0 ^ 2 + u0 y 1 ^ 2 + u0 y 2 ^ 2 := q01.add (q 2)
      unfold belP
      rw [← hcdef, ← he, pd_cmul _ qs, pd_add' q01 (q 2), pd_add' (q 0) (q 1), pd_sq (d 0),
        pd_sq (d 1), pd_sq (d 2)]
      ring
    have lap := lap_eigen h hc i x
    have c0 := hc.c0 x
    have c1 := hc.c1 x
    have c2 := hc.c2 x
    have uv : ∀ k, belU ν κ u0 t x k = e * u0 x k := fun k => rfl
    have hce : c = ν * κ ^ 2 := hcdef
    rw [dt, gP]
    simp only [p1, p2, uv, Fin.sum_univ_three] at lap ⊢
    rw [hce]
    fin_cases i <;> simp only [Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk] at lap ⊢
    · linear_combination (-(ν * e)) * lap + (e ^ 2 * u0 x 2) * c1 - (e ^ 2 * u0 x 1) * c2
    · linear_combination (-(ν * e)) * lap + (e ^ 2 * u0 x 0) * c2 - (e ^ 2 * u0 x 2) * c0
    · linear_combination (-(ν * e)) * lap + (e ^ 2 * u0 x 1) * c0 - (e ^ 2 * u0 x 0) * c1

/-! ## ABC flows: a three-parameter family of arbitrary amplitude -/

def abc (A B C : ℝ) : V3 → V3 := fun x =>
  ![A * Real.sin (2 * Real.pi * x 2) + C * Real.cos (2 * Real.pi * x 1),
    B * Real.sin (2 * Real.pi * x 0) + A * Real.cos (2 * Real.pi * x 2),
    C * Real.sin (2 * Real.pi * x 1) + B * Real.cos (2 * Real.pi * x 0)]

lemma pd_trig (a b : ℝ) (k j : Fin 3) (x : V3) :
    pdd j (fun y : V3 => a * Real.sin (2 * Real.pi * y k) + b * Real.cos (2 * Real.pi * y k)) x
      = if j = k then 2 * Real.pi * (a * Real.cos (2 * Real.pi * x k)
          - b * Real.sin (2 * Real.pi * x k)) else 0 := by
  have l := (hasFDerivAt_apply (𝕜 := ℝ) k x).const_mul (2 * Real.pi)
  have H : HasFDerivAt (fun y : V3 => a * Real.sin (2 * Real.pi * y k)
      + b * Real.cos (2 * Real.pi * y k)) _ x := (l.sin.const_mul a).add (l.cos.const_mul b)
  unfold pdd
  rw [H.fderiv]
  split_ifs with hj
  · subst hj
    simp
    ring
  · simp [Ne.symm hj]

lemma abc_eq (A B C : ℝ) :
    (fun y => abc A B C y 0) = (fun y : V3 => (A * Real.sin (2 * Real.pi * y 2)
        + 0 * Real.cos (2 * Real.pi * y 2)) + (0 * Real.sin (2 * Real.pi * y 1)
        + C * Real.cos (2 * Real.pi * y 1))) ∧
    (fun y => abc A B C y 1) = (fun y : V3 => (B * Real.sin (2 * Real.pi * y 0)
        + 0 * Real.cos (2 * Real.pi * y 0)) + (0 * Real.sin (2 * Real.pi * y 2)
        + A * Real.cos (2 * Real.pi * y 2))) ∧
    (fun y => abc A B C y 2) = (fun y : V3 => (C * Real.sin (2 * Real.pi * y 1)
        + 0 * Real.cos (2 * Real.pi * y 1)) + (0 * Real.sin (2 * Real.pi * y 0)
        + B * Real.cos (2 * Real.pi * y 0))) := by
  refine ⟨?_, ?_, ?_⟩ <;> funext y <;> simp [abc]

lemma abc_pd (A B C : ℝ) (j : Fin 3) (x : V3) :
    pdd j (fun y => abc A B C y 0) x
      = (if j = 2 then 2 * Real.pi * (A * Real.cos (2 * Real.pi * x 2)) else 0)
        + (if j = 1 then -(2 * Real.pi * (C * Real.sin (2 * Real.pi * x 1))) else 0) ∧
    pdd j (fun y => abc A B C y 1) x
      = (if j = 0 then 2 * Real.pi * (B * Real.cos (2 * Real.pi * x 0)) else 0)
        + (if j = 2 then -(2 * Real.pi * (A * Real.sin (2 * Real.pi * x 2))) else 0) ∧
    pdd j (fun y => abc A B C y 2) x
      = (if j = 1 then 2 * Real.pi * (C * Real.cos (2 * Real.pi * x 1)) else 0)
        + (if j = 0 then -(2 * Real.pi * (B * Real.sin (2 * Real.pi * x 0))) else 0) := by
  have d : ∀ (a b : ℝ) (k : Fin 3), Differentiable ℝ fun y : V3 =>
      a * Real.sin (2 * Real.pi * y k) + b * Real.cos (2 * Real.pi * y k) := by
    intro a b k; fun_prop
  obtain ⟨e0, e1, e2⟩ := abc_eq A B C
  refine ⟨?_, ?_, ?_⟩
  · rw [e0, pd_add' (d _ _ _) (d _ _ _), pd_trig, pd_trig]; simp
  · rw [e1, pd_add' (d _ _ _) (d _ _ _), pd_trig, pd_trig]; simp
  · rw [e2, pd_add' (d _ _ _) (d _ _ _), pd_trig, pd_trig]; simp

lemma abc_datum (A B C : ℝ) : Datum1 (abc A B C) := by
  refine ⟨?_, fun x j => ?_, fun x => ?_⟩
  · have c : ∀ k : Fin 3, ContDiff ℝ ∞ fun y : V3 => 2 * Real.pi * y k := fun k =>
      contDiff_const.mul (contDiff_pi.1 contDiff_id k)
    refine contDiff_pi.2 fun i => ?_
    fin_cases i <;> simp [abc]
    · exact (contDiff_const.mul (c 2).sin).add (contDiff_const.mul (c 1).cos)
    · exact (contDiff_const.mul (c 0).sin).add (contDiff_const.mul (c 2).cos)
    · exact (contDiff_const.mul (c 1).sin).add (contDiff_const.mul (c 0).cos)
  · have per : ∀ k : Fin 3,
        Real.sin (2 * Real.pi * (x + Pi.single j 1 : V3) k) = Real.sin (2 * Real.pi * x k) ∧
        Real.cos (2 * Real.pi * (x + Pi.single j 1 : V3) k) = Real.cos (2 * Real.pi * x k) := by
      intro k
      by_cases hk : k = j
      · subst hk
        rw [Pi.add_apply, Pi.single_eq_same, mul_add, mul_one]
        exact ⟨Real.sin_add_two_pi _, Real.cos_add_two_pi _⟩
      · rw [Pi.add_apply, Pi.single_eq_of_ne hk, add_zero]
        exact ⟨rfl, rfl⟩
    simp only [abc, (per _).1, (per _).2]
  · rw [Fin.sum_univ_three, (abc_pd A B C 0 x).1, (abc_pd A B C 1 x).2.1,
      (abc_pd A B C 2 x).2.2]
    simp

lemma abc_curl (A B C : ℝ) : CurlEigen (2 * Real.pi) (abc A B C) := by
  refine ⟨fun x => ?_, fun x => ?_, fun x => ?_⟩
  · rw [(abc_pd A B C 1 x).2.2, (abc_pd A B C 2 x).2.1]
    simp [abc]; ring
  · rw [(abc_pd A B C 2 x).1, (abc_pd A B C 0 x).2.2]
    simp [abc]; ring
  · rw [(abc_pd A B C 0 x).2.1, (abc_pd A B C 1 x).1]
    simp [abc]; ring

lemma belU_zero (ν κ : ℝ) (u0 : V3 → V3) : belU ν κ u0 0 = u0 := by
  funext x i; simp [belU]

/-- **Every ABC flow, with arbitrary amplitudes `A B C`, has a global classical solution.** -/
theorem abc_global (ν A B C : ℝ) : ∃ u P, Sol1 ν u P ∧ u 0 = abc A B C :=
  ⟨_, _, beltrami_solution ν (2 * Real.pi) (abc_datum A B C) (abc_curl A B C), belU_zero _ _ _⟩

end

end NS.Phys

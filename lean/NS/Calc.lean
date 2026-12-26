import NS.Imports

/-!
# Calculus on `S3 = [0,∞) × ℝ³` for the physical-space energy argument

`D k f p` is the derivative of `f : ℝ × ℝ³ → ℝ` at `p` in direction `k` (`0` = time, `k.succ` = space `k`),
taken *within* `S3`, so that it is meaningful (and continuous) up to `t = 0`.
-/

namespace NS.Phys

open Set

abbrev PS := ℝ × (Fin 3 → ℝ)

def S3 : Set PS := Ici 0 ×ˢ univ

lemma uniq_S3 : UniqueDiffOn ℝ S3 := (uniqueDiffOn_Ici 0).prod uniqueDiffOn_univ

lemma mem_S3 {p : PS} : p ∈ S3 ↔ 0 ≤ p.1 := by simp [S3]

def dirv (k : Fin 4) : PS :=
  Fin.cases ((1 : ℝ), (0 : Fin 3 → ℝ)) (fun j => ((0 : ℝ), (Pi.single j 1 : Fin 3 → ℝ))) k

@[simp] lemma dirv_zero : dirv 0 = ((1 : ℝ), (0 : Fin 3 → ℝ)) := rfl
@[simp] lemma dirv_succ (j : Fin 3) : dirv j.succ = ((0 : ℝ), (Pi.single j 1 : Fin 3 → ℝ)) := rfl

noncomputable def D (k : Fin 4) (f : PS → ℝ) (p : PS) : ℝ := fderivWithin ℝ f S3 p (dirv k)

/-- time derivative and space derivatives -/
noncomputable def Dt (f : PS → ℝ) (p : PS) : ℝ := D 0 f p
noncomputable def Ds (j : Fin 3) (f : PS → ℝ) (p : PS) : ℝ := D j.succ f p

lemma Ds_eq (j : Fin 3) (f : PS → ℝ) : Ds j f = D j.succ f := rfl
lemma Dt_eq (f : PS → ℝ) : Dt f = D 0 f := rfl

section Basic
variable {f g : PS → ℝ} {p : PS} {k : Fin 4}

lemma D_hasFDeriv {L : PS →L[ℝ] ℝ} (h : HasFDerivWithinAt f L S3 p) (hp : p ∈ S3) :
    D k f p = L (dirv k) := by
  simp only [D]; rw [h.fderivWithin (uniq_S3 p hp)]

lemma D_add (hp : p ∈ S3) (hf : DifferentiableWithinAt ℝ f S3 p)
    (hg : DifferentiableWithinAt ℝ g S3 p) :
    D k (fun q => f q + g q) p = D k f p + D k g p := by
  have h : HasFDerivWithinAt (fun q => f q + g q) _ S3 p :=
    hf.hasFDerivWithinAt.add hg.hasFDerivWithinAt
  rw [D_hasFDeriv h hp]
  simp [D]

lemma D_sub (hp : p ∈ S3) (hf : DifferentiableWithinAt ℝ f S3 p)
    (hg : DifferentiableWithinAt ℝ g S3 p) :
    D k (fun q => f q - g q) p = D k f p - D k g p := by
  have h : HasFDerivWithinAt (fun q => f q - g q) _ S3 p :=
    hf.hasFDerivWithinAt.sub hg.hasFDerivWithinAt
  rw [D_hasFDeriv h hp]
  simp [D]

lemma D_mul (hp : p ∈ S3) (hf : DifferentiableWithinAt ℝ f S3 p)
    (hg : DifferentiableWithinAt ℝ g S3 p) :
    D k (fun q => f q * g q) p = f p * D k g p + g p * D k f p := by
  have h : HasFDerivWithinAt (fun q => f q * g q) _ S3 p :=
    hf.hasFDerivWithinAt.mul hg.hasFDerivWithinAt
  rw [D_hasFDeriv h hp]
  simp [D]

lemma D_const_mul (hp : p ∈ S3) (c : ℝ) (hf : DifferentiableWithinAt ℝ f S3 p) :
    D k (fun q => c * f q) p = c * D k f p := by
  have h : HasFDerivWithinAt (fun q => c * f q) _ S3 p := hf.hasFDerivWithinAt.const_mul c
  rw [D_hasFDeriv h hp]
  simp [D]

lemma D_congr (h : ∀ q ∈ S3, f q = g q) (hp : p ∈ S3) : D k f p = D k g p := by
  simp only [D]
  rw [fderivWithin_congr (fun q hq => h q hq) (h p hp)]

lemma D_expt (hp : p ∈ S3) (c : ℝ) :
    D k (fun q : PS => Real.exp (c * q.1)) p = c * Real.exp (c * p.1) * (dirv k).1 := by
  have h : HasFDerivAt (fun q : PS => Real.exp (c * q.1))
      (Real.exp (c * p.1) • (c • ContinuousLinearMap.fst ℝ ℝ (Fin 3 → ℝ))) p :=
    ((hasFDerivAt_fst (𝕜 := ℝ) (p := p)).const_mul c).exp
  rw [D_hasFDeriv h.hasFDerivWithinAt hp]
  simp
  ring

lemma smD {m n : WithTop ℕ∞} (hf : ContDiffOn ℝ n f S3) (h : m + 1 ≤ n) (k : Fin 4) :
    ContDiffOn ℝ m (D k f) S3 :=
  (hf.fderivWithin uniq_S3 h).clm_apply contDiffOn_const

lemma dwa {n : WithTop ℕ∞} (hf : ContDiffOn ℝ n f S3) (hn : n ≠ 0) (hp : p ∈ S3) :
    DifferentiableWithinAt ℝ f S3 p := hf.differentiableOn hn p hp

lemma dAdd (hf : DifferentiableWithinAt ℝ f S3 p) (hg : DifferentiableWithinAt ℝ g S3 p) :
    DifferentiableWithinAt ℝ (fun q => f q + g q) S3 p := hf.add hg
lemma dSub (hf : DifferentiableWithinAt ℝ f S3 p) (hg : DifferentiableWithinAt ℝ g S3 p) :
    DifferentiableWithinAt ℝ (fun q => f q - g q) S3 p := hf.sub hg
lemma dMul (hf : DifferentiableWithinAt ℝ f S3 p) (hg : DifferentiableWithinAt ℝ g S3 p) :
    DifferentiableWithinAt ℝ (fun q => f q * g q) S3 p := hf.mul hg
lemma dCmul (c : ℝ) (hf : DifferentiableWithinAt ℝ f S3 p) :
    DifferentiableWithinAt ℝ (fun q => c * f q) S3 p := hf.const_mul c

end Basic

/-! ## Sum of three squares -/

def sq3 (w : Fin 3 → PS → ℝ) : PS → ℝ := fun p => w 0 p * w 0 p + w 1 p * w 1 p + w 2 p * w 2 p

section sq
variable {w : Fin 3 → PS → ℝ} {p : PS}

lemma D_sq3 (hw : ∀ i, ContDiffOn ℝ 2 (w i) S3) (hp : p ∈ S3) (k : Fin 4) :
    D k (sq3 w) p = 2 * (w 0 p * D k (w 0) p + w 1 p * D k (w 1) p + w 2 p * D k (w 2) p) := by
  have d : ∀ i, DifferentiableWithinAt ℝ (w i) S3 p := fun i => dwa (hw i) (by norm_num) hp
  have e : sq3 w = fun q => (w 0 q * w 0 q + w 1 q * w 1 q) + w 2 q * w 2 q := rfl
  rw [e, D_add hp (dAdd (dMul (d 0) (d 0)) (dMul (d 1) (d 1))) (dMul (d 2) (d 2)),
    D_add hp (dMul (d 0) (d 0)) (dMul (d 1) (d 1)), D_mul hp (d 0) (d 0), D_mul hp (d 1) (d 1),
    D_mul hp (d 2) (d 2)]
  ring

lemma D_D_sq3 (hw : ∀ i, ContDiffOn ℝ 2 (w i) S3) (hp : p ∈ S3) (k m : Fin 4) :
    D m (D k (sq3 w)) p =
      2 * ((D m (w 0) p * D k (w 0) p + w 0 p * D m (D k (w 0)) p) +
        (D m (w 1) p * D k (w 1) p + w 1 p * D m (D k (w 1)) p) +
        (D m (w 2) p * D k (w 2) p + w 2 p * D m (D k (w 2)) p)) := by
  have d : ∀ i, DifferentiableWithinAt ℝ (w i) S3 p := fun i => dwa (hw i) (by norm_num) hp
  have dk : ∀ i, DifferentiableWithinAt ℝ (D k (w i)) S3 p := fun i =>
    dwa (smD (m := 1) (hw i) (by norm_num) k) (by norm_num) hp
  have e : ∀ q ∈ S3, D k (sq3 w) q = 2 * ((w 0 q * D k (w 0) q + w 1 q * D k (w 1) q) +
      w 2 q * D k (w 2) q) := fun q hq => by rw [D_sq3 hw hq k]
  rw [D_congr (g := fun q => 2 * ((w 0 q * D k (w 0) q + w 1 q * D k (w 1) q) +
      w 2 q * D k (w 2) q)) e hp]
  rw [D_const_mul hp 2 (dAdd (dAdd (dMul (d 0) (dk 0)) (dMul (d 1) (dk 1))) (dMul (d 2) (dk 2))),
    D_add hp (dAdd (dMul (d 0) (dk 0)) (dMul (d 1) (dk 1))) (dMul (d 2) (dk 2)),
    D_add hp (dMul (d 0) (dk 0)) (dMul (d 1) (dk 1)), D_mul hp (d 0) (dk 0), D_mul hp (d 1) (dk 1),
    D_mul hp (d 2) (dk 2)]
  ring

lemma contDiffOn_sq3 {n : WithTop ℕ∞} (hw : ∀ i, ContDiffOn ℝ n (w i) S3) :
    ContDiffOn ℝ n (sq3 w) S3 :=
  (((hw 0).mul (hw 0)).add ((hw 1).mul (hw 1))).add ((hw 2).mul (hw 2))

end sq

/-! ## The flux field -/

lemma D_flux {E a q r w π : PS → ℝ} {p : PS} {s : Fin 4} (hp : p ∈ S3) (ν : ℝ)
    (hE : D s E p = 0) (dE : DifferentiableWithinAt ℝ E S3 p)
    (da : DifferentiableWithinAt ℝ a S3 p) (dq : DifferentiableWithinAt ℝ q S3 p)
    (dr : DifferentiableWithinAt ℝ r S3 p) (dw : DifferentiableWithinAt ℝ w S3 p)
    (dπ : DifferentiableWithinAt ℝ π S3 p) :
    D s (fun x => E x * (a x * q x - ν * r x + 2 * w x * π x)) p =
      E p * (D s a p * q p + a p * D s q p - ν * D s r p +
        2 * (D s w p * π p + w p * D s π p)) := by
  have dG : DifferentiableWithinAt ℝ (fun x => a x * q x - ν * r x + 2 * w x * π x) S3 p :=
    dAdd (dSub (dMul da dq) (dCmul ν dr)) (dMul (dCmul 2 dw) dπ)
  rw [D_mul hp dE dG, hE, mul_zero, add_zero,
    D_add hp (dSub (dMul da dq) (dCmul ν dr)) (dMul (dCmul 2 dw) dπ),
    D_sub hp (dMul da dq) (dCmul ν dr), D_mul hp da dq, D_const_mul hp ν dr,
    D_mul hp (dCmul 2 dw) dπ, D_const_mul hp 2 dw]
  ring

lemma pair_bound (x y b M : ℝ) (hb : |b| ≤ M) : -(M * (x * x + y * y) / 2) ≤ x * y * b := by
  have h1 : |x * y| ≤ (x * x + y * y) / 2 := by
    rw [abs_le]; constructor <;> nlinarith [sq_nonneg (x + y), sq_nonneg (x - y)]
  have h2 : |x * y * b| ≤ (x * x + y * y) / 2 * M := by
    rw [abs_mul]
    exact mul_le_mul h1 hb (abs_nonneg _) (by nlinarith [mul_self_nonneg x, mul_self_nonneg y])
  have := neg_abs_le (x * y * b)
  nlinarith

/-! ## The pointwise energy inequality -/

def Wf (A B : Fin 3 → PS → ℝ) (i : Fin 3) : PS → ℝ := fun p => A i p - B i p
def Pif (Pp Q : PS → ℝ) : PS → ℝ := fun p => Pp p - Q p
noncomputable def Ee (K : ℝ) : PS → ℝ := fun p => Real.exp (-2 * K * p.1)

/-- the divergence-form field: component `0` is the weighted energy density, `j+1` its flux -/
noncomputable def Fld (A B : Fin 3 → PS → ℝ) (Pp Q : PS → ℝ) (ν K : ℝ) : Fin 4 → PS → ℝ :=
  Fin.cases (motive := fun _ => PS → ℝ)
    (fun p => Ee K p * sq3 (Wf A B) p)
    (fun j p => Ee K p * (A j p * sq3 (Wf A B) p - ν * D j.succ (sq3 (Wf A B)) p
      + 2 * Wf A B j p * Pif Pp Q p))

section Main
variable (A B : Fin 3 → PS → ℝ) (Pp Q : PS → ℝ) (ν K : ℝ) {p : PS}

theorem div_le (hp : p ∈ S3) (hν : 0 ≤ ν)
    (hA : ∀ i, ContDiffOn ℝ 3 (A i) S3) (hB : ∀ i, ContDiffOn ℝ 3 (B i) S3)
    (hP : ContDiffOn ℝ 3 Pp S3) (hQ : ContDiffOn ℝ 3 Q S3)
    (dA : Ds 0 (A 0) p + Ds 1 (A 1) p + Ds 2 (A 2) p = 0)
    (dB : Ds 0 (B 0) p + Ds 1 (B 1) p + Ds 2 (B 2) p = 0)
    (mA : ∀ i, Dt (A i) p + (A 0 p * Ds 0 (A i) p + A 1 p * Ds 1 (A i) p + A 2 p * Ds 2 (A i) p)
      = ν * (Ds 0 (Ds 0 (A i)) p + Ds 1 (Ds 1 (A i)) p + Ds 2 (Ds 2 (A i)) p) - Ds i Pp p)
    (mB : ∀ i, Dt (B i) p + (B 0 p * Ds 0 (B i) p + B 1 p * Ds 1 (B i) p + B 2 p * Ds 2 (B i) p)
      = ν * (Ds 0 (Ds 0 (B i)) p + Ds 1 (Ds 1 (B i)) p + Ds 2 (Ds 2 (B i)) p) - Ds i Q p)
    (hM : ∀ i j, |Ds j (B i) p| ≤ K / 3) :
    ∑ k : Fin 4, D k (Fld A B Pp Q ν K k) p ≤ 0 := by
  have hA2 : ∀ i, ContDiffOn ℝ 2 (A i) S3 := fun i => (hA i).of_le (by norm_num)
  have hB2 : ∀ i, ContDiffOn ℝ 2 (B i) S3 := fun i => (hB i).of_le (by norm_num)
  have hW : ∀ i, ContDiffOn ℝ 2 (Wf A B i) S3 := fun i => (hA2 i).sub (hB2 i)
  have hPi : ContDiffOn ℝ 2 (Pif Pp Q) S3 :=
    (hP.of_le (by norm_num)).sub (hQ.of_le (by norm_num))
  -- differentiability facts
  have dwA : ∀ q ∈ S3, ∀ i, DifferentiableWithinAt ℝ (A i) S3 q := fun q hq i =>
    dwa (hA i) (by norm_num) hq
  have dwB : ∀ q ∈ S3, ∀ i, DifferentiableWithinAt ℝ (B i) S3 q := fun q hq i =>
    dwa (hB i) (by norm_num) hq
  have dDA : ∀ q ∈ S3, ∀ i k, DifferentiableWithinAt ℝ (D k (A i)) S3 q := fun q hq i k =>
    dwa (smD (m := 2) (hA i) (by norm_num) k) (by norm_num) hq
  have dDB : ∀ q ∈ S3, ∀ i k, DifferentiableWithinAt ℝ (D k (B i)) S3 q := fun q hq i k =>
    dwa (smD (m := 2) (hB i) (by norm_num) k) (by norm_num) hq
  -- derivatives of `W`
  have dW1 : ∀ q ∈ S3, ∀ k i, D k (Wf A B i) q = D k (A i) q - D k (B i) q := fun q hq k i =>
    D_sub hq (dwA q hq i) (dwB q hq i)
  have dW2 : ∀ k m i, D m (D k (Wf A B i)) p = D m (D k (A i)) p - D m (D k (B i)) p := by
    intro k m i
    rw [D_congr (g := fun q => D k (A i) q - D k (B i) q) (fun q hq => dW1 q hq k i) hp]
    exact D_sub hp (dDA p hp i k) (dDB p hp i k)
  have dPi : ∀ k, D k (Pif Pp Q) p = D k Pp p - D k Q p := fun k =>
    D_sub hp (dwa hP (by norm_num) hp) (dwa hQ (by norm_num) hp)
  have hE0 : D 0 (Ee K) p = -2 * K * Ee K p := by
    unfold Ee; rw [D_expt hp]; simp
  have hEs : ∀ j : Fin 3, D j.succ (Ee K) p = 0 := fun j => by
    unfold Ee; rw [D_expt hp]; simp
  have dE : DifferentiableWithinAt ℝ (Ee K) S3 p := by
    unfold Ee
    have : Differentiable ℝ (fun q : PS => Real.exp (-2 * K * q.1)) := by fun_prop
    exact (this p).differentiableWithinAt
  have hq2 : ContDiffOn ℝ 2 (sq3 (Wf A B)) S3 := contDiffOn_sq3 hW
  have dq : DifferentiableWithinAt ℝ (sq3 (Wf A B)) S3 p := dwa hq2 (by norm_num) hp
  have dr : ∀ j : Fin 3, DifferentiableWithinAt ℝ (D j.succ (sq3 (Wf A B))) S3 p := fun j =>
    dwa (smD (m := 1) hq2 (by norm_num) _) (by norm_num) hp
  have dwW : ∀ i, DifferentiableWithinAt ℝ (Wf A B i) S3 p := fun i => dwa (hW i) (by norm_num) hp
  have dpi : DifferentiableWithinAt ℝ (Pif Pp Q) S3 p := dwa hPi (by norm_num) hp
  have flux : ∀ j : Fin 3, D j.succ (fun x => Ee K x * (A j x * sq3 (Wf A B) x
      - ν * D j.succ (sq3 (Wf A B)) x + 2 * Wf A B j x * Pif Pp Q x)) p =
      Ee K p * (D j.succ (A j) p * sq3 (Wf A B) p + A j p * D j.succ (sq3 (Wf A B)) p
        - ν * D j.succ (D j.succ (sq3 (Wf A B))) p
        + 2 * (D j.succ (Wf A B j) p * Pif Pp Q p + Wf A B j p * D j.succ (Pif Pp Q) p)) :=
    fun j => D_flux hp ν (hEs j) dE (dwA p hp j) dq (dr j) (dwW j) dpi
  have time : D 0 (fun x => Ee K x * sq3 (Wf A B) x) p =
      Ee K p * D 0 (sq3 (Wf A B)) p + sq3 (Wf A B) p * (-2 * K * Ee K p) := by
    rw [D_mul hp dE dq, hE0]
  rw [Fin.sum_univ_succ]
  simp only [Fld, Fin.cases_zero, Fin.cases_succ]
  rw [Fin.sum_univ_three]
  rw [time, flux 0, flux 1, flux 2]
  simp only [D_sq3 hW hp, D_D_sq3 hW hp, dW1 p hp, dW2, dPi]
  simp only [sq3, Wf, Pif]
  simp only [Ds_eq, Dt_eq] at dA dB mA mB hM
  have hG : 0 ≤ ∑ i : Fin 3, ∑ j : Fin 3, (D j.succ (A i) p - D j.succ (B i) p) ^ 2 :=
    Finset.sum_nonneg fun i _ => Finset.sum_nonneg fun j _ => sq_nonneg _
  have hpb := fun i j => pair_bound (A i p - B i p) (A j p - B j p) (D j.succ (B i) p) (K / 3)
    (hM i j)
  have hE : 0 ≤ Ee K p := (Real.exp_pos _).le
  have key : -2 * K * (∑ i : Fin 3, (A i p - B i p) ^ 2)
      - 2 * ν * (∑ i : Fin 3, ∑ j : Fin 3, (D j.succ (A i) p - D j.succ (B i) p) ^ 2)
      - 2 * (∑ i : Fin 3, ∑ j : Fin 3, (A i p - B i p) * (A j p - B j p) * D j.succ (B i) p)
      ≤ 0 := by
    have hνG := mul_nonneg hν hG
    simp only [Fin.sum_univ_three] at hνG ⊢
    have := hpb 0 0; have := hpb 0 1; have := hpb 0 2
    have := hpb 1 0; have := hpb 1 1; have := hpb 1 2
    have := hpb 2 0; have := hpb 2 1; have := hpb 2 2
    nlinarith
  refine le_of_eq_of_le (b := Ee K p * (-2 * K * (∑ i : Fin 3, (A i p - B i p) ^ 2)
      - 2 * ν * (∑ i : Fin 3, ∑ j : Fin 3, (D j.succ (A i) p - D j.succ (B i) p) ^ 2)
      - 2 * (∑ i : Fin 3, ∑ j : Fin 3, (A i p - B i p) * (A j p - B j p) * D j.succ (B i) p)))
    ?_ (mul_nonpos_of_nonneg_of_nonpos hE key)
  simp only [Fin.sum_univ_three]
  have a0 := mA 0; have a1 := mA 1; have a2 := mA 2
  have b0 := mB 0; have b1 := mB 1; have b2 := mB 2
  linear_combination (Ee K p * ((A 0 p - B 0 p) ^ 2 + (A 1 p - B 1 p) ^ 2 + (A 2 p - B 2 p) ^ 2)) * dA
    + (2 * Ee K p * (Pp p - Q p)) * dA - (2 * Ee K p * (Pp p - Q p)) * dB
    + (2 * Ee K p * (A 0 p - B 0 p)) * (a0 - b0) + (2 * Ee K p * (A 1 p - B 1 p)) * (a1 - b1)
    + (2 * Ee K p * (A 2 p - B 2 p)) * (a2 - b2)

end Main

end NS.Phys

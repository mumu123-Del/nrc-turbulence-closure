/-!
# 从 Peano 公理出发构造自然数算术

本文件不使用 Lean 内置的 `Nat`。唯一的原始对象是归纳类型 `N`，
它由两条构造规则给出：`zero : N` 与 `succ : N → N`。
这是 Peano 公理的直接形式化：零是自然数，每个自然数都有唯一的后继，
并且归纳原理成立（由 `N` 的归纳定义自动给出）。

所有定理都只依赖这个归纳定义和 Lean 的逻辑，没有额外公理。
它与 Navier–Stokes、克雷命题无关。
-/

namespace Foundations

inductive N : Type where
  | zero : N
  | succ : N → N
  deriving Repr

open N

/-- 加法由对第二个参数的递归定义。 -/
def add : N → N → N
  | m, zero => m
  | m, succ n => succ (add m n)

/-- 乘法由对第二个参数的递归定义。 -/
def mul : N → N → N
  | _, zero => zero
  | m, succ n => add (mul m n) m

instance : Add N := ⟨add⟩
instance : Mul N := ⟨mul⟩

theorem add_zero (m : N) : m + zero = m := rfl

theorem add_succ (m n : N) : m + succ n = succ (m + n) := rfl

theorem zero_add (n : N) : zero + n = n := by
  induction n with
  | zero => rfl
  | succ n ih => exact congrArg succ ih

theorem succ_add (m n : N) : succ m + n = succ (m + n) := by
  induction n with
  | zero => rfl
  | succ n ih => exact congrArg succ ih

theorem add_comm (m n : N) : m + n = n + m := by
  induction n with
  | zero => exact (zero_add m).symm
  | succ n ih => rw [add_succ, ih, succ_add]

theorem add_assoc (a b c : N) : a + b + c = a + (b + c) := by
  induction c with
  | zero => rfl
  | succ c ih => rw [add_succ, add_succ, add_succ, ih]

theorem zero_mul (n : N) : zero * n = zero := by
  induction n with
  | zero => rfl
  | succ n ih => show zero * n + zero = zero; rw [add_zero, ih]

theorem mul_succ (m n : N) : m * succ n = m * n + m := rfl

theorem mul_zero (m : N) : m * zero = zero := rfl

theorem succ_mul (m n : N) : succ m * n = m * n + n := by
  induction n with
  | zero => rfl
  | succ n ih =>
    -- 目标：succ m * succ n = m * succ n + succ n
    show succ m * n + succ m = (m * n + m) + succ n
    rw [ih, add_succ, add_succ, add_assoc, add_assoc, add_comm n m]

end Foundations

#print axioms Foundations.add_comm
#print axioms Foundations.add_assoc
#print axioms Foundations.succ_mul

"""数值核验：模型满足 W1、W2，并验证定理 1 的不等式（纯 Python，无第三方依赖）。"""
import cmath
import math
import random

random.seed(0)
nu = 0.1
ks = [k for k in range(-8, 9) if k != 0]
a0 = [complex(random.gauss(0, 1), random.gauss(0, 1)) for _ in ks]


def E(t):
    return sum(abs(a * math.exp(-nu * k * k * t)) ** 2 for a, k in zip(a0, ks))


def D(t):
    return 2 * nu * sum(k * k * abs(a * math.exp(-nu * k * k * t)) ** 2 for a, k in zip(a0, ks))


lam = 2 * nu
n = 2001
ts = [20.0 * i / (n - 1) for i in range(n)]
worst_ratio = 0.0
for t in ts:
    e, d = E(t), D(t)
    # W2: D >= lam * E
    assert d >= lam * e - 1e-12, f"W2 fails at t={t}"
    # 定理 1: E(t) <= E(0) e^{-lam t}
    bound = E(0.0) * math.exp(-lam * t)
    assert e <= bound + 1e-12, f"Theorem 1 fails at t={t}"
    worst_ratio = max(worst_ratio, e / bound)

# W1: dE/dt = -D（中心差分）
h = 1e-5
for t in [0.5, 3.0, 10.0]:
    dE = (E(t + h) - E(t - h)) / (2 * h)
    assert abs(dE + D(t)) < 1e-6 * max(1.0, D(t)), f"W1 fails at t={t}"

print("W1、W2、定理 1 数值核验通过。")
print(f"最大比值 E(t)/bound(t) = {worst_ratio:.6f}（应 ≤ 1）")

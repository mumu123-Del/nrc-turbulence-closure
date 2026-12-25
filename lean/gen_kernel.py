import math, numpy as np
from fractions import Fraction as F
lam,a,b=F(47,125),F(2,125),F(1,250)
P1,P2=F(7,10),F(7,20)
def lin(x_mid,P):
    k=math.floor(x_mid/P); fr=x_mid/P-k
    # value = c0 + c1*t
    if fr<F(1,2): return (1+4*k, -4/P), k, True
    return (1-4*(k+1), 4/P), k, False
pts=[F(7,80)*i for i in range(11)]+[F(15,16),F(1)]
out=[]; names=[]
for i,(l,r) in enumerate(zip(pts,pts[1:])):
    m=(l+r)/2
    E=F(math.floor(math.exp(-2*float(r))*10**6)-1,10**6)
    (c10,c11),k1,h1=lin(m,P1); (c20,c21),k2,h2=lin(m,P2)
    cv=lambda t:1+t**2/2+t**4/24
    d=lambda t:t+t**3/6
    L0=lam*(cv(m)-d(m)*m)-a*c10-b*c20; L1=lam*d(m)-a*c11-b*c21
    ts=np.linspace(float(l),float(r),200)
    L=float(L0)+float(L1)*ts
    val=4*L**2*(1+float(E)*(1+2*(float(r)-ts)+2*(float(r)-ts)**2))-1
    print(i,float(l),float(r),val.min())
    def q(x): return f"({x.numerator}/{x.denominator} : ℝ)"
    triT=[]
    for j,(P,c0,c1,k,h) in enumerate([(P1,c10,c11,k1,h1),(P2,c20,c21,k2,h2)]):
        lemma = "tri_up" if h else "tri_down"
        triT.append(f"  have h{j+1} : tri (t / {q(P)}) = {q(c0)} + {q(c1)} * t := by\n    rw [{lemma} ({k}) (t / {q(P)}) (by push_cast; rw [le_div_iff₀ (by norm_num)]; linarith) (by push_cast; rw [div_le_iff₀ (by norm_num)]; linarith)]\n    push_cast; ring\n")
    w=r-l
    out.append(f"""lemma piece{i} (t : ℝ) (hl : {q(l)} ≤ t) (hr : t ≤ {q(r)}) : G t + aw t ≤ {q(lam)} * Real.cosh t := by
{''.join(triT)}  have hE : {q(E)} ≤ Real.exp (-2 * {q(r)}) := by
    refine exp_lower {q(r)} {q(E)} (by norm_num) (by norm_num) (by norm_num) ?_
    norm_num [Finset.sum_range_succ, Nat.factorial]
  refine piece t {q(r)} {q(E)} ({q(L0)} + {q(L1)} * t) _ (by norm_num) hr hE (by linarith) ?_ ?_
  · have u0 : 0 ≤ t - {q(l)} := by linarith
    have u1 : 0 ≤ {q(r)} - t := by linarith
    nlinarith [mul_nonneg (mul_nonneg u0 u0) (mul_nonneg u0 u0), mul_nonneg (mul_nonneg u0 u0) (mul_nonneg u0 u1),
      mul_nonneg (mul_nonneg u0 u0) (mul_nonneg u1 u1), mul_nonneg (mul_nonneg u0 u1) (mul_nonneg u1 u1),
      mul_nonneg (mul_nonneg u1 u1) (mul_nonneg u1 u1)]
  · have c1 := cosh_tangent {q(m)} t (by norm_num) (by linarith)
    unfold aw
    rw [h1, h2]
    linarith
""")
    names.append((i,l,r))
split="".join(f"  rcases le_total t ({r.numerator}/{r.denominator} : ℝ) with h{i} | h{i}\n  · exact piece{i} t (by linarith) h{i}\n" for i,l,r in names)
head=open('kernel_head.lean').read()
tail=open('kernel_tail.lean').read().replace('  SPLIT\n',split)
open('NS/Kernel.lean','w').write(head+"\n".join(out)+tail)

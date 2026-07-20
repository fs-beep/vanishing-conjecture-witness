# Explicit witness for the failure of Zhao's Vanishing Conjecture (degree-4 homogeneous form).
# Pipeline: Alpoge's 3D Keller counterexample F0
#   -> normalize (linear automorphism)                        [witnesses preserved]
#   -> BCW Prop 3.1 degree reduction to degree <= 3           [automorphism compositions]
#   -> BCW doubling to X + N with J(N) nilpotent              [automorphism compositions]
#   -> BCW T-homogenization: L = id + H3, H3 cubic homog      [T=1 specialization lemma]
#   -> de Bondt-van den Essen symmetrization P = i*sum v_j H3_j(u+iv), quartic homogeneous
# Direct machine checks: every witness transport is verified by exact evaluation,
# and the final collision is verified directly on G_P = z - grad(P).
from fractions import Fraction as Fr
import sys
sys.setrecursionlimit(10000)

# ---------- Gaussian rationals ----------
class GQ:
    __slots__ = ('re','im')
    def __init__(self, re=0, im=0):
        self.re = Fr(re); self.im = Fr(im)
    def __add__(a,b): return GQ(a.re+b.re, a.im+b.im)
    def __sub__(a,b): return GQ(a.re-b.re, a.im-b.im)
    def __neg__(a): return GQ(-a.re, -a.im)
    def __mul__(a,b): return GQ(a.re*b.re - a.im*b.im, a.re*b.im + a.im*b.re)
    def __eq__(a,b): return a.re==b.re and a.im==b.im
    def is_zero(a): return a.re==0 and a.im==0
    def __repr__(a):
        if a.im==0: return str(a.re)
        return f"({a.re}{'+' if a.im>=0 else '-'}{abs(a.im)}i)"
ZERO=GQ(0); ONE=GQ(1); I=GQ(0,1)

# ---------- sparse polynomials: dict{ mono : GQ }, mono = tuple of (varindex, exp) sorted ----------
def madd(m1, m2):
    d = {}
    for i,e in m1: d[i] = d.get(i,0)+e
    for i,e in m2: d[i] = d.get(i,0)+e
    return tuple(sorted(d.items()))
def mdeg(m): return sum(e for _,e in m)
EMPTY = tuple()

def padd(a, b):
    r = dict(a)
    for m,c in b.items():
        s = r.get(m, ZERO) + c
        if s.is_zero(): r.pop(m, None)
        else: r[m] = s
    return r
def pneg(a): return {m: -c for m,c in a.items()}
def psub(a,b): return padd(a, pneg(b))
def pscale(a, c):
    if c.is_zero(): return {}
    return {m: c*cc for m,cc in a.items()}
def pmul(a, b):
    r = {}
    for m1,c1 in a.items():
        for m2,c2 in b.items():
            m = madd(m1,m2); c = c1*c2
            s = r.get(m, ZERO)+c
            if s.is_zero(): r.pop(m, None)
            else: r[m] = s
    return r
def pvar(i): return {((i,1),): ONE}
def pconstG(c): return {EMPTY: c} if not c.is_zero() else {}
def pdiff(a, i):
    r = {}
    for m,c in a.items():
        d = dict(m)
        if i in d:
            e = d[i]; nc = c*GQ(e)
            if e==1: del d[i]
            else: d[i] = e-1
            mm = tuple(sorted(d.items()))
            s = r.get(mm, ZERO)+nc
            if s.is_zero(): r.pop(mm, None)
            else: r[mm]=nc if mm not in r else s
    # careful accumulation
    r2 = {}
    for m,c in a.items():
        d = dict(m)
        if i in d:
            e=d[i]; nc=c*GQ(e)
            if e==1: del d[i]
            else: d[i]=e-1
            mm=tuple(sorted(d.items()))
            s=r2.get(mm,ZERO)+nc
            if s.is_zero(): r2.pop(mm,None)
            else: r2[mm]=s
    return r2
def peval(a, pt):  # pt: list of GQ
    tot = ZERO
    for m,c in a.items():
        v = c
        for i,e in m:
            x = pt[i]
            for _ in range(e): v = v*x
        tot = tot + v
    return tot
def pdeg(a): return max((mdeg(m) for m in a), default=-1)
def homog_part(a, d): return {m:c for m,c in a.items() if mdeg(m)==d}

# ---------- Stage 0: Alpoge's map, exact re-verification ----------
x,y,z = 0,1,2
X=pvar(x); Y=pvar(y); Z=pvar(z)
one = pconstG(ONE)
def C(q): return pconstG(GQ(Fr(q)))
xy = pmul(X,Y); u = padd(one, xy); u2 = pmul(u,u); u3 = pmul(u2,u)
w4 = padd(C(4), pscale(xy, GQ(3)))
F0 = [ padd(pmul(u3,Z), pmul(pmul(pmul(Y,Y),u), w4)),
       padd(Y, padd(pscale(pmul(pmul(X,u2),Z),GQ(3)), pscale(pmul(pmul(X,pmul(Y,Y)),w4),GQ(3)))),
       padd(pscale(X,GQ(2)), padd(pscale(pmul(pmul(X,X),Y),GQ(-3)), pneg(pmul(pmul(pmul(X,X),X),Z)))) ]
wa = [GQ(1), GQ(Fr(-3,2)), GQ(Fr(13,2))]
wb = [GQ(-1), GQ(Fr(3,2)), GQ(Fr(13,2))]
img_a = [peval(f, wa) for f in F0]; img_b = [peval(f, wb) for f in F0]
assert img_a == img_b and wa != wb, "stage0 collision failed"
print("stage0: collision re-verified")

# ---------- Stage 1: normalize to MA^1 (identity linear part) ----------
# JF0(0) = [[0,0,1],[0,1,0],[2,0,0]] ; inverse = [[0,0,1/2],[0,1,0],[1,0,0]]
Linv = [[GQ(0),GQ(0),GQ(Fr(1,2))],[GQ(0),GQ(1),GQ(0)],[GQ(1),GQ(0),GQ(0)]]
F = [ None,None,None ]
for i in range(3):
    acc = {}
    for j in range(3):
        acc = padd(acc, pscale(F0[j], Linv[i][j]))
    F[i] = acc
nvars = 3
# checks: F = id + (terms of degree >= 2)
for i in range(3):
    lin = {m:c for m,c in F[i].items() if mdeg(m)<=1}
    assert lin == pvar(i), f"normalization linear part wrong at {i}"
assert [peval(f,wa) for f in F] == [peval(f,wb) for f in F]
print("stage1: normalized, linear part = id, collision preserved")

# ---------- Stage 2: BCW Proposition 3.1 degree reduction ----------
def top_monomial(F):
    best = None
    for i,f in enumerate(F):
        for m,c in f.items():
            d = mdeg(m)
            if d>=4 and (best is None or d>best[0]):
                best = (d, i, m, c)
    return best
steps = 0
while True:
    t = top_monomial(F)
    if t is None: break
    d, i, m, c = t
    # split m into P (with coefficient c) and Q, both of degree >= 2, <= d-2
    half = d//2
    exps = []
    for vi,e in m: exps += [vi]*e
    Pv, Qv = exps[:half], exps[half:]
    def mono_of(lst):
        dd = {}
        for vi in lst: dd[vi]=dd.get(vi,0)+1
        return tuple(sorted(dd.items()))
    mP, mQ = mono_of(Pv), mono_of(Qv)
    Ppoly = {mP: c}          # carries the coefficient
    Qpoly = {mQ: ONE}
    w1, w2 = nvars, nvars+1
    nvars += 2
    # F'_i = F_i - c*m - w1*Q - P*w2 - w1*w2 ; new components w1+P, w2+Q
    F[i] = psub(F[i], {m:c})
    F[i] = psub(F[i], pmul(pvar(w1), Qpoly))
    F[i] = psub(F[i], pmul(Ppoly, pvar(w2)))
    F[i] = psub(F[i], pmul(pvar(w1), pvar(w2)))
    F.append(padd(pvar(w1), Ppoly))
    F.append(padd(pvar(w2), Qpoly))
    # witness transport: append (-P(pt), -Q(pt))
    for pt in (wa, wb):
        pP = peval(Ppoly, pt); pQ = peval(Qpoly, pt)
        pt.append(-pP); pt.append(-pQ)
    steps += 1
    if steps % 10 == 0:
        assert [peval(f,wa) for f in F] == [peval(f,wb) for f in F], "collision lost mid-reduction"
assert [peval(f,wa) for f in F] == [peval(f,wb) for f in F] and wa != wb
for i,f in enumerate(F):
    lin = {mm:cc for mm,cc in f.items() if mdeg(mm)<=1}
    assert lin == pvar(i), f"linear part disturbed at {i}"
    assert pdeg(f) <= 3
print(f"stage2: degree reduced to <=3 in {steps} steps, nvars={nvars}, collision preserved")

# ---------- Stage 3: doubling  F'' (x,y) = (x + F2(x) + y, y - F3(x)) ----------
n = nvars
F2 = [homog_part(F[i],2) for i in range(n)]
F3 = [homog_part(F[i],3) for i in range(n)]
for i in range(n):
    assert padd(padd(pvar(i), F2[i]), F3[i]) == F[i], "unexpected degree structure"
def shift_poly(p, k):  # shift variable indices by k
    return { tuple(sorted(((vi+k,e) for vi,e in m))): c for m,c in p.items() }
G2map = []
for i in range(n):
    G2map.append(padd(padd(pvar(i), F2[i]), pvar(n+i)))     # x_i + F2_i(x) + y_i
for i in range(n):
    G2map.append(psub(pvar(n+i), F3[i]))                    # y_i - F3_i(x)
new_wa = list(wa) + [peval(F3[i], wa) for i in range(n)]
new_wb = list(wb) + [peval(F3[i], wb) for i in range(n)]
wa, wb = new_wa, new_wb
nvars = 2*n
F = G2map
assert [peval(f,wa) for f in F] == [peval(f,wb) for f in F] and wa != wb
print(f"stage3: doubled, nvars={nvars}, collision preserved")

# ---------- Stage 4: T-homogenization  L = id + H3 cubic homogeneous ----------
N1 = [homog_part(psub(F[i], pvar(i)), 1) for i in range(nvars)]
N2 = [homog_part(psub(F[i], pvar(i)), 2) for i in range(nvars)]
N3 = [homog_part(psub(F[i], pvar(i)), 3) for i in range(nvars)]
for i in range(nvars):
    assert padd(pvar(i), padd(N1[i], padd(N2[i], N3[i]))) == F[i]
T = nvars
nvars += 1
L = []
for i in range(T):
    comp = padd(pvar(i), padd( pmul(N1[i], pmul(pvar(T),pvar(T))), padd( pmul(N2[i], pvar(T)), N3[i] ) ))
    L.append(comp)
L.append(pvar(T))
wa = wa + [GQ(1)]; wb = wb + [GQ(1)]
assert [peval(f,wa) for f in L] == [peval(f,wb) for f in L] and wa != wb
H3 = [psub(L[i], pvar(i)) for i in range(nvars)]
for h in H3:
    for m in h: assert mdeg(m)==3, "H3 not cubic homogeneous"
print(f"stage4: homogenized, nvars={nvars}, L = id + H3 with H3 cubic homogeneous, collision preserved")

# ---------- Stage 5: symmetrization  P(u,v) = i * sum_j v_j * H3_j(u + i v) ----------
N3v = nvars
# variables of P: u_0..u_{N-1} -> indices 0..N-1 ; v_0..v_{N-1} -> indices N..2N-1
# expand H3_j(u+iv): substitute each variable k by (u_k + i v_k)
def subst_uiv(p):
    out = {}
    for m,c in p.items():
        factors = []
        for vi,e in m:
            lin = padd(pvar(vi), pscale(pvar(N3v+vi), I))
            for _ in range(e): factors.append(lin)
        term = pconstG(c)
        for f in factors: term = pmul(term, f)
        out = padd(out, term)
    return out
P = {}
for j in range(N3v):
    Hj = subst_uiv(H3[j])
    P = padd(P, pmul(pvar(N3v+j), Hj))
P = pscale(P, I)
for m in P: assert mdeg(m)==4, "P not quartic homogeneous"
print(f"stage5: P built, quartic homogeneous in {2*N3v} variables, {len(P)} monomials")

# ---------- Stage 6: explicit collision for G_P = z - grad(P) ----------
# w-coords: q_a=wa, q_b=wb collide under L=id+H3. Take v_b=0, solve (I+JH3(q_a)^T) v_a = i(H3(q_a)-H3(q_b))
qa, qb = wa, wb
H3_qa = [peval(h, qa) for h in H3]
H3_qb = [peval(h, qb) for h in H3]
# JH3(q_a)^T action: (M^T v)_k = sum_j dH3_j/dz_k (q_a) * v_j ; build sparse columns
Jcols = []  # Jcols[j][k] = dH3_j/dz_k evaluated at qa (store dict k->GQ)
for j in range(N3v):
    col = {}
    for m,c in H3[j].items():
        for vi,e in m:
            # derivative wrt vi
            d = dict(m); nc = c*GQ(e)
            if e==1: del d[vi]
            else: d[vi]=e-1
            val = nc
            for vv,ee in sorted(d.items()):
                xx = qa[vv]
                for _ in range(ee): val = val*xx
            col[vi] = col.get(vi, ZERO) + val
    Jcols.append({k:v for k,v in col.items() if not v.is_zero()})
def MT_apply(v):  # (JH3(qa)^T v)_k = sum_j Jcols[j][k]*v_j
    out = [ZERO]*N3v
    for j in range(N3v):
        vj = v[j]
        if vj.is_zero(): continue
        for k,val in Jcols[j].items():
            out[k] = out[k] + val*vj
    return out
rhs = [ I*(H3_qa[j]-H3_qb[j]) for j in range(N3v) ]
# v_a = sum_{k>=0} (-M^T)^k rhs  (terminates: JH3 nilpotent)
va = [ZERO]*N3v; term = rhs; it = 0
while any(not t.is_zero() for t in term):
    va = [va[i]+term[i] for i in range(N3v)]
    term = [ -t for t in MT_apply(term) ]
    it += 1
    assert it <= N3v+2, "series did not terminate: JH3 not nilpotent at qa?"
print(f"stage6: solved for v_a, nilpotent series terminated after {it} terms (JH3 nilpotency witnessed at q_a)")
# points in (u,v): u = w - i v
za = [ qa[k] - I*va[k] for k in range(N3v) ] + va
zb = list(qb) + [ZERO]*N3v
assert za != zb
# G_P(z) = z - grad P ; evaluate exactly at za, zb
def grad_eval(P, pt, nv):
    g = [ZERO]*nv
    for m,c in P.items():
        for idx in range(len(m)):
            vi,e = m[idx]
            nc = c*GQ(e)
            val = nc
            for jdx in range(len(m)):
                vv,ee = m[jdx]
                eff = ee-1 if jdx==idx else ee
                xx = pt[vv]
                for _ in range(eff): val = val*xx
            g[vi] = g[vi] + val
    return g
nP = 2*N3v
ga = grad_eval(P, za, nP); gb = grad_eval(P, zb, nP)
GPa = [za[k]-ga[k] for k in range(nP)]
GPb = [zb[k]-gb[k] for k in range(nP)]
assert GPa == GPb, "final collision FAILED"
print("stage6: DIRECT EXACT CHECK PASSED: (z - grad P)(z_a) == (z - grad P)(z_b), z_a != z_b")

# ---------- Stage 7: Hessian nilpotency spot-checks (mod p at rational points) ----------
import random
random.seed(1)
p_mod = (1<<61) - 1
def gq_modp(g):
    # map GQ to pair (re,im) mod p ; i kept symbolically via pair arithmetic
    def frmod(fr): return (fr.numerator % p_mod) * pow(fr.denominator, p_mod-2, p_mod) % p_mod
    return (frmod(g.re), frmod(g.im))
def cmul(a,b): return ((a[0]*b[0]-a[1]*b[1])%p_mod, (a[0]*b[1]+a[1]*b[0])%p_mod)
def cadd(a,b): return ((a[0]+b[0])%p_mod,(a[1]+b[1])%p_mod)
ok_all = True
for trial in range(2):
    pt = [GQ(random.randint(-3,3), random.randint(-3,3)) for _ in range(nP)]
    ptm = [gq_modp(g) for g in pt]
    # Hessian entries H[k][l] = d2P/dzk dzl at pt (mod p)
    Hs = [dict() for _ in range(nP)]
    for m,c in P.items():
        # second partials of the monomial
        varlist = list(m)
        for i1 in range(len(varlist)):
            vi,ei = varlist[i1]
            for i2 in range(len(varlist)):
                vj,ej = varlist[i2]
                if vi==vj and ei==1 and i1==i2: continue
                coef = ei*(ej if vi!=vj else ei-1) if True else 0
                if vi==vj:
                    if ei<2: continue
                    coef = ei*(ei-1)
                else:
                    coef = ei*ej
                if i1!=i2 and vi==vj: continue
                if i1>i2: continue
                # evaluate monomial with exponents reduced
                d=dict(m); d[vi]-=1; d[vj]=d.get(vj,0)-1
                if d[vi]<0 or d[vj]<0: continue
                val = gq_modp(c); val = cmul(val, (coef%p_mod,0))
                good=True
                for vv,ee in d.items():
                    if ee<0: good=False;break
                    xx=ptm[vv]
                    for _ in range(ee): val=cmul(val,xx)
                if not good: continue
                Hs[vi][vj]=cadd(Hs[vi].get(vj,(0,0)),val)
                if vi!=vj: Hs[vj][vi]=cadd(Hs[vj].get(vi,(0,0)),val)
    # iterate M*vec many times: if nilpotent, must die within nP steps
    vec=[(random.randint(0,p_mod-1),random.randint(0,p_mod-1)) for _ in range(nP)]
    died=False
    for k in range(nP+1):
        if all(v==(0,0) for v in vec): died=True; break
        nv=[(0,0)]*nP
        for r in range(nP):
            acc=(0,0)
            for cidx,val in Hs[r].items():
                acc=cadd(acc,cmul(val,vec[cidx]))
            nv[r]=acc
        vec=nv
    if not (died or all(v==(0,0) for v in vec)): ok_all=False
print("stage7: Hessian nilpotency spot-checks (mod p, random points):", "PASSED" if ok_all else "FAILED")

# ---------- save artifacts ----------
with open('/home/claude/vc/P_polynomial.txt','w') as f:
    f.write(f"# Quartic homogeneous Hessian-nilpotent P in {nP} variables z_0..z_{nP-1}\n")
    f.write(f"# (first {N3v} are 'u' vars, last {N3v} are 'v' vars); {len(P)} monomials; coefficients in Q(i)\n")
    for m,c in sorted(P.items()):
        mono = "*".join(f"z{vi}^{e}" if e>1 else f"z{vi}" for vi,e in m)
        f.write(f"{c!r} : {mono}\n")
with open('/home/claude/vc/witnesses.txt','w') as f:
    f.write("z_a = [" + ", ".join(repr(t) for t in za) + "]\n\n")
    f.write("z_b = [" + ", ".join(repr(t) for t in zb) + "]\n")
print(f"artifacts saved. FINAL: P quartic homogeneous, {nP} variables, {len(P)} monomials.")
print("dimension chain: 3 ->", n, "(deg reduction) ->", 2*n, "(doubling) ->", N3v, "(homogenize) ->", nP, "(symmetrize)")

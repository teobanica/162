"""Independent check of Theorem 9.3 adapted from the referee program of Claude Opus 5.5.
Recover the six-dimensional Lie algebra and its centroid directly from the Gram matrix.
Test the two local Killing forms in the eigenspaces of a centroid generator with square 7.
"""
from fractions import Fraction as Q
from itertools import combinations
import math
def qm(x, y, B):                      # quaternions (1,i,j,k), i^2=-1, j^2=B, k=ij
    a, b = -1, B; x0, x1, x2, x3 = x; y0, y1, y2, y3 = y
    return (x0*y0 + a*x1*y1 + b*x2*y2 - a*b*x3*y3,
            x0*y1 + x1*y0 - b*x2*y3 + b*x3*y2,
            x0*y2 + x2*y0 + a*x1*y3 - a*x3*y1,
            x0*y3 + x3*y0 + x1*y2 - x2*y1)
def conj(x): return (x[0], -x[1], -x[2], -x[3])
def add(x, y): return tuple(u+v for u, v in zip(x, y))
Z4 = (0, 0, 0, 0)
def mm(X, Y, B): return [[add(qm(X[r][0], Y[0][s], B), qm(X[r][1], Y[1][s], B)) for s in range(2)] for r in range(2)]
def star(X): return [[conj(X[s][r]) for s in range(2)] for r in range(2)]
def vec(X): return [X[r][s][t] for r in range(2) for s in range(2) for t in range(4)]
def unvec(v): return [[tuple(v[8*r+4*s:8*r+4*s+4]) for s in range(2)] for r in range(2)]
def nullspace(rows, n):
    M = [list(map(Q, r)) for r in rows]; piv = []; k = 0
    for c in range(n):
        i = next((i for i in range(k, len(M)) if M[i][c] != 0), None)
        if i is None: continue
        M[k], M[i] = M[i], M[k]; x = M[k][c]; M[k] = [y/x for y in M[k]]
        for i in range(len(M)):
            if i != k and M[i][c] != 0: x = M[i][c]; M[i] = [u-x*v for u, v in zip(M[i], M[k])]
        piv.append(c); k += 1
    out = []
    for c in range(n):
        if c in piv: continue
        v = [Q(0)]*n; v[c] = Q(1)
        for i, p in enumerate(piv): v[p] = -M[i][c]
        out.append(v)
    return out
def solve(Bm, v):                     # coordinates of v in the basis Bm (columns given as list of vectors)
    n = len(Bm); rows = [[Bm[j][i] for j in range(n)]+[-v[i]] for i in range(len(v))]
    s = nullspace(rows, n+1); s = [x for x in s if x[n] != 0][0]; return [x/s[n] for x in s[:n]]
def model(a, c):
    B = a*a-7; H = [[(0, c, 0, 0), Z4], [Z4, (0, a, 1, 0)]]
    E = [unvec([int(i == j) for j in range(16)]) for i in range(16)]
    imgs = [vec([[add(x, y) for x, y in zip(r1, r2)] for r1, r2 in zip(mm(star(X), H, B), mm(H, X, B))]) for X in E]
    rows = [[imgs[j][i] for j in range(16)] for i in range(16)]
    L = nullspace(rows, 16); assert len(L) == 6
    Lm = [unvec(v) for v in L]
    br = lambda X, Y: vec([[add(x, tuple(-t for t in y)) for x, y in zip(r1, r2)] for r1, r2 in zip(mm(X, Y, B), mm(Y, X, B))])
    C = [[solve(L, br(Lm[p], Lm[q])) for q in range(6)] for p in range(6)]    # [e_p,e_q] = sum C[p][q][r] e_r
    # centroid: T with T[x,y]=[Tx,y]
    rows = []
    for p in range(6):
        for q in range(6):
            for r in range(6):                # (T [e_p,e_q])_r - ([T e_p, e_q])_r = 0, T e_p = sum T[s][p] e_s
                row = [Q(0)]*36
                for s in range(6): row[r*6+s] += C[p][q][s]
                for s in range(6): row[s*6+p] -= C[s][q][r]
                rows.append(row)
    cen = nullspace(rows, 36); assert len(cen) == 2
    T = [[[x[r*6+s] for s in range(6)] for r in range(6)] for x in cen]
    I6 = [[Q(int(r == s)) for s in range(6)] for r in range(6)]
    def mat(A, B_): return [[sum(A[r][k]*B_[k][s] for k in range(6)) for s in range(6)] for r in range(6)]
    T0 = T[0] if any(T[0][r][s] != (T[0][0][0] if r == s else 0) for r in range(6) for s in range(6)) else T[1]
    T2 = mat(T0, T0)                         # T0^2 = al T0 + be I
    al, be = None, None
    for r in range(6):
        for s in range(6):
            if r != s and T0[r][s] != 0: al = T2[r][s]/T0[r][s]; break
        if al is not None: break
    be = T2[0][0]-al*T0[0][0]
    t = [[T0[r][s]-al/2*I6[r][s] for s in range(6)] for r in range(6)]; m = be+al*al/4
    q2 = m/7; num, den = q2.numerator, q2.denominator; sq = math.isqrt(num*den)
    assert sq*sq == num*den, "centroid is not Q(sqrt 7)"
    t = [[x*den/sq for x in r] for r in t]; assert mat(t, t) == [[7*x for x in r] for r in I6]
    # (ad e_p ad e_s)(e_q) = [e_p,[e_s,e_q]], trace sum_q C[s][q][r] C[p][r][q]
    kil = [[sum(C[s][q][r]*C[p][r][q] for q in range(6) for r in range(6)) for s in range(6)] for p in range(6)]
    return t, kil
def legendre(u, p): return 1 if pow(u % p, (p-1)//2, p) == 1 else -1
def val(x, p):
    if x == 0: return 99
    v = 0
    while x % p == 0: x //= p; v += 1
    return v
def hilbert(x, y, p):                       # x,y nonzero integers mod p^K, p odd
    assert x and y
    a, b = val(x, p), val(y, p); u, w = x//p**a, y//p**b
    return (-1)**(a*b*((p-1)//2)) * legendre(u, p)**b * legendre(w, p)**a
def isotropic(G, p, K):                     # ternary form, Gram over Z/p^K (p-adic diagonalization)
    M = p**K; G = [[x % M for x in r] for r in G]; diag = []
    n = 3; idx = list(range(3))
    while idx:
        best = min(((val(G[i][i], p), i) for i in idx), default=None)
        offb = min(((val(G[i][j], p), i, j) for i in idx for j in idx if i < j), default=(99, 0, 0))
        assert min(best[0], offb[0]) < K, "Increase local precision"
        if best[0] > offb[0]:               # make a diagonal entry small: e_i -> e_i + e_j
            _, i, j = offb
            for k in range(3): G[i][k] = (G[i][k]+G[j][k]) % M
            for k in range(3): G[k][i] = (G[k][i]+G[k][j]) % M
            continue
        _, i = best; d = G[i][i]; v = val(d, p); u = d//p**v; ui = pow(u, -1, M)
        for j in idx:
            if j != i:
                f = G[j][i]//p**v*ui % M
                for k in range(3): G[j][k] = (G[j][k]-f*G[i][k]) % M
                for k in range(3): G[k][j] = (G[k][j]-f*G[k][i]) % M
        diag.append(d); idx.remove(i)
    d1, d2, d3 = diag; hw = hilbert(d1, d2, p)*hilbert(d1, d3, p)*hilbert(d2, d3, p)
    # Multiplication as integers preserves the known leading unit of each diagonal entry.
    return hw == hilbert(-1, -d1*d2*d3, p)
def sqrt7(p, K):
    r = next(x for x in range(p) if (x*x-7) % p == 0); M = p
    for _ in range(K): M *= p; r = (r-(r*r-7)*pow(2*r, -1, M)) % M
    return r % p**K
def pattern(a, c, R, K=40):
    t, kil = model(a, c); out = []
    den = 1
    for r in kil:
        for x in r: den = den*x.denominator//math.gcd(den, x.denominator)
    for p in R:
        M = p**K; r0 = sqrt7(p, K)
        if (r0-a) % p: r0 = (-r0) % M                           # eigenvalue congruent to a mod p
        res = []
        for root in (r0, (-r0) % M):
            P = [[(int(t[i][j]) if t[i][j].denominator == 1 else t[i][j].numerator*pow(t[i][j].denominator, -1, M)) + (root if i == j else 0) for j in range(6)] for i in range(6)]
            # The image of t + root is the eigenspace for root since (t - root)(t + root) = 0.
            cols = [[P[i][j] % M for i in range(6)] for j in range(6)]
            pick = []
            for cset in combinations(range(6), 3):
                sub = [[cols[j][i] for j in cset] for i in range(6)]
                ok = any(val(det3([sub[i] for i in rs]), p) == 0 for rs in combinations(range(6), 3))
                if ok: pick = cset; break
            assert len(pick) == 3
            Bv = [cols[j] for j in pick]
            G = [[sum(Bv[x][i]*(kil[i][j]*den).numerator*Bv[y][j] for i in range(6) for j in range(6)) % M for y in range(3)] for x in range(3)]
            res.append(isotropic(G, p, K-5))
        assert res[0] != res[1], (a, c, p, res)           # exactly one of the 2 ideals is anisotropic
        out.append(0 if not res[0] else 1)                  # 0 when the a-eigenspace is anisotropic
    return out
def det3(m): return m[0][0]*(m[1][1]*m[2][2]-m[1][2]*m[2][1])-m[0][1]*(m[1][0]*m[2][2]-m[1][2]*m[2][0])+m[0][2]*(m[1][0]*m[2][1]-m[1][1]*m[2][0])
def factor(n):
    f = {}; d = 2
    while d*d <= n:
        while n % d == 0: f[d] = f.get(d, 0)+1; n //= d
        d += 1
    if n > 1: f[n] = f.get(n, 0)+1
    return f
total = 0
for a in (8, 20, 44, 52, 692):
    R = sorted(p for p, e in factor(a*a-7).items() if p % 4 == 3 and e % 2)
    assert R
    base = pattern(a, 1, R); pats = set()
    for k in range(len(R)):
        for U in combinations(R[:-1], k):
            c = math.prod(U); x = pattern(a, c, R)
            d = [(u-v) % 2 for u, v in zip(x, base)]
            assert d == [int(p in U) for p in R] or d == [1-int(p in U) for p in R]
            pats.add(tuple(x)); total += 1
    assert len(pats) == 2**(len(R)-1)
    print("a =", a, " R =", R, " models:", 2**(len(R)-1), " distinct anisotropy patterns:", len(pats))
assert total == 16
print(total, "models: centroid Q(sqrt 7), one anisotropic ideal at each prime of R, pattern = indicator of U up to complement")

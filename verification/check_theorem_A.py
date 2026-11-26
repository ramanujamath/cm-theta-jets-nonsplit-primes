#!/usr/bin/env python3
"""Check of Theorem A(a) and of every step of its proof on an explicit CM curve.

The curve.  For d = 7, the lattice O_K * Omega (K = Q(sqrt(-7))) normalised by
wp''(t0) = 2 at a 2-torsion point t0 gives the model

    y^2 + a1 x y = x^3 + x,   a1^2 = 3 sqrt(7)   (a1^4 = 63, discriminant -1),

with j = -3375, i.e. CM by O_K and good reduction at every odd prime.  The
constant c in g'' = x + c (g = -log theta) is c = e1 + s2(Lambda) = 2/sqrt(7)
(computed numerically in Section 3 of the paper's appendix; the sign flips with
the sign of sqrt(7)).  We put v = y + a1 x / 2, so that v^2 = x^3 + (a1^2/4) x^2 + x
and all series have coefficients in Q(sqrt 7); O[[v]] = O[[y]] at odd primes.

We work at l = 3, 5 (inert in K) and l = 7 = d, both signs of sqrt(7), and
both 3-adic embeddings of Q(sqrt 7) (3 splits there).  Checks:

 H  Hypothesis 3.1: U (part of v in degrees = 1 mod q-1) has
    v_l(U_n) = -(n-1) rho at n = q^j and v_l(U_n) + (n-1) rho >= v(pi) otherwise,
    i.e. Y(z) = U(varpi z)/varpi == sum_j z^(q^j) mod pi.
 S1 Step 1 (Frobenius congruence): q g(z) - g(pi z) lies in pi O[[v]].
 S2 Step 2 (averaging): exp(g_flat - g) lies in O[[v]].
 S3 Steps 3-4: Xi_1 = -g_flat(varpi z)/c_varpi is integral and
    Xi_1 == lambda Y^(l+1) (inert l, lambda a unit) or lambda (Y^2 - z^2/2) (l = d) mod pi.

Plain Python 3, exact arithmetic in Q(sqrt 7).
Usage: python3 check_theorem_A.py [degree]   (default 130; about a minute)
"""
import sys, math
from fractions import Fraction as Fr

N = int(sys.argv[1]) if len(sys.argv) > 1 else 130
Z = (Fr(0), Fr(0)); ONE = (Fr(1), Fr(0))
def add(a, b): return (a[0] + b[0], a[1] + b[1])
def sub(a, b): return (a[0] - b[0], a[1] - b[1])
def mul(a, b): return (a[0] * b[0] + 7 * a[1] * b[1], a[0] * b[1] + a[1] * b[0])
def sc(a, c): return (a[0] * c, a[1] * c)
def iszero(a): return a[0] == 0 and a[1] == 0

def smul(A, B):
    C = [Z] * (N + 1)
    for i, a in enumerate(A):
        if iszero(a): continue
        for j in range(0, N + 1 - i):
            if not iszero(B[j]): C[i + j] = add(C[i + j], mul(a, B[j]))
    return C

def series(sign):
    beta = (Fr(0), Fr(3 * sign, 4))                    # a1^2/4 = 3 sqrt7 / 4
    x = [Z] * (N + 3); x2 = [Z] * (N + 3); x3 = [Z] * (N + 3)
    for n in range(2, N + 3):                          # x = v^2 - beta x^2 - x^3
        s = Z
        for k in range(2, n - 1):
            if not iszero(x[k]) and not iszero(x[n - k]): s = add(s, mul(x[k], x[n - k]))
        x2[n] = s; s = Z
        for k in range(2, n - 3):
            if not iszero(x[k]) and not iszero(x2[n - k]): s = add(s, mul(x[k], x2[n - k]))
        x3[n] = s
        x[n] = sub(sub(ONE if n == 2 else Z, mul(beta, x2[n])), x3[n])
    zv = [Z] * (N + 1)                                 # z(v) = int dx / (2v)
    for n in range(2, N + 2): zv[n - 1] = sc(x[n], Fr(n, 2 * (n - 1)))
    # revert to v(z), keeping powers of v(z)
    v = [Z] * (N + 1); v[1] = ONE
    pw = [[Z] * (N + 1) for _ in range(N + 1)]; pw[1][1] = ONE
    for n in range(2, N + 1):
        for k in range(2, n + 1):
            s = Z
            for j in range(1, n - k + 2):
                if not iszero(v[j]) and not iszero(pw[k - 1][n - j]): s = add(s, mul(v[j], pw[k - 1][n - j]))
            pw[k][n] = s
        s = Z
        for k in range(2, n + 1):
            if not iszero(zv[k]) and not iszero(pw[k][n]): s = add(s, mul(zv[k], pw[k][n]))
        v[n] = sc(s, -1); pw[1][n] = v[n]
    xz = [Z] * (N + 1)
    for m in range(N + 1):
        s = Z
        for k in range(2, m + 1):
            if not iszero(x[k]) and not iszero(pw[k][m]): s = add(s, mul(x[k], pw[k][m]))
        xz[m] = s
    # powers of z(v), to re-expand series in z as series in v
    zp = [[Z] * (N + 1) for _ in range(N + 1)]; zp[0][0] = ONE
    for k in range(1, N + 1): zp[k] = smul(zp[k - 1], zv)
    return v, xz, zp

def vint(n, l):
    if n == 0: return math.inf
    c = 0
    while n % l == 0: n //= l; c += 1
    return c
def vq(x, l): x = Fr(x); return vint(x.numerator, l) - vint(x.denominator, l)
def sqrt7(l, K, r):
    s, M = r, l
    while M < l ** K:
        M *= l; s = (s - (s * s - 7) * pow(2 * s, -1, M)) % M
    return s
class Val:
    def __init__(self, l, root=None):
        self.l = l; self.s = sqrt7(l, 300, root) if root else None
    def __call__(self, a):
        r, t = a; l = self.l
        if r == 0 and t == 0: return math.inf
        if l == 7: return min(vq(r, 7) if r else math.inf, vq(t, 7) + Fr(1, 2) if t else math.inf)
        if self.s is None: return min(vq(r, l) if r else math.inf, vq(t, l) if t else math.inf)
        D = math.lcm(r.denominator, t.denominator); R, T = int(r * D), int(t * D)
        w = (R + T * self.s) % l ** 300
        assert w != 0
        return vint(w, l) - vint(D, l)

def in_v(F, zp):
    """Re-expand a series F(z) as a series in v."""
    G = [Z] * (N + 1)
    for k in range(N + 1):
        if iszero(F[k]): continue
        for m in range(N + 1):
            if not iszero(zp[k][m]): G[m] = add(G[m], mul(F[k], zp[k][m]))
    return G

def check(sign, l, root, data):
    v, xz, zp = data
    V = Val(l, root)
    if l == 7: q, vpi, pi2 = 7, Fr(1, 2), Fr(-7)      # pi = sqrt(-7), pi^2 = -7
    else: q, vpi, pi2 = l * l, Fr(1), Fr(l * l)       # pi = l
    rho = vpi / (q - 1)
    c = (Fr(0), Fr(2 * sign, 7))                       # c = 2/sqrt7 (sign of sqrt7)
    g = [Z] * (N + 1)
    g[2] = sc(c, Fr(1, 2))
    for n in range(3, N + 1): g[n] = sc(xz[n - 2], Fr(1, n * (n - 1)))
    res = {}
    # H: Hypothesis 3.1 (b), (c)
    U = [v[n] if n % (q - 1) == 1 else Z for n in range(N + 1)]
    Uv = in_v(U, zp)
    okb = Uv[1] == ONE and all(V(a) >= 0 for a in Uv)
    okc = True
    for n in range(1, N + 1):
        if n % (q - 1) != 1 or iszero(U[n]): continue
        if n in [q ** j for j in range(6)]: okc &= (V(U[n]) == -(n - 1) * rho)
        else: okc &= (V(U[n]) + (n - 1) * rho >= vpi)
    res["H(b),(c)"] = okb and okc
    # S1: q g(z) - g(pi z) in pi O[[v]]  (g is even, so pi^n = (pi^2)^(n/2))
    G = [Z] * (N + 1)
    for n in range(2, N + 1, 2): G[n] = sc(g[n], Fr(q) - pi2 ** (n // 2))
    res["Step 1"] = all(V(a) >= vpi for a in in_v(G, zp))
    # S2: exp(g_flat - g) in O[[v]]
    flat = lambda n: n % (q - 1) == (l + 1) % (q - 1)
    H = [Z] * (N + 1)
    for n in range(N + 1):
        if not flat(n): H[n] = sc(g[n], -1)
    E = [Z] * (N + 1); E[0] = ONE                      # E = exp(H): n E_n = sum k H_k E_{n-k}
    for n in range(1, N + 1):
        s = Z
        for k in range(1, n + 1):
            if not iszero(H[k]) and not iszero(E[n - k]): s = add(s, sc(mul(H[k], E[n - k]), Fr(k)))
        E[n] = sc(s, Fr(1, n))
    res["Step 2"] = all(V(a) >= 0 for a in in_v(E, zp))
    # S3-4: Xi_1 integral and congruent (coefficients compared after removing varpi powers)
    okA = True
    if l != 7:
        lam = sc(g[l + 1], -l)                         # lambda = -l g_{l+1}
        okA &= (V(lam) == 0)
        P = [Z] * (N + 1); P[0] = ONE
        for _ in range(l + 1): P = smul(P, U)
        for n in range(l + 1, N + 1):
            if not flat(n): continue
            Xi = sc(g[n], -l)                          # [z^n] Xi_1 / varpi^(n-l-1)
            okA &= V(Xi) + (n - l - 1) * rho >= 0
            okA &= V(sub(Xi, mul(lam, P[n]))) + (n - l - 1) * rho >= vpi
    else:
        P = smul(U, U)
        for n in range(8, N + 1):
            if not flat(n): continue
            # [z^n] Xi_1 = -d g_n varpi^(n-8); compare with lambda varpi^(n-2)[z^n]U^2,
            # lambda = -d c varpi^-6:  need v(g_n - c [z^n]U^2) + (n-8) rho + v(d) >= v(pi)
            okA &= 1 + V(g[n]) + (n - 8) * rho >= 0
            okA &= V(sub(g[n], mul(c, P[n]))) + (n - 8) * rho + 1 >= vpi
    res["Steps 3-4"] = okA
    emb = f", sqrt7 = {root} mod 3" if root else ""
    print(f"sqrt7 sign {sign:+d}, l = {l}{emb}: " + ", ".join(f"{k} {'OK' if b else 'FAIL'}" for k, b in res.items()))
    return all(res.values())

ok = True
for sign in (1, -1):
    data = series(sign)
    for l, root in ((3, 1), (3, 2), (5, None), (7, None)):
        ok &= check(sign, l, root, data)
print("ALL CHECKS PASSED" if ok else "SOME CHECK FAILED")

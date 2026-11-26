#!/usr/bin/env python3
"""Numerical check of Theorem B (the count) on series in normal form.

We build F with F(varpi z) = exp(c_varpi * Xi(z)),  Xi = sum lambda_{ej} Gamma_e^(l^j),
in the field Q(varpi) with varpi^M = l exactly (M = (q_l - 1)/v(pi_l), so that
v(varpi) = rho_l), and compute every jet a! [z^a] F along the coordinate
directions (rows, n = n' = 1) for all multi-indices a of total degree <= B_max
on one orbit of places under the partner maps. We check

   v(jet) >= D_l(a) - f_orbit * (1 + log_l max(B,1)),

the bound of Theorem B with the loss taken over the variables actually used
(which is stronger than the stated f n' loss), and report the minimal slack.

Places: Phi = (Z/N)^x, partner of tau for e is -l^e tau.
Plain Python 3, exact arithmetic.
Usage: python3 check_count.py
"""
import math, itertools, random
from fractions import Fraction as Fr

def vl_int(x, l):
    if x == 0: return None
    v = 0
    while x % l == 0: x //= l; v += 1
    return v

def vl(x, l):
    x = Fr(x)
    return vl_int(x.numerator, l) - vl_int(x.denominator, l)

class Field:
    """Elements of Q(w), w^M = l, as dict r -> Fraction (0 <= r < M)."""
    def __init__(self, l, M): self.l, self.M = l, M
    def mul(self, a, b):
        c = {}
        for r1, x in a.items():
            for r2, y in b.items():
                r = r1 + r2; k = 0
                while r >= self.M: r -= self.M; k += 1
                c[r] = c.get(r, 0) + x * y * self.l ** k
        return {r: x for r, x in c.items() if x != 0}
    def add(self, a, b):
        c = dict(a)
        for r, x in b.items(): c[r] = c.get(r, 0) + x
        return {r: x for r, x in c.items() if x != 0}
    def scale(self, a, s): return {r: x * s for r, x in a.items() if x * s != 0}
    def val(self, a):
        """Valuation (v(l)=1). Different r have different fractional parts, so no cancellation."""
        if not a: return None
        return min(vl(x, self.l) + Fr(r, self.M) for r, x in a.items())
    def wpow(self, e):
        """w^e for integer e (possibly negative)."""
        k, r = divmod(e, self.M)
        return {r: Fr(self.l) ** k}

def params(l, d):
    if l == d:
        return dict(q=d, vpi=Fr(1, 2), I0=lambda e: e >= 0, M=2 * (d - 1))
    return dict(q=l * l, vpi=Fr(1), I0=lambda e: e % 2 == 1, M=l * l - 1)

def run(N, d, l, terms, Bmax, label, directions=False, withW=False):
    P = params(l, d)
    q, vpi, M = P["q"], P["vpi"], P["M"]
    K = Field(l, M)
    rho = vpi / (q - 1); gamma = Fr(1, l - 1) - rho
    units = [u for u in range(1, N) if math.gcd(u, N) == 1]
    # orbit of 1 under all partner maps actually used
    es = sorted({e for e, j, lam in terms})
    orbit = {1}; changed = True
    while changed:
        changed = False
        for t in list(orbit):
            for e in es:
                s = (-pow(l, e, N) * t) % N
                if s not in orbit: orbit.add(s); changed = True
    orbit = sorted(orbit); idx = {t: i for i, t in enumerate(orbit)}; f = len(orbit)
    # polynomial in f variables: dict exponent-tuple -> field element
    def partner(t, e): return (-pow(l, e, N) * t) % N
    # c_varpi * Gamma_e^(l^j)(w / varpi) = varpi^{(l+1) - (l^e+1) l^j} / l * Gamma_e^(l^j)(w)
    rng = random.Random(2026 + N + l)
    def gamma_poly(e):
        # coupling with integer coefficients <xi_tau, xi_tau'>_e (random directions xi)
        p = {}
        for t in orbit:
            a = [0] * f; a[idx[t]] += l ** e; a[idx[partner(t, e)]] += 1
            cf = rng.randint(1, 3 * l) if directions else 1
            p[tuple(a)] = p.get(tuple(a), 0) + cf
        return p
    def poly_mul(a, b, deg):
        c = {}
        for ea, xa in a.items():
            for eb, xb in b.items():
                e = tuple(i + j for i, j in zip(ea, eb))
                if sum(e) > deg: continue
                c[e] = c.get(e, 0) + xa * xb
        return {e: x for e, x in c.items() if x != 0}
    # G(w) = sum lam * varpi^{...}/l * Gamma_e(w)^{l^j}, as dict exponent -> field element
    G = {}
    for e, j, lam in terms:
        g = gamma_poly(e); gp = {tuple([0] * f): 1}
        for _ in range(l ** j): gp = poly_mul(gp, g, Bmax)
        coeff = K.scale(K.wpow((l + 1) - (l ** e + 1) * l ** j), Fr(lam, l))
        for ex, x in gp.items():
            G[ex] = K.add(G.get(ex, {}), K.scale(coeff, x))
    G = {e: x for e, x in G.items() if x}
    # F = exp(G) graded: n F_n = sum_k k G_k F_{n-k}
    Gk = {}
    for ex, x in G.items(): Gk.setdefault(sum(ex), {})[ex] = x
    Fn = {0: {tuple([0] * f): {0: Fr(1)}}}
    for n in range(1, Bmax + 1):
        acc = {}
        for k, gk in Gk.items():
            if k > n or (n - k) not in Fn: continue
            for e1, x1 in gk.items():
                for e2, x2 in Fn[n - k].items():
                    e = tuple(a + b for a, b in zip(e1, e2))
                    acc[e] = K.add(acc.get(e, {}), K.scale(K.mul(x1, x2), Fr(k)))
        Fn[n] = {e: K.scale(x, Fr(1, n)) for e, x in acc.items() if x}
    if withW:
        # multiply by W(w/varpi), W = prod_tau 1/(1 - z_tau): coefficient varpi^{-|a|}
        newF = {}
        for n in range(0, Bmax + 1):
            acc = {}
            for m in range(0, n + 1):
                for e2, x2 in Fn[m].items():
                    for a in itertools.product(range(n - m + 1), repeat=f):
                        if sum(a) != n - m: continue
                        e = tuple(i + j for i, j in zip(a, e2))
                        acc[e] = K.add(acc.get(e, {}), K.mul(x2, K.wpow(-(n - m))))
            newF[n] = {e: x for e, x in acc.items() if x}
        Fn = newF
    # check every multi-index up to Bmax (zero jets satisfy any bound)
    minslack = None; worst = None; nonzero = 0; checked = 0; maxgap = None
    for B in range(1, Bmax + 1):
        loss = f * (1 + math.log(B, l))
        for a in itertools.product(range(B + 1), repeat=f):
            if sum(a) != B: continue
            checked += 1
            x = Fn[B].get(a)
            if not x: continue
            nonzero += 1
            fact = 1
            for ai in a: fact *= math.factorial(ai)
            v = K.val(x) + vl(fact, l)
            D = Fr(0)
            for t in orbit:
                at = a[idx[t]]
                e = 1 if l != d else 1
                for e in range(1, 64):
                    if not P["I0"](e) or l ** e > 10 ** 6: continue
                    D += vpi * max(Fr(at, l ** e) - a[idx[partner(t, e)]], 0)
                if l == d:
                    D -= Fr(1, 2) * min(at, a[idx[partner(t, 0)]])
            gap = float(D - v)
            if maxgap is None or gap > maxgap[0]: maxgap = (gap, a, loss)
            slack = float(v - D) + loss
            if minslack is None or slack < minslack:
                minslack, worst = slack, (a, float(v), float(D), loss)
    # tightness: smallest v - D over non-zero jets (how much of the loss is used)
    ok = minslack is None or minslack >= -1e-9
    print(f"[{label}] N={N}, d={d}, l={l}, places in orbit={orbit}, terms={terms}, B<={Bmax}: "
          f"{checked} multi-indices, {nonzero} non-zero jets, min slack {minslack:.3f} "
          f"at a={worst[0]} (v={worst[1]:.3f}, D={worst[2]:.3f}, loss={worst[3]:.3f}); "
          f"largest shortfall D - v = {maxgap[0]:.3f} at a={maxgap[1]} (allowed {maxgap[2]:.3f}) -> {'OK' if ok else 'FAIL'}")
    return ok

def main():
    ok = True
    # with an integral factor W and random coupling coefficients (directions)
    ok &= run(8, 7, 3, [(1, 0, 1), (3, 0, 1)], 60, "inert l=3, W*exp(c(Gamma_1+Gamma_3)), random directions", True, True)
    ok &= run(8, 7, 5, [(1, 0, 1)], 30, "inert l=5, W*exp(c Gamma_1), random directions", True, True)
    ok &= run(8, 7, 7, [(0, 0, 1), (1, 0, 1)], 24, "l=d=7, W*exp(c(Gamma_0+Gamma_1)), random directions", True, True)
    # inert l = 3 in Q(sqrt(-7)); N = 8, partner tau -> 5 tau
    ok &= run(8, 7, 3, [(1, 0, 1)], 48, "inert l=3, Xi = Gamma_1")
    ok &= run(8, 7, 3, [(1, 0, 1), (1, 1, 2), (3, 0, 1)], 40, "inert l=3, Xi = Gamma_1 + 2 Gamma_1^3 + Gamma_3")
    # inert l = 5 in Q(sqrt(-7)); N = 8, partner tau -> -5 tau = 3 tau
    ok &= run(8, 7, 5, [(1, 0, 1)], 40, "inert l=5, Xi = Gamma_1")
    # inert l = 3, N = 16: -3 has order 4 mod 16, orbit of size 4
    ok &= run(16, 7, 3, [(1, 0, 1)], 16, "inert l=3, N=16, Xi = Gamma_1")
    # ramified l = d = 7, N = 8: partners -tau (e even) and tau (e odd)
    ok &= run(8, 7, 7, [(0, 0, 1), (1, 0, 1)], 40, "l=d=7, Xi = Gamma_0 + Gamma_1")
    print("ALL CHECKS PASSED" if ok else "SOME CHECK FAILED")

if __name__ == "__main__":
    main()

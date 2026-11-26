#!/usr/bin/env python3
"""Katz's rate on genuine CM elliptic curves (checks the mechanism behind
Corollary 3.2 and Theorem C).

For a CM curve with good supersingular reduction at a prime l inert in the CM
field, let z be the formal logarithm and t = -x/y the formal parameter, so
t = exp_F(z) as a power series. Lubin-Tate theory predicts

    v_l([z^n] t) >= -(n-1)/(l^2-1)   for all n,  with equality at n = l^(2j),

hence  v_l(n! [z^n] t) >= gamma*n - s_l(n)/(l-1) + rho  with gamma = l/(l^2-1),
rho = 1/(l^2-1), and equality at n = l^(2j).

The script also checks that the curve is CM-supersingular at l by verifying
a_p = 0 (point count) at the inert primes used.

Plain Python 3, exact rational arithmetic.
Usage: python3 check_katz_rate.py [max_degree]
"""
import sys
from fractions import Fraction as Fr

def vl(x, l):
    """l-adic valuation of a nonzero rational."""
    x = Fr(x)
    if x == 0:
        return None
    n, d, v = x.numerator, x.denominator, 0
    while n % l == 0:
        n //= l; v += 1
    while d % l == 0:
        d //= l; v -= 1
    return v

def digitsum(n, l):
    s = 0
    while n:
        s += n % l; n //= l
    return s

def vfact(n, l):
    s = 0
    while n:
        n //= l; s += n
    return s

def series_mul(a, b, N):
    c = [Fr(0)] * (N + 1)
    for i, ai in enumerate(a):
        if ai == 0: continue
        for j in range(0, N + 1 - i):
            if b[j]: c[i + j] += ai * b[j]
    return c

def series_inv(a, N):
    """1/a for a[0] != 0."""
    b = [Fr(0)] * (N + 1)
    b[0] = 1 / a[0]
    for n in range(1, N + 1):
        s = sum(a[k] * b[n - k] for k in range(1, n + 1) if a[k])
        b[n] = -s / a[0]
    return b

def formal_group_exp(ainv, N):
    """Return coefficients of t = exp_F(z) up to z^N for the Weierstrass curve
    y^2 + a1 xy + a3 y = x^3 + a2 x^2 + a4 x + a6, with t = -x/y, w = -1/y."""
    a1, a2, a3, a4, a6 = map(Fr, ainv)
    M = N + 3
    # w(t) = t^3 + a1 t w + a2 t^2 w + a3 w^2 + a4 t w^2 + a6 w^3  (fixed point)
    w = [Fr(0)] * (M + 1)
    for _ in range(M):
        w2 = series_mul(w, w, M); w3 = series_mul(w2, w, M)
        new = [Fr(0)] * (M + 1)
        new[3] += 1
        for i in range(M + 1):
            if i + 1 <= M: new[i + 1] += a1 * w[i] + a4 * w2[i]
            if i + 2 <= M: new[i + 2] += a2 * w[i]
            new[i] += a3 * w2[i] + a6 * w3[i]
        if new == w: break
        w = new
    # x = t/w, y = -1/w; invariant differential omega = dt * (1 + ...)
    # omega = dx / (2y + a1 x + a3).  Use the standard expansion:
    # omega/dt = 1 / (1 + a1 t ... ) computed via x(t), y(t) as Laurent series.
    # Work with u = w/t^3 (unit series) to keep power series.
    u = [w[i + 3] if i + 3 <= M else Fr(0) for i in range(M + 1)]  # w = t^3 u
    uinv = series_inv(u, M)            # 1/u
    # x = t/w = t^-2 / u ; y = -1/w = -t^-3 / u
    # dx/dt = d/dt (t^-2 uinv) = -2 t^-3 uinv + t^-2 uinv'
    du = [ (i + 1) * uinv[i + 1] if i + 1 <= M else Fr(0) for i in range(M + 1)]
    # multiply by t^3: t^3 dx/dt = -2 uinv + t du
    A = [-2 * uinv[i] + (du[i - 1] if i >= 1 else 0) for i in range(M + 1)]
    # t^3 (2y + a1 x + a3) = -2 uinv + a1 t uinv + a3 t^3
    B = [-2 * uinv[i] + (a1 * uinv[i - 1] if i >= 1 else 0) + (a3 if i == 3 else 0)
         for i in range(M + 1)]
    omega = series_mul(A, series_inv(B, M), M)       # omega/dt
    logc = [Fr(0)] * (N + 1)                         # log(t) = sum omega_k t^{k+1}/(k+1)
    for k in range(N):
        logc[k + 1] = omega[k] / (k + 1)
    # invert: t = exp(z), compose by Lagrange-free iteration
    t = [Fr(0)] * (N + 1); t[1] = Fr(1)
    for n in range(2, N + 1):
        # coefficient of z^n in log(t(z)) must be 0
        pw = t[:]; acc = Fr(0)
        for k in range(2, n + 1):
            pw = series_mul(pw, t, N)
            acc += logc[k] * pw[n]
        t[n] = -acc
    return t, logc

def ap(ainv, p):
    a1, a2, a3, a4, a6 = ainv
    cnt = 1
    for x in range(p):
        for y in range(p):
            if (y*y + a1*x*y + a3*y - (x**3 + a2*x*x + a4*x + a6)) % p == 0:
                cnt += 1
    return p + 1 - cnt

CURVES = {
    "y^2 = x^3 - x  (CM by Z[i])": ((0, 0, 0, -1, 0), [3, 7, 11]),
    "49a1: y^2 + xy = x^3 - x^2 - 2x - 1  (CM by -7)": ((1, -1, 0, -2, -1), [3, 5]),
}

def main():
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 90
    allok = True
    for name, (ainv, primes) in CURVES.items():
        for l in primes:
            a = ap(ainv, l)
            q = l * l
            t, _ = formal_group_exp(ainv, N)
            rho = Fr(1, q - 1); gamma = Fr(l, q - 1)
            lower_ok = True; eq_ok = True; eqs = []
            for n in range(1, N + 1):
                if t[n] == 0: continue
                v = vl(t[n], l)
                if v < -(n - 1) * rho: lower_ok = False
                vv = vfact(n, l) + v
                if vv < gamma * n - Fr(digitsum(n, l), l - 1) + rho - Fr(0): lower_ok = False
            j = 0
            while q ** j <= N:
                n = q ** j
                v = vl(t[n], l) if t[n] != 0 else None
                ok = (v == -(n - 1) * rho)
                eqs.append((n, v, -(n - 1) * rho, ok))
                eq_ok &= ok
                j += 1
            allok &= (a == 0) and lower_ok and eq_ok
            print(f"{name}, l={l}: a_l={a} (supersingular: {a == 0}); "
                  f"lower bound for n<={N}: {lower_ok}; equality at n=q^j: "
                  + ", ".join(f"n={n}: v={v} (pred {p})" for n, v, p, _ in eqs))
    print("ALL CHECKS PASSED" if allok else "SOME CHECK FAILED")

if __name__ == "__main__":
    main()

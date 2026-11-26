#!/usr/bin/env python3
"""The constants of the example curve (d = 7), computed numerically.

For tau = (1 + sqrt(-7))/2 and Lambda = Z + Z tau (CM by O_K, K = Q(sqrt(-7))), the
script computes e_1, e_2, e_3 from theta constants and s_2(Lambda) = G_2(tau) - pi/Im(tau),
rescales so that wp''(t0) = 2 at the 2-torsion point t0, and prints

    a1^4 = (12 e1)^2 / ((e1 - e2)(e1 - e3)),   c = (e1 + s_2) / sqrt((e1 - e2)(e1 - e3)).

For t0 = 1/2 it finds a1^4 = 63 (so the model y^2 + a1 xy = x^3 + x has discriminant
a1^4 - 64 = -1) and c = 2/sqrt(7) up to the sign of the square root, together with
a1^2 = 3 sqrt(7) for the same choice.  It also checks j = (a1^4 - 48)^3/(a1^4 - 64) = -3375.
Plain Python 3, double precision.
"""
import cmath, math

tau = complex(0.5, math.sqrt(7) / 2)
q = cmath.exp(2j * math.pi * tau)
th2 = sum(2 * cmath.exp(1j * math.pi * tau * (n + 0.5) ** 2) for n in range(0, 40))
th3 = 1 + 2 * sum(cmath.exp(1j * math.pi * tau * n * n) for n in range(1, 40))
th4 = 1 + 2 * sum((-1) ** n * cmath.exp(1j * math.pi * tau * n * n) for n in range(1, 40))
pi = math.pi
e = [(pi ** 2 / 3) * (th3 ** 4 + th4 ** 4),          # wp(1/2)
     (pi ** 2 / 3) * (th2 ** 4 - th4 ** 4),          # wp(tau/2)
     -(pi ** 2 / 3) * (th2 ** 4 + th3 ** 4)]         # wp((1+tau)/2)
sigma1 = lambda n: sum(dd for dd in range(1, n + 1) if n % dd == 0)
G2 = (pi ** 2 / 3) * (1 - 24 * sum(sigma1(n) * q ** n for n in range(1, 60)))
s2 = G2 - pi / tau.imag
names = ["1/2", "tau/2", "(1+tau)/2"]
ok = True
for i in range(3):
    e1 = e[i]; e2, e3 = [e[j] for j in range(3) if j != i]
    P = (e1 - e2) * (e1 - e3)
    mu = 1 / cmath.sqrt(P)
    a1sq = 12 * e1 * mu; c = (e1 + s2) * mu
    print(f"t0 = {names[i]}: a1^4 = {a1sq**2:.12f}, a1^2 = {a1sq:.12f}, c = {c:.12f}")
    if i == 0:
        ok &= abs(a1sq ** 2 - 63) < 1e-9
        ok &= abs(abs(c) - 2 / math.sqrt(7)) < 1e-12 and abs(c.imag) < 1e-12
        ok &= abs(a1sq - 3 * math.sqrt(7) * (1 if c.real > 0 else -1)) < 1e-9
A = 63
ok &= ((A - 48) ** 3 / (A - 64) == -3375)
print("j(a1^4 = 63) =", (A - 48) ** 3 / (A - 64))
print("for t0 = 1/2: a1^4 = 63, discriminant a1^4 - 64 = -1, c = 2/sqrt(7) with a1^2 = 3 sqrt(7):",
      "CONFIRMED" if ok else "NOT CONFIRMED")

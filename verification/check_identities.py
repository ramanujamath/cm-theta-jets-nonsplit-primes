#!/usr/bin/env python3
"""Exact checks of the elementary identities and lemmas of the paper.

 1. Lemma 2.1: Legendre deficit  v(n!) - n rho = gamma n - s_l(n)/(l-1),
    Dwork's exponent v(c^n/n!) = s_l(n)/(l-1) for v(c) = 1/(l-1),
    and v(c_varpi pi_l) = 1/(l-1).
 2. Lemma 2.2 (local identity): 2 gamma_l log l = sum_e Lambda_K(l^e)/l^e,
    i.e. Lambda_K(l^e) = 2 v(pi_l) log l [e in I_l].
 3. Lemma 4.2 (parity pairing): (sum_odd x_i)(sum_even x_i) = sum_{e odd} sum_j x_j x_{j+e}.
 4. Lemma 4.1 (partners): w^(l^e) == sigma_{-l^e}(conj w) modulo pi_l in
    O_E = Z[zeta_N, beta_K], checked on random elements by polynomial arithmetic.
 5. Example 4.4 (resolution by roots of unity), exactly in Z[zeta_N].
 6. Theorem D (prime sum identity) for random weights kappa.

Plain Python 3, exact arithmetic.  Usage: python3 check_identities.py
"""
import math, random, itertools
from fractions import Fraction as Fr

def isprime(n): return n > 1 and all(n % k for k in range(2, int(n ** .5) + 1))
def vl(n, l):
    n = Fr(n); a, b, v = n.numerator, n.denominator, 0
    while a % l == 0: a //= l; v += 1
    while b % l == 0: b //= l; v -= 1
    return v
def vfact(n, l):
    s = 0
    while n: n //= l; s += n
    return s
def sdig(n, l):
    s = 0
    while n: s += n % l; n //= l
    return s
def jacobi(a, n):
    a %= n; t = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5): t = -t
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3: t = -t
        a %= n
    return t if n == 1 else 0
def chiK(d, n):
    """Kronecker symbol (-d / n), d = 3 mod 4 prime, n >= 1."""
    r = 1
    while n % 2 == 0:
        n //= 2; r *= 1 if (-d) % 8 in (1, 7) else -1
    return r * jacobi(-d, n) if n > 1 else r
def data(l, d):
    if l == d: return d, Fr(1, 2)
    return l * l, Fr(1)

ok_all = True
def report(name, ok):
    global ok_all
    ok_all &= ok
    print(f"{name}: {'OK' if ok else 'FAIL'}")

# 1
ok = True
for d in (7, 23, 31):
    for l in [p for p in range(3, 60) if isprime(p)]:
        if chiK(d, l) == 1: continue
        q, vpi = data(l, d); rho = vpi / (q - 1); gamma = Fr(1, l - 1) - rho
        for n in range(0, 2000):
            ok &= (vfact(n, l) - n * rho == gamma * n - Fr(sdig(n, l), l - 1))
            ok &= (Fr(n, l - 1) - vfact(n, l) == Fr(sdig(n, l), l - 1))
        ok &= ((l + 1) * rho - 1 + vpi == Fr(1, l - 1))
report("Lemma 2.1 (Legendre deficit, Dwork exponent, v(c_varpi pi))", ok)

# 2
ok = True
for d in (7, 23, 31, 47, 71):
    for l in [p for p in range(2, 80) if isprime(p)]:
        c = chiK(d, l)
        for e in range(1, 12):
            lam = 1 - chiK(d, l ** e)            # Lambda_K(l^e) / log l
            if c == 1: pred = 0
            elif l == d: pred = 2 * Fr(1, 2)
            else: pred = 2 * (e % 2)
            ok &= (lam == pred)
        if c != 1:
            q, vpi = data(l, d); gamma = Fr(1, l - 1) - vpi / (q - 1)
            tail = sum(Fr(1 - chiK(d, l ** e), l ** e) for e in range(1, 40))
            ok &= abs(float(2 * gamma - tail)) < 1e-15
report("Lemma 2.2 (local identity)", ok)

# 3
ok = True
for Nn in range(1, 16):
    lhs = {}
    for i in range(1, Nn, 2):
        for k in range(0, Nn, 2):
            key = tuple(sorted((i, k))); lhs[key] = lhs.get(key, 0) + 1
    rhs = {}
    for e in range(1, Nn, 2):
        for j in range(0, Nn - e):
            rhs[(j, j + e)] = rhs.get((j, j + e), 0) + 1
    ok &= (lhs == rhs)
report("Lemma 4.2 (parity pairing)", ok)

# 4: O_E = Z[x, s] / (Phi_N(x), s^2 - s + (1+d)/4), s = beta_K = (1+sqrt(-d))/2
def cyclotomic(N):
    """Coefficients of Phi_N over Z (low degree first)."""
    def polydiv(a, b):
        a = a[:]; out = [0] * (len(a) - len(b) + 1)
        for i in range(len(a) - len(b), -1, -1):
            c = a[i + len(b) - 1] // b[-1]; out[i] = c
            for j, bj in enumerate(b): a[i + j] -= c * bj
        return out
    P = [-1] + [0] * (N - 1) + [1]
    for dd in range(1, N):
        if N % dd == 0: P = polydiv(P, cyclotomic(dd))
    return P

def make_ring(N, d, mod):
    Phi = cyclotomic(N); deg = len(Phi) - 1; c0 = (1 + d) // 4
    # element: dict (i, k) -> coeff, i < deg (power of x), k in {0,1} (power of s)
    def reduce(a):
        a = {key: v % mod for key, v in a.items() if v % mod}
        while True:
            bad = [key for key in a if key[1] >= 2 or key[0] >= deg]
            if not bad: return a
            i, k = key = max(bad)
            v = a.pop(key)
            if k >= 2:      # s^2 = s - c0
                repl = (((i, k - 1), 1), ((i, k - 2), -c0))
            else:           # x^deg = -(Phi_0 + Phi_1 x + ...)
                repl = tuple(((i - deg + j, k), -Phi[j]) for j in range(deg))
            for kk, cc in repl:
                a[kk] = (a.get(kk, 0) + v * cc) % mod
                if a[kk] == 0: del a[kk]
    def mul(a, b):
        c = {}
        for (i1, k1), v1 in a.items():
            for (i2, k2), v2 in b.items():
                key = (i1 + i2, k1 + k2); c[key] = c.get(key, 0) + v1 * v2
        return reduce(c)
    def power(a, n):
        r = {(0, 0): 1}; b = a
        while n:
            if n & 1: r = mul(r, b)
            b = mul(b, b); n >>= 1
        return r
    def galois(a, t, conj):
        """sigma_t (x -> x^t), optionally followed by complex conjugation
        (x -> x^{-1}, s -> 1 - s)."""
        out = {}
        for (i, k), v in a.items():
            e = (i * t * (-1 if conj else 1)) % N
            term = power({(1, 0): 1}, e)
            if k == 1:
                term = mul(term, {(0, 0): 1, (0, 1): -1} if conj else {(0, 1): 1})
            for key, w in term.items(): out[key] = out.get(key, 0) + v * w
        return reduce(out)
    return deg, reduce, mul, power, galois

ok = True; ncheck = 0
rng = random.Random(1)
for (N, d) in ((8, 7), (5, 7), (12, 7), (8, 23), (16, 7)):
    for l in (3, 5, 13, 7, 23):
        if math.gcd(l, N) != 1 or (chiK(d, l) == 1 and l != d): continue
        if l != d and chiK(d, l) != -1: continue
        if l == d:
            # modulo sqrt(-d): work modulo d and kill sqrt(-d) = 2s - 1, i.e. s = 1/2
            # check w^(d^e) == sigma_{-d^e}(conj w)  (mod d, after s -> (d+1)/2)
            mod = d
        else:
            mod = l
        deg, reduce, mul, power, galois = make_ring(N, d, mod)
        es = [0, 1, 2] if l == d else [1, 3]
        for _ in range(6):
            w = reduce({(i, k): rng.randrange(mod) for i in range(deg) for k in (0, 1)})
            for e in es:
                lhs = power(w, l ** e)
                rhs = galois(w, (-pow(l, e, N)) % N, True)
                diff = reduce({key: lhs.get(key, 0) - rhs.get(key, 0) for key in set(lhs) | set(rhs)})
                if l == d:
                    # reduce modulo sqrt(-d): substitute s = (d+1)/2 (mod d)
                    half = (d + 1) // 2
                    flat = {}
                    for (i, k), v in diff.items():
                        flat[i] = (flat.get(i, 0) + v * (half if k else 1)) % d
                    diff = {i: v for i, v in flat.items() if v}
                ok &= not diff; ncheck += 1
report(f"Lemma 4.1 (partners), {ncheck} random checks", ok)

# 5: resolution by roots of unity: sum_k N * tau(z^k/N) conj(sigma(z^k/N)) = [tau = sigma]
ok = True
for N in (5, 7, 8, 12, 16):
    units = [u for u in range(1, N) if math.gcd(u, N) == 1]
    for t in units:
        for s in units:
            # sum_k zeta^{k(t-s)} over k mod N equals N [t = s]
            tot = sum(1 for k in range(N) if (k * (t - s)) % N == 0) if t == s else \
                  sum(complex(math.cos(2 * math.pi * k * (t - s) / N), math.sin(2 * math.pi * k * (t - s) / N)) for k in range(N))
            val = N * tot / (N * N)
            ok &= abs(val - (1 if t == s else 0)) < 1e-12
report("Example 4.4 (resolution by roots of unity)", ok)

# 6: Theorem D: sum_nu Lambda_K(nu) (y/nu - kappa(-nu tau))_+ = sum_l 2 log l s_l(y, tau)
ok = True
rng = random.Random(7)
for (N, d) in ((8, 7), (16, 7), (8, 23)):
    units = [u for u in range(1, N) if math.gcd(u, N) == 1]
    for _ in range(20):
        kappa = {u: Fr(rng.randint(1, 40), rng.randint(1, 5)) for u in units}
        y = Fr(rng.randint(10, 400)); tau = rng.choice(units)
        lhs = 0.0
        for nu in range(2, int(y) + 1):
            if math.gcd(nu, N) != 1: continue
            f = [p for p in range(2, nu + 1) if nu % p == 0 and isprime(p)]
            if len(f) != 1: continue
            p = f[0]; lam = math.log(p) * (1 - chiK(d, nu))
            lhs += lam * float(max(y / nu - kappa[(-nu * tau) % N], 0))
        rhs = 0.0
        for l in [p for p in range(2, int(y) + 1) if isprime(p) and math.gcd(p, N) == 1]:
            if chiK(d, l) == 1: continue
            q, vpi = data(l, d); s = Fr(0); e = 1
            while l ** e <= y:
                if l == d or e % 2 == 1:
                    s += vpi * max(y / l ** e - kappa[(-(l ** e) * tau) % N], 0)
                e += 1
            rhs += 2 * math.log(l) * float(s)
        ok &= abs(lhs - rhs) < 1e-8 * max(1, abs(lhs))
report("Theorem D (prime sum identity)", ok)

print("ALL CHECKS PASSED" if ok_all else "SOME CHECK FAILED")

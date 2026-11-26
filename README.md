# Divisibility of jets of CM theta functions at non-split primes

A manuscript, with verification scripts, on the Taylor coefficients ("jets") of theta functions of
an elliptic curve with complex multiplication by Q(√−d), d ≡ 7 mod 8 prime, at primes ℓ that do not
split in Q(√−d). These are the primes where the curve is supersingular.

- [`paper/main.pdf`](paper/main.pdf): the manuscript, 9 pages
- [`paper/main.tex`](paper/main.tex): its source
- [`verification/`](verification): three scripts that check the results by exact computation

## The results

- **Theorem B (the count).** Any power series in *coupling normal form*,
  F(ϖz) = 𝒲(z)·exp(c_ϖ Ξ(z)) with Ξ a combination of the couplings Γ_e = Σ z_τ^{ℓ^e} z_{−ℓ^e τ},
  has jets along products of linear forms divisible by ℓ^{D_ℓ(a)}, up to a loss f n′(1 + log_ℓ B).
  The *predicted divisibility* is
  D_ℓ(a) = v(π_ℓ) Σ_τ Σ_e (a_τ/ℓ^e − a_{−ℓ^e τ})₊. It is Katz's rate γ_ℓ B, reduced by the orders
  of differentiation at the *partner* places −ℓ^e τ.
- **Theorem A (theta products).** The theta function of the CM curve, and every product of theta
  functions along a resolution of the identity over a cyclotomic CM field, has this normal form.
  Part (b) is proved in full. Part (a), the one-variable statement, is machine-checked in Lean and
  given here in outline.
- **Theorem C (the rate is attained).** In one variable the rate γ_ℓ = ℓ/(ℓ²−1) is attained exactly
  at n = ℓ^{2j}.
- **Theorem D (the prime sum).** The predicted divisibility, weighted by 2 log ℓ and summed over ℓ,
  is the prime sum Σ_ν Λ(ν)(1 − χ_K(ν))(y/ν − κ(−ντ))₊.

## Verification

Plain Python 3, no dependencies, exact rational arithmetic.

```sh
cd verification
python3 check_identities.py   # elementary lemmas, the partner lemma (234 checks), Theorem D
python3 check_count.py        # Theorem B on series in normal form, 8 configurations
python3 check_katz_rate.py    # Lubin–Tate behaviour of two CM curves at inert primes (~40 s)
```

Each script ends with `ALL CHECKS PASSED` when everything holds.

- `check_count.py` computes every jet exactly in Q(ϖ), ϖ^M = ℓ. In the hardest case
  (ℓ = 3, B ≤ 60) the largest shortfall below D_ℓ is 3.5 at a = (0, 53). That is exactly the
  Legendre deficit s₃(53)/2, so the logarithmic loss is needed.
- `check_katz_rate.py` uses y² = x³ − x (CM by Z[i]) at ℓ = 3, 7, 11 and
  y² + xy = x³ − x² − 2x − 1 (CM by Q(√−7)) at ℓ = 3, 5. For each it checks
  v_ℓ([zⁿ] exp_F) ≥ −(n−1)/(ℓ²−1), with equality at n = ℓ^{2j}.

To build the paper:

```sh
cd paper && latexmk -pdf main.tex
```

## Status and provenance

This is a draft. It has not been refereed.

- The results come from one part of a Lean 4 development
  ([lsernau/grh-lean](https://github.com/lsernau/grh-lean), folder `grh/src/New/Derivatives`). That
  development implements a method of Levent Alpöge, and its documents say the Lean text was written
  by Claude (Anthropic). The exposition this draft starts from is `paper/GRH-reading.pdf` in
  [gmailbob/verify-RH-Lean](https://github.com/gmailbob/verify-RH-Lean), Section 6. The manuscript
  does not depend on that application and does not mention it beyond provenance.
- The manuscript and scripts were written with Claude.
- **Proved in full here:** Theorems A(b), B, C, D and all lemmas.
- **Taken from the Lean development:** the formal-group hypothesis (Hypothesis 3.1) and two
  properties of CM theta functions. Theorem A(a) is given in outline, and the text says so.
- **Open points** (Section 9 of the paper): derive Hypothesis 3.1 in the text, write a full human
  proof of Theorem A(a), remove d ≡ 7 mod 8, and compare carefully with Katz, Bannai–Kobayashi,
  Guerzhoy and Larson–Smith before claiming novelty.
- Authorship and credit are still to be decided.

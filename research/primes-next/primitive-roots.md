# Primitive roots: the engine does not reduce them, but factoring + GRH does (honest status)

Dated 7 Dec 2026, **revised 13 Dec 2026** after OpenAI's 11–12 Dec release claiming the generalised Riemann
hypothesis (see §0). The 7 Dec verdict stands for the *engine route*: the counting+finding method does not
compute a primitive root mod `p` in `p^{o(1)}`. What changes is the *factoring route*: the sentence "combining
with subexponential factoring leaves Burgess's `p^{1/4+ε}` unchanged" was only true unconditionally on GRH,
and GRH is now claimed with a Lean development. The corrected statement is in §0; the original §§1–5 follow,
with §3 amended.

## 0. Correction and the conditional corollary (13 Dec 2026)

**Classical fact (Shoup 1992, Thm 1.3; Wang 1961 before it).** Assume the extended Riemann hypothesis for
Dirichlet `L`-functions. Then the least primitive root `g(p)` modulo a prime `p` satisfies
`g(p) = O(r^4 (log r + 1)^4 (log p)^2)`, `r = ω(p−1)`; since `r = O(log p / log log p)`, `g(p) = (log p)^{O(1)}`
(Wang's bound was `O(r^6 (log p)^2)`). Verified 13 Dec 2026 from the published text of Shoup's paper (abstract
and Theorem 1.3 as indexed from doi:10.1090/S0025-5718-1992-1106981-9 and the STOC'90 version
doi:10.1145/100216.100293), and from three independent restatements: Martin, Acta Arith. 80 (1997) 277–288
(who notes the bound also holds for the least *prime* primitive root); McGown–Treviño–Trudgian, "Resolving
Grosswald's conjecture on GRH" (2016); Grossman, ECCC TR15-207 (2015), who states the `O((log p)^6)` corollary
and remarks that, given the factorisation of `p−1`, GRH makes deterministic brute force polynomial-time.
Shoup's own PDF was not readable from this container (AMS 403), so the theorem number and exact bound rest
on the indexed full text plus the three restatements, which agree.

**What the classical literature does *not* give:** a deterministic way to factor `p−1`. Without the prime
factors of `p−1` one cannot *verify* that a candidate is a primitive root, so even under GRH the
deterministic algorithm was "factor `p−1` by the best deterministic method, then search `g = 2, 3, …`", and
deterministic factoring was `exp(O((log p)^{1/3+o(1)}))`-ish at best heuristically, `p^{1/4+o(1)}` rigorously
(Pollard–Strassen; Shparlinski's `q^{1/4+ε}` for finding a primitive root in `F_q`, TCS 157 (1996) 273–275,
is the rigorous deterministic benchmark without GRH).

**The corollary (on paper; conditional on two unrefereed claims).** Let `b = ⌊log₂ p⌋ + 1`.

1. Factor `p−1` completely by iterating `minFac` (`minFac_TM_rate`, machine-checked in our factoring note
   relative to Anthropic's `eth` development: `minFac N` in `⌊C·2^{C·len/√log₂(len+2)}⌋` steps on an
   `len`-bit input). At most `b` iterations, each on an input of at most `b` bits, so the full factorisation
   costs `2^{O(b/√log b)}` (this iteration step is on paper, not formalised; the single-step theorem is).
2. For `g = 1, 2, 3, …` test `g^{(p−1)/q} ≢ 1 (mod p)` for each prime `q ∣ p−1`. Each test is
   `r = O(b/log b)` modular exponentiations, `poly(b)` total. The test is correct and complete:
   `PrimitiveRootTest.orderOf_eq_iff_pow_div_prime_ne_one` (Mathlib-only, this folder; axioms
   `propext, Classical.choice, Quot.sound`; see `PrimitiveRootTest.out`).
3. Stop at the first `g` that passes; it is the least primitive root (`leastPrimRoot`, `not_isPrimRoot_of_lt`,
   same file). Under GRH the number of candidates is `g(p) = poly(b)` by Shoup.

Total: deterministic, `2^{O(b/√log b)} · poly(b) = 2^{O(b/√log b)} = p^{o(1)}`, **conditional on (i) GRH for
Dirichlet `L`-functions and (ii) Anthropic's claimed `#SAT` engine** (through `minFac_TM_rate`). The
bottleneck is the factoring step; the search is polynomial.

**Status of (i).** On 11–12 Dec 2026 OpenAI's `math` repository (commit `0a7d702ba`) added a 145-page
manuscript "ERH for Dedekind zeta functions" and a Lean development `lean/OAI/NumberTheory/
ExtendedRiemannHypothesis/` (631 files, 78k lines) whose `FormalConjectures.lean` states and proves
`generalized_riemann_hypothesis (q) [NeZero q] (χ : DirichletCharacter ℂ q) (hχ : χ.IsPrimitive) (s)
(hs : χ.LFunction s = 0) (hs_nontrivial : s ∉ Int.cast '' trivialZeros χ) : s.re = 1/2`, together with
`riemannHypothesis : RiemannHypothesis`. This is exactly the hypothesis Shoup's theorem needs (imprimitive
characters mod `p` are induced from primitive ones with the same non-trivial zeros; for prime `p` every
non-trivial character mod `p` is primitive anyway). **We have not built this development**; our checks were
textual only (0 files containing `sorry`, 0 `axiom` declarations, 0 `native_decide` in that directory).
OpenAI's own README says the results "could have issues" and are "raw research data". The manuscript is
unrefereed and days old. Alpöge's 7 Dec announcement (statements-only release) also lists ERH among the
claimed theorems; no proof is public. So (i) is *claimed*, not established, and we say so wherever we use it.

**Is this new?** The composition is trivial once both inputs are granted: "GRH ⇒ `g(p) = poly(log p)`" is
Wang/Shoup, "given the factorisation of `p−1`, GRH makes the search polynomial" is Grossman's remark, and
"factoring in `2^{O(b/√log b)}`" is our factoring note. What we add is only the observation that the three
compose into the first deterministic `p^{o(1)}` least-primitive-root algorithm that is unconditional *given*
the two 2026 claims, replacing the `p^{1/4+ε}` (Burgess–Shparlinski) benchmark and, in the deterministic
column, Grossman's `exp(O(√(log p log log p)))`, which is pseudo-deterministic (randomised), not deterministic.
Hexagon searches on 13 Dec 2026 ("primitive root" 13 hits, "least primitive root" 0, "Shoup" 0) show nobody
stating it there. It is a one-paragraph corollary and is presented as such in the primes-AP note (§4.1);
it does not merit a separate paper.

**What does NOT change.** §2 below: the engine itself (COUNT/FIND) cannot count primitive roots `≤ X` in
`p^{o(1)}` for safe primes, because the condition has degree `q = Θ(p)`. The least primitive root is found
by *search*, not by the engine; the engine contributes only through factoring. The 7 Dec text's error was
to treat Burgess as the only available bound on the search length; under GRH it is not.

**Not used.** A 2025 paper in J. Math. Cryptology (Carella, doi:10.1515/jmc-2024-0017) claims
`g(p) ≪ (log p)^{1+ε}` *unconditionally*. We have not checked it, it is not cited by the 2024–2026 surveys we
found as establishing the bound, and we do not rely on it; if it were right the GRH hypothesis in the
corollary above would be unnecessary.

## 1. The three descriptors and the one criterion

The engine counts solutions of **constant-size** level-0 descriptions: a fixed number of variables,
products `x·y`, linear chains (coefficient mass ≤ 32/side) and comparisons, giving `U=O(n)` and time
`T_C(n)=2^{O(n/√log n)}`. If a description has `s` product slots, `c_S=Θ(s)`, `c₀=2²²c_S`, and
`U=c₀·O(n)=Θ(s·n)`; the engine time becomes `2^{O(sn/√log(sn))}`. With `s=Θ(1)` this is `2^{O(n/√log n)}`
(good); with `s=Θ(n)` (as modular exponentiation forces) it is `2^{O(n²/√log n)} ≫ 2^n` (useless).

**Criterion.** A problem reduces iff its indicator/weight is expressible with `O(1)` products. The pivotal
operation for multiplicative structure mod `p` is **`x^e mod p`**, and:

- `e` a **fixed constant** (e.g. `y²`, `y³`): `O(1)` products. Fine.
- `e` of `Θ(log p)` bits (a generic divisor/exponent): `Θ(log p)` products by repeated squaring, and there
  is no shorter straight-line program for a generic exponent. **Not fine.**

## 2. Why primitive roots hit the bad case

`g∈F_p^*` is a primitive root iff `ord_p(g)=p−1`, iff for every prime `q∣p−1`,
`g^{(p−1)/q} ≢ 1 (mod p)`, iff for every prime `q∣p−1`, `g` is **not** a `q`-th power residue. Indeed

> `g^{(p−1)/q} ≡ 1 (mod p)  ⟺  g ∈ (F_p^*)^q  ⟺  ∃y: g ≡ y^q (mod p)`,

because `x↦x^q` has image the unique subgroup of order `(p−1)/q`, whose elements are the `(p−1)/q`
solutions of `z^{(p−1)/q}=1`. (Verified: `#{1≤g<p: g^{(p−1)/d}≡1}=(p−1)/d` for every `d∣p−1`, and the
"image of `x↦x^q`" and "kernel-style `g^{(p−1)/q}≡1`" sets coincide, for `p∈{7,11,13,31,101}`:
`check.py §B2`. The order criterion itself is now machine-checked: `PrimitiveRootTest.lean`.)

Now count primitive roots `≤ X` by inclusion–exclusion over the radical `rad(p−1)=∏q`:
```
#{g ≤ X : g primitive root} = Σ_{d | rad(p−1)} μ(d) · #{g ≤ X : g^{(p−1)/d} ≡ 1 (mod p)}
                            = Σ_{d | rad(p−1)} μ(d) · #{g ≤ X : g is a d-th power mod p}.
```
(The full-range case `X=p−1` collapses to `Σ_{d∣p−1} μ(d)(p−1)/d = φ(p−1)` — verified `== totient ==`
direct order count for all primes `3≤p<200`, `check.py §B1`.) The number of terms is
`2^{ω(p−1)} ≤ τ(p−1) = p^{o(1)}`, which is fine. **The fatal factor is inside each term:**
`#{g ≤ X : ∃y, g ≡ y^d (mod p)}` requires the descriptor `g = y^d mod p`, i.e. `y^d`.

For a generic `p`, `p−1` has a **large prime factor** `q`. The extreme, common case is a **safe prime**
`p = 2q+1` with `q` prime: then `rad(p−1)=2q`, `q=(p−1)/2 = Θ(p)`, and the term `d=q` (or the equivalent
"not a `q`-th power" clause) needs `y^q` with `q=Θ(p)`, i.e. `log₂q = Θ(log p) = Θ(n)` products. So
`s=Θ(n)`, `U=Θ(n²)`, engine time `2^{O(n²/√log n)} ≫ 2^n = p`. (Safe primes: for
`p=5,7,11,23,47,59,83,107,…` the largest prime factor of `p−1` is `(p−1)/2`, and
`#primitive roots = φ(p−1)`, so the primitive-root condition genuinely involves that large `q`:
`check.py §B3`.)

There is no way around the large `q`: a primitive root must fail the `q`-th-power test for the **largest**
prime `q∣p−1`, and that test is intrinsically a degree-`q` condition. **COUNT is blocked.** Consequently
FIND (count + bisection) is blocked: there is no `p^{o(1)}` count of primitive roots `≤ X` to bisect on.

## 3. Factoring: what it does and does not rescue (amended 13 Dec)

Our factoring note gives `minFac`, hence the full factorisation of `p−1` (an `n`-bit number), in
`2^{O(n/√log n)} = p^{o(1)}`. This helps *testing*: given `p−1 = ∏qᵢ^{aᵢ}`, a candidate `g` is tested as a
primitive root in `poly(n)` time (compute `g^{(p−1)/qᵢ} mod p` for each of the `ω(p−1)=O(n/log n)` primes
`qᵢ`). The bottleneck is the **search**: deterministically one must try `g = 2,3,…` up to the least
primitive root `g(p)`, and

> **unconditionally** the best proven bound is `g(p) = O(p^{1/4+ε})` (Burgess 1962);
> **under GRH** it is `g(p) = O(ω(p−1)^4 (log ω(p−1)+1)^4 (log p)^2) = (log p)^{O(1)}` (Shoup 1992).

So factoring + search is `p^{1/4+ε}·poly(n)` unconditionally — the classical deterministic bound,
unchanged — but `2^{O(n/√log n)}·poly(n) = p^{o(1)}` under GRH, with the factoring step as the bottleneck.
The engine would need to shortcut the *search* to do better without GRH, i.e. to COUNT primitive roots
`≤ X` in `p^{o(1)}` and bisect, exactly the step §2 shows is impossible. The 7 Dec version of this section
dismissed the GRH case in a parenthesis because GRH was a hypothesis; with GRH now claimed (§0) the GRH case
is the one to state, as a conditional corollary.

## 4. Contrast: least quadratic non-residue DOES reduce (the `q=2` case)

The least QNR is the primitive-root problem's degree-2 shadow: `g` a QNR `⟺` `g` not a square `⟺`
`¬∃y: g≡y² (mod p)`, and `y²` is **one** product. Counting squares in a prefix block is therefore a
constant-size pattern, and prefix search gives the least QNR in `p^{o(1)}` — this is exactly
`01-classnumber-v2` (`lqnr_TM_rate`, machine-checked, via `NR(π)=r−z₀−(S−z₀)/2`). (We verified the
degree-2 facts: `#nonzero QR = (p−1)/2` via `y²`, and least QNR `= 3,2,5,2,11` for `p=7,13,23,101,1009`:
`check.py §C`.) It is *also* poly-time from OpenAI's quasi-RH (entry 003: `n(p)≤C(log p)^A`). So the least
QNR is **not** a new result — but it is the clean boundary of what reduces: **degree 2 yes, degree `=` a
large prime factor of `p−1` no.** Primitive roots sit on the wrong side *for the engine*; they are reached
by search, whose length GRH controls.

## 5. Summary

| object | characteristic condition | descriptor degree | engine reduces? | best deterministic time |
|--------|--------------------------|-------------------|-----------------|-------------------------|
| quadratic residue / least QNR | `∃y: g≡y² (mod p)` | 2 (O(1) products) | **yes** (class-number note; also poly-time) | `p^{o(1)}` (machine-checked), poly under quasi-RH |
| `q`-th power residue, `q` fixed small | `∃y: g≡y^q` | `q` = O(1) | yes | `p^{o(1)}` |
| `q`-th power residue, `q` = large prime ∣ `p−1` | `∃y: g≡y^q`, `log q=Θ(log p)` | `Θ(n)` products | **no** | — |
| **primitive root** | not a `q`-th power for **every** prime `q∣p−1` (incl. the largest) | `Θ(n)` products | **no** | `p^{1/4+ε}` unconditionally; `2^{O(b/√log b)}` under GRH + engine (§0, on paper) |

The engine gives no improvement on its own; the conditional improvement in the last cell comes entirely
from factoring (engine) plus Shoup's GRH bound on the search. Identities in §1–§4 are numerically verified
in `check.py §B,§C`; the order criterion and the existence/minimality of the least primitive root are
machine-checked in `PrimitiveRootTest.lean` (Mathlib only).

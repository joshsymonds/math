# Lichtman, "A short proof of the twin prime and Goldbach conjectures over F_q[T]" — audited summary

Paper: Hexagon 2612.01398v1 (J. D. Lichtman, 12 Dec 2026, 6 pp, unrefereed; "developed over several
discussions with GPT 6.0–6.2 Astra"). Also at github.com/primitiveprime/TwinGoldFqt.
Theorem 1: for q a power of an odd prime p with q > (600ep)², Σ_{F∈M_n} Λ(F)Λ(F+h) = S_q(h) q^n + O_q(q^{(1−c)n}).

Date of this summary: 13 Dec 2026. Status key: **[lead-checked]** = verified by the session lead directly
against the paper's text; **[referee-A]**/**[referee-B]** = the elementary/numerical reviewer and the
cohomology reviewer (`elementary-review.md`, `cohomology-review.md`), both AI, both read by the lead but
not independently re-derived; **[not checked]** = nobody here checked it. None of this is a claim of this
project; it is a review of someone else's unrefereed paper.

## 1. Verdict on the proof

- **No fatal error found by either reviewer.** [referee-A] found 0 errors in §1, §4–5 and the closing
  bookkeeping of Prop 1, with every testable identity exact on every instance (identity (1), parametrisation
  (5), the A_h = (1−z)H_h and H_h(1) = S_q(h) identities, Pellet's formula including repeated roots, the fibre
  formula for μ(f) with its sign; 81 + 17,364 + 109,654 + 607 instances across q = 3,5,7,9,11). [referee-B]
  found Prop 1, Lemma 2 and Lemma 3 correct at 80–90% confidence, with two **fillable gaps** in Prop 1:
  - G1: "pullback from Z₀" on a boundary stratum shows only local constancy along C as written; the fill is
    that the chart is one morphism on a Zariski neighbourhood of the whole stratum, the identity on it, so the
    restriction is constant (this is Sawin's Lemmas 3.9–3.10, who flags exactly this a-dependence).
  - G2: from "lisse with geometrically constant graded pieces" to equal σFr^s-traces at t = 0 and t = 1; fill
    by the geometric-monodromy-invariant filtration (each step σ- and Frobenius-stable, graded pieces are
    Galois modules).
  Plus minor points: [L] is étale but not finite (trace still exists); deg W ≤ n−2 and w_{n−1}=0 is one of the
  2n equations; closure of X = zero scheme needs a citation (Sawin Lemma 3.1); the iterated-residue injectivity
  in Lemma 3 is only sketched; notation is overloaded (D, m, A, a, R, ε mean different things in different
  sections). [referee-A]/[referee-B]
- **Safety net.** [referee-B] states that Prop 1's *statement* already follows from Sawin, Acta Math. 2021,
  Prop. 8.16 (θ = 101/200 needs only q ≳ 281 there), so Theorem 1's truth does not depend on the new short
  proof of Prop 1; only the novelty does. [not checked by the lead against Sawin's paper.]
- **Numerical evidence for Prop 1's conclusion in tiny cases** [referee-A]: |S_a(s) − S_b(s)| computed exactly
  for q = 3 (n ≤ 7, s ≤ 7), q = 5, 7; grows like ≈ Q^{D/2} (Q = q^s), inside the claimed Q^{(D+1)/2} with room
  to spare and far below the trivial Q^D. Evidence about the conclusion, not about the étale proof.

## 2. The q-threshold [lead-checked]

Where (600ep)² comes from, read off the paper's text:
- Prop 2 (long divisors, §4–5): for j > J = ⌊101n/200⌋ and k = deg Q ≤ n/2, d = j − k > n/200. The fibre
  parameter is t = ⌈d/p⌉ ≥ d/p, punctures M < 3n, so M/t < 3n·p/(n/200) = 600p =: R, and Lemma 3 needs
  R < √q/e, i.e. √q > 600ep.
- Prop 1 (short divisors, §2): the closing inequality n·2^{D+5n+2}·q^{(D+1)/2} ≪ q^{(1−δ)D} with
  D ≥ n − J ≥ 49n/100 needs 2^{1+5n/D} < q^{1/2−δ}; the paper notes 2^{1+500/49} ≈ 2359 < 1800e ≤ 600ep.
  So Prop 1 is satisfied with a large margin and **does not set the threshold**; the threshold is Lemma 3's.
  (Both reviewers reached this independently.)

Re-tuning J = ⌊θn⌋ with ½ < θ < 1 [lead-checked bookkeeping; numerics by referee-A and recomputed by the lead]:
- Prop 2 then has d > (θ−½)n, so M/t < 3p/(θ−½) and Lemma 3 needs √q > 3ep/(θ−½).
- Prop 1 has D ≥ (1−θ)n and needs √q > 2^{1+5/(1−θ)} (for some δ > 0; the paper's δ = ½log_q(√q/(600ep))
  is just one admissible choice).
- Nothing else in the proof depends on θ beyond positivity of constants (d/p ≤ t ≤ d/3+1 uses p ≥ 3; the
  o(n) terms and c₁ only need θ − ½ > 0). [referee-A, agreed by lead's reading of §5.]
- So Theorem 1 holds (given the paper's Prop 1 and Lemma 3 as proved) whenever
  **√q > Φ(p) := min_θ max( 2^{1+5/(1−θ)}, 3ep/(θ−½) )**, attained where the two agree.

| p | Φ(p) | Φ(p)² | paper: smallest k with p^k > (600ep)² | Sawin–Shusterman q > 685090p²: smallest k | re-tuned: smallest k |
|---|---|---|---|---|---|
| 3 | 2370.2 | 5.62e6 | 16 | 15 | 15 |
| 5 | 2570.2 | 6.61e6 | 12 | 11 | **10** |
| 7 | 2761.5 | 7.63e6 | 10 | 9 | 9 |
| 11 | 3124.1 | 9.76e6 | 9 | 8 | **7** |
| 13 | 3297.5 | 1.09e7 | 8 | 8 | **7** |
| 101 | 9230.7 | 8.52e7 | 6 | 5 | **4** |
| 1009 | 51771.7 | 2.68e9 | 5 | 4 | 4 |

- Φ(p)² < 685090p² for every p ≥ 3 (margin 9% at p = 3, growing with p), so the re-tuned theorem's range
  strictly contains Sawin–Shusterman's (Annals 2022; threshold confirmed by web search earlier this session).
  As p → ∞, Φ(p)/p → 6e, i.e. q > 266p²(1+o(1)), but convergence is very slow (Φ/p ≈ 51 at p = 10³, 28 at
  10⁶). Gou–Wang–Xu (arXiv 2611.18825) already cover every odd q > 10^200, so the large-p regime is moot;
  the honest gain is one power of p for p = 5, 11, 13, 101 among the primes tabulated.
- **As stated, the paper's Theorem 1 covers no q that Sawin–Shusterman do not**: (600e)² ≈ 2.66·10⁶ > 685090.
  The paper's value is the short proof, not the range; the re-tuning is what makes its range competitive.
- Further sharpenings tried by [referee-A]: exact binomial instead of 2^{N+1} in Lemma 2 (Φ(3): 2370 → 2218;
  no change in powers for general h); exact tail of (6) instead of the e-factor (negligible); for constant h,
  M ≤ 2n−2 gives √q > 2ep/(θ−½) and, with the binomial, one more power at p = 3 (3^14) and p = 7 (7^8).
  Floor of the method: every p needs q > 3.6·10⁶, so e.g. 3^13 is out of reach by these means.
- Referee-B's proposals D2/D3 (replace the unit group G_a by exterior powers of the root-incidence pushforward,
  so that all j ≤ D terms cancel exactly in S_a − S_b; conjecture b_c(G_a) ≤ 2^{n+O(m)}) would shrink Prop 1's
  base but, since Prop 1 is not the binding constraint, would not move Theorem 1's range unless Lemma 3 / §5
  also improve. [referee-B; not checked.]

## 3. What we did not do

- Nobody here re-derived the étale-cohomology steps from scratch; [referee-B] checked them against the cited
  sources (Katz App. A, Sawin §3/§8, Sawin–Shusterman 2512.24080, Wan–Zhang, Hexagon 2611.00789) and rates
  the residual risk at 15–20% that some step needs more than routine repair, with Sawin §3 as the repair kit.
- No contact with the author; nothing posted. `feedback-draft.md` is a draft only.
- No Lean. There is nothing here that is machine-checkable at reasonable cost.

## 4. Files

`cohomology-review.md` (referee-B), `elementary-review.md` (referee-A), `scripts/` + `*_output.txt`
(referee-A's tests; run with `python3 -I`), `retune_output.txt` (threshold tables), `feedback-draft.md`.

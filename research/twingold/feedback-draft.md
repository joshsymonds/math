# Draft feedback to the author of Hexagon 2612.01398 — NOT SENT; for the repository owner to decide

Dear Dr Lichtman,

we read "A short proof of the twin prime and Goldbach conjectures over F_q[T]" (2612.01398v1) line by line,
with two independent AI referee passes (one on the elementary sections 1, 4, 5 and the bookkeeping of
Proposition 1, one on the étale cohomology of Proposition 1 and Lemmas 1–3), followed by a human-directed
audit of the parts that could be checked by hand. We found no error. Below are (a) two places where the
argument of Proposition 1 seems compressed enough that a reader may stumble, (b) small points of wording,
and (c) an observation on the hypothesis q > (600ep)² that you may wish to use.

**(a) Two compressed steps in Proposition 1.**
1. On a boundary stratum Z₀ × C you conclude that z*Ru_*Q₂ is "a pullback from Z₀" because the local model
   is a product over C. Taken literally this gives only local constancy along C, leaving possible monodromy
   around the deleted points of C (Sawin, Acta Math., flags exactly this before his Lemma 3.10: his chart
   depends on the residue a). The argument closes because your coordinate change is a single morphism on a
   Zariski neighbourhood of the *whole* stratum and is the identity on the stratum, so the restriction is in
   fact constant on each stratum; one sentence saying so (or a citation of Sawin Lemmas 3.9–3.10) would help.
2. From "lisse with geometrically constant graded pieces" you pass directly to equality of the traces of
   σFr^s at t = 0 and t = 1. The step is right but deserves the three lines: filter R^i f_! by successive
   geometric-monodromy invariants (each step is σ- and Frobenius-stable since π₁^geom is normal), each graded
   piece is pulled back from a Gal(F̄_q/F_q)-module, so its σFr^s-trace is the same at any two F_q-points, and
   traces add through the filtration. Lisse-ness itself follows because lisse sheaves on a connected normal
   curve are closed under kernels, cokernels and extensions.

**(b) Minor.** The map [L] is étale and quasi-finite but not finite (fibre degree L^r jumps); the trace for
étale maps is all that is used. Since deg PQ ≤ 2n−2, the T^{2n−1} equation reads w_{n−1} = 0, so deg W ≤ n−2.
A citation (Sawin Lemma 3.1) for "the closure of X is the zero scheme of the boundary equations" would help.
The iterated-residue injectivity in Lemma 3 is sketched; the local computation at a point on exactly the i
chosen hyperplanes (units have square roots in a strictly henselian ring) completes it. The letters D, m, A,
a, R, ε are each used with two meanings across sections.

**(c) The hypothesis.** As stated, q > (600ep)² ≈ 2.66·10⁶p² is more restrictive than Sawin–Shusterman's
q > 685090p², so Theorem 1 as printed covers no new q; the value of the paper is the proof. But the constant
is set entirely by Lemma 3 via M/t < 600p (Proposition 1 holds with a large margin: it needs only
2^{1+5n/D} < q^{1/2−δ}, i.e. √q ≳ 2200 at J = ⌊101n/200⌋). If one takes J = ⌊θn⌋ with ½ < θ < 1, then
d = j − k > (θ−½)n, M/t < 3p/(θ−½), and Proposition 1 needs √q > 2^{1+5/(1−θ)}; nothing else in the proof
depends on θ beyond the positivity of the constants. Optimising θ gives

  Theorem 1 for √q > Φ(p) := min_θ max( 2^{1+5/(1−θ)}, 3ep/(θ−½) ),

with Φ(3) ≈ 2370, Φ(5) ≈ 2570, Φ(7) ≈ 2762, Φ(11) ≈ 3124, Φ(101) ≈ 9231, and Φ(p)/p → 6e as p → ∞ (slowly).
Φ(p)² < 685090p² for every p ≥ 3 (by 9% at p = 3), so the re-tuned statement strictly contains the
Sawin–Shusterman range, and in smallest admissible power of p it gains one power for p = 5, 11, 13, 101
(e.g. 5^10 instead of 5^11, 101^4 instead of 101^5). Keeping the exact binomial in Lemma 2 instead of
2^{N+1}, and for constant h using M ≤ 2n−2, gains a little more (3^14, 7^8). We would be glad to send the
scripts.

With best regards,
[name]

---
Repository: research/twingold/ in github.com/xennygrimmato/eth-hamiltonicity (reviews, scripts, tables).

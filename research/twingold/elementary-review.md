# Elementary review of "A short proof of the twin prime and Goldbach conjectures over F_q[T]"

Paper: J. D. Lichtman, Hexagon 2612.01398 (12 Dec 2026), unrefereed, AI-assisted. PDF read from
`/home/user/primitiveprime/twingoldfqt/TwinGoldFqt.pdf`, pages 1 to 6.

Scope: the elementary part only. That is Section 1 (Theorem 1 from Props 1 and 2), Sections 4 and 5
(Prop 2), and the closing bookkeeping of the Prop 1 proof that turns its cohomological bound into the
stated error. **Prop 1 and Lemma 3 are black boxes** with exactly their stated hypotheses and conclusions.
Lemmas 1 and 2 and the étale-cohomology steps of Prop 1 belong to the other reviewer. The re-tuning in
Section 4 below also uses one internal inequality of the Prop 1 proof (see 4.1). It is flagged there.

Tags:
- [OK] checked by hand.
- [OK-num] checked numerically (the script is named).
- [GAP] the step is not justified as written.
- [ERR] the step is wrong.
- [?] I could not decide.

Scripts are in `scripts/` and their outputs in `test_*_output.txt` and `retune_output.txt`.
All scripts are pure Python, with numpy for the large finite-field log tables and the FFT. Run them with `python3 -I`.

---------------------------------------------------------------------------------------------------

## 0. Summary

* **No [ERR] found in the elementary part.** Every algebraic identity I could test was exact on every
  instance:
  * identity (1);
  * the parametrisation (5);
  * the decomposition of the long-divisor terms;
  * A_h = (1-z)H_h, and H_h(1) = S_q(h);
  * Pellet's formula, including repeated roots;
  * the fibre formula for mu(f) with its sign eps.

  For the fibre formula, deliberately mis-signed variants are caught. The bookkeeping in Section 1
  and in Section 5 is correct as far as I can check by hand.
* **[GAP] items are all minor.** None is a hole in the logic.
  * G1: the notation is overloaded (D, m, A, a, R, eps). It does not cause an error, but it makes checking hard.
  * G2: the statement that analyticity of A_h on |z| <= sqrt q comes from H_h is implicit.
  * G3: Prop 1 as stated (a black box) does not expose the inequality that re-tuning needs.

  The puncture bound M < 3n is correct as stated. In fact M <= 2n − 2 + deg rad h, and this is attained
  (M = 3n − 3 was observed), so it cannot be improved uniformly in h. See 2.13.
* **Numerical tests of Prop 1's key claim** (test (e)):
  * The differences S_a(s) - S_b(s) were computed exactly over F_{q^s} for:
    * q = 3, s <= 7 (D = 2..5);
    * q = 5, s <= 5;
    * q = 7, s <= 4;
    * q = 9, s = 1 only.
  * They grow like about q^{sD/2}. That is well inside the claimed q^{s(D+1)/2} and far below the trivial q^{sD}.
    For example, at q = 3, n = 7, m = 2 (D = 5), s = 7 the spread is 1.31e8. The claimed bound 3^{21} is
    about 1.05e10, the trivial bound 3^{35} is about 5e16, and 3^{17.5} is about 2.2e8.
  * For m = 1 and for D = 1 the test is uninformative: the difference is identically 0, or the claim is
    no stronger than the trivial bound. Details are in Section 5.
* **The paper's hypothesis q > (600ep)^2 is about 2.66*10^6 p^2.** This is *more* restrictive than
  Sawin–Shusterman's q > 685090 p^2 for every p (SS figure as given in the task; not re-checked against [1]).
  So as stated the theorem adds no new q.
* **Re-tuning J = floor(theta n).** The theorem holds whenever

      sqrt q > Phi(p) := min_{1/2<theta<1} max( 2^{1+5/(1-theta)} , 3 e p/(theta - 1/2) ).

  This agrees with the task's back-of-envelope reading. The curves cross at a unique theta_p. Some values:
  * Phi(3) = 2370.2 (q > 5.62e6);
  * Phi(5) = 2570.2;
  * Phi(7) = 2761.5;
  * Phi(11) = 3124.1;
  * Phi(13) = 3297.5;
  * Phi(101) = 9230.7;
  * Phi(1009) = 51772.

  Phi(p)^2 < 685090 p^2 for every p >= 3, but only by 9% at p = 3. As p -> infinity,
  Phi(p)/p -> 6e = 16.31, but very slowly. In smallest admissible q = p^k, the re-tuned version beats SS
  only for some p (5, 11, 13 and 101 in the table). For p = 3, 7 and 1009 the smallest admissible power is the same as SS's.
  The table is in Section 4.

---------------------------------------------------------------------------------------------------

## 1. Section 1: Theorem 1 from Propositions 1 and 2

**1.1 [OK] [OK-num test_a] The divisor expansion of Lambda.**
> "Λ(F) = −Σ_{C|F} μ(C) deg C = −d/dz Π_{P|F}(1 − z^{deg P})|_{z=1}."

Λ = μ * deg, so Λ = −Σ μ(C) deg C. The product is Σ_{C|F} μ(C) z^{deg C}.

**1.2 [OK] The coprimality claim.**
> "For Λ(F)Λ(F+h) ≠ 0, we have (F,h) = 1."

Suppose F = P^a, F + h = P'^b and P | h. Then P | F + h, so P' = P. Since deg h < n, both have degree n,
so F + h = F, which contradicts h ≠ 0.

**1.3 [OK] [OK-num test_a] Identity (1).**
> "S_n(h) = ... = −Σ_{j=1}^n j Σ_{C∈M_j,(C,h)=1} μ(C) Σ_{B∈M_{n−j},(B,h)=1} Λ(h + CB)."

The identity is exact. `test_a_identity1.py` checks it on 81 pairs (n, h):
* q = 3, n <= 7;
* q = 5, n <= 5;
* q = 7, n <= 4;
* q = 9, n <= 4.

The pairs include constant, non-monic and composite h. Both sides agreed in all 81 cases.

**1.4 [OK] [OK-num test_a] Dropping (B,h)=1 for j <= J.**
> "dropping (B,h) = 1 in (1) adds only prime powers h + CB = P^{n/deg P} with P | h and deg P | n.
> For fixed C, each P determines at most one B, so the added weight is at most Σ_{P|h} deg P < n."

This is correct: P | B and P | h force P | h + CB. The test checks, for every C, that every added term
has this shape and that the added weight is <= Σ_{P|h, deg P | n} deg P. It held in all 81 cases.

**1.5 [OK] Applying Prop 1 with g = C and a = h mod C.**
> "Setting G = h + CB, so B = (G − h)/C, we obtain from Proposition 1 with g = C and a = h mod C ..."

B ↦ h + CB is a bijection from M_{n−j} onto the monic G of degree n with G ≡ h (mod C), because
deg h < n. C is squarefree because μ(C) ≠ 0, h is a unit mod C because (C,h)=1, and 1 <= j <= J.
All hypotheses of Prop 1 hold.

**1.6 [OK] The error bookkeeping in (3).**
> "the progression errors total ≪_q Σ_{j≤J} j q^j q^{(1−δ)(n−j)} ≤ n^2 q^{n−δ(n−J)}, absorbing the
> O_q(n^2 q^J) from dropping (B,h)=1. Proposition 2 handles j > J."

* Each term is j q^{n−δ(n−j)} <= n q^{n−δ(n−J)}, and there are at most n terms.
* The cost of dropping is Σ_{j≤J} j q^j n <= n^2 q^J (times q/(q−1)). This is <= n^2 q^{n−δ(n−J)}
  because (1−δ)(n−J) >= 0.
* The signs in (3) are right.

**1.7 [OK] [OK-num test_a] The generating function.**
> "A_h(z) := Σ_{(C,h)=1} μ(C)/φ(C) z^{deg C} = Π_{P∤h}(1 − z^{deg P}/(|P|−1))", and
> "Π_P(1 − z^{deg P}/|P|)^{−1} = Σ_F (z/q)^{deg F} = 1/(1−z). Hence A_h(z) = (1 − z)H_h(z)".

There are two exact checks, both in Fraction arithmetic:
* the direct sum over C against the Euler product, up to degree 7 (q=3), 4 (q=5) and 3 (q=9);
* A_h = (1−z)H_h as power series, using the counts of irreducibles by degree.

Both held for 12 choices of h.

**1.8 [OK] [OK-num test_a] H_h(1) = S_q(h).**
For P∤h, (1 − 1/(|P|−1))/(1 − 1/|P|) = |P|(|P|−2)/(|P|−1)^2 = 1 − 1/(|P|−1)^2. Numerically,
−Σ_{j≤J} j[z^j]A_h tends to S_q(h): at J = 36, q = 3, the error is 2e−15.

**1.9 [OK] + [GAP-minor G2: an implicit step, easily filled] [OK-num test_a] Cauchy bound and omega(R) = o(n).**
> "On |z| ≤ √q, each factor at P ∤ h is 1 + O_q(|P|^{−3/2}), and the factors at P | h contribute at most
> (1 − q^{−1/2})^{−ω(h)} = q^{o(n)}. ... at most Σ_{a=1}^K q^a primes of degree ≤ K divide R, and at most
> 2n/(K + 1) others do. Hence ω(R) = o(n) uniformly."

All of this is correct. One point is only implicit (G2):
* The Euler product for A_h converges only for |z| < 1.
* The product for H_h converges absolutely and uniformly on |z| <= sqrt q (in fact on |z| < q), since
  Σ_P |P|^{-3/2} < ∞. So A_h = (1−z)H_h gives the analytic continuation that Cauchy needs.

The bound is lossy. A_h is analytic on |z| < q, so [z^j]A_h ≪_{q,ε} q^{−(1−ε)j+o(n)}. Numerically
|[z^j]A_h| q^j stays O(10^2) up to j = 36 (q = 3). This would let the Cauchy term save
(1−ε)θ instead of θ/2. That never binds (any saving > 0 suffices), so it does not matter.

**1.10 [OK] The final choice of c.**
> "choosing c = c_q with 0 < c < min(101/400, 49δ/100, c_1)."

The three error terms are:
* n q^{n−J/2+o(n)}, with J/2 >= 101n/400 − 1/2;
* n^2 q^{n−δ(n−J)}, with n − J >= 99n/200 > 49n/100;
* n^4 q^{(1−c_1)n}.

All the inequalities are strict, so the polynomial factors in n are absorbed. Correct.

**1.11 [OK] The closing remarks.**
> "proper prime powers in either position contribute ≪ n Σ_{a≤n/2} q^a ≪_q n q^{n/2} ... Finally
> S_q(h) ≥ S_q(1) > 0".

This is correct, because every factor of S_q(h)/S_q(1) is >= 1.

---------------------------------------------------------------------------------------------------

## 2. Sections 4 and 5: Proposition 2 (long divisors)

**2.1 [OK] [OK-num test_d (ii)] The split of Lambda(N) into (Q, Z).**
> "For each divisor L | N write N = QZ. Take Q = L if deg L ≤ n/2 and Z = L otherwise, so k = deg Q ≤ n/2,
> strictly in the second case."

Each divisor L corresponds to exactly one (Q, case) pair.

`test_d_param.py` (ii) checks this exactly. For every j > n/2 it compares two quantities:
* T_j = Σ_{C∈M_j,(C,h)=1} μ(C) Σ_{B,(B,h)=1} Λ(h+CB);
* −Σ_B Σ_{k≤n/2} Σ_{Q,(Q,B)=(Q,h)=1} [k μ(Q) Σ_W μ(C) + [k<n/2](n−k) Σ_W μ(C)μ(Z)].

The test covered q=3 with n=5 and 6, q=5 with n=4, and q=9 with n=3. All 40 (h, j) cases were equal.

**2.2 [OK] Coprimality.**
> "Since (BC, h) = 1, we have (N, h) = (B, N) = 1 and hence (BQ, h) = (B, Q) = 1."

We have (N,h) = (BC,h) = 1 and (B,N) = (B,h) = 1. Pairs with (B,Q) ≠ 1 have no solutions. Pairs with
(Q,h) ≠ 1 have only solutions with (C,h) ≠ 1. So the restriction loses nothing.

**2.3 [OK] [OK-num test_d (i)] Parametrisation (5) and its uniqueness.**
> "Choose u ≡ −h/B mod Q of degree < k (u = 0 if Q = 1). All solutions of BC + h = QZ are given uniquely by
> C = u + QW, Z = v_0 + BW, v_0 = (h + Bu)/Q, W ∈ M_d, d = j − k > n/200."

This is correct:
* C ≡ u (mod Q) gives W = (C − u)/Q, which is monic of degree d.
* Z = (BC + h)/Q = v_0 + BW.
* deg v_0 < n − k.
* d >= floor(101n/200) + 1 − n/2 > n/200.

The test enumerated all C ∈ M_j for 607 random (q, B, Q, h, j, k):
* q=3 with n=6;
* q=5 with n=5;
* q=7 with n=4;
* q=9 with n=4.

In every case the solution set was exactly {u + QW}, Z was v_0 + BW, the degree bounds held, and the
coprimality in 2.4 held. There were 0 failures.

**2.4 [OK] [OK-num test_d (i)] The coprimality (a_i, A_i) = 1.**
> "Reducing Qv_0 − Bu = h modulo Q and B gives (u, Q) = (v_0, B) = 1, so (a_i, A_i) = (f_i, A_i) = 1."

This is correct.

**2.5 [OK] The pair count and the weights.**
> "There are at most q^{n−j+k} = q^{n−d} pairs B, Q, and the degree weights and sums over j, k cost at most 2n^4."

**2.6 [OK] The derivative fibres.**
> "Choose one monic representative r for each derivative W′. Since the kernel of differentiation consists of
> pth powers, W = r + s^p, deg s < t = ⌈d/p⌉, gives q^{d−t} fibers of size q^t."

* Elements of F_q[T] with zero derivative are the polynomials in T^p. These are p-th powers, since F_q is perfect.
* W − r has degree < d, including when p | d, so p deg s < d, which is the same as deg s <= t − 1.
* s runs over *all* polynomials of degree < t, not only monic ones. That matches the v-sum in Lemma 3.

**2.7 [OK] The formula for D.**
> "D = Af′ − A′f = A^2 r′ + Aa′ − A′a."

This is constant on the fibre. `test_c` checks it against Af' − A'f.

**2.8 [OK] [OK-num test_c] The case D = 0.**
> "If D = 0, coprimality forces f | f′, hence f′ = 0 and μ(f) = 0."

Here deg f >= 1, and f' = 0 makes f a p-th power. On 26 fibres with D = 0, mu(f) = 0 at every s.

**2.9 [OK] [OK-num test_b] Pellet's formula, including repeated roots.**
> "Frobenius acts on the Vandermonde by the sign of the root permutation, giving Pellet's formula
> μ(f) = (−1)^m η_q(disc f), also for repeated roots."

The test is exhaustive over all monic f of degree 1..7 (q=3), 1..5 (q=5), 1..4 (q=7) and 1..4 (q=9).
That is 17,364 polynomials, 3,090 of them non-squarefree, with 0 mismatches. The resultant routine was
also checked against Π g(roots) for split f.

**2.10 [OK] [OK-num test_c] The discriminant/resultant identity and the denominator.**
> "For monic f, disc f = (−1)^{C(m,2)} Res(f, D)/Res(f, A). The denominator equals Res(a + Ar, A) since
> f ≡ a + Ar mod A and both have degree m."

The convention is Res(f,g) = lc(f)^{deg g} Π_{f(α)=0} g(α), with f first.

Mod f, A f' ≡ D, so Res(f, Af') = Res(f, D) and Res(f,A)Res(f,f') = Res(f,D).

The denominator needs the convention with f first, since Res(f,A) = (−1)^{m deg A} Π_{A(β)=0} f(β).
Both f and a + Ar are monic of degree m, so the sign (−1)^{m deg A} is the same for both. With the
arguments swapped, the formula fails: the mutant "Res(A,f)" is wrong on 1,858 of 10,500 evaluations at q=7.

**2.11 [OK] [OK-num test_c] The fibre formula for mu(f), with its sign eps.**
> "μ(f) = ε Π_{P^e‖D, P∤A} η_P(s + c_P)^e, c_P^p = r + a/A (mod P),
> ε = (−1)^m η_q( (−1)^{C(m,2)+m deg D} λ^m / Res(a + Ar, A) ) Π_{P^e‖D} η_P(b_P)^e."

By hand: Res(f, D) = λ^m (−1)^{m deg D} Π_P N_{k_P/F_q}(f mod P)^e. Also f ≡ A(s+c_P)^p mod P when
P∤A, and f ≡ a mod P when P|A. Finally η_q∘N = η_P and η^p = η, because p is odd.

`test_c_fibre_mu.py` tests the formula exactly as printed on random fibres:
* random A of degree 0..3, possibly non-squarefree;
* random a, with deg a < deg A in half the cases (case f_1) and deg a < d + deg A otherwise (case f_2);
* d = 1..6;
* every s with deg s < t, or 60 random s.

Results:

| q | fibres | evaluations | mismatches | fibres with a repeated factor in D | primes P dividing both A and D |
|---|---|---|---|---|---|
| 3 | 4000 | 23,607 | 0 | 903 | 532 |
| 5 | 2500 | 18,940 | 0 | 388 | 237 |
| 7 | 1500 | 10,500 | 0 | 168 | 80 |
| 9 | 1500 | 50,007 | 0 | 124 | 75 |
| 11 | 600 | 6,600 | 0 | 46 | 19 |

Mutants are caught. Each of the following fails on dozens to thousands of evaluations whenever
η_q(−1) = −1 (q = 3, 7, 11):
* dropping (−1)^{m deg D};
* dropping (−1)^{C(m,2)};
* dropping (−1)^m;
* dropping η_P(b_P) at P | A;
* using λ instead of λ^m;
* swapping Res.

For q ≡ 1 mod 4 (q = 5, 9) the sign mutants are invisible, as they must be. The λ and b_P mutants are
caught for all q.

**2.12 [OK] The local factors.**
> "For even e the factor η_P(s + c_P)^e = 1 on nonzero inputs."

This holds, and the zero is still a puncture.

> "Since (Q,h) = 1, the condition (C,h) = 1 excludes one residue of s at each P | h."

The excluded residue is s ≡ −c_{1,P}.

> "When both character factors occur at P, P ∤ BQ and c^p_{2,P} − c^p_{1,P} = h/(BQ) mod P."

This holds because Qv_0 − Bu = h. When P | h, the zeros of both characters coincide with the excluded
residue, so "the point stays excluded" is right.

**2.13 [OK] [OK-num test_d (iii)] The puncture count.**
> "Since deg a_i < d + deg A_i, we have deg D_i ≤ d + 2 deg A_i. The character factors contribute at most
> 2(d + deg Q + deg B) = 2n punctures, the shift at most deg rad h < n, so M < 3n."

This is correct, and slightly better holds: deg D_i <= d + 2 deg A_i − 1. So:
* in case 2, M <= 2n − 2 + deg rad h <= 3n − 3;
* in case 1, M <= d + 2k − 1 + deg rad h, which is also < 3n.

The test asserts M <= 2n − 2 + deg rad h on random case-2 fibres (900 draws for q = 3, 5, 7 and n = 8, 6, 6; draws failing the coprimality conditions are skipped). There were no violations.

**The bound is attained.** At q = 3, n = 8 a fibre had M = 21 = 3n − 3: deg rad h = 7, all the
character punctures were distinct, and none coincided with a shift puncture.

So uniformly in h with deg h < n, M < 3n cannot be improved inside this argument. For constant h,
M <= 2n − 2.

There is a cheaper route for primes P | h. Drop (C,h)=1 globally, which costs O(q^{o(n)}) terms by the
argument of 1.4. But then (Q,h) = 1 is lost, and with it (u,Q) = 1 and Res(f,A) ≠ 0, so one gets
punctures at P | (Q,h) back. I did not pursue this; it is [?] whether it can beat 2n + deg rad h in general.

**2.14 [OK] Admissibility of Lemma 3.**
> "Thus M/t < 600p by d > n/200, and R = 600p is admissible since √q > 600ep."

We have t >= d/p > n/(200p) and M < 3n, so M/t < 600p. Lemma 3 needs M/t <= R < sqrt q/e, which is
exactly the hypothesis. The claim "ε = log_q(√q/(600ep)) = 2δ" matches the tail estimate at the end of
Lemma 3's proof, √q(eM/(t√q))^t, with R = 600p.

**2.15 [OK] The local sums.**
> "For each P | A the complete local sum has absolute value at most one. A single quadratic character sums
> to zero. Deleting a second point changes its sum by at most one. For a ≠ b ... Σ η_P((x−a)(x−b)) = −1.
> Hence |⟨u_P⟩| ≤ |P|^{−1} at P | A and |⟨u_P⟩| ≤ 1 elsewhere."

At P | A we have P ∤ Qh, so there is no shift puncture and c_1 is defined. The possible shapes of u_P are:
* η(x+c_1) alone: the sum is 0;
* η(x+c_1) with a puncture at −c_2 (v_P(D_2) even and >= 2): the sum is −η(c_1−c_2), of modulus 1;
* η(x+c_1)η(x+c_2) with c_1 ≠ c_2: the sum is −1;
* P | B: no f_2 factor.

All cases are covered.

**2.16 [OK] The count of fibres with a given A.**
> "Write D_1 = λAGY^2 with G | rad(Qh) squarefree, Y monic ... λAGY^2 ≡ Qu′ − Q′u (mod Q^2),
> deg Y ≤ deg Q + d/2. Fix one solution Y_0. For P^b‖Q, squarefreeness of AG gives P^{2b−1} | (Y − Y_0)(Y + Y_0).
> One factor has valuation at least b, so Y ≡ ±Y_0 (mod P^b). There are at most 2^{ω(Q)} classes modulo Q and
> hence q^{d/2+o(n)} possibilities for Y. Each D_1 determines r′."

Each step checks out:
* v_P(AG) <= 1 at P | Q, because (A,Q) = 1 and G is squarefree.
* The valuation step is pigeonhole: two factors with total valuation >= 2b − 1 cannot both be < b.
* deg D_1 <= d + 2k − 1.
* Counting monic Y in at most 2^{ω(Q)} classes with deg Y <= k + d/2 gives <= 2^{ω(Q)}(2q^{d/2} + k + 1).
* D_1 = Q^2 r' + Qu' − Q'u gives r', and r' gives the fibre.

This step does not use odd characteristic.

**2.17 [OK] The final bound and the choice of c_1.**
> "we bound the W-sum by q^{d/2+t+o(n)} + O_q(q^{d−εt}). Since d/p ≤ t ≤ d/3 + 1 and d > n/200, choosing
> c_1 = c_1(q) with 0 < c_1 ≤ min(1/3200, ε/(200p)) gives O_q(q^{d−c_1 n})."

The first term uses d/2 − t >= d/6 − 1 > n/1200 − 1. Since c_1 <= 1/3200 < 1/1200, the q^{o(n)} is
absorbed. The second term uses εt >= εd/p > εn/(200p). Correct.

**G1 [GAP, presentational, not mathematical]** Symbols are reused with different meanings:
* D is n − m in Prop 1 and Af' − A'f in Section 4.
* m is deg g in Prop 1 and deg f in Section 4.
* A is A_i, and also the product of primes with odd valuation.
* a is a residue class, and also a_i.
* R is a generic polynomial in Section 1 and the conductor ratio in Lemma 3.

None of this causes an error. A revision should rename them.

**G3 [GAP, for re-tuning only]** Prop 1 is stated only for q > (600ep)^2 with the specific δ. Any change of J needs the
inequality inside its proof, |S_a(1) − S_b(1)| <= n 2^{D+5n+2} q^{(D+1)/2}, and that sits in the other
reviewer's scope. This is easy to fix: restate Prop 1 with that explicit bound.

---------------------------------------------------------------------------------------------------

## 3. Every use of a hypothesis on q or p in the elementary part

| place | what is used | why |
|---|---|---|
| Thm 1, Prop 1 (definition of δ) | sqrt q > 600 e p | gives δ > 0 (cosmetic: δ is tied to Prop 2's ε) |
| end of Prop 1 proof | 2^{1+500/49} < 1800e <= 600ep < sqrt q | the power saving q^{(1−δ)D}. It needs sqrt q > 2^{1+5/(1−θ)}; with θ = 101/200 that is 2196.5. The paper's 2^{1+500/49} = 2359 is a rounded version and already true for p >= 3. This is not the binding constraint. |
| Section 1 (Cauchy) | q >= 3 | the factors at P∤h are nonzero on the circle. Any q works. |
| Section 4 (Pellet, η, the formula for μ) | q odd (p odd) | the quadratic character, and η^p = η |
| Section 4 (fibres) | p = char | t = ⌈d/p⌉ |
| Section 5 (main term) | p >= 3 | t <= d/3 + 1 < d/2. For p = 2 the saving d/2 − t would vanish. |
| Section 5 (Lemma 3) | sqrt q > e R with R = 600p, i.e. q > (600ep)^2 | admissibility, and ε > 0. **This is the binding constraint in the paper.** |
| Lemmas 1–3 (black box) | odd characteristic | out of scope |

---------------------------------------------------------------------------------------------------

## 4. Re-tuning J = floor(θ n), 1/2 < θ < 1 (`scripts/retune.py`, output in `retune_output.txt`)

### 4.1 Where θ enters (all checked by hand)

1. **Prop 1 range.** m <= J gives D = n − m >= n − J >= (1−θ)n. This is exact with the floor.
   Prop 1 needs n 2^{D+5n+2} q^{(D+1)/2} ≪ q^{(1−δ)D} uniformly in D >= (1−θ)n. With x = D/n this reads
   2^{(x+5)/x} < q^{1/2−δ}. The left side is decreasing in x, so the worst case is x = 1−θ. Hence:

       (P1)  sqrt q > 2^{1 + 5/(1−θ)}   (strict; then some δ>0 works and the factor n is absorbed).

   Doing the bookkeeping directly, as Σ_{j≤J} j q^j × (the Prop 1 error at m = j), gives the same
   condition. This step **uses the internal inequality of the Prop 1 proof** (G3), not Prop 1's statement.
2. **Progression error** n^2 q^{n−δ(n−J)}: saving δ(1−θ) > 0. There is no further condition.
3. **Cauchy main-term error** n q^{n−J/2+o(n)}: saving θ/2 > 0. There is no condition.
4. **Prop 2.** j >= J+1 > θn and k <= n/2 give d > (θ − 1/2)n. This is exact with the floor, and
   replaces "d > n/200". Then t >= d/p > (θ−1/2)n/p and M <= 3n − 3 < 3n, so M/t < 3p/(θ − 1/2) =: R.
   Lemma 3 needs R < sqrt q/e:

       (P2)  sqrt q > 3 e p/(θ − 1/2)   (strict; then ε = log_q(sqrt q/(eR)) > 0).

5. **c_1.** The main-term part q^{d/2+t+o(n)} needs t <= d/p + 1 < d/2, which holds for p >= 3 with no
   condition on q. Then c_1 < min((θ−1/2)(1/2−1/p), ε(θ−1/2)/p) works. The paper's "t <= d/3 + 1" and
   "1/3200" are the θ = 101/200 instances.
6. **c.** Take c < min(θ/2, δ(1−θ), c_1). This is positive. There is no condition.
7. **o(n) terms** (ω(Qh), 2^{ω(Q)}, ω(h)): these are q^{o(n)}, independent of θ, and absorbed because every saving is linear in n.
8. **Floors**: covered in items 1 and 4. Both inequalities, n − J >= (1−θ)n and J + 1 > θn, hold exactly.

**Resulting exact hypothesis** (with Prop 1's internal bound and Lemma 3 as stated):

    q = p^k, p odd, and  sqrt q > Phi(p) := min_{θ∈(1/2,1)} max( 2^{1+5/(1−θ)}, 3ep/(θ−1/2) ).

The first function increases in θ and the second decreases. Both conditions are strict, so the
admissible set is open, and the minimum is the value at the unique crossing θ_p:

    2^{1+5/(1−θ_p)} (θ_p − 1/2) = 3 e p,     Phi(p) = 3ep/(θ_p − 1/2).

This confirms the task's back-of-envelope reading, and I found no other place where the cutoff enters.

### 4.2 Optional sharpenings (each legitimate only if the quoted intermediate inequality is accepted)

* **(a) Unsimplified binomial in Prop 1.** Using b_c <= 2^{2n} C(D+3n+1, 2n+1) and C(N,k) <= 2^{N H(k/N)},
  (P1) becomes sqrt q > 2^{[2 + (4−θ)H(2/(4−θ))]/(1−θ)}, where H is the binary entropy. The exponent is
  decreasing in D/n (checked), so the worst case is still D = (1−θ)n. The gain is small: at θ = 101/200
  the bound drops from 2196.5 to 2039.9. As θ → 1/2 the floor drops from 2^{11} = 2048 to about 1906.
  **For every p this method needs q > 3.6·10^6 at the very least.**
* **(b) Exact tail of (6).** Use Σ_{i≥t−1} C(M,i) q^{−i/2} with C(μt,t) ≈ (μ^μ/(μ−1)^{μ−1})^t instead of
  (eμ)^t. The condition becomes sqrt q > μ^μ/(μ−1)^{μ−1} ≈ e(μ − 1/2). This is negligible: on top of (a), Phi(3) moves
  from 2217.62 to 2217.43.
* **(c) M.** In general, M <= 2n − 2 + deg rad h. For **constant h** (twin primes with h ∈ F_q^×),
  M <= 2n − 2, so (P2) becomes sqrt q > 2ep/(θ−1/2). Uniformly over deg h < n, 3n − 3 is attained (2.13).

### 4.3 Table: smallest admissible q = p^k

The "q >" column gives the real-number bound, and k is the smallest exponent with p^k above it.
* (i) paper: q > (600ep)^2.
* (ii) Sawin–Shusterman as given: q > 685090 p^2.
* (iii) re-tuned, as in 4.1.
* (iv) re-tuned with the unsimplified binomial (4.2a).
* (v) constant h only, with (a), (b) and (c).

| p | (i) paper: q >, k | (ii) SS: q >, k | (iii) re-tuned Phi(p), q >, k | (iv) +binomial: q >, k | (v) const h, all: q >, k |
|---|---|---|---|---|---|
| 3 | 2.394e7, **k=16** | 6.166e6, **k=15** | 2370.2 (θ=0.5103), 5.618e6, **k=15** | 4.918e6, k=15 | 4.482e6, **k=14** |
| 5 | 6.650e7, k=12 | 1.713e7, k=11 | 2570.2 (θ=0.5159), 6.606e6, **k=10** | 5.811e6, k=10 | 5.064e6, k=10 |
| 7 | 1.303e8, k=10 | 3.357e7, k=9 | 2761.5 (θ=0.5207), 7.626e6, **k=9** | 6.734e6, k=9 | 5.659e6, **k=8** |
| 11 | 3.219e8, k=9 | 8.290e7, k=8 | 3124.1 (θ=0.5287), 9.760e6, **k=7** | 8.670e6, k=7 | 6.889e6, k=7 |
| 13 | 4.496e8, k=8 | 1.158e8, k=8 | 3297.5 (θ=0.5321), 1.087e7, **k=7** | 9.681e6, k=7 | 7.524e6, k=7 |
| 101 | 2.714e10, k=6 | 6.989e9, k=5 | 9230.7 (θ=0.5892), 8.521e7, **k=4** | 7.801e7, k=4 | 4.685e7, k=4 |
| 1009 | 2.708e12, k=5 | 6.975e11, k=4 | 51771.7 (θ=0.6589), 2.680e9, **k=4** | 2.506e9, k=4 | 1.290e9, k=4 |

What the table shows:
* The paper's own hypothesis is worse than SS for every p: (600e)^2 = 2.66·10^6 against 6.85·10^5.
* The re-tuned real bound Phi(p)^2 is below 685090 p^2 for every p >= 3, since Phi(p)/p is decreasing.
  So "Theorem 1 holds for q > 685090 p^2" follows from the re-tuning, given the black boxes and the inequality of G3. At p = 3 the margin is only 9%
  (5.618e6 against 6.166e6).
* In terms of the smallest power, the re-tuning gains one power over SS for p = 5, 11, 13 and 101. It is
  equal for p = 3, 7 and 1009. It gains a further power only for constant h and with all the
  sharpenings (p = 3: 3^14, p = 7: 7^8).

**Limit as p → ∞.** θ_p → 1 and Phi(p)/p → 3e/(1/2) = 6e ≈ 16.31, i.e. q > (6e)^2 p^2 (1+o(1)) ≈ 266 p^2.
For constant h the limit is 4e ≈ 10.87 (about 118 p^2). The convergence is very slow. From 2^{1+5/(1−θ)}(θ−1/2) = 3ep one gets
1 − θ_p ≈ 5/log_2(6ep), so Phi(p)/p ≈ 6e(1 + 10/log_2(6ep)) for very large p. That estimate is only
asymptotic: at p = 10^100 it gives 16.79 against the true 16.81, but at p = 10^3 it gives 27.9 against
the true 51.4. Exact values:

| p | Phi(p)/p |
|---|---|
| 10^3 | 51.4 |
| 10^6 | 28.2 |
| 10^12 | 21.2 |
| 10^30 | 18.1 |
| 10^100 | 16.8 |

For comparison, SS has sqrt q/p > 827.7 and the paper 1631.0.

---------------------------------------------------------------------------------------------------

## 5. Numerical test of Prop 1's key claim (test (e), `scripts/test_e_prop1.py`, output `test_e_output.txt`)

**Setup.** g is monic squarefree of degree m and a, b are units mod g defined over F_q. D = n − m and Q = q^s. Define

    S_a(s) = Σ_{F ∈ M_n(F_Q), F ≡ a mod g} Λ_Q(F),     spread(s) = max_{a,b} |S_a(s) − S_b(s)|.

The proof of Prop 1 claims S_a(s) − S_b(s) = Σ c_α α^s with every |α| <= q^{(D+1)/2}. So the claim
predicts spread(s) = O(Q^{(D+1)/2}). The trivial size is Q^D. Square-root cancellation would give Q^{D/2}.

**Three independent computations, cross-validated:**
* **E1** is the definition. It factors every monic F of degree n over F_q (s = 1), and over F_9 for q = 3, s = 2.
* **E2** is the "fixed tuple" count: S_a(s) = #{x ∈ F_{Q^n} : charpoly_{F_{Q^n}/F_Q}(x) ≡ a mod g}. Here
  F(α) = Π_i(α − x^{Q^i}) is computed from discrete logs in F_{p^{sn}} (sn <= 16). It covers both split g
  and irreducible g with roots in F_{q^2}.
* **E3** works for split g = (T−α_1)(T−α_2) only. It is the exact character formula
  S_c(s) = (Q−1)^{−2}[Q^n − 2 + (−1)^{n+1} Σ_{χ≠1} χ̄(c) S_1(χ)^n], where
  S_1(χ) = Σ_{y∈F_Q} χ_1(α_1−y)χ_2(α_2−y). The formula follows from the Hasse–Davenport relation and is
  evaluated with a 2D FFT. The output is an integer to within 4e−3 in every case, so the rounding is unambiguous.

**Validation.** E1 = E2 on every unit for q = 3 at s = 1 and 2, for:
* n = 4 and 5 with g = T(T−1);
* n = 4 with g = T^2+1 (irreducible);
* n = 4 with g = T^3−T.

E3 = E2 wherever both were run: g = T(T−1), n = 4 and 5, s = 1 and 2 in the validation block, and also
s = 3, 4 (n = 4) and s = 3 (n = 5) in the growth tables, plus q = 3 with n = 6 at s <= 2, and q = 5, 7 with n = 4 at s <= 2. E2 and E3 produce identical spreads there.

**Prop 1 main term at s = 1 (E1).** These are tiny cases, uninformative about the exponent, and given
for the record. The paper's constant n 2^{D+5n+2} dwarfs everything here.

| q | n | m | D | #g | max \|S_a(1) − q^n/φ(g)\| | max spread | q^D | q^{(D+1)/2} | q^{D/2} |
|---|---|---|---|---|---|---|---|---|---|
| 3 | 3 | 1 | 2 | 3 | 0.50 | 0 | 9 | 5.2 | 3.0 |
| 3 | 4 | 2 | 2 | 6 | 4.12 | 7 | 9 | 5.2 | 3.0 |
| 3 | 5 | 2 | 3 | 6 | 5.62 | 11 | 27 | 9.0 | 5.2 |
| 3 | 6 | 2 | 4 | 6 | 12.12 | 23 | 81 | 15.6 | 9.0 |
| 3 | 6 | 3 | 3 | 12 | 21.56 | 30 | 27 | 9.0 | 5.2 |
| 3 | 7 | 2 | 5 | 6 | 21.62 | 43 | 243 | 27.0 | 15.6 |
| 3 | 7 | 3 | 4 | 12 | 28.12 | 49 | 81 | 15.6 | 9.0 |
| 5 | 5 | 2 | 3 | 12 | 20.21 | 40 | 125 | 25.0 | 11.2 |
| 7 | 5 | 2 | 3 | 12 | 43.14 | 75 | 343 | 49.0 | 18.5 |
| 9 | 5 | 2 | 3 | 12 | 78.11 | 150 | 729 | 81.0 | 27.0 |

(The full list is in `test_e_output.txt`.) For m = 1 the error is exactly 1/(q−1): S_a(1) = (q^n−1)/(q−1)
for every a, by surjectivity of the norm.

**Growth in s (the real test).** The table gives spread(s) for the split modulus g = T(T−1), with D = n − 2.
For D = 2 the claim (exponent 1.5) sits between the trivial exponent 2 and the square-root exponent 1.
For D >= 3 the claim is the only thing ruling out weights D+2..2D. The last column is
log_q(spread(s_max))/s_max, the apparent growth exponent.

| q | n | D | s = 1 | 2 | 3 | 4 | 5 | 6 | 7 | claim exp. (D+1)/2 | trivial D | observed exp. |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 3 | 4 | 2 | 1 | 29 | 71 | 401 | 479 | 1709 | 1849 | 1.5 | 2 | 0.98 |
| 3 | 5 | 3 | 1 | 61 | 719 | 239 | 6001 | 54181 | 159179 | 2 | 3 | 1.56 |
| 3 | 6 | 4 | 1 | 347 | 2881 | 10933 | 287401 | 4561397 | 7895999 | 2.5 | 4 | 2.07 |
| 3 | 7 | 5 | 1 | 547 | 4283 | 332347 | 3800999 | 73095623 | 131465040 | 3 | 5 | 2.43 |
| 5 | 4 | 2 | 12 | 68 | 728 | 3200 | 14958 | – | – | 1.5 | 2 | 1.19 |
| 5 | 5 | 3 | 30 | 709 | 5905 | 90010 | 610275 | – | – | 2 | 3 | 1.66 |
| 7 | 4 | 2 | 23 | 278 | 1976 | 14528 | – | – | – | 1.5 | 2 | 1.23 |
| 7 | 5 | 3 | 60 | 1969 | 57360 | 498375 | – | – | – | 2 | 3 | 1.69 |

The ratio spread(s)/Q^{(D+1)/2} stays below 1.43 at every computed point, and is 0.013 to 0.12 at
the largest s. Against Q^{D/2} the ratio stays in [0.06, 9.1] with no upward trend.

Other moduli (E2, s <= 4):

| case | s = 1 | 2 | 3 | 4 |
|---|---|---|---|---|
| q = 3, n = 4, irreducible g = T^2+1 (D = 2) | 7 | 29 | 106 | 488 |
| q = 3, n = 5, g = T^3 − T (D = 2) | 0 | 0 | 0 | – |
| q = 3, n = 3, g = T (m = 1, D = 2) | 0 | 0 | 0 | 0 (and 0 at s = 5) |

The q = 3, n = 4, irreducible g row grows like the split case. The two rows that are identically 0 are
uninformative. For m = 1 this is the exact norm equidistribution, which is classical. For the
q = 3, n = 5, g = T^3 − T row I did not look for the reason.

**Reading.** In every case the differences grow like about Q^{D/2}: the observed exponent is within
about 0.25 of D/2, and noisy at these sizes. The larger deviations are for q = 5, 7, where only s <= 4 or 5 is available. That is consistent with the claim (D+1)/2 with room to
spare, and far from the trivial D.

The informative cases are D = 3, 4 and 5 (q = 3, n = 5, 6, 7; q = 5, 7, n = 5). An eigenvalue of weight
2D − 1, e.g. |α| = 3^{2.5} for D = 3, would give spread of order 15.6^7 ≈ 2·10^8 at s = 7. The observed
value is 1.6·10^5.

So **[OK-num] within these tiny cases** the conclusion of Prop 1's pole argument holds, and is in fact
consistent with the stronger Q^{D/2}. This is evidence about the conclusion only, not about the étale
argument. With s <= 7 one cannot exclude an eigenvalue of weight in (D, D+1] with a small coefficient,
and nothing here tests large n.


---------------------------------------------------------------------------------------------------

## 6. Caveats

* "Verified" here means only what is listed above. The étale inputs (Prop 1's cohomological bound (4),
  the Betti bound, and Lemma 3) were not examined. Test (e) is evidence about Prop 1's conclusion in tiny
  cases, not a check of its proof.
* All the numerical tests are at tiny n (n <= 8) and tiny q (q <= 11). The bookkeeping claims are
  asymptotic in n, so they were checked by hand only.
* The SS threshold 685090 p^2 was taken from the task statement and not re-checked against [1].

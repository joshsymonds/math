# Referee report: étale-cohomology parts of Lichtman, "A short proof of the twin prime and Goldbach conjectures over F_q[T]" (Hexagon 2612.01398v1)

Scope: Proposition 1 (Section 2), Lemmas 1 and 2 (Section 3), Lemma 3 (Section 4), and the constant 2^{5n} in Prop 1. Sections 1, 4 (apart from Lemma 3) and 5 belong to the other reviewer.

Sources checked (downloaded and read, not just cited):
- Katz, *Affine cohomological transforms*, Appendix A (author's PDF, web.math.princeton.edu/~nmk/old/ACT.pdf): Cor. A.5 read.
- Sawin, arXiv 2102.09730 (= Acta Math. 233): §1 (Thms 1.1, 1.2), §3 (compactification, Lemmas 3.1-3.10), §4.1, §8.4 and Prop. 8.16 read.
- Hexagon 2611.00789v1 ("A short proof of Deligne's bound ... after Alpöge"), Lemma 2 (p. 4) read. This is the reference [5] the source file links to.
- Sawin–Shusterman, arXiv 2512.24080, Thm 1.3 and its hypotheses read.
- Wan–Zhang, arXiv 2501.12623, Thm 4.2.1 and Lemma 4.2.2 read.
- Gou–Wang–Xu, arXiv 2611.18825, Prop. 7.1 located (skimmed only).

Severity scale: [FATAL] the proof breaks; [GAP] an argument is missing that a specialist could probably fill (I supply it where I can); [MINOR] wording or bookkeeping; [OK] checked and correct. Each verdict gives my confidence.

---

## 0. Summary

**I found no [FATAL] issue in my scope.**

| # | Item | Verdict | Confidence |
|---|------|---------|-----------|
| G1 | Prop 1: why z\*Ru\_\*Q₂ on a stratum Z₀×C comes from Z₀ | [GAP], fillable (filled below; this is Sawin Lemma 3.9/3.10) | 85% |
| G2 | Prop 1: from "lisse with geometrically constant graded pieces" to equal traces of σFr^s at t=0 and t=1 | [GAP], fillable (filled below) | 90% |
| G3 | Prop 1: the compactification equals the zero scheme of the boundary equations, i.e. X is dense in it | [MINOR]: cite Sawin Lemma 3.1, or use the CM argument below | 95% |
| M1 | [L] is étale and quasi-finite but **not finite** (its fibre degree L^r jumps) | [MINOR]: the trace for étale maps still exists, so the argument stands | 95% |
| M2 | Unit-group presentation: deg W ≤ n−2, and the top coefficient w\_{n−1}=0 is one of the 2n equations | [MINOR], consistent | 99% |
| M3 | Lemma 3: the "iterated residue" injectivity step is only sketched | [MINOR] (argument supplied) | 90% |
| M4 | Lemma 2: degree-one equations "homogenized to degree two" as x₀·L | [MINOR], harmless | 95% |
| OK | Trace formula, fixed points, Artin/generic base change step, Deligne step (4), unit-group trace identity, degeneration of Leray via [L], 2n-quadric presentation and Betti bound, pole argument, averaging over b | [OK] | 85-95% |
| OK | Lemma 1, Lemma 2 (including Katz Cor. A.5 as used), Lemma 3 and tail bound (6) | [OK] | 85-90% |

Overall verdicts:
- **Proposition 1: correct**, about 80% confidence. Two places say too little (G1, G2), and both can be completed with standard arguments. Sawin's paper contains the first of these explicitly.
- **Lemma 2: correct**, about 85-90% confidence. Sanity checks: for r=1, N=1 (two points) and r=N=2 (four Bézout points) the bound is attained.
- **Lemma 3: correct**, about 85-90% confidence.

**Safety net for Theorem 1.** Prop 1's *statement* already follows from Sawin, Acta Math. Prop. 8.16 (= Thm 1.2) for every q allowed by Theorem 1:
- Take θ = 101/200. Sawin's condition q > 4^{1/(1−θ)}(1/(1−θ) − 1/2)² e² ≈ 281 is far below (600ep)².
- Sawin's saving is δ_S = 1/2 − log_q(2^{θ/(1−θ)} e(1+θ)/(1−θ)) ≈ 1/2 − log_q 16.8.
- Lichtman's saving is δ = 1/4 − (1/2)log_q(600ep) < δ_S.
- Sawin's implied constant depends only on q and θ.

So Theorem 1 does not depend on whether the new short proof of Prop 1 is right. The novelty, and the risk, is only in the *new proof*.

**On the constant (part D).** In this paper Prop 1 does **not** set the q-threshold of Theorem 1:
- Prop 1 needs 2^{1+5n/D} < q^{1/2−δ} = (600ep·√q)^{1/2}. With D ≥ 49n/100 this needs only about q > 1.3·10⁶.
- Theorem 1 already assumes q > (600ep)² ≥ 2.4·10⁷. That threshold comes from Lemma 3 and Section 5 (R = 600p < √q/e).

Lowering 2^{5n} would therefore improve Prop 1's own saving and threshold, but would not change Theorem 1 unless Section 5 also improves. Section 5 is outside my scope.

---

## A. Proposition 1 (short divisors), step by step

Notation from the paper:
- D = n − m.
- B_a ≅ A^D is the set of monic F of degree n with F ≡ a mod g; write F = a + gH with H monic of degree D.
- X_a ⊂ A^n is the ordered-root cover: tuples (x_i) with ∏(T − x_i) ∈ B_a.

### A.1 Twisted trace formula and fixed points: [OK] (95%)

σ (an n-cycle) commutes with Frobenius, so σ∘Fr^s is the Frobenius of a twisted F_{q^s}-structure. The Grothendieck–Lefschetz formula therefore gives #Fix(σFr^s) = Σ(−1)^i Tr(σFr^s | H^i_c(X_a)), up to the harmless choice of σ versus σ^{−1}.

Write the fixed-point condition as x_{σ(i)} = x_i^{q^s}. Then x₁ ∈ F_{q^{sn}} and x_i = x₁^{q^{s(i−1)}}. If x₁ has degree d over F_{q^s} with minimal polynomial P, then F = P^{n/d}, and the d roots of P give d fixed tuples. So F = P^e contributes deg_{F_{q^s}} P = Λ_{q^s}(F), and every other F contributes 0.

The count runs over B_a(F_{q^s}), i.e. F ∈ F_{q^s}[T] with F ≡ a mod g. This is the same index set used in the unit-group formula in A.4, which A.7 needs.

### A.2 Interpolation family, compactification, strata, lisse-ness

**Curve C.** a(t)(α_j) = (1−t)a(α_j) + t b(α_j) is linear in t. It vanishes for at most one t per j, and never at t = 0 or 1 because a and b are units. So C = A¹ minus at most m points: defined over F_q, geometrically connected, and containing 0 and 1. [OK]

**Finiteness.** X = {(x, t) : ∏(T − x_i) ≡ a(t) mod g}. The x_i are roots of F = a(t) + gH, so X is finite over A^D × C. [OK]

**Boundary equations.** For squarefree g, F ≡ a(t) mod g is equivalent to F(α_j) = a(t)(α_j) for all j. Bihomogenizing gives ∏_i(α_j z_i − x_i) = a(t)(α_j)∏_i z_i.

The paper does not say why the closure of X equals this zero scheme: [MINOR] G3. This is Sawin Lemma 3.1. A self-contained argument:
- Locally the scheme is the complete intersection described below, so it is CM and has pure dimension D+1.
- Its boundary {some x_i = ∞} has dimension at most D. Each stratum has free coordinates x_rest and t, with at least one coordinate in I_∞ and at least one in each I_j.
- So no component lies in the boundary, and X is dense.

**Strata are nonempty, and the chart is correct.** On the boundary the right-hand side vanishes. For i ∈ I_∞ the factor α_j z_i − x_i equals −x_i ≠ 0, so some x_i equals α_j. Hence every I_j is nonempty. In X itself no x_i equals α_j, because a(t)(α_j) ≠ 0 on C. Dehomogenizing reproduces exactly the paper's ∏_{I_j} y_i = e_j ∏_{I_∞} v_i with the stated e_j. [OK]

**The coordinate change is étale.** e_j depends on the y_i in the other blocks I_k (k ≠ j), so the change y_{i_j} ↦ y_{i_j}/e_j is not diagonal. Its Jacobian on the selected coordinates is nevertheless diagonal plus terms y_{i_j}·∂(e_j^{−1}), which vanish on the stratum. So the determinant there is ∏ e_j^{−1}, as the paper says. [OK]

**G1: "pullback from Z₀" ([GAP], fillable; this is the step to scrutinise).** The paper reasons: the model pair is a product over C, so étale and smooth base change identify (z\*Ru\_\*Q₂)|_{Z₀×C} with a pullback from Z₀.

Taken literally this is not enough. Étale-*local* product structure only shows the restriction is *locally* constant along C; it could still have monodromy around the deleted points of C. Sawin flags exactly this issue (arXiv v2, just before Lemma 3.10): the restriction of his chart map e to the boundary "is not necessarily the product of a morphism with the identity, because our formulas for the b_i depend on a". He fixes it by restricting to Z̃, the locus where the *selected* coordinates vanish.

The paper's stratification by exact index sets has the needed property:

1. The functions e_j are regular and invertible on a **Zariski** neighbourhood W of the **whole** stratum Z₀×C. So the chart Φ = (y', y, v, x_rest, t) is one morphism on W, étale on an open set containing the stratum.
2. Φ maps into M × A^{rest} × C, where M is the model ∏_{I_j} y = ∏ v. Φ^{−1}(boundary) = boundary.
3. On the stratum all y and v vanish, so Φ restricts to the identity in (x_rest, t).
4. Étale base change for Ru\_\* (u an open immersion) together with Künneth for M × (smooth) then gives

   (z\*Ru\_\*Q₂)|_{Z₀×C} ≅ constant complex with stalk (Ru_{M\*}Q₂)₀ (over F̄_q).

This is stronger than "pulled back from Z₀". Hence R(pr_C)_! of it is RΓ_c(Z₀) ⊗ (constant), which is geometrically constant.

Alternative route: (M, M∖{∏v = 0}) is a normal toric pair (a fibre product of semistable families over A¹). Its characteristic monoid is generated by the classes of the global divisors {x_i = ∞} and {x_i = α_j}, so Gabber's log purity gives R^q u\_\*Q₂ ≅ ∧^q \bar M^{gp} ⊗ Q₂(−q), which is constant on strata.

**Where several strata meet.** This is not an issue:
- The localisation filtration only needs a statement on each stratum separately.
- The local model at a point of a deeper stratum contains the neighbouring shallower strata, and we never need to glue across them.
- Closures of strata are unions of strata (larger index sets), so the open/closed ordering exists.

[OK]

**"Geometrically constant quotients ⇒ lisse" ([GAP]/[MINOR] G2a).** The localisation triangles give long exact sequences, so each H^i(K) is an iterated extension of kernels and cokernels of maps between geometrically constant sheaves. The paper's phrasing hides this. The conclusion is still right:
- Lisse Q₂-sheaves on the connected normal curve C form an abelian category, closed under kernels, cokernels and extensions.
- Under all three operations, every geometric Jordan–Hölder factor stays trivial.

So each H^i(K) is lisse, and its geometric monodromy is unipotent. This is Sawin Lemma 3.10's formulation, and it is the statement A.3 needs.

### A.3 Affine part and equality of traces: [OK] with [GAP] G2 filled (90%)

**Artin vanishing.** For affine étale V → C_{F̄_q}, X_V is finite over A^D × V, so affine of dimension at most D+1. Hence H^i(X_V) = 0 for i > D+1. Taking the colimit over such V gives R^i f\_\* = 0 for i > D+1. [OK]

**R^{D+1} f\_\* is punctual.** By generic base change, on a dense open of C the stalk is H^{D+1} of an affine D-dimensional fibre, which is 0. A map from a punctual sheaf to a lisse sheaf on a normal curve is 0. [OK]

**The isomorphism.** Apply Rf̄\_\* = Rf̄\_! to u\_!Q → Ru\_\*Q → z\_\*z\*Ru\_\*Q to get Rf\_! → Rf\_\* → K. For i ≥ D+1 the long exact sequence gives H^i(K) ≅ R^{i+1}f\_!. So R^i f\_! ≅ H^{i−1}(K) for i ≥ D+2, as claimed. [OK]

**Equality of traces (the heart; G2b).** Let ℒ = R^i f\_! with i ≥ D+2. It is lisse with unipotent geometric monodromy, and σ acts on it because σ acts on X over C.

1. Let W₁ ⊂ ℒ be the largest geometrically constant lisse subsheaf (the π₁^geom-invariants). Let W₂/W₁ be the invariants of ℒ/W₁, and so on. Unipotence means the filtration exhausts ℒ.
2. π₁^geom is normal in π₁^arith, so each W_k is stable under arithmetic Frobenius. Each W_k is also σ-stable, since σ commutes with π₁.
3. Each gr_k is a lisse sheaf with trivial geometric monodromy on the geometrically connected C. Because π₁(C) → Gal(F̄_q/F_q) is surjective, gr_k is the pullback of a Gal(F̄_q/F_q)-module V_k, and σ|_{gr_k} is the pullback of an endomorphism of V_k (Hom between pullbacks equals Hom of Galois modules).
4. For t ∈ C(F_q), Frob_t maps to the arithmetic Frobenius. So (gr_k)_t ≅ V_k compatibly with σ·Fr^s, for t = 0 and for t = 1.
5. Traces are additive in filtrations, so Tr(σFr^s | H^i_c(X_a)) = Tr(σFr^s | H^i_c(X_b)) for i ≥ D+2.

No semisimplification problem arises: we never identify ℒ₀ with ℒ₁, only their graded pieces, where the identification is canonical.

**Deligne step (4).** σ has finite order and commutes with Fr, so the eigenvalues of σFr^s are ζ·λ^s with |ζ| = 1. Weil II gives weights ≤ i on H^i_c for every embedding ι. So for i ≤ D+1 each trace is at most dim·q^{s(D+1)/2}, and (4) holds with C = Σ_{i≤D+1}(dim H^i_c(X_a) + dim H^i_c(X_b)). This constant is huge (it involves Betti numbers of X_a), but it is used only qualitatively in A.7, which is legitimate. [OK]

### A.4 Unit group and the trace identity: [OK] (95%)

- G_a is open in the rank-n bundle of residues P mod F: it is the complement of the norm Res(F, P) = 0.
- Over F̄ the fibre is ∏_ρ (k[T]/(T−ρ)^{e_ρ})^× ≅ G_m^r × (unipotent group ≅ A^{n−r}).
- Stalk of E_j: H^{2n−j}_c(fibre)(n−j) = H^{2r−j}_c(G_m^r)(r−j) = (∧^j H¹(G_m^r)(1))^∨ = ∧^j(perm)^∨ ≅ ∧^j(perm), with no residual twist. Fr permutes the torus factors with the roots, so this is the permutation representation on the distinct roots.
- Σ_j(−z)^j Tr(∧^j) = det(1 − z·Fr | perm) = ∏_{P|F}(1 − z^{deg P}).
- Its derivative at z = 1 is −deg P if F = P^e and 0 if F has at least two prime factors, i.e. −Λ_{q^s}(F).
- Summing over F ∈ B_a(F_{q^s}) with Grothendieck–Lefschetz gives the displayed formula for S_a(s).

### A.5 Total multiplicity via [L]: [OK] (90%), with [MINOR] M1

- [L] is étale: its differential is multiplication by the unit L·u^{L−1}. It is quasi-finite and separated, but **not finite**: its fibre degree is L^r, which jumps (for n = 2, F = T² − c, there are 4 square roots for c ≠ 0 and 2 for c = 0). The paper says only "étale", which is the property it actually uses. For an étale map the counit [L]\_![L]\*Q → Q exists, and π∘[L] = π, so applying Rπ\_! gives an endomorphism Φ_L of Rπ\_!Q₂. [OK]
- The counit commutes with base change to fibres (proper base change for (−)\_!).
- On a fibre, the trace on H^v_c is Poincaré dual to [L]\* on H^{2n−v}.
- [L] is a group homomorphism of torus × unipotent group, and [L] on the unipotent factor is an automorphism (L prime to p). So [L]\* is multiplication by L^w on H^w = ∧^w H¹(torus).
- Hence Φ_L acts on R^vπ\_!Q₂ by the scalar L^{2n−v}. An endomorphism of a sheaf is determined on stalks.
- Φ_L acts on the Leray spectral sequence (functorial through the canonical filtration). The differential d_ν (ν ≥ 2) goes between pieces on which Φ_L acts by L^{2n−v} and by L^{2n−v+ν−1}. These scalars differ and we are over Q₂, so d_ν = 0.
- So E₂ = E_∞ and Σ_j b_c(B_a, E_j) = b_c(G_a). Degeneration is genuinely needed here, because without it E_∞ ≤ E₂ goes the wrong way.

### A.6 Presentation by 2n quadrics: [OK] (95%), with [MINOR] M2

Variables: H (D of them), P, Q, W (n each), so N = D + 3n. The equations are the coefficients of PQ − (a + gH)W − 1 in degrees 0..2n−1, so r = 2n.
- They are quadrics: PQ and HW are bilinear.
- Since deg PQ ≤ 2n−2, the T^{2n−1} equation reads w_{n−1} = 0. So really deg W ≤ n−2, and "Q, W of degree < n" is loose but consistent.

**Scheme-theoretic isomorphism with G_a** (functor of points, over any ring R):
- An R-point of the zero scheme gives P invertible mod F, since Q is an inverse.
- Conversely, R[T]/F is free with basis 1, …, T^{n−1}, so Q is unique of degree < n. W = (PQ−1)/F is unique because F is monic.

So the zero scheme *is* G_a: smooth of pure dimension D+n = N − r and cut out scheme-theoretically by 2n quadrics, exactly Lemma 2's hypotheses. The paper's "adjugate formula" remark gives regularity of the inverse map, which the functor argument already covers.

Bound: 2^{2n} C(D+3n+1, 2n+1) ≤ 2^{D+5n+1}. [OK]

### A.7 Pole argument and cancellation: [OK] (95%)

- S_a(s) − S_b(s) = Σ_α c_α α^s holds for **all** s ≥ 1. The c_α are signed sums of j times multiplicities, so Σ|c_α| ≤ Σ_j j·(b_c(B_a,E_j) + b_c(B_b,E_j)) ≤ n·(b_c(G_a) + b_c(G_b)).
- (4) is a bound on the *same numbers*, obtained through the other formula, so mixing the two descriptions is legitimate.
- The series Σ_s (S_a(s) − S_b(s)) z^s converges for |z| < q^{−(D+1)/2} and equals Σ_α c_α αz/(1 − αz). With the α distinct and c_α ≠ 0, partial fractions are unique, so there is a pole at each 1/α.
- Hence |α| ≤ q^{(D+1)/2}. Cancellation between a-side and b-side eigenvalues is harmless: only α with c_α ≠ 0 enter.
- This is Lemma 2 of Hexagon 2611.00789v1 (checked) with signed but nonzero coefficients in place of positive ones. The rational-function argument does not use positivity once equal α's have been merged.

Averaging: Σ*_b S_b(1) = q^n − Σ_{P|g, deg P | n} deg P, so E_g(n) ≤ m. [OK]

Final numerics: n·2^{D+5n+2} q^{(D+1)/2} ≪_q q^{(1−δ)D}. This needs 2^{1+5n/D} < q^{1/2−δ} = (600ep√q)^{1/2}. With D ≥ 49n/100 the left side is at most 2^{1+500/49} ≈ 2359, and the right side exceeds 600ep ≥ 1800e ≈ 4893. [OK]

---

## B. Lemmas 1 and 2

### Lemma 1 (hyperplane complements, F₂ coefficients): [OK] (95%)

- **Gysin sequence.** H^i(U') → H^i(U) → H^{i−1}(Z)(−1). Z = U' ∩ H is the complement in H ≅ A^{N−1} of at most s−1 hyperplanes (parallel ones disappear, repeated ones merge). Pascal's rule then gives the bound C(s, i).
- **Generation.** The kernel of the residue map comes from U' (induction). Its image is spanned by products of Kummer classes on Z, each the restriction of a Kummer class of the same equation on U'. The residue formula ∂([h] ⌣ v) = ord_Z(h)·v|_Z holds with ord = 1.
- **Coefficients.** Odd characteristic makes μ₂ ≅ Z/2 étale, and Tate twists are trivial over F̄.

### Lemma 2 (Betti bound 2^r C(N+1, r+1)): [OK] (85-90%)

**Weak Lefschetz.** Katz Cor. A.5, as printed: for f : X → P quasi-finite and K perverse on X, for H in a dense open set of hyperplanes, the restriction H^i(X, K) → H^i(f^{−1}H, K|) is an isomorphism for i < −1 and injective for i = −1. Apply it to V_j ⊂ A^{r+j} ⊂ P^{r+j} with K = Q₂[j]: H^k(V_j) → H^k(V_{j−1}) is an isomorphism for k < j−1 and injective for k = j−1. This is exactly what the paper uses. [OK]

**Reduction to middle degree.** Generic linear sections of the smooth V are smooth (Bertini holds in every characteristic for hyperplane sections) and cut out by the restricted equations. Duality on the smooth V_k, plus hockey-stick summation, gives Σ_k 2^r C(r+k, k) = 2^r C(N+1, r+1). [OK]

**Degeneration to diagonal quadrics.**
- If every r columns of (a_{ji}) are independent, a diagonal solution with at most r nonzero coordinates is 0. So every projective solution has at least r+1 nonzero coordinates and the Jacobian has rank r. The same holds on {x₀ = 0}.
- So the projective rank-drop loci (of the family and of its boundary) are closed and avoid t = 1, hence finite. Near 1, smooth proper base change shows that compactly supported Betti numbers of the affine part are locally constant. [OK]

**Euler identity.** At points with x₀ = 1 it shows the affine Jacobian rank equals the projective one, so affine rank drops occur over finitely many t. t = 0 is not among them, because V_k is smooth and cut out by r equations, so its Jacobian has rank r. [OK]

**Middle-degree specialisation.**
- 𝒱 → B is smooth affine of relative dimension k, with smooth total space of dimension k+1.
- Artin vanishing and duality give R^iπ\_! = 0 for i < k, and H^k_c(𝒱) ≅ H^{k+2}(𝒱)^∨ = 0.
- In the Leray spectral sequence, E₂^{0,k} = H⁰_c(B, ℋ) survives and is a subquotient of 0.
- Γ_c is left exact, so a punctual kernel of ℋ → j\_\*j\*ℋ would inject into H⁰_c(B, ℋ) = 0.
- Hence ℋ₀ ↪ (ℋ_η̄)^{I₀}, and dim H^k_c(V_k) ≤ dim H^k_c(diagonal fibre).

This argument is neat and correct. [OK]

**Diagonal computation.**
- Squaring: sq\_\*Q₂ = Q₂ ⊕ j\_!ℒ_χ on A¹ (here j\_! = j\_\*). By finite base change to the k-plane L, H^k_c(Y) = ⊕_S H^k_c(U_S, ℒ_S).
- Duality on the smooth U_S, and ℒ_S^∨ ≅ ℒ_S.
- The quadratic character reduces to the trivial character mod 2, so rank H^k(U_S, ℒ_{Z₂}) ≤ dim H^k(U_S, F₂) ≤ C(|S|, k) by Lemma 1 and Nakayama.
- Σ_S C(|S|, k) = 2^{m−k} C(m, k) with m − k = r. [OK]

[MINOR] M4: a degree-one equation L, "homogenized to degree two", becomes x₀L. That adds the component x₀ = 0 at t = 0, but t = 0 is only used through the affine chart, so nothing breaks.

**Sanity checks.**
- r = 1, N = 1 (x² = 1): b_c = 2, the bound is 2.
- r = N = 2 (two conics, 4 points): bound 4·C(3,3) = 4, attained.
- r = 1, N = 2 (smooth conic ≅ G_m): b_c = 2, bound 6.

**Comparison.** For complete intersections of quadrics, Lemma 2 is stronger than Wan–Zhang Thm 4.2.1: that gives dim H^{N−r}_c ≤ M(N; 2, …, 2) ≤ C(N−1, r−1)·2^N.

---

## C. Lemma 3 (short versus complete sums): [OK] (85-90%)

- **Setup.** X = ∏_α (A¹ ∖ C_α) over F̄_q, with dim X = Σ_{C_P≠∅} deg P ≤ M. Evaluation A^t → A^{dim X} is linear, and injective for t ≤ dim X by CRT. So U = A^t minus the M affine hyperplanes {v(α) = c}.
- **The sheaf ℒ.** Since η_P = η_q ∘ N, ℒ is the Kummer sheaf of ∏_P ∏_{a∈S_P} N(x − a), descended to F_q, and its traces are ∏u_P. [OK]
- **t ≥ dim X.** The means agree exactly by CRT. [OK]
- **Restriction H^i(X, F₂) → H^i(U, F₂).** Künneth gives the basis of products of Kummer classes from distinct factors. It is surjective in all degrees by Lemma 1, because products of two classes from the same factor are pulled back from H² of an affine curve, which is 0. [OK]
- **Injectivity for i < t ([MINOR] M3, supplied).** For i < t, the i evaluation forms at distinct α are independent (Vandermonde), and the intersection has dimension t − i ≥ 1. A further hyperplane is either disjoint from it (same α) or cuts it properly (new α, and i + 1 ≤ t). So a point p of the intersection avoids all other hyperplanes. Restrict to the punctured strict henselisation at p, where the local cohomology is ∧^*(F₂^i) (normal crossings, odd characteristic). There:
  - Kummer classes of functions that are units at p vanish, because units have square roots in a strictly henselian ring.
  - The chosen product restricts to the generator in degree i.
  So the functional detects exactly one basis product, and restriction is an isomorphism for i < t. [OK]
- **Relative cohomology.** H^j(X, U; F₂) = 0 for j < t follows. Then H^j(X, U; ℒ_{Z₂})/2 ↪ H^j(X, U; F₂) = 0, and the groups are finitely generated, so Nakayama gives integral vanishing. Hence restriction with ℒ coefficients is an isomorphism for i < t−1. [OK]
- **Betti bounds.** The same mod-2 reduction bounds both twisted Betti numbers by C(M, i). [OK]
- **Trace formula and weights.** q^{−b}Σ(trace) = Σ(−1)^i Tr(Fr^{−1} | H^i(ℒ^∨)). ℒ is pure of weight 0, so eigenvalues of Fr^{−1} on H^i have absolute value at most q^{−i/2}. The degrees i ≥ t−1 then give (6). [OK]
- **Tail.** Rankin's trick with y = z√q ≥ 1 gives (q^{−1/2}/z)^{t−1}(1+z)^M. With z = t/M and t ≤ M, this is at most √q·(eM/(t√q))^t, hence O(q^{−εt}) for M/t ≤ R < √q/e. [OK]
- **The citation to Sawin–Shusterman [8, Thm 1.3].** That theorem assumes no trivial (or Artin–Schreier) geometric factors and slopes ≤ 1 at ∞, so it cannot handle the indicator-function factors. Lemma 3 does not use it: the citation is only for comparison, and the lemma is self-contained.
- **The citation to [6, Prop. 7.1] (Gou–Wang–Xu)** is a "cf.". I located it but did not check it in detail. Lemma 3 does not need it.

---

## D. The constant 2^{5n}. All items below are **proposals, not results**, except where marked "provable".

**Context.** As shown in §0, Prop 1 is not what limits q in Theorem 1. Improving b_c(G_a) improves Prop 1's saving δ and its stand-alone threshold (currently 2^{1+5n/D} < q^{1/2−δ}, i.e. 2^{1+500/49} ≈ 2359 per unit of D). It does not improve Theorem 1's (600ep)² unless Sections 4-5 also improve.

**D1 (provable, cosmetic).** Drop the forced variable and equation w_{n−1} = 0. Then N = D + 3n − 1 and r = 2n − 1, so b_c(G_a) ≤ 2^{2n−1}C(D+3n, 2n). Also keep exact binomials instead of 2^{N+1}. With D = n − ⌊101n/200⌋, the per-D base (b_c·q^{(D+1)/2} ≤ base^D·q^{D/2}) moves from about 2197-2212 (the paper's 2^{(D+5n+1)/D}) to about 1956-2039 (computed for n = 200 … 20000). This is a gain of about 8% in the base. The exponent stays at 5n, so this is not worth doing on its own.

**D2 (proposal, high confidence in the mechanism; checked only on paper).** Bypass G_a for the trace identity, and observe that the j ≤ D pieces cancel exactly.
- Let ν : R_a = {(F, x) : F(x) = 0} → B_a. Then ∧^j ν\_\*Q₂ has the same stalks as E_j (∧^j of the permutation representation on the distinct roots), so the trace identity holds verbatim with E'_j := ∧^j ν\_\*Q₂.
- The sign-isotypic part of the collision locus vanishes (a transposition fixes it pointwise). Hence H^\*_c(B_a, E'_j) = H^\*_c(R_a^{(j)}, ε), where R_a^{(j)} = {(F, S) : S a j-set of distinct roots of F} and ε is the sign system.
- The roots avoid the α_i. For **j ≤ D**, the fibre of R_a^{(j)} → UConf_j(A¹ ∖ {α₁, …, α_m}) over S is the affine space {H : H ≡ −a g^{−1} mod ∏_S(T − x)} of dimension D − j. So H^\*_c(B_a, E'_j) ≅ H^\*_c(UConf_j(A¹ ∖ m pts), ε)(−(D−j))[−2(D−j)], which is **independent of a**.
- Graded ∧^j of H^\*_c(A¹ ∖ m pts) has total dimension C(m+j−1, j) + C(m+j−2, j−1).

Consequences:
- In S_a(s) − S_b(s) only the terms with **j > D** survive, i.e. contributions from F with more than D distinct roots.
- The j ≤ D part of the total multiplicity is only C(n, m) + C(n−1, D−1) ≤ 2^{n+1}.
- So all of the "excess" in 2^{D+5n} must come from j > D, or from the slack in Lemma 2.

The open problem then becomes: bound Σ_{D<j≤n} b_c(R_a^{(j)}, ε). For j > D, R_a^{(j)} embeds in UConf_j as a D-dimensional subvariety, cut out by j − D conditions on the residue −a/g mod G_S. Equivalently it is {(G, F') : G squarefree, deg F' = n − j < m, GF' ≡ a mod g}: a "squarefree polynomials in a progression with sign sheaf" space, of lower dimension. This is where Sawin needs §8.4, so I do not claim a cheap bound. Possible routes:
- (a) a quadric presentation in (G, F', H) ⊂ A^{n+D}, with n bilinear equations, plus the Sawin–Shusterman Appendix B / Gou–Wang–Xu §7.6 device of auxiliary Bezout polynomials for squarefreeness and the sign. Each auxiliary pair costs about 2j variables, so this helps only if j − D is small.
- (b) an induction on (n, m) that uses the a-independence above at each level.

**D3 (proposal; speculative but well motivated).** G_a is the space of coprime pairs (F, P) with F ∈ B_a and deg P < n, an open subset of A^{D+n}. Its intrinsic Betti numbers look far smaller than 2^{D+5n}:
- m = 0 (no congruence): G is the space of based rational maps Rat_n. Its rational cohomology is that of S¹, so b_c = 2 (Segal; Cohen–Cohen–Mann–Milgram; the étale analogue is in Farb–Wolfson, *Topology and arithmetic of resultants I*. I recall this; I did not re-check it here). D2 gives the same value: 1 + 1.
- D = 0: b_c = 2^r ≤ 2^n.

Conjecture: b_c(G_a) ≤ 2^{O(m)}·C(n, m), or at least 2^{n+O(m)}.

Suggested proof route: stratify the resultant hypersurface by d = deg gcd(F, P).
- For d ≥ m the stratum is an A^{d−m}-bundle over 𝒰^{(n−d)} := {(F', P') coprime, F' monic of degree n − d coprime to g}, with no congruence condition.
- For 𝒰^{(k)}, the [L]-trick plus the D2 computation gives R^{(j)} ≅ UConf_j(A¹ ∖ m pts) × Ω_{k−j}. Here Ω is a complement of at most m hyperplanes, with b ≤ 2^m by Lemma 1. So b_c(𝒰^{(k)}) ≤ 2^{m+1}C(m+k, m), provided E_j ≅ ∧^jν\_\*Q as sheaves (which needs proof).
- The strata with d < m have the same "short" structure as D2's j > D terms, and are the only hard part.

If b_c(G_a) ≤ 2^{n+cm}, Prop 1's per-D base would drop from about 2^{11.2} to about 2^{(n+cm)/D} ≈ 2^{2+2c}.

**D4 (rejected candidates, for the record).**
- Present G_a as {y·Res(F, P) = 1}: one equation of degree about 2n. Wan–Zhang/Katz bounds then grow like (2n)^{D+n}, which is worse.
- Write PQ ≡ 1 mod F without W: the remainder of T^k mod F has degree up to n−1 in the coefficients of F, so the equations are not quadrics.
- Fibre G_a over the (Q, W)-space A^{2n−1}: the fibres are affine-linear, but the rank strata are determinantal loci with minors of degree up to 2n, and there is no ready Betti bound for them.
- Normalize away scalars (the G_m-action P ↦ cP): this saves a factor of about 2 at most.
- Wan–Zhang Thm 4.2.1 for quadrics: C(N−1, r−1)·2^N per degree, which is worse than Lemma 2 here.

---

## E. Points the author should fix (all minor)

1. G1: state that the chart Φ is defined on a Zariski neighbourhood of the whole stratum and restricts to the identity on it, so z\*Ru\_\*Q₂ is constant on each stratum. Or cite Sawin Lemmas 3.9-3.10, which handle exactly the dependence on a.
2. G2: replace "filtrations with geometrically constant quotients" by "iterated extensions of geometrically constant sheaves (so lisse with unipotent geometric monodromy)". Add the three-line invariant-filtration argument for equality of the σFr^s traces at the two rational points 0 and 1.
3. G3: cite Sawin Lemma 3.1 for the fact that the closure of X is the zero scheme of the boundary equations.
4. M1: [L] is étale but not finite. Say "trace for the étale map [L]".
5. M2: write deg W ≤ n−2, or note the linear equation w_{n−1} = 0.
6. M3: one sentence on the local computation behind "iterated residue" in Lemma 3.
7. Say explicitly that Prop 1's statement is also a consequence of Sawin Prop. 8.16 (θ = 101/200), so readers see that the short proof is an alternative route, not a dependency.

## F. Confidence statement

I checked every step of Sections 2-4 that is in my scope, line by line, against the cited sources where I could reach them (all were reachable). The most delicate points are the global constancy on strata (G1) and the trace-equality step (G2). For both I reconstructed complete arguments and matched them to Sawin's own treatment, including his explicit warning about the a-dependence of the chart. The remaining risk is an error in my own reconstruction of these sheaf-theoretic details. I rate this as low but not negligible, about 15-20% that some step needs more than a routine repair. A repair, if needed, would come from Sawin §3. The theorem-level conclusion is protected in any case by Sawin Prop. 8.16.

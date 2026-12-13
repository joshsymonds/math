"""Parameter re-tuning J = floor(theta n), 1/2 < theta < 1.

Constraints (derived in elementary-review.md, Section 4):
  (P1) Prop 1 (short divisors, D = n - m >= (1-theta) n):
       simplified Betti bound 2^{D+5n+1}:        sqrt q > 2^{1 + 5/(1-theta)}
       unsimplified 2^{2n} C(D+3n+1, 2n+1):      sqrt q > 2^{[2 + (4-theta) H(2/(4-theta))]/(1-theta)}
           (H = binary entropy; the exponent is decreasing in x = D/n, so x = 1-theta is the worst case)
  (P2) Prop 2 (long divisors, d > (theta - 1/2) n, t >= d/p, M <= kappa n):
       Lemma 3 as stated (M/t <= R < sqrt q / e):  sqrt q > e * kappa p / (theta - 1/2)
       inequality (6) with exact binomials:         sqrt q > mu^mu / (mu-1)^(mu-1),  mu = kappa p/(theta-1/2)
  kappa = 3 for general h (M <= 2n - 2 + deg rad h <= 3n - 3);  kappa = 2 for constant h.
The theorem holds (with some c > 0) iff some theta satisfies both strictly, i.e.
  sqrt q > Phi(p) := min_theta max(P1(theta), P2(theta))  (attained where the curves cross).
"""
import math


def H2(x):
    return -x * math.log2(x) - (1 - x) * math.log2(1 - x)


def P1_simple(th):
    return 2 ** (1 + 5 / (1 - th))


def P1_binom_exp(x):
    # log2 of required sqrt(q) when D = x n
    return (2 + (x + 3) * H2(2 / (x + 3))) / x


def P1_binom(th):
    return 2 ** P1_binom_exp(1 - th)


def P2_lemma3(th, p, kappa=3):
    return math.e * kappa * p / (th - 0.5)


def P2_exact(th, p, kappa=3):
    mu = kappa * p / (th - 0.5)
    return math.exp(mu * math.log(mu) - (mu - 1) * math.log(mu - 1))


def Phi(p, P1, P2):
    lo, hi = 0.5 + 1e-12, 1 - 1e-12
    for _ in range(200):
        mid = (lo + hi) / 2
        if P1(mid) < P2(mid, p):
            lo = mid
        else:
            hi = mid
    th = (lo + hi) / 2
    return max(P1(th), P2(th, p)), th


def smallest_power(p, bound_q, strict=True):
    """smallest p^k with p^k > bound_q"""
    k = 1
    while not (p ** k > bound_q):
        k += 1
    return k


if __name__ == "__main__":
    # monotonicity check of the unsimplified exponent in x = D/n
    xs = [0.05 + 0.01 * i for i in range(96)]
    ex = [P1_binom_exp(x) for x in xs]
    print("unsimplified P1 exponent decreasing in x on [0.05, 1]:", all(a > b for a, b in zip(ex, ex[1:])))
    print("simplified vs unsimplified P1 at theta = 101/200: %.1f vs %.1f; paper's 2^(1+500/49) = %.1f"
          % (P1_simple(101 / 200), P1_binom(101 / 200), 2 ** (1 + 500 / 49)))
    print("paper's P2 at theta = 101/200 (kappa=3): sqrt q > %.4f p  (= 600e p = %.4f p)" % (P2_lemma3(101 / 200, 1), 600 * math.e))
    print()
    variants = [
        ("retuned (simplified Betti, Lemma 3 as stated, M<3n)", P1_simple, lambda th, p: P2_lemma3(th, p, 3)),
        ("retuned + unsimplified binomial", P1_binom, lambda th, p: P2_lemma3(th, p, 3)),
        ("retuned + unsimplified binomial + exact tail of (6)", P1_binom, lambda th, p: P2_exact(th, p, 3)),
        ("constant h only (M<=2n-2), simplified Betti", P1_simple, lambda th, p: P2_lemma3(th, p, 2)),
        ("constant h + unsimplified binomial + exact tail", P1_binom, lambda th, p: P2_exact(th, p, 2)),
    ]
    ps = [3, 5, 7, 11, 13, 101, 1009]
    print("p | paper q>(600ep)^2 | SS q>685090p^2 | " + " | ".join(v[0] for v in variants))
    for p in ps:
        row = []
        kb = smallest_power(p, (600 * math.e * p) ** 2)
        ks = smallest_power(p, 685090 * p * p)
        row.append(f"p={p}: paper k={kb} (q={p**kb:.3e}, bound {(600*math.e*p)**2:.3e}); SS k={ks} (q={p**ks:.3e}, bound {685090*p*p:.3e})")
        for name, P1, P2 in variants:
            val, th = Phi(p, P1, P2)
            k = smallest_power(p, val ** 2)
            row.append(f"   {name}: sqrt q > {val:.2f} = {val/p:.3f} p (theta*={th:.4f}), q > {val**2:.4e}, smallest p^k: k={k} (q={p**k:.3e})")
        print("\n".join(row))
    print()
    print("large-p behaviour: Phi(p)/(e kappa p / (1/2)) -> 1, i.e. sqrt q > 6e p (1+o(1)) for kappa=3 (6e = %.3f, (6e)^2 = %.1f)" % (6 * math.e, (6 * math.e) ** 2))
    for p in [10 ** 3, 10 ** 6, 10 ** 12, 10 ** 30, 10 ** 100]:
        val, th = Phi(p, P1_simple, lambda th, p: P2_lemma3(th, p, 3))
        val2, th2 = Phi(p, P1_simple, lambda th, p: P2_lemma3(th, p, 2))
        print(f"  p=1e{round(math.log10(p))}: Phi/p = {val/p:.3f} (theta*={th:.5f});  constant-h Phi/p = {val2/p:.3f}")
    print("compare: paper sqrt(q)/p > 600e = %.1f;  SS sqrt(q)/p > sqrt(685090) = %.1f" % (600 * math.e, math.sqrt(685090)))
    # crossover p where retuned beats SS in the real-number bound (not just the power)
    print()
    for p in [3, 5, 7]:
        val, _ = Phi(p, P1_simple, lambda th, p: P2_lemma3(th, p, 3))
        print(f"  p={p}: retuned bound on q = {val**2:.4e}  vs SS bound {685090*p*p:.4e}  ratio {val**2/(685090*p*p):.3f}")

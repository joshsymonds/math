"""Test (c): the paper's formula for mu(f) on a derivative fibre (Section 4).

Setting: A monic, a with (a, A) = 1 and deg a < d + deg A, r monic of degree d,
W = r + s^p with deg s < t = ceil(d/p), f = a + A W (monic, degree m = d + deg A),
D = A f' - A' f = A^2 r' + A a' - A' a  (constant on the fibre).

Paper's claim: if D = 0 then mu(f) = 0 on the whole fibre; otherwise, writing
D = lambda * prod P^e,
  mu(f) = eps * prod_{P^e || D, P not| A} eta_P(s + c_P)^e,   c_P^p = r + a/A (mod P),
  eps = (-1)^m eta_q( (-1)^{C(m,2) + m deg D} lambda^m / Res(a + A r, A) )
        * prod_{P^e || D} eta_P(b_P)^e,   b_P = A mod P if P not| A, a mod P if P | A.
Res(f, g) = lc(f)^{deg g} prod_{f(x)=0} g(x).

We test the formula exactly as printed, and also several deliberately wrong
variants (mutants) to show the test is able to detect sign errors.
"""
import os, sys, random, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ffq import GF, PolyRing


def run(p, k, n_inst, seed, max_s=60):
    rng = random.Random(seed)
    F = GF(p, k)
    R = PolyRing(F)
    q = F.q
    stats = dict(inst=0, D0=0, D0_bad=0, evals=0, bad=0, rep=0, PdivA=0)
    mutants = {name: 0 for name in ["no_m_degD", "no_binom", "no_(-1)^m", "no_bP_at_P|A",
                                    "no_bP_all", "Res(A,f)", "lambda^1", "no_lambda"]}
    while stats["inst"] < n_inst:
        al = rng.randint(0, 3)
        d = rng.randint(1, 6)
        if al + d > 8:
            continue
        A = R.rand_monic(al, rng)
        # a: arbitrary with deg a < d + deg A (the paper's case f_2), sometimes deg a < deg A (case f_1)
        if al > 0 and rng.random() < 0.5:
            a = R.rand_poly_deg_lt(al, rng)
        else:
            a = R.rand_poly_deg_lt(al + d, rng)
        if al == 0:
            pass  # A = 1, any a is coprime
        elif not a or R.gcd(a, A) != (1,):
            continue
        r = R.rand_monic(d, rng)
        m = al + d
        t = -(-d // p)
        Dp = R.sub(R.add(R.mul(R.mul(A, A), R.deriv(r)), R.mul(A, R.deriv(a))), R.mul(R.deriv(A), a))
        # sanity: D = A f' - A' f for f at s = 0
        f0 = R.add(a, R.mul(A, r))
        assert Dp == R.sub(R.mul(A, R.deriv(f0)), R.mul(R.deriv(A), f0))
        stats["inst"] += 1
        svals = list(R.polys_deg_lt(t)) if q ** t <= max_s else [R.rand_poly_deg_lt(t, rng) for _ in range(max_s)]
        if not Dp:
            stats["D0"] += 1
            for s in svals:
                f = R.add(a, R.mul(A, R.add(r, R.pow(s, p))))
                if R.mu(f) != 0:
                    stats["D0_bad"] += 1
            continue
        lam, fac = R.factor(Dp)
        degD = R.deg(Dp)
        if any(e > 1 for e in fac.values()):
            stats["rep"] += 1
        Ainv = {}
        cP = {}
        bP = {}
        for P in fac:
            if R.mod(A, P):  # P does not divide A
                y = R.mod(R.add(r, R.mul(a, R.invmod(A, P))), P)
                cP[P] = R.prootP(y, P)
                bP[P] = R.mod(A, P)
            else:
                bP[P] = R.mod(a, P)
                stats["PdivA"] += 1
        resA = R.res(R.add(a, R.mul(A, r)), A)
        resA_swapped = R.res(A, R.add(a, R.mul(A, r)))
        assert resA != 0

        def eps_variant(v):
            sgn_exp = 0
            if v != "no_binom":
                sgn_exp += m * (m - 1) // 2
            if v != "no_m_degD":
                sgn_exp += m * degD
            lam_pow = {"lambda^1": lam, "no_lambda": 1}.get(v, F.pw(lam, m))
            ra = resA_swapped if v == "Res(A,f)" else resA
            val = F.mul[lam_pow][F.inv[ra]]
            if sgn_exp % 2:
                val = F.neg[val]
            e = F.eta[val]
            if v != "no_(-1)^m":
                e *= (-1) ** m
            if v != "no_bP_all":
                for P, ex in fac.items():
                    if v == "no_bP_at_P|A" and P not in cP:
                        continue
                    e *= R.etaP(bP[P], P) ** ex
            return e

        eps = eps_variant(None)
        epsm = {v: eps_variant(v) for v in mutants}
        for s in svals:
            f = R.add(a, R.mul(A, R.add(r, R.pow(s, p))))
            assert R.deg(f) == m and f[-1] == 1
            prod = 1
            for P, ex in fac.items():
                if P in cP:
                    prod *= R.etaP(R.add(s, cP[P]), P) ** ex
            mu = R.mu(f)
            stats["evals"] += 1
            if eps * prod != mu:
                stats["bad"] += 1
            for v in mutants:
                if epsm[v] * prod != mu:
                    mutants[v] += 1
    return q, stats, mutants


if __name__ == "__main__":
    for (p, k, n_inst) in [(3, 1, 4000), (5, 1, 2500), (7, 1, 1500), (3, 2, 1500), (11, 1, 600)]:
        q, st, mut = run(p, k, n_inst, seed=1000 + p * 10 + k)
        print(f"q={q}: {st}")
        print(f"      mutant mismatch counts: {mut}")

"""Test (d): the parametrisation (5) and the Prop 2 decomposition.

(i) For random B in M_{n-j}, Q in M_k with (B,Q) = (BQ,h) = 1, d = j - k >= 1:
    {C in M_j : Q | BC + h} == {u + QW : W in M_d},  u = -h/B mod Q (deg u < k),
    and then Z = (BC+h)/Q = v0 + BW with v0 = (h+Bu)/Q, deg v0 < n-k,
    (u,Q) = 1, (v0,B) = 1.
(ii) Exact identity, for every j > n/2 (so d >= 1 for all k <= n/2):
    T_j := sum_{C in M_j,(C,h)=1} mu(C) sum_{B in M_{n-j},(B,h)=1} Lambda(h+CB)
         = - sum_B sum_{k<=n/2} sum_{Q in M_k,(Q,B)=(Q,h)=1}
               [ k mu(Q) sum_{W,(C,h)=1} mu(C) + [k<n/2] (n-k) sum_{W,(C,h)=1} mu(C) mu(Z) ].
(iii) The puncture count M <= 2n - 2 + deg rad h (paper: M < 3n) on random fibres.
"""
import os, sys, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ffq import GF, PolyRing

rng = random.Random(11)


def part_i(p, k_, n, trials):
    F = GF(p, k_); R = PolyRing(F); q = F.q
    ok = bad = 0
    for _ in range(trials):
        j = rng.randint(n // 2 + 1, n)
        k = rng.randint(0, n // 2)
        d = j - k
        B = R.rand_monic(n - j, rng); Q = R.rand_monic(k, rng)
        h = R.norm([rng.randrange(q) for _ in range(rng.randint(1, n))])
        if not h or R.gcd(B, Q) != (1,) or R.gcd(R.mul(B, Q), h) != (1,):
            continue
        u = () if k == 0 else R.mod(R.neg(R.mul(h, R.invmod(B, Q))), Q)
        qq, rem = R.divmod(R.add(h, R.mul(B, u)), Q)
        assert not rem
        v0 = qq
        sols = set(C for C in R.monics(j) if not R.mod(R.add(R.mul(B, C), h), Q))
        param = {}
        for W in R.monics(d):
            C = R.add(u, R.mul(Q, W))
            param[C] = W
        good = (sols == set(param)) and len(param) == q ** d
        for C, W in param.items():
            Z, r0 = R.divmod(R.add(R.mul(B, C), h), Q)
            good &= (not r0) and Z == R.add(v0, R.mul(B, W))
        good &= (R.deg(u) < k) and (R.deg(v0) < n - k)
        good &= (k == 0 or R.gcd(u, Q) == (1,)) and (n - j == 0 or R.gcd(v0, B) == (1,))
        ok += good; bad += (not good)
    return q, ok, bad


def part_ii(p, k_, n, hs):
    F = GF(p, k_); R = PolyRing(F); q = F.q
    res = []
    for h in hs:
        for j in range(n // 2 + 1, n + 1):
            direct = 0
            for C in R.monics(j):
                if R.gcd(C, h) != (1,):
                    continue
                mC = R.mu(C)
                if not mC:
                    continue
                for B in R.monics(n - j):
                    if R.gcd(B, h) == (1,):
                        direct += mC * R.Lambda(R.add(h, R.mul(C, B)))
            dec = 0
            for B in R.monics(n - j):
                if R.gcd(B, h) != (1,):
                    continue
                for k in range(0, n // 2 + 1):
                    d = j - k
                    for Q in R.monics(k):
                        if R.gcd(Q, B) != (1,) or R.gcd(Q, h) != (1,):
                            continue
                        u = () if k == 0 else R.mod(R.neg(R.mul(h, R.invmod(B, Q))), Q)
                        v0 = R.divmod(R.add(h, R.mul(B, u)), Q)[0]
                        s1 = s2 = 0
                        for W in R.monics(d):
                            C = R.add(u, R.mul(Q, W))
                            if R.gcd(C, h) != (1,):
                                continue
                            mC = R.mu(C)
                            if not mC:
                                continue
                            s1 += mC
                            if 2 * k < n:
                                Z = R.add(v0, R.mul(B, W))
                                s2 += mC * R.mu(Z)
                        dec += -(k * R.mu(Q) * s1 + (n - k) * s2)
            res.append((q, n, h, j, direct, dec, direct == dec))
    return res


def part_iii(p, k_, n, trials):
    """puncture count on random fibres, case 2 (both C and Z)"""
    F = GF(p, k_); R = PolyRing(F); q = F.q
    worst = 0
    worst_ratio = 0
    for _ in range(trials):
        j = rng.randint(n // 2 + 1, n)
        k = rng.randint(0, (n - 1) // 2)
        d = j - k
        B = R.rand_monic(n - j, rng); Q = R.rand_monic(k, rng)
        h = R.norm([rng.randrange(q) for _ in range(rng.randint(1, n))])
        if not h or R.gcd(B, Q) != (1,) or R.gcd(R.mul(B, Q), h) != (1,):
            continue
        u = () if k == 0 else R.mod(R.neg(R.mul(h, R.invmod(B, Q))), Q)
        v0 = R.divmod(R.add(h, R.mul(B, u)), Q)[0]
        r = R.rand_monic(d, rng)
        punct = {}  # P -> set of residues (as tuples)
        for (a, A) in [(u, Q), (v0, B)]:
            D = R.sub(R.add(R.mul(R.mul(A, A), R.deriv(r)), R.mul(A, R.deriv(a))), R.mul(R.deriv(A), a))
            if not D:
                continue
            assert R.deg(D) <= d + 2 * R.deg(A) - 1
            for P in R.factor(D)[1]:
                if R.mod(A, P):
                    y = R.mod(R.add(r, R.mul(a, R.invmod(A, P))), P)
                    c = R.prootP(y, P)
                    punct.setdefault(P, set()).add(R.mod(R.neg(c), P))
        for P in R.factor(h)[1] if R.deg(h) > 0 else []:
            y = R.mod(R.add(r, R.mul(u, R.invmod(Q, P))), P)
            c = R.prootP(y, P)
            punct.setdefault(P, set()).add(R.mod(R.neg(c), P))
        M = sum(len(S) * R.deg(P) for P, S in punct.items())
        degrad = sum(R.deg(P) for P in R.factor(h)[1]) if R.deg(h) > 0 else 0
        assert M <= 2 * n - 2 + degrad, (M, n, degrad)
        worst = max(worst, M)
        worst_ratio = max(worst_ratio, M / n)
    return q, worst, worst_ratio


if __name__ == "__main__":
    print("== (i) parametrisation (5) ==")
    for (p, k_, n, tr) in [(3, 1, 6, 300), (5, 1, 5, 200), (7, 1, 4, 200), (3, 2, 4, 150)]:
        qq, ok, bad = part_i(p, k_, n, tr)
        print("q=%d n=%d ok=%d bad=%d" % (qq, n, ok, bad))
    print("== (ii) decomposition of the j > n/2 terms of (1) ==")
    for (p, k_, n) in [(3, 1, 5), (3, 1, 6), (5, 1, 4), (3, 2, 3)]:
        F = GF(p, k_); R = PolyRing(F)
        hs = [(1,), R.norm((0, 1)), R.norm((1, 1, 1))[:n] if n > 2 else (2,), R.norm((2, 0, 1)) if n > 2 else (1, 1)]
        hs = [h for h in hs if h and R.deg(h) < n]
        out = part_ii(p, k_, n, hs)
        print(f"q={out[0][0]} n={n}: {len(out)} (h,j) cases, all equal: {all(o[-1] for o in out)}; e.g. {out[:3]}")
    print("== (iii) puncture count, case 2 fibres ==")
    for (p, k_, n, tr) in [(3, 1, 8, 400), (5, 1, 6, 300), (7, 1, 6, 200)]:
        print("q=%d worst M=%d worst M/n=%.3f (n=%d)" % (part_iii(p, k_, n, tr) + (n,)))

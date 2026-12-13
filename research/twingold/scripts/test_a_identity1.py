"""Test (a): identity (1), the 'dropping (B,h)=1' claim, and the main-term identities
A_h(z) = sum_{(C,h)=1} mu(C)/phi(C) z^deg C = prod_{P not| h}(1 - z^deg P/(|P|-1)) = (1-z) H_h(z),
H_h(1) = S_q(h), and the decay of [z^j] A_h (paper: << q^{-j/2 + o(n)} via Cauchy on |z| = sqrt q).
"""
import os, sys, random, math
from fractions import Fraction
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ffq import GF, PolyRing

rng = random.Random(7)


def tables(R, n):
    Lam, Mu = {}, {}
    for e in range(0, n + 1):
        for f in R.monics(e):
            Lam[f] = R.Lambda(f) if e > 0 else 0
            Mu[f] = R.mu(f) if e > 0 else 1
    return Lam, Mu


def phi(R, C):
    _, fac = R.factor(C)
    v = 1
    for P, e in fac.items():
        v *= (R.absval(P) - 1) * R.absval(P) ** (e - 1)
    return v


def test_identity1(p, k, nmax, nh):
    F = GF(p, k); R = PolyRing(F); q = F.q
    Lam, Mu = tables(R, nmax)
    out = []
    for n in range(2, nmax + 1):
        hs = [(1,), (F.neg[1],)] + [R.norm([rng.randrange(q) for _ in range(rng.randint(1, n))]) for _ in range(nh)]
        hs = [h for h in hs if h and R.deg(h) < n]
        for h in hs:
            lhs = sum(Lam[f] * Lam[R.add(f, h)] for f in R.monics(n))
            rhs = 0
            drop_ok = True
            maxadded = 0
            bound = sum(R.deg(P) for P in R.factor(h)[1] if n % R.deg(P) == 0) if R.deg(h) > 0 else 0
            for j in range(1, n + 1):
                for C in R.monics(j):
                    if Mu[C] == 0 or R.gcd(C, h) != (1,):
                        continue
                    inner = 0
                    added = 0
                    for B in R.monics(n - j):
                        G = R.add(h, R.mul(C, B))
                        if R.gcd(B, h) == (1,):
                            inner += Lam[G]
                        else:
                            if Lam[G]:
                                added += Lam[G]
                                _, fac = R.factor(G)
                                (P, e), = fac.items()
                                if R.mod(h, P) or R.deg(P) * e != n:
                                    drop_ok = False
                    rhs += -j * Mu[C] * inner
                    if added > bound:
                        drop_ok = False
                    maxadded = max(maxadded, added)
            out.append((q, n, h, lhs, rhs, lhs == rhs, drop_ok, maxadded, bound))
    return out


def nirr(q, e):
    """number of monic irreducibles of degree e over F_q (necklace formula)"""
    s = 0
    for d in range(1, e + 1):
        if e % d == 0:
            mu = mobius_int(e // d)
            s += mu * q ** d
    return s // e


def mobius_int(n):
    res, m, pp = 1, n, 2
    while pp * pp <= m:
        if m % pp == 0:
            m //= pp
            if m % pp == 0:
                return 0
            res = -res
        pp += 1
    if m > 1:
        res = -res
    return res


def series_mul(a, b, N):
    c = [Fraction(0)] * (N + 1)
    for i, x in enumerate(a):
        if x:
            for j in range(0, N + 1 - i):
                if b[j]:
                    c[i + j] += x * b[j]
    return c


def series_pow_binom(e, coef, expo, N):
    """(1 + coef z^e)^expo truncated, expo integer (may be negative)"""
    s = [Fraction(0)] * (N + 1)
    i = 0
    bc = Fraction(1)
    while e * i <= N:
        s[e * i] = bc * coef ** i
        bc = bc * (expo - i) / (i + 1)
        i += 1
    return s


def Ah_series(q, omega_e, N):
    """A_h(z) = prod_e (1 - z^e/(q^e-1))^{pi(e) - omega_e}, truncated at z^N"""
    s = [Fraction(1)] + [Fraction(0)] * N
    for e in range(1, N + 1):
        s = series_mul(s, series_pow_binom(e, Fraction(-1, q ** e - 1), nirr(q, e) - omega_e.get(e, 0), N), N)
    return s


def Hh_series(q, omega_e, N):
    s = [Fraction(1)] + [Fraction(0)] * N
    for e in range(1, N + 1):
        w = omega_e.get(e, 0)
        s = series_mul(s, series_pow_binom(e, Fraction(-1, q ** e), -w, N), N)
        s = series_mul(s, series_pow_binom(e, Fraction(-1, q ** e - 1), nirr(q, e) - w, N), N)
        s = series_mul(s, series_pow_binom(e, Fraction(-1, q ** e), -(nirr(q, e) - w), N), N)
    return s


def Sq(q, omega_e, E=400):
    lg = 0.0
    for e in range(1, 60):  # tail e >= 60 is < 1e-25 for q >= 3
        w = omega_e.get(e, 0)
        Pe = float(q) ** e
        lg += -w * math.log1p(-1 / Pe) + (nirr(q, e) - w) * math.log1p(-1 / (Pe - 1) ** 2)
    return math.exp(lg)


if __name__ == "__main__":
    print("== identity (1) and the dropping claim ==")
    allok = True
    rows = []
    for (p, k, nmax, nh) in [(3, 1, 7, 4), (5, 1, 5, 3), (7, 1, 4, 3), (3, 2, 4, 3)]:
        res = test_identity1(p, k, nmax, nh)
        nok = sum(1 for r in res if r[5]); ndrop = sum(1 for r in res if r[6])
        print(f"q={res[0][0]}: {len(res)} (n,h) cases, identity (1) exact in {nok}, dropping claim ok in {ndrop}")
        allok &= (nok == len(res) and ndrop == len(res))
        rows += res
    for r in rows[-6:]:
        print("   sample:", r)
    print("all identity-(1) checks passed:", allok)

    print("\n== A_h: direct sum over C vs Euler product, and A_h = (1-z)H_h ==")
    for (p, k, Jd) in [(3, 1, 7), (5, 1, 4), (3, 2, 3)]:
        F = GF(p, k); R = PolyRing(F); q = F.q
        for h in [(1,), R.norm((0, 1)), R.norm((1, 0, 1)), R.mul((1, 1), (2 % p, 1)) if q > 3 else R.norm((0, 1, 1))]:
            _, fac = R.factor(h)
            om = {}
            for P in fac:
                om[R.deg(P)] = om.get(R.deg(P), 0) + 1
            A = Ah_series(q, om, Jd)
            H = Hh_series(q, om, Jd)
            oneminusz_H = [H[0]] + [H[i] - H[i - 1] for i in range(1, Jd + 1)]
            direct = [Fraction(0)] * (Jd + 1)
            for j in range(0, Jd + 1):
                for C in R.monics(j):
                    if R.gcd(C, h) != (1,):
                        continue
                    m = R.mu(C) if j > 0 else 1
                    if m:
                        direct[j] += Fraction(m, phi(R, C) if j > 0 else 1)
            print(f"q={q} h={h}: direct==Euler: {direct == A}, A==(1-z)H: {A == oneminusz_H}")

    print("\n== H_h(1) = S_q(h): partial sums -sum_{j<=J} j [z^j]A_h, and |[z^j]A_h| q^{j/2}, q^j ==")
    for q, om, label in [(3, {}, "h=1"), (3, {1: 2, 2: 1}, "h with 2 linear + 1 quadratic prime"), (5, {1: 3}, "h=(T)(T-1)(T-2)"), (9, {1: 1}, "h=T")]:
        N = 36 if q == 3 else 24
        A = Ah_series(q, om, N)
        S = Sq(q, om)
        ps = 0
        line = []
        for j in range(1, N + 1):
            ps += -j * A[j]
            if j in (2, 4, 8, 12, 16, 24, 36):
                line.append(f"J={j}: err={abs(float(ps) - S):.2e} |a_J|q^(J/2)={abs(float(A[j])) * q ** (j / 2):.2e} |a_J|q^J={abs(float(A[j])) * q ** j:.2e}")
        print(f"q={q} {label}: S_q(h)={S:.12f}")
        for l in line:
            print("    ", l)

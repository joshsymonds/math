"""Test (e): Proposition 1 numerically.

S_a(s) := sum over monic F of degree n over F_{q^s} with F = a (mod g) of Lambda_{q^s}(F),
for g in F_q[T] squarefree monic of degree m and a a unit mod g (a defined over F_q).
D = n - m.  The proof of Prop 1 claims S_a(s) - S_b(s) = sum_alpha c_alpha alpha^s with every
|alpha| <= q^{(D+1)/2} (trivial size: q^{sD}); and Prop 1 states S_a(1) = q^n/phi(g) + error.

Three independent computations:
 E1  definition, by factoring every F in the class (s = 1 for q = 3,5,7,9; s = 2 for q = 3 via F_9[T]).
 E2  'fixed tuple' count: S_a(s) = #{x in F_{Q^n} : charpoly_{F_{Q^n}/F_Q}(x) = a mod g}, Q = q^s,
     evaluated through discrete logs in F_{p^N}, N = sn (q = p), using F(alpha) = prod_i (alpha - x^{Q^i}).
 E3  (split g of degree 2 only) Hasse-Davenport/character formula
       S_c(s) = (Q-1)^{-2} [ Q^n - 2 + (-1)^{n+1} sum_{chi != 1} chibar(c) S_1(chi)^n ],
       S_1(chi) = sum_{y in F_Q} chi_1(alpha_1 - y) chi_2(alpha_2 - y),
     evaluated with a 2D FFT; validated against E2 where both are available, then used for larger s.
"""
import os, sys, math, itertools, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ffq import GF, PolyRing


# ---------------------------------------------------------------- helpers
def prime_factors(n):
    fs, d = [], 2
    while d * d <= n:
        if n % d == 0:
            fs.append(d)
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        fs.append(n)
    return fs


def primitive_poly(p, N):
    F = GF(p); R = PolyRing(F)
    T = (0, 1)
    order = p ** N - 1
    pf = prime_factors(order)
    import random
    rng = random.Random(12345 + N)
    while True:
        # random candidates (a lexicographic scan is very slow: for even N the constant term of a
        # primitive polynomial is forced to be a primitive root of F_p, so most candidates fail)
        f = tuple(rng.randrange(p) for _ in range(N)) + (1,)
        if f[0] == 0:
            continue
        # Rabin irreducibility
        if R.powmod(T, p ** N, f) != R.mod(T, f):
            continue
        ok = True
        for r in prime_factors(N):
            g = R.sub(R.powmod(T, p ** (N // r), f), T)
            if R.gcd(g, f) != (1,):
                ok = False
                break
        if not ok:
            continue
        if all(R.powmod(T, order // l, f) != (1,) for l in pf):
            return f


class BigField:
    """F_{p^N} with elements encoded as base-p integers (polynomial basis), exp/log tables in numpy."""

    def __init__(self, p, N):
        self.p, self.N = p, N
        size = p ** N
        self.size = size
        f = primitive_poly(p, N)
        Fp = GF(p); R = PolyRing(Fp)
        pw = np.array([p ** i for i in range(N)], dtype=np.int64)
        self.pw = pw
        B = p ** ((N + 1) // 2)
        # first block T^0..T^{B-1}
        digs = np.zeros((B, N), dtype=np.float64)
        cur = [1] + [0] * (N - 1)
        for i in range(B):
            digs[i] = cur
            # multiply by T
            top = cur[-1]
            cur = [0] + cur[:-1]
            if top:
                for j in range(N):
                    cur[j] = (cur[j] - top * f[j]) % p
        # multiplication-by-T^B matrix: column i = digits of T^{B+i}
        M = np.zeros((N, N), dtype=np.float64)
        for i in range(N):
            v = R.powmod((0, 1), B + i, f)
            v = list(v) + [0] * (N - len(v))
            M[:, i] = v
        MT = M.T.copy()
        exp = np.empty(size - 1, dtype=np.int64)
        pos = 0
        while pos < size - 1:
            take = min(B, size - 1 - pos)
            exp[pos:pos + take] = np.rint(digs[:take] @ pw.astype(np.float64)).astype(np.int64)
            pos += take
            digs = np.fmod(digs @ MT, p)
        log = np.full(size, -1, dtype=np.int64)
        log[exp] = np.arange(size - 1, dtype=np.int64)
        assert (log[1:] >= 0).all()
        self.exp, self.log = exp, log

    def sub_from_const(self, cdig, xs):
        """ints of (c - x) for x in xs (int array), c given by digit vector"""
        p = self.p
        out = np.zeros_like(xs)
        rem = xs.copy()
        for j in range(self.N):
            d = rem % p
            rem //= p
            out += ((cdig[j] - d) % p) * self.pw[j]
        return out

    def digits(self, c):
        return [(c // self.p ** j) % self.p for j in range(self.N)]


# ---------------------------------------------------------------- E1: definition
_PP_CACHE = {}


def prime_powers(p, k, n, s):
    """list of (F, Lambda(F)) for monic F of degree n over F_{q^s} that are prime powers"""
    key = (p, k, n, s)
    if key not in _PP_CACHE:
        if s == 1:
            FF = GF(p, k)
        else:
            assert k == 1 and s == 2
            FF = GF(p, 2)  # F_p embedded as 0..p-1
        RR = PolyRing(FF)
        lst = []
        for F_ in RR.monics(n):
            lam = RR.Lambda(F_)
            if lam:
                lst.append((F_, lam))
        _PP_CACHE[key] = (RR, lst)
    return _PP_CACHE[key]


def E1(p, k, n, g, s=1):
    """S_a(s) for all units a in F_q[T]/g by factoring every F (s = 1, or s = 2 for q = p via GF(p,2))."""
    Fq = GF(p, k); Rq = PolyRing(Fq)
    m = Rq.deg(g)
    RR, lst = prime_powers(p, k, n, s)
    out = {}
    for F_, lam in lst:
        r = RR.mod(F_, g)
        if s == 2 and any(c >= p for c in r):
            continue  # residue class not defined over F_p
        out[r] = out.get(r, 0) + lam
    units = [a for a in Rq.polys_deg_lt(m) if a and Rq.gcd(a, g) == (1,)]
    return {a: out.get(a, 0) for a in units}


def phi_g(R, g):
    _, fac = R.factor(g)
    v = 1
    for P, e in fac.items():
        v *= (R.absval(P) - 1) * R.absval(P) ** (e - 1)
    return v


# ---------------------------------------------------------------- E2: fixed tuples via discrete logs
def E2(p, n, g, s, field_cache={}):
    """q = p prime.  Returns {a: S_a(s)} for all units a in F_p[T]/g (g squarefree, roots in F_{p^2})."""
    Fp = GF(p); R = PolyRing(Fp)
    Q = p ** s
    N = s * n
    m = R.deg(g)
    _, fac = R.factor(g)
    assert all(e == 1 for e in fac.values())
    degs = [R.deg(P) for P in fac]
    assert max(degs) <= 2
    if 2 in degs:
        assert N % 2 == 0, "need alpha in F_{Q^n}"
    key = (p, N)
    if key not in field_cache:
        field_cache.clear()
        field_cache[key] = BigField(p, N)
    K = field_cache[key]
    size = K.size
    # roots of g as ints in F_{p^N}; F_{p^2} = {0} U <gamma^((size-1)/(p^2-1))>
    roots = []
    for P in fac:
        if R.deg(P) == 1:
            roots.append((Fp.neg[P[0]], 1))  # alpha in F_p (int encoding = alpha)
        else:
            # find roots of P among F_{p^2} elements
            step = (size - 1) // (p * p - 1)
            for t in range(p * p - 1):
                z = int(K.exp[t * step])
                # evaluate P at z: need field mult; use logs
                # P = c0 + c1 T + T^2 ; compute z^2 + c1 z + c0
                lz = int(K.log[z])
                z2 = int(K.exp[(2 * lz) % (size - 1)])
                terms = [z2]
                if P[1]:
                    terms.append(int(K.exp[(lz + int(K.log[P[1]])) % (size - 1)]))
                if P[0]:
                    terms.append(P[0])
                tot = [0] * N
                for tt in terms:
                    dg = K.digits(tt)
                    tot = [(a + b) % p for a, b in zip(tot, dg)]
                if all(c == 0 for c in tot):
                    roots.append((z, 2))
    assert len(roots) == m, roots

    def frob_Q(z):  # z -> z^Q
        return int(K.exp[(int(K.log[z]) * Q) % (size - 1)])

    # evaluation of a in F_p[T]/g at roots -> log
    units = [a for a in R.polys_deg_lt(m) if a and R.gcd(a, g) == (1,)]

    def eval_int(a, z):
        tot = [0] * N
        lz = int(K.log[z]) if z else None
        for i, c in enumerate(a):
            if not c:
                continue
            if i == 0:
                dg = K.digits(c)
            else:
                if z == 0:
                    continue
                v = int(K.exp[(i * lz + int(K.log[c])) % (size - 1)])
                dg = K.digits(v)
            tot = [(x + y) % p for x, y in zip(tot, dg)]
        return sum(c * p ** j for j, c in enumerate(tot))

    targets = {a: tuple(int(K.log[eval_int(a, z)]) for z, _ in roots) for a in units}
    # for each root: full log of F(alpha) as function of x
    E1_ = (Q ** n - 1) // (Q - 1)
    E2_ = (Q ** n - 1) // (Q * Q - 1) if N % 2 == 0 else None
    counts = {}
    chunk = 1 << 22
    tg_arr = np.array([targets[a] for a in units], dtype=np.int64)  # (#units, m)
    res = np.zeros(len(units), dtype=np.int64)
    for start in range(0, size, chunk):
        xs = np.arange(start, min(size, start + chunk), dtype=np.int64)
        LF = []
        for z, dz in roots:
            ly = K.log[K.sub_from_const(K.digits(z), xs)]
            if dz == 1 or (s % 2 == 0):
                # alpha fixed by Q-Frobenius
                val = np.where(ly >= 0, (ly % (Q - 1)) * E1_ % (size - 1), -1)
            else:
                zb = frob_Q(z)
                assert zb != z
                lyb = K.log[K.sub_from_const(K.digits(zb), xs)]
                ok = (ly >= 0) & (lyb >= 0)
                val = np.where(ok, ((ly + Q * lyb) % (Q * Q - 1)) * E2_ % (size - 1), -1)
            LF.append(val)
        LF = np.stack(LF, axis=1)
        for ui in range(len(units)):
            res[ui] += int(np.all(LF == tg_arr[ui], axis=1).sum())
    return {a: int(res[i]) for i, a in enumerate(units)}


# ---------------------------------------------------------------- E3: HD / FFT, split g of degree 2
def E3(p, n, alphas, s):
    """q = p, g = (T - a1)(T - a2), a_i in F_p.  Returns {(c1,c2) in (F_p^x)^2: S(s)} as floats/ints."""
    Q = p ** s
    K = BigField(p, s) if s > 1 else None
    a1, a2 = alphas
    if s == 1:
        # F_p: logs by brute force
        gen = next(gg for gg in range(2, p + 1) if len(set(pow(gg, i, p) for i in range(p - 1))) == p - 1) if p > 2 else 1
        log = {pow(gen, i, p): i for i in range(p - 1)}
        L1 = np.array([log.get((a1 - y) % p, -1) for y in range(p)])
        L2 = np.array([log.get((a2 - y) % p, -1) for y in range(p)])
        logc = lambda c: log[c % p]
    else:
        xs = np.arange(Q, dtype=np.int64)
        L1 = K.log[K.sub_from_const(K.digits(a1), xs)]
        L2 = K.log[K.sub_from_const(K.digits(a2), xs)]
        logc = lambda c: int(K.log[c])
    ok = (L1 >= 0) & (L2 >= 0)
    H = np.zeros((Q - 1, Q - 1), dtype=np.float64)
    np.add.at(H, (L1[ok], L2[ok]), 1.0)
    S1 = np.fft.fft2(H)
    del H
    S1n = S1 ** n
    del S1
    S1n[0, 0] = 0.0
    G = np.fft.ifft2(S1n) * (Q - 1) ** 2
    del S1n
    out = {}
    for c1 in range(1, p):
        for c2 in range(1, p):
            l1, l2 = logc(c1), logc(c2)
            val = ((Q ** n - 2) + (-1) ** (n + 1) * G[l1, l2].real) / (Q - 1) ** 2
            out[(c1, c2)] = val
    return out


def summarize(vals):
    v = list(vals)
    return max(v) - min(v)


if __name__ == "__main__":
    t0 = time.time()
    print("== E1: definition, s = 1: Prop 1 main term q^n/phi(g) and spread max_a,b |S_a - S_b| ==")
    print(" q  n  m  D  #g  max|S_a(1)-q^n/phi(g)|  max spread  q^D  q^((D+1)/2)  q^(D/2)")
    for (p, k, n, m) in [(3, 1, 3, 1), (3, 1, 4, 1), (3, 1, 4, 2), (3, 1, 5, 2), (3, 1, 6, 2), (3, 1, 6, 3), (3, 1, 7, 2), (3, 1, 7, 3),
                         (5, 1, 4, 2), (5, 1, 5, 2), (5, 1, 5, 3), (7, 1, 4, 2), (7, 1, 5, 2), (3, 2, 4, 2), (3, 2, 5, 2)]:
        Fq = GF(p, k); Rq = PolyRing(Fq); q = Fq.q
        gs = [g for g in Rq.monics(m) if Rq.mu(g) != 0]
        if len(gs) > 12:
            import random
            random.Random(5).shuffle(gs)
            gs = gs[:12]
        worst_main = 0.0
        worst_spread = 0
        for g in gs:
            Sd = E1(p, k, n, g)
            ph = phi_g(Rq, g)
            worst_main = max(worst_main, max(abs(v - q ** n / ph) for v in Sd.values()))
            worst_spread = max(worst_spread, summarize(Sd.values()))
        D = n - m
        print(f"{q:2d} {n:2d} {m:2d} {D:2d} {len(gs):3d}  {worst_main:12.2f}  {worst_spread:8d}  {q**D:6d}  {q**((D+1)/2):9.1f}  {q**(D/2):7.1f}")
    print(f"(E1 s=1 done, {time.time()-t0:.0f}s)")

    print("\n== validation: E1 (definition over F_9[T], s=2) vs E2 (fixed tuples) vs E3 (HD/FFT), q = 3 ==")
    R3 = PolyRing(GF(3))
    for n, g in [(4, (0, 2, 1)), (4, (1, 0, 1)), (5, (0, 2, 1)), (4, (0, 2, 0, 1))]:
        for s in (1, 2):
            e1 = E1(3, 1, n, g, s=s)
            e2 = E2(3, n, g, s)
            line = f"n={n} g={g} s={s}: E1==E2: {e1 == e2}"
            if R3.deg(g) == 2 and g == (0, 2, 1):  # T(T-1)
                e3 = E3(3, n, (0, 1), s)
                # map unit a <-> (a(0), a(1))
                agree = all(abs(e3[(R3.evaluate(a, 0), R3.evaluate(a, 1))] - e2[a]) < 1e-6 for a in e2)
                line += f", E3==E2: {agree}"
            print("   ", line, sorted(e2.values()))
    print(f"(validation done, {time.time()-t0:.0f}s)")

    print("\n== E2: growth in s.  spread(s) = max_{a,b} |S_a(s) - S_b(s)|;  ratio r(s) = spread(s)/spread(s-1) ==")
    plan = [  # (p, n, g, smax)  g over F_p
        (3, 3, (0, 1), 5),          # m=1, D=2 (expect exact equality)
        (3, 4, (0, 2, 1), 4),       # T(T-1): m=2, D=2
        (3, 4, (1, 0, 1), 4),       # T^2+1 irreducible: m=2, D=2
        (3, 5, (0, 2, 1), 3),       # m=2, D=3
        (3, 5, (0, 2, 0, 1), 3),    # T(T-1)(T-2) = T^3 - T: m=3, D=2
        (3, 6, (0, 2, 1), 2),       # m=2, D=4
        (5, 4, (0, 4, 1), 2),       # T(T-1) over F_5: m=2, D=2
        (7, 4, (0, 6, 1), 2),       # T(T-1) over F_7
    ]
    for p, n, g, smax in plan:
        R = PolyRing(GF(p)); m = R.deg(g); D = n - m
        prev = None
        for s in range(1, smax + 1):
            if (p ** (s * n)) > 5e7:
                break
            tt = time.time()
            e2 = E2(p, n, g, s)
            sp = summarize(e2.values())
            Qs = p ** s
            print(f"  q={p} n={n} g={g} (m={m},D={D}) s={s}: spread={sp}  /Q^D={sp/Qs**D:.3e}  /Q^((D+1)/2)={sp/Qs**((D+1)/2):.3e}  /Q^(D/2)={sp/Qs**(D/2):.3e}"
                  + (f"  r={sp/prev:.2f}" if prev else "") + f"   [{time.time()-tt:.0f}s]")
            prev = sp if sp else None
    print(f"(E2 done, {time.time()-t0:.0f}s)")

    print("\n== E3 (HD/FFT), split g = T(T-1), larger s ==")
    for p, n, smax in [(3, 4, 7), (3, 5, 7), (3, 6, 7), (3, 7, 7), (5, 4, 5), (5, 5, 5), (7, 4, 4), (7, 5, 4)]:
        D = n - 2
        prev = None
        rows = []
        for s in range(1, smax + 1):
            Q = p ** s
            if (Q - 1) ** 2 > 2.5e7:
                break
            e3 = E3(p, n, (0, 1), s)
            vals = list(e3.values())
            # integrality check
            dev = max(abs(v - round(v)) for v in vals)
            sp = max(vals) - min(vals)
            rows.append((s, sp, dev))
            print(f"  q={p} n={n} D={D} s={s}: spread={sp:.1f} (max dist to integer {dev:.1e})  /Q^D={sp/Q**D:.3e}  /Q^((D+1)/2)={sp/Q**((D+1)/2):.3e}  /Q^(D/2)={sp/Q**(D/2):.3e}"
                  + (f"  r={sp/prev:.2f}" if prev else ""))
            prev = sp if sp > 0.5 else None
    print(f"(all done, {time.time()-t0:.0f}s)")

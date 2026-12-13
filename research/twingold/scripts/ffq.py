"""Minimal F_q[T] arithmetic for small odd q (q = p or q = p^k), pure Python.

Field elements are ints 0..q-1.  For q = p they are residues mod p.  For q = p^k
(k > 1) an element sum c_i x^i (c_i in F_p) is encoded as sum c_i p^i, with x a
root of a fixed monic irreducible of degree k over F_p.

Polynomials over F_q are tuples of field elements, lowest degree first, with no
trailing zeros; the zero polynomial is ().
"""
import itertools
import random


class GF:
    def __init__(self, p, k=1):
        self.p, self.k, self.q = p, k, p ** k
        q = self.q
        if k == 1:
            self.add = [[(a + b) % p for b in range(q)] for a in range(q)]
            self.mul = [[(a * b) % p for b in range(q)] for a in range(q)]
        else:
            mod = self._find_irred(p, k)  # monic, low->high, length k+1
            self.modulus = mod

            def dig(a):
                return [(a // p ** i) % p for i in range(k)]

            def enc(v):
                return sum((c % p) * p ** i for i, c in enumerate(v))

            self.add = [[enc([x + y for x, y in zip(dig(a), dig(b))]) for b in range(q)] for a in range(q)]
            mul = [[0] * q for _ in range(q)]
            for a in range(q):
                da = dig(a)
                for b in range(q):
                    db = dig(b)
                    prod = [0] * (2 * k - 1)
                    for i in range(k):
                        for j in range(k):
                            prod[i + j] += da[i] * db[j]
                    for e in range(2 * k - 2, k - 1, -1):
                        c = prod[e] % p
                        if c:
                            for i in range(k + 1):
                                prod[e - k + i] -= c * mod[i]
                    mul[a][b] = enc(prod[:k])
            self.mul = mul
        self.neg = [next(b for b in range(q) if self.add[a][b] == 0) for a in range(q)]
        self.sub = [[self.add[a][self.neg[b]] for b in range(q)] for a in range(q)]
        self.inv = [None] + [next(b for b in range(q) if self.mul[a][b] == 1) for a in range(1, q)]
        # quadratic character eta_q, extended by zero
        sq = set(self.mul[a][a] for a in range(1, q))
        self.eta = [0] + [1 if a in sq else -1 for a in range(1, q)]
        self.one = 1
        self.minus_one = self.neg[1]
        # p-th power and p-th root (Frobenius is a bijection on F_q)
        self.frob = [self.pw(a, p) for a in range(q)]
        self.proot = [0] * q
        for a in range(q):
            self.proot[self.frob[a]] = a

    @staticmethod
    def _find_irred(p, k):
        for tail in itertools.product(range(p), repeat=k):
            f = list(tail) + [1]
            if f[0] == 0:
                continue
            # no roots / no factors: brute force over all monic of degree <= k//2
            ok = True
            for d in range(1, k // 2 + 1):
                for t2 in itertools.product(range(p), repeat=d):
                    g = list(t2) + [1]
                    if _divides_modp(g, f, p):
                        ok = False
                        break
                if not ok:
                    break
            if ok:
                return f
        raise ValueError

    def pw(self, a, e):
        r = 1
        while e:
            if e & 1:
                r = self.mul[r][a]
            a = self.mul[a][a]
            e >>= 1
        return r

    def from_int(self, c):
        """image of the integer c in the prime field"""
        c %= self.p
        return c  # prime-field elements are encoded as 0..p-1 in both cases


def _divides_modp(g, f, p):
    f = [c % p for c in f]
    dg = len(g) - 1
    for e in range(len(f) - 1, dg - 1, -1):
        c = f[e] % p
        if c:
            for i in range(dg + 1):
                f[e - dg + i] = (f[e - dg + i] - c * g[i]) % p
    return all(c % p == 0 for c in f[:dg])


class PolyRing:
    def __init__(self, F):
        self.F = F
        self._irr_cache = {}
        self._fac_cache = {}

    # ---------- basic ----------
    @staticmethod
    def norm(a):
        a = list(a)
        while a and a[-1] == 0:
            a.pop()
        return tuple(a)

    @staticmethod
    def deg(a):
        return len(a) - 1  # deg 0 = -1

    def add(self, a, b):
        F = self.F
        n = max(len(a), len(b))
        return self.norm([F.add[a[i] if i < len(a) else 0][b[i] if i < len(b) else 0] for i in range(n)])

    def sub(self, a, b):
        F = self.F
        n = max(len(a), len(b))
        return self.norm([F.sub[a[i] if i < len(a) else 0][b[i] if i < len(b) else 0] for i in range(n)])

    def neg(self, a):
        return tuple(self.F.neg[c] for c in a)

    def scal(self, c, a):
        return self.norm([self.F.mul[c][x] for x in a])

    def mul(self, a, b):
        if not a or not b:
            return ()
        F = self.F
        res = [0] * (len(a) + len(b) - 1)
        for i, x in enumerate(a):
            if x == 0:
                continue
            mx = F.mul[x]
            for j, y in enumerate(b):
                if y:
                    res[i + j] = F.add[res[i + j]][mx[y]]
        return self.norm(res)

    def divmod(self, a, b):
        F = self.F
        if not b:
            raise ZeroDivisionError
        a = list(a)
        db = len(b) - 1
        inv = F.inv[b[-1]]
        qt = [0] * max(len(a) - db, 0)
        for e in range(len(a) - 1, db - 1, -1):
            c = a[e]
            if c:
                c = F.mul[c][inv]
                qt[e - db] = c
                mc = F.mul[c]
                for i in range(db + 1):
                    a[e - db + i] = F.sub[a[e - db + i]][mc[b[i]]]
        return self.norm(qt), self.norm(a[:db] if db > 0 else [])

    def mod(self, a, b):
        return self.divmod(a, b)[1]

    def monic(self, a):
        if not a:
            return a
        return self.scal(self.F.inv[a[-1]], a)

    def gcd(self, a, b):
        while b:
            a, b = b, self.mod(a, b)
        return self.monic(a)

    def deriv(self, a):
        F = self.F
        return self.norm([F.mul[F.from_int(i)][a[i]] for i in range(1, len(a))])

    def powmod(self, a, e, m):
        r = (1,)
        a = self.mod(a, m)
        while e:
            if e & 1:
                r = self.mod(self.mul(r, a), m)
            a = self.mod(self.mul(a, a), m)
            e >>= 1
        return r

    def pow(self, a, e):
        r = (1,)
        while e:
            if e & 1:
                r = self.mul(r, a)
            a = self.mul(a, a)
            e >>= 1
        return r

    def invmod(self, a, m):
        """inverse of a modulo m (assumes gcd 1)"""
        r0, r1 = m, self.mod(a, m)
        s0, s1 = (), (1,)
        while r1:
            qq, rr = self.divmod(r0, r1)
            r0, r1 = r1, rr
            s0, s1 = s1, self.sub(s0, self.mul(qq, s1))
        assert len(r0) == 1, "not invertible"
        return self.mod(self.scal(self.F.inv[r0[0]], s0), m)

    def evaluate(self, a, x):
        F = self.F
        r = 0
        for c in reversed(a):
            r = F.add[F.mul[r][x]][c]
        return r

    # ---------- enumeration ----------
    def monics(self, n):
        q = self.F.q
        for tail in itertools.product(range(q), repeat=n):
            yield tuple(tail) + (1,)

    def polys_deg_lt(self, t):
        q = self.F.q
        for v in itertools.product(range(q), repeat=t):
            yield self.norm(v)

    def rand_monic(self, n, rng=random):
        return tuple(rng.randrange(self.F.q) for _ in range(n)) + (1,)

    def rand_poly_deg_lt(self, t, rng=random):
        return self.norm([rng.randrange(self.F.q) for _ in range(t)])

    # ---------- irreducibles / factorization ----------
    def irreducibles(self, e):
        if e in self._irr_cache:
            return self._irr_cache[e]
        small = [P for d in range(1, e // 2 + 1) for P in self.irreducibles(d)]
        res = []
        for f in self.monics(e):
            if e > 1 and f[0] == 0:
                continue
            if all(self.mod(f, P) for P in small):
                res.append(f)
        self._irr_cache[e] = res
        return res

    def factor(self, f):
        """factorization of a nonzero polynomial: (lc, {P: e}) with P monic irreducible"""
        key = f
        if key in self._fac_cache:
            return self._fac_cache[key]
        lc = f[-1]
        g = self.monic(f)
        fac = {}
        d = 1
        while 2 * d <= self.deg(g):
            for P in self.irreducibles(d):
                while True:
                    qq, r = self.divmod(g, P)
                    if r:
                        break
                    fac[P] = fac.get(P, 0) + 1
                    g = qq
                if 2 * d > self.deg(g):
                    break
            d += 1
        if self.deg(g) >= 1:
            fac[g] = fac.get(g, 0) + 1
        res = (lc, fac)
        if len(self._fac_cache) < 200000:
            self._fac_cache[key] = res
        return res

    def mu(self, f):
        _, fac = self.factor(f)
        if any(e > 1 for e in fac.values()):
            return 0
        return (-1) ** len(fac)

    def Lambda(self, f):
        _, fac = self.factor(f)
        if len(fac) == 1:
            (P, e), = fac.items()
            return self.deg(P)
        return 0

    def absval(self, P):
        return self.F.q ** self.deg(P)

    # ---------- resultants, characters ----------
    def res(self, f, g):
        """Res(f,g) = lc(f)^deg g * prod_{f(a)=0} g(a)  (Sylvester resultant)."""
        F = self.F
        if not f or not g:
            return 0
        df, dg = self.deg(f), self.deg(g)
        if df == 0:
            return F.pw(f[0], dg)
        if dg == 0:
            return F.pw(g[0], df)
        r = self.mod(g, f)
        if not r:
            return 0
        dr = self.deg(r)
        # Res(f,g) = lc(f)^(dg-dr) Res(f,r);  Res(f,r) = (-1)^(df*dr) Res(r,f)
        val = F.pw(f[-1], dg - dr)
        sub = self.res(r, f)
        if (df * dr) % 2:
            sub = F.neg[sub]
        return F.mul[val][sub]

    def disc(self, f):
        """discriminant of monic f: (-1)^(m(m-1)/2) Res(f, f')"""
        m = self.deg(f)
        r = self.res(f, self.deriv(f)) if self.deriv(f) else 0
        if (m * (m - 1) // 2) % 2:
            r = self.F.neg[r]
        return r

    def etaP(self, x, P):
        """quadratic character of F_q[T]/P at x mod P (0 if P | x); returns -1/0/1"""
        x = self.mod(x, P)
        if not x:
            return 0
        e = (self.absval(P) - 1) // 2
        y = self.powmod(x, e, P)
        if y == (1,):
            return 1
        assert y == (self.F.minus_one,), y
        return -1

    def prootP(self, x, P):
        """the unique c in F_q[T]/P with c^p = x"""
        return self.powmod(x, self.absval(P) // self.F.p, P)

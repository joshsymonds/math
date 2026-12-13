"""Test (b): Pellet's formula mu(f) = (-1)^deg f * eta_q(disc f), exhaustively over
monic f of small degree (squarefree and non-squarefree), for q = 3, 5, 7, 9.
Also sanity-checks the resultant routine against prod g(roots) for split f."""
import os, sys, itertools, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ffq import GF, PolyRing

random.seed(1)
cases = [(3, 1, 7), (5, 1, 5), (7, 1, 4), (3, 2, 4)]  # (p, k, max degree)
for p, k, N in cases:
    F = GF(p, k)
    R = PolyRing(F)
    q = F.q
    # resultant sanity: f = prod (T - a_i), Res(f, g) = prod g(a_i)
    for _ in range(300):
        m = random.randint(1, 5)
        roots = [random.randrange(q) for _ in range(m)]
        f = (1,)
        for a in roots:
            f = R.mul(f, (F.neg[a], 1))
        g = R.norm([random.randrange(q) for _ in range(random.randint(1, 6))])
        if not g:
            continue
        val = 1
        for a in roots:
            val = F.mul[val][R.evaluate(g, a)]
        assert R.res(f, g) == val, (f, g)
    tot = bad = sqf = 0
    for n in range(1, N + 1):
        for f in R.monics(n):
            mu = R.mu(f)
            d = R.disc(f)
            pred = (-1) ** n * F.eta[d]
            tot += 1
            sqf += (mu != 0)
            if pred != mu:
                bad += 1
    print(f"q={q}: monic f of degree 1..{N}: {tot} polys ({sqf} squarefree), Pellet mismatches: {bad}")

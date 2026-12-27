"""Exact checks of the degradation lemma and the run-count converse.

1. For small n, m and rational p, the law of the m-trace deletion output equals
   the composition BDC(p^m) -> K, where K deletes each surviving position with
   the pattern law Bern(p)^m conditioned on not all ones.  We compare the two
   output distributions exactly for every input word.
2. Consequently the ML error of any code on the m-trace channel is at least its
   ML error on BDC(p^m).  We check this for random codes.
3. Run-count identity: sum over y of (#parents(y)-1)_+ >= sum_x r(x) - |D_1(C)|.
"""
from fractions import Fraction as Fr
from itertools import product, combinations
import random

def subseq_dist(x, p):
    """Law of x after independent deletions with probability p (exact)."""
    n = len(x)
    out = {}
    for mask in range(1 << n):
        k = bin(mask).count('1')
        pr = p ** k * (1 - p) ** (n - k)
        y = tuple(x[i] for i in range(n) if not (mask >> i) & 1)
        out[y] = out.get(y, 0) + pr
    return out

def mtrace_dist(x, p, m):
    d = subseq_dist(x, p)
    res = {(): 1}
    for _ in range(m):
        new = {}
        for t, a in res.items():
            for y, b in d.items():
                new[t + (y,)] = new.get(t + (y,), 0) + a * b
        res = new
    return res

def composed_dist(x, p, m):
    """BDC(p^m) followed by the conditioned pattern channel."""
    n = len(x)
    pm = p ** m
    pats = [pat for pat in product((0, 1), repeat=m) if not all(pat)]
    wts = {pat: p ** sum(pat) * (1 - p) ** (m - sum(pat)) / (1 - pm) for pat in pats}
    res = {}
    for mask in range(1 << n):
        k = bin(mask).count('1')
        pr = pm ** k * (1 - pm) ** (n - k)
        y = [x[i] for i in range(n) if not (mask >> i) & 1]
        # apply pattern channel to y
        dist = {tuple(() for _ in range(m)): Fr(1)}
        for letter in y:
            nd = {}
            for t, a in dist.items():
                for pat in pats:
                    t2 = tuple(t[c] + (() if pat[c] else (letter,)) for c in range(m))
                    nd[t2] = nd.get(t2, 0) + a * wts[pat]
            dist = nd
        for t, a in dist.items():
            res[t] = res.get(t, 0) + pr * a
    return res

def ml_error(code, law):
    """Average ML error of a code given law(x) -> dict output->prob."""
    tot = {}
    for x in code:
        for y, a in law(x).items():
            tot.setdefault(y, []).append(a)
    succ = sum(max(v) for v in tot.values())
    return 1 - succ / len(code)

def main():
    p = Fr(1, 5)
    for n, m in [(3, 2), (4, 2), (3, 3)]:
        for x in product((0, 1), repeat=n):
            a = mtrace_dist(x, p, m)
            b = composed_dist(x, p, m)
            keys = set(a) | set(b)
            assert all(a.get(k, 0) == b.get(k, 0) for k in keys), (x, n, m)
        print('PASS composition identity n', n, 'm', m)
    rng = random.Random(1)
    for n, m in [(4, 2), (5, 2), (4, 3)]:
        words = list(product((0, 1), repeat=n))
        for trial in range(6):
            code = rng.sample(words, rng.randint(2, len(words)))
            e_m = ml_error(code, lambda x: mtrace_dist(x, p, m))
            e_1 = ml_error(code, lambda x: subseq_dist(x, p ** m))
            assert e_m >= e_1, (code, e_m, e_1)
        print('PASS ML error comparison n', n, 'm', m)
    # run-count bound and single-deletion error formula on BDC
    for n in range(4, 11):
        words = list(product((0, 1), repeat=n))
        for trial in range(30):
            code = rng.sample(words, rng.randint(2, len(words)))
            par = {}
            runs = 0
            for x in code:
                D = {x[:i] + x[i + 1:] for i in range(n)}
                runs += len(D)
                for y in D:
                    par[y] = par.get(y, 0) + 1
            lhs = sum(c - 1 for c in par.values())
            assert lhs == runs - len(par)
            assert lhs >= runs - 2 ** (n - 1)
            # error given exactly one deletion (uniform position), ML on weights
            W = {}
            for x in code:
                for i in range(n):
                    y = x[:i] + x[i + 1:]
                    W.setdefault(y, {}).setdefault(x, 0)
                    W[y][x] += 1
            succ = sum(max(v.values()) for v in W.values())
            err = 1 - Fr(succ, n * len(code))
            assert err >= Fr(runs - 2 ** (n - 1), n * len(code))
        print('PASS run-count converse n', n)

    # Levenshtein run bound |D_j(x)| >= C(runs-j+1, j), exhaustive
    from math import comb
    for q, nmax in [(2, 10), (3, 7)]:
        for n in range(1, nmax + 1):
            for x in product(range(q), repeat=n):
                runs = 1 + sum(x[i] != x[i + 1] for i in range(n - 1))
                for j in (1, 2, 3):
                    if j > n:
                        continue
                    D = {tuple(x[i] for i in range(n) if i not in S)
                         for S in combinations(range(n), j)}
                    assert len(D) >= comb(max(runs - j + 1, 0), j), (x, j)
        print('PASS run bound q', q, 'n <=', nmax, 'j <= 3')

main()

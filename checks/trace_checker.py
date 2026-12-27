"""Independent functional verifier of the trace recovery lemma.

Standard library. Run with python -B trace_checker.py. The literal prefix strings
here are deliberate for verification. They are not the linear-time trie version.
"""
from bisect import bisect_left, bisect_right
from collections import Counter
from itertools import combinations, product
from random import Random
import json


def params(m, b, mode):
    h = (m-1)//2 if mode == 'mixed' else m-1
    w, d = 2*h+1, b*h
    L = 2*d+1
    return h, w, d, L, 2*L+b-1, 2*w+h+1


def unbordered(s):
    return all(s[:k] != s[-k:] for k in range(1, len(s)))


def good_tiles(x, m, b, mode):
    h, w, d, L, M, B = params(m, b, mode)
    return [j for j in range(M, len(x)+1, M) if unbordered(x[j-L:j])]


def premise(x, m, b, mode, marks):
    """Fail precisely if some H+1 consecutive marked slots fit too few whole good tiles."""
    h, w, d, L, M, B = params(m, b, mode)
    good = good_tiles(x, m, b, mode)
    idx = sorted(i for i, j in marks)
    return all(bisect_right(good, r+1) - bisect_left(good, l+M) > B
               for l, r in zip(idx, idx[h:]))


def vote(values):
    counts = Counter(values)
    return next((v for v, k in counts.items() if k*2 > len(values) and v is not None), None)


def recover(ys, b, mode, stats):
    m = len(ys)
    h, w, d, L, M, B = params(m, b, mode)
    first = ys[0]
    ends, z = [], 0
    while z + L <= len(first):
        if unbordered(first[z:z+L]):
            ends.append(z+L)
            z += L+b
        else:
            z += 1
    nxt = [ends[k:k+w] for k in range(0, len(ends)-w+1, w)]
    stats['full_groups'] += len(nxt)
    stats['max_full_groups'] = max(stats['max_full_groups'], len(nxt))
    prev = [((0,)*m, '')]*w

    def propose(state, z):
        if state is None:
            return
        cuts, prefix = state
        expected = z-cuts[0] if z is not None else len(first)-cuts[0]
        if expected < 0:
            return
        new, pieces = [], []
        for i, (y, a) in enumerate(zip(ys, cuts)):
            if z is None:
                e = len(y)
            elif i == 0:
                e = z
            else:
                pattern = first[z-L:z]
                lo, hi = max(a+L, a+expected-d), min(len(y), a+expected+d)
                hits = [u for u in range(lo, hi+1) if y[u-L:u] == pattern]
                assert len(hits) <= 1
                if not hits:
                    return
                e = hits[0]
            if abs((e-a)-expected) > d or e < a:
                return
            new.append(e)
            pieces.append(y[a:e])
        if mode == 'deletion':
            block = max(pieces, key=len)
        elif mode == 'insertion':
            block = min(pieces, key=len)
        else:
            block = vote(pieces)
            if block is None:
                return
        return tuple(new), prefix + block
    for group in nxt + [[None]]:
        out = []
        for end in group:
            proposed = [propose(state, end) for state in prev]
            stats['disagreements'] += int(len(set(proposed)) > 1)
            stats['failed_votes'] += int(vote(proposed) is None)
            out.append(vote(proposed))
        prev = out
    return prev[0][1] if prev[0] else None


def check(x, m, b, mode, changed, stats):
    if len(changed) > params(m,b,mode)[0]:
        assert premise(x, m, b, mode, changed)
    yy = [list(x) for _ in range(m)]
    for (i, j), out in changed.items():
        assert 0 <= len(out) <= b+1
        assert mode != 'deletion' or out in (x[i], '')
        assert mode != 'insertion' or x[i] in out
        yy[j][i] = out
    ys = [''.join(y) for y in yy]
    got = recover(ys, b, mode, stats)
    assert got == x, (x, ys, m, b, mode, changed, got)
    stats['cases'] += 1
    stats[mode] += 1
    stats['marks'] += len(changed)
    if len(changed) > params(m,b,mode)[0]:
        stats['distributed'] += 1


def words(alpha, n):
    for letters in product(alpha, repeat=n):
        yield ''.join(letters)


def choices(mode, c):
    return [s for k in range(3) for s in words('01', k)
            if (mode != 'insertion' or c in s) and
            (mode != 'deletion' or s in ('', c))]


def brute(stats):
    for mode in ['deletion', 'insertion', 'mixed']:
        for h, nmax in [(1, 8), (2, 3)]:
            m = (2*h if mode == 'mixed' else h)+1
            for n in range(nmax+1):
                for x in words('01', n):
                    for k in range(h+1):
                        for marks in combinations(product(range(n), range(m)), k):
                            for emissions in product(*(choices(mode, x[i]) for i,j in marks)):
                                check(x, m, 1, mode, dict(zip(marks, emissions)), stats)


def seams(stats):
    # Exhaustive one-mark perturbations of deterministic, anchor-heavy
    # strings. Include odd/even m, endpoints, ties and staggered anchors.
    for x in ['0011'*6, '0110'*6, '0'+'0110'*9+'1',
              '0110'*3+'0'*45+'1001'*3]:
        for m, mode in [(2,'deletion'), (2,'insertion'), (3,'mixed'), (4,'mixed')]:
            for i, j in product(range(len(x)), range(m)):
                for s in choices(mode, x[i]):
                    check(x, m, 1, mode, {(i,j): s}, stats)
    # Walk through every pair of distinct source positions with an error
    # in the anchor trace. Include simultaneous edits on different reads.
    x = '000011'*10
    for m, mode in [(3,'deletion'), (3,'insertion'), (5,'mixed')]:
        for i in range(len(x)):
            for k in range(i,len(x)):
                def change(c):
                    if mode == 'insertion':
                        return str(1-int(c))+c
                    return '' if mode == 'deletion' else str(1-int(c))*2
                for j in ([1] if i == k else [0,1]):
                    check(x,m,1,mode,{(i,0): change(x[i]), (k,j): change(x[k])},stats)


def clustered(stats):
    rng = Random(3141592)
    for mode, b, m, alpha in product(['deletion', 'insertion', 'mixed'], [1, 2, 4], range(2, 9), ['01', '0123']):
        h, w, d, L, M, B = params(m, b, mode)
        if not h:
            continue
        for trial in range(5):
            rand = lambda k: ''.join(rng.choices(alpha, k=k))
            # Alternate dense anchor opportunities and iid samples. Include
            # multiple corruptions at one source index and at the boundaries.
            x = ((rand(M-L)+'0'*(L-1)+'1')*(4*B+15)
                 if trial % 2 == 0 else rand(M*(12*B+3)))
            good = good_tiles(x, m, b, mode)
            changes = {}
            a = 0
            while a < len(x):
                cap = min(len(x)-a, 1 if trial == 2 else M)
                ids = [(a, rng.randrange(m))]
                while len(ids) < h:
                    p = (a+rng.randrange(cap), rng.randrange(m))
                    if p not in ids:
                        ids.append(p)
                for i, j in ids:
                    if mode == 'deletion':
                        value = ''
                    elif mode == 'insertion':
                        u = rng.randrange(b+1)
                        value = rand(u)+x[i]+rand(b-u)
                    else:
                        value = rng.choice(['', rand(b+1), rand(1)])
                    changes[i,j] = value
                next_ix = bisect_left(good, max(i for i,j in ids)+M) + B
                if next_ix >= len(good):
                    break
                a = good[next_ix]
                if a + M >= len(x):
                    a = len(x)-1
                    if a < good[next_ix]:
                        break
            check(x,m,b,mode,changes,stats)


if __name__ == '__main__':
    results = {}
    for f in (brute, seams, clustered):
        stats = Counter()
        f(stats)
        results[f.__name__] = dict(stats)
    print(json.dumps(results, indent=2))

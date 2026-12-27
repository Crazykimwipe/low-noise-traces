"""Search for critical families of deletion (or insertion) balls.

A family X of length-n words is critical for radius d if the whole family has
no common subsequence of length n-d, while every proper subfamily has one.
The Helly number h(q,n,d) is the largest size of a critical family.
"""
import itertools, sys
from functools import lru_cache

def subseqs(x, d):
    out = {x}
    for _ in range(d):
        out = {s[:i] + s[i+1:] for s in out for i in range(len(s))}
    return frozenset(out)

def superseqs(x, d, q):
    out = {x}
    for _ in range(d):
        out = {s[:i] + (a,) + s[i:] for s in out for i in range(len(s) + 1) for a in range(q)}
    return frozenset(out)

# simpler explicit driver because the leave-one-out list for |F|=1 is the empty
# intersection (everything); handle the first step explicitly.
def search2(q, n, d, kmax, mode='del'):
    words = list(itertools.product(range(q), repeat=n))
    if mode == 'del':
        ball = {x: subseqs(x, d) for x in words}
    else:
        ball = {x: superseqs(x, d, q) for x in words}
    inv = {}
    for x, B in ball.items():
        for z in B:
            inv.setdefault(z, []).append(x)
    index = {x: i for i, x in enumerate(words)}
    stats = {}
    examples = {}
    def meet(S, last):
        s = set()
        for z in S:
            for x in inv[z]:
                if index[x] > last:
                    s.add(x)
        return s
    def dfs(F, T, L):
        k = len(F)
        last = index[F[-1]]
        # closing word
        cand = None
        for Li in L:
            s = meet(Li, last)
            cand = s if cand is None else cand & s
            if not cand:
                break
        if cand:
            for x in cand:
                if not (ball[x] & T):
                    stats[k + 1] = stats.get(k + 1, 0) + 1
                    examples.setdefault(k + 1, F + [x])
        if k + 1 >= kmax:
            return
        for x in sorted(meet(T, last), key=lambda w: index[w]):
            B = ball[x]
            L2 = [Li & B for Li in L] + [T]
            if any(not Li for Li in L2):
                continue
            dfs(F + [x], T & B, L2)
    for x in words:
        # with one word, leave-one-out set is "everything": represent by the ball of the
        # second word when it is chosen. Handle k=1 -> choose second word explicitly.
        last = index[x]
        T = ball[x]
        # pairs: critical family of size 2 = two words with disjoint balls
        for y in words[last + 1:]:
            B = ball[y]
            if not (B & T):
                stats[2] = stats.get(2, 0) + 1
                examples.setdefault(2, [x, y])
            elif kmax > 2:
                dfs([x, y], T & B, [B, T])
    return stats, examples

if __name__ == '__main__':
    q, n, d, kmax = map(int, sys.argv[1:5])
    mode = sys.argv[5] if len(sys.argv) > 5 else 'del'
    stats, ex = search2(q, n, d, kmax, mode)
    print('q', q, 'n', n, 'd', d, 'kmax', kmax, mode, 'critical counts', dict(sorted(stats.items())))
    for k in sorted(ex):
        print(k, [''.join(map(str, w)) for w in ex[k]])

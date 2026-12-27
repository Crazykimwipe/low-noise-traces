"""Independent checks for the bounded-witness common subsequence lemma.

Standard library. This enumerates candidate languages explicitly. It does
not implement the linear-width automaton. See Lemma 5.2 of the paper.
"""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, product
from random import Random
import json


def words(n,q=2):
    return [''.join(s) for s in product('012'[:q],repeat=n)]


@lru_cache(None)
def sub(x,y):
    it=iter(y)
    return all(c in it for c in x)


@lru_cache(None)
def branch(a,b,limit,up):
    """Cover every short common supersequence, or long common subsequence."""
    if up:
        if max(len(a),len(b))>limit:
            return ()
    elif min(len(a),len(b))<limit:
        return ()
    if not a or not b:
        return (a+b if up else '',)
    if a[0]==b[0]:
        return tuple(a[0]+w for w in branch(a[1:],b[1:],limit-1,up))
    if up:
        left=[a[0]+t for t in branch(a[1:],b,limit-1,True)]
        right=[b[0]+t for t in branch(a,b[1:],limit-1,True)]
    else:
        left=list(branch(a[1:],b,limit,False))
        right=list(branch(a,b[1:],limit,False))
    return tuple(dict.fromkeys(left+right))


def works(z,x,up):
    return sub(x,z) if up else sub(z,x)


def witness(F,d,up,stats):
    from math import comb
    n=len(F[0])
    caps=[1]
    for s in range(1,d+1):
        caps.append(sum(comb(s+j,j)*caps[s-j] for j in range(1,s+1)))
    visited=[0]*(d+1)
    limit=n+d if up else n-d
    certificate={F[0]}
    def visit(z,depth):
        assert depth<=d
        a=abs(len(z)-n)
        visited[a]+=1
        assert visited[a]<=caps[a]
        stats["search_nodes"]+=1
        x=next((x for x in F if not works(z,x,up)),None)
        if x is None:
            return z
        certificate.add(x)
        children=branch(z,x,limit,up)
        assert len(children)<=4**d
        for s,num in Counter(abs(len(c)-n) for c in children).items():
            assert s>a and num<=comb(2*s-a,s-a)
        for z2 in children:
            assert (len(z2)>len(z)) if up else (len(z2)<len(z))
            ans=visit(z2,depth+1)
            if ans is not None:
                return ans
        return None
    ans=visit(F[0],0)
    assert len(certificate)<=1+sum(caps)
    return ans,certificate


def families(stats):
    rng=Random(41508)
    for n,q in [(2,3),(3,2),(4,2)]:
        V=words(n,q)
        for d,up in product([1,2],[False,True]):
            targets=words(n+d if up else n-d,q)
            via={x:sum(1<<i for i,z in enumerate(targets) if works(z,x,up)) for x in V}
            def feasible(F):
                ok=(1<<len(targets))-1
                for x in F:
                    ok &= via[x]
                return bool(ok)
            for size in range(1,len(V)+1):
                fs=(combinations(V,size) if n<=3 or size<=4
                    else (rng.sample(V,size) for _ in range(100)))
                for F in fs:
                    ans,cert=witness(F,d,up,stats)
                    stats["families"]+=1
                    if ans is None:
                        assert not feasible(cert) and not feasible(F)
                        stats["certificates"]+=1
                    else:
                        assert all(works(ans,x,up) for x in F) and feasible(F)
                        stats["found"]+=1


def emissions(x,up):
    seen={}
    choices=lambda c: ([(c,0),(c+'0',1),(c+'1',1),('0'+c,1),('1'+c,1)]
                       if up else [(c,0),('',1)])
    for seq in product(*(choices(c) for c in x)):
        s=''.join(c for c,w in seq)
        k=sum(w for c,w in seq)
        seen[s]=min(seen.get(s,k),k)
    return tuple(seen.items())


def small_traces(stats):
    for n,m,d in [(4,2,1),(3,2,2),(3,3,1)]:
        for up in [False,True]:
            obs=defaultdict(set)
            for x in words(n):
                possibilities=emissions(x,up)
                for out in product(possibilities,repeat=m):
                    if sum(k for y,k in out)<m*(d+1):
                        obs[tuple(y for y,k in out)].add(x)
            for y,F in obs.items():
                ans,_=witness(sorted(F),d,up,stats)
                assert ans is not None and all(works(ans,x,up) for x in F)
                stats["observations"]+=1
                stats["ambiguous"]+=int(len(F)>1)
                stats["max_candidates"]=max(stats["max_candidates"],len(F))


def scores(stats):
    # Every tile has length 2. Each bit of g says its tile is successful.
    # Enumerate all mark multiplicities including ties in the source index.
    M=2
    for m,n in [(2,6),(3,4)]:
        for cnt in product(range(m+1),repeat=n):
            slots=tuple(i for i,v in enumerate(cnt) for _ in range(v))
            for g in product([0,1],repeat=n//M):
                for B in [0,1,2]:
                    def ok(a,b):
                        return sum(t for i,t in enumerate(g) if a<=M*i and M*i+M-1<=b)<=B
                    @lru_cache(None)
                    def interval(i):
                        if i>=n:
                            return 0
                        return max([interval(i+1)]+[sum(cnt[i:j+1])//m+interval(j+1)
                                                    for j in range(i,n) if ok(i,j)])
                    @lru_cache(None)
                    def tuple_opt(i):
                        if i+m>len(slots):
                            return 0
                        return max([tuple_opt(i+1)]+[1+tuple_opt(j+1)
                            for j in range(i+m-1,len(slots)) if ok(slots[i],slots[j])])
                    total=0
                    latest=[]
                    for mark in slots:
                        latest.append(mark)
                        latest=latest[-m:]
                        if len(latest)==m and ok(latest[0],latest[-1]):
                            total+=1
                            latest=[]
                    assert total==tuple_opt(0)>=interval(0)
                    stats["score_tests"]+=1
                    stats["strictly_stronger"]+=int(total>interval(0))


if __name__=="__main__":
    summaries={}
    for task in [families,small_traces,scores]:
        c=Counter()
        task(c)
        summaries[task.__name__]=dict(c)
    print(json.dumps(summaries,indent=2))

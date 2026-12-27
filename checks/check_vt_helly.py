"""Independent finite checks for the differential syndrome and Helly search."""
from itertools import combinations, product
from functools import lru_cache


def syndrome(x,q):
    return sum((i+1)*((a-b)%q) for i,(a,b) in enumerate(zip(x,x[1:]+(0,))))


def test_vt():
    count=0
    for q in range(2,8):
        for n in range(2,7):
            for y in product(range(q),repeat=n-1):
                s=syndrome(y,q)
                v=y+(0,)
                w=[(a-b)%q for a,b in zip(v,v[1:])]
                seen={}
                for a in range(q):
                    for j in range(n):
                        x=y[:j]+(a,)+y[j:]
                        delta=syndrome(x,q)-s
                        r=(a-v[j])%q
                        assert delta==r+sum(w[j:])+q*j*int(j>0 and r>w[j-1])
                        assert 0<=delta<q*n and delta%q==a
                        assert seen.setdefault(delta,x)==x
                        count+=1
    print("All differential VT placements:",count)


def words(n):
    return sorted("".join(x) for x in product("01",repeat=n))


def contains(a,b):
    # Is b a subsequence of a?
    it=iter(a)
    return all(c in it for c in b)


@lru_cache(None)
def candidate_pairs(z,x,grow,budget):
    if budget<0:
        return frozenset()
    if not (z and x):
        if len(z+x)>budget:
            return frozenset()
        return frozenset([z+x if grow else ""])
    if z[0]==x[0]:
        return frozenset(z[0]+u for u in candidate_pairs(z[1:],x[1:],grow,budget))
    out=set()
    for a,b in ((z,x),(x,z)):
        for u in candidate_pairs(a[1:],b,grow,budget-1):
            out.add((a[0] if grow else "")+u)
    return frozenset(out)


def test_helly():
    count=0
    for n in range(1,4):
        base=words(n)
        for d in range(n+1):
            for grow in (False,True):
                target=words(n+d if grow else n-d)
                valid=(lambda z,x:contains(z,x)) if grow else (lambda z,x:contains(x,z))
                for length in range(1,len(base)+1):
                    for family in combinations(base,length):
                        opt=any(all(valid(z,x) for x in family) for z in target)
                        seen=set([family[0]])
                        def search(z,depth=0):
                            assert depth<=d
                            x=next((x for x in family if not valid(z,x)),None)
                            if x is None:
                                return True
                            seen.add(x)
                            options=candidate_pairs(z,x,grow,2*d)
                            assert len(options)<=4**d
                            for u in sorted(options):
                                if abs(n-len(u))<=d and search(u,depth+1):
                                    return True
                            return False
                        assert search(family[0])==opt
                        if not opt:
                            assert len(seen)<=(2,4,16,104)[d]
                            assert not any(all(valid(z,x) for x in seen) for z in target)
                        count+=1
    print("All nonempty binary families for n<=3, all d and both directions:",count)


if __name__=="__main__":
    test_vt()
    test_helly()
    print("PASS")

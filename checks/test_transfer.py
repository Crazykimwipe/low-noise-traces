"""Direct enumeration of all short feasible annotated-source languages."""
from collections import defaultdict
from itertools import product
from random import Random
from transfer import automaton,reduce_traces,rule
from vt import encode, checks, single


def subseq(a,b):
    it=iter(b)
    return all(c in it for c in a)


def outputs(x,up):
    def options(c):
        if up:return (c,c+'0',c+'1','0'+c,'1'+c)
        return (c,'')
    return {''.join(w) for w in product(*(options(c) for c in x))}


def language(graph):
    if not graph:return set()
    now={(0,'')}
    for layer,_ in graph:
        now={(j,u+c) for i,u in now for c,j in layer[i]}
    return {x for _,x in now}


def check():
    cases=amb=0
    for n,m,d in [(4,2,1),(3,2,2),(3,3,1)]:
        for up in (False,True):
            # All slots lie within a single short neighborhood.
            accepted=defaultdict(set)
            for digits in product("01",repeat=n):
                x=''.join(digits)
                for obs in product(sorted(outputs(x,up)),repeat=m):
                    if sum(abs(n-len(y)) for y in obs)<m*(d+1):accepted[obs].add(x)
            for obs,words in accepted.items():
                graph,*_=automaton(obs,n,2,d,up)
                assert language(graph)==words
                ans,_,_,_=reduce_traces(obs,n,2,d,up)
                assert ans is not None and abs(len(ans)-n)<=d
                for x in words:
                    assert subseq(x,ans) if up else subseq(ans,x)
                cases+=1
                amb+=int(len(words)>1)
            print("short",n,m,d,"insertion" if up else "deletion",len(accepted))
    print("total tuples",cases,"ambiguous",amb)
    assert reduce_traces(["00","11"],2,2,1)[0] is None


def separated():
    rng=Random(52818441)
    for up in [False,True]:
        for m,d in [(2,0),(2,1),(3,1)]:
            z=rule(m,d)
            # Explicitly good 0..01 tiles, random first half. For each
            # cluster spend <m marks except the central one which spends
            # exactly m if d=1. Gaps contain more than B whole good tiles.
            gap=z.B+4
            for repeat in range(2):
                tiles=[''.join(rng.choices("0123",k=z.L))+'0'*(z.L-1)+'1'
                       for _ in range(4*gap+2)]
                x=''.join(tiles)
                events=[set(rng.sample(range(m),(m if d and j==2 else m-1))) for j in range(5)]
                reads=[]
                for i in range(m):
                    a=list(x)
                    for j in range(5):
                        if i in events[j]:
                            k=j*gap*z.M+rng.randrange(z.L)
                            a[k]=(rng.choice("0123")+a[k] if up else "")
                    reads.append(''.join(a))
                ans,size,width,calls=reduce_traces(reads,len(x),4,d,up)
                assert ans is not None and abs(len(ans)-len(x))<=d
                assert subseq(x,ans) if up else subseq(ans,x)
                print("separated",up,m,d,len(x),size,width,calls)
    # One-deletion differential VT interface, at most three total deletions.
    n=150
    for _ in range(200):
        x=encode(n,4,''.join(rng.choices("0123",k=n-len(checks(n,4)))))
        drop=set(rng.sample(range(2*n),rng.randrange(4)))
        reads=[''.join(c for k,c in enumerate(x) if k+n*i not in drop) for i in range(2)]
        ans,*_=reduce_traces(reads,n,4,1)
        assert ans and single(ans,n,4)==x
    print("VT composition",200)


if __name__=="__main__":
    check()
    separated()


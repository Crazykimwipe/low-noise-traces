"""Independent offline finite-precision check using interval-defined languages.

A word is its base-q integer, with leading zeros implicit. Exact arbitrary
integers supply an oracle independent of the word-RAM implementation.
"""
from collections import Counter
from random import Random
import json


class Code:
    def __init__(self,q,n,holes,stats):
        self.q=q
        self.n=n
        self.power=[q**i for i in range(n+1)]
        self.T=1<<((16*q*(n+1)-1).bit_length())
        self.holes=holes
        self.size=self.power[-1]-sum(b-a for a,b in holes)
        assert self.size*n*n >= (n*n-1)*self.power[-1]
        self.stats=stats
        self.cache={}

    def count(self,u,k):
        # Prefix u of length k defines an integer interval of length q^(n-k).
        length=self.power[self.n-k]
        left=u*length
        return length-sum(max(0,min(b,left+length)-max(a,left)) for a,b in self.holes)

    def weights(self,u,k):
        key=(u,k)
        if key in self.cache:
            return self.cache[key]
        parent=self.count(u,k)
        assert parent>0
        children=[self.count(u*self.q+j,k+1) for j in range(self.q)]
        assert sum(children)==parent
        w=[x*(self.T+2*self.q)//parent for x in children]
        assert sum(w)>=self.T+self.q
        self.stats["tiny_children"]+=sum(x!=0 and t==0 for x,t in zip(children,w))
        if self.n<=14:
            self.cache[key]=w
        return w

    def step(self,R,u,k):
        d,p=0,1
        while R<self.T:
            R*=self.q
            d+=1
            p*=self.q
        assert self.T<=R<self.q*self.T and p<=self.q*self.T
        self.stats["steps"]+=1
        self.stats["zero_refill"]+=int(d==0)
        end=0
        intervals=[]
        for w in self.weights(u,k):
            length=R*w//self.T
            cut=min(R,end+length)
            self.stats["clippings"]+=int(length>0 and end<R<end+length)
            intervals.append((end,cut-end))
            end=cut
        assert end==R
        return d,p,intervals

    def encode(self,value):
        R,word,state,used=1,0,0,0
        for j in range(self.n):
            d,p,intervals=self.step(R,word,j)
            got=max(0,min(d,self.n-1-used))
            f=value//self.power[max(0,self.n-1-used-got)]%self.power[got]
            state=state*p+f*(self.q**(d-got))
            used+=d
            a=next(t for t,(lo,length) in enumerate(intervals) if lo<=state<lo+length)
            lo,R=intervals[a]
            state-=lo
            assert 0<=state<R
            word=word*self.q+a
        assert used>=self.n and 0<R<self.q**(used-self.n+1) and self.count(word,self.n)==1
        return word

    def inverse(self,word):
        R,u,k=1,0,0
        data=[]
        for j in range(self.n):
            d,p,intervals=self.step(R,u,j)
            s=word//self.power[self.n-1-j]%self.q
            lo,R=intervals[s]
            if not R:
                return None
            data.append((d,p,lo))
            u=u*self.q+s
            k+=d
        assert 0<R<self.q**(k-self.n+1) and k>=self.n
        # Compute Z by two independent formulas. One is a full-integer
        # recurrence and the other a reverse walk over bounded states.
        Z=0
        for _,p,a in data:
            Z=Z*p+a
        low=0
        suffix=False
        retained=[]
        live=k
        for d,p,a in reversed(data):
            low,digits=divmod(low+a,p)
            kept=max(0,min(d,self.n-1-live+d))
            live-=d
            if kept:
                kept_digits,drop=divmod(digits,self.q**(d-kept))
                retained.append((kept,kept_digits))
                suffix |= drop!=0
            else:
                suffix |= digits!=0
        assert low==0 and live==0
        m=0
        for d,f in reversed(retained):
            m=m*(self.q**d)+f
        m+=int(suffix)
        gap=self.q**(k-self.n+1)
        assert m==(Z+gap-1)//gap
        result=(m if m<self.power[-2] and self.encode(m)==word else None)
        assert (result is not None)==(Z<=m*gap<Z+R)
        return result


def check():
    rng=Random(913265)
    stats=Counter()
    for q,n in [(2,2),(2,5),(2,8),(2,10),(3,6),(4,5),(7,4),(2,65),(3,71),(7,70)]:
        cap=q**n//n**2
        h=0
        while q**(n-h)>cap:
            h+=1
        size=q**(n-h)
        for holes in [[],[(1,size)],[(q**n-size,q**n-1)],[(q**n//3,q**n//3+cap)]]:
            c=Code(q,n,holes,stats)
            stats["languages"]+=1
            if n<=10:
                pairs={c.encode(m):m for m in range(q**(n-1))}
                assert len(pairs)==q**(n-1)
                for w in range(q**n):
                    assert c.inverse(w)==pairs.get(w)
                    stats["all_outputs"]+=1
                stats["all_messages"]+=len(pairs)
            else:
                tests=[0,1,q**(n-1)-1]+[rng.randrange(q**(n-1)) for j in range(13)]
                for m in tests:
                    assert c.inverse(c.encode(m))==m
                    stats["large_roundtrips"]+=1
                for w in [0,1,q**n-1]:
                    c.inverse(w)
    assert stats["tiny_children"] and stats["zero_refill"] and stats["clippings"]
    return dict(stats)


if __name__=="__main__":
    print(json.dumps(check(),indent=2))

"""Finite enumerative one-symbol encoder for the low-noise trace theorem.

The default uses a single enumerated block. The caller can choose a smaller
number of complete tiles per block to exercise the streaming carry. Only
the last L symbols of a tile determine whether its end is an anchor.
"""
from bisect import bisect_left
from functools import lru_cache
from itertools import product
from trace import parameters, aperiodic


def digits(z,n,q):
    out=["0"]*n
    for i in range(n-1,-1,-1):
        z,u=divmod(z,q)
        out[i]=str(u)
    if z:raise ValueError("out of range")
    return "".join(out)


class Shaper:
    def __init__(self, n, q, m, model, b=1, block_tiles=None):
        self.n,self.q=n,q
        h,self.W,d,self.L=parameters(m,model,b)
        self.M=2*self.L+b-1
        self.r=h+1
        if not (2<=q<=4 and h>=1 and n>=self.M and q**self.L<=2**17):
            raise ValueError("use 2..4 digits, H>=1, n>=M and q^L<=131072 in the demo")
        self.s=n//self.M if block_tiles is None else block_tiles
        if not (1<=self.s<=min(300,n//self.M)):
            raise ValueError("use between 1 and 300 complete tiles per block")
        self.a=self.M*self.s
        self.blocks=n//self.a
        self.Q=q**self.a
        self.S=q**self.L
        self.good,self.bad=[],[]
        for i in range(self.S):
            (self.good if aperiodic(digits(i,self.L,q),2*d) else self.bad).append(i)
        ng=q**(self.M-self.L)*len(self.good)
        nb=q**self.M-ng

        @lru_cache(None)
        def count(t,u,z):
            # z is remaining budget, u the number of preceding consecutive bad tiles.
            if z<0:return 0
            if t==0:return 1
            if (t+u)**self.r-u**self.r<=z:
                return q**(self.M*t)
            return ng*count(t-1,0,z)+nb*count(t-1,u+1,z-(u+1)**self.r+u**self.r)
        self.count=count
        self.ng=ng

        def fits(z):
            G=count(self.s,0,z)
            if G==0:return False
            c=self.Q//q-1
            for _ in range(self.blocks-1):
                c=((c+1)*self.Q-1)//G
                if c>=G:return False
            return c<G
        hi=0
        while not fits(hi):
            hi=min(self.s**self.r,max(1,2*hi))
        lo=-1
        while hi-lo>1:
            mid=(hi+lo)//2
            if fits(mid):hi=mid
            else:lo=mid
        self.budget=hi
        self.G=count(self.s,0,self.budget)
        self.suffix=n-self.a*self.blocks

    def unrank(self,v):
        if not 0<=v<self.G:raise ValueError("rank")
        q,M,L,r=self.q,self.M,self.L,self.r
        out=[]
        u,z=0,self.budget
        for t in reversed(range(self.s)):
            good_count=self.count(t,0,z)
            if v<self.ng*good_count:
                idx,v=divmod(v,good_count)
                group=self.good
                u=0
            else:
                v-=self.ng*good_count
                z-=(u+1)**r-u**r
                u+=1
                idx,v=divmod(v,self.count(t,u,z))
                group=self.bad
            head,tail=divmod(idx,len(group))
            out.append(digits(head,M-L,q)+digits(group[tail],L,q))
        assert v==0
        return "".join(out)

    def rank(self,word):
        if len(word)!=self.a:raise ValueError("block size")
        v=u=0
        z=self.budget
        for j in range(self.s):
            t=self.s-1-j
            head,tail=divmod(int(word[j*self.M:(j+1)*self.M],self.q),self.S)
            group=self.good
            k=bisect_left(group,tail)
            if k<len(group) and group[k]==tail:
                u=0
            else:
                v+=self.ng*self.count(t,0,z)
                z-=(u+1)**self.r-u**self.r
                if z<0:raise ValueError("tile budget exceeded")
                u+=1
                group=self.bad
                k=bisect_left(group,tail)
            v+=(head*len(group)+k)*self.count(t,u,z)
        return v

    def encode(self,u):
        if len(u)!=self.n-1 or not set(u)<=set("0123"[:self.q]):raise ValueError("message")
        x=int(u[:self.a-1],self.q)
        blocks=[]
        for i in range(self.blocks-1):
            j=self.a-1+i*self.a
            v=int(u[j:j+self.a],self.q)
            x,rank=divmod(x*self.Q+v,self.G)
            blocks.append(self.unrank(rank))
        blocks.append(self.unrank(x))
        return "".join(blocks)+u[self.a*self.blocks-1:]

    def inverse(self,x):
        if len(x)!=self.n or not set(x)<=set("0123"[:self.q]):raise ValueError("word")
        ranks=[self.rank(x[i*self.a:(i+1)*self.a]) for i in range(self.blocks)]
        carry=ranks.pop()
        out=[]
        for rank in reversed(ranks):
            carry,v=divmod(carry*self.G+rank,self.Q)
            out.append(digits(v,self.a,self.q))
        return digits(carry,self.a-1,self.q)+"".join(reversed(out))+x[self.a*self.blocks:]


if __name__=="__main__":
    from random import Random
    from trace import recover
    rng=Random(721)
    a=Shaper(12,2,2,"deletion")
    for j in range(a.G):
        assert a.rank(a.unrank(j))==j
    for u in product("01", repeat=11):
        m="".join(u)
        assert a.inverse(a.encode(m))==m
    print("exhaustive binary 12, ranks",a.G,"messages",2048)
    for n,q,c,model,s in [(150,4,2,"deletion",None),(150,4,3,"deletion",None),
                         (150,4,3,"mixed",None),(150,4,5,"mixed",None),
                         (240,2,3,"mixed",10),(549,4,3,"deletion",9)]:
        a=Shaper(n,q,c,model,block_tiles=s)
        trials=300
        for _ in range(trials):
            u="".join(rng.choices("0123"[:q],k=n-1))
            x=a.encode(u)
            assert len(x)==n and a.inverse(x)==u
            i=rng.randrange(n)
            y=[x[:i]+x[i+1:]]+[x]*(c-1)
            assert a.inverse(recover(y,model))==u
        print(n,q,c,model,"tiles/block",a.s,"blocks",a.blocks,"budget",a.budget,
              "allowed fraction",round(a.G/a.Q,5),"trials",trials)

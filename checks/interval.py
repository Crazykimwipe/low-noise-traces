"""One-symbol finite-precision distribution matcher for the trace experiment.

The actual word-RAM theorem is in trace-linear.tex. This reference uses Python
integers to build the within-block count tables. After training, each transition
is driven by small integers. Only the proof's digital channel is modelled.
"""
from functools import lru_cache
from bisect import bisect_left
from itertools import product
from random import Random
from shaping import Shaper, digits


class Interval:
    def __init__(self, n, q, m, model, b=1, block_tiles=None, prefix=0):
        a=self.a=Shaper(n,q,m,model,b,block_tiles)
        self.n,self.q=n,q
        if not 0<=prefix<=n:raise ValueError("prefix")
        self.prefix=prefix
        self.input_length=n if prefix else n-1
        self.remaining=self.input_length-prefix
        self.A=q**prefix if prefix else 1
        self.initial=self.A-1 if prefix else 1
        self.alphabet="0123"[:q]
        # Union bound over full blocks. Exp(1/8) < 8/7.
        def enough(z):
            g=a.count(a.s,0,z)
            if prefix:return 4*self.A*a.blocks*(a.Q-g)<=a.Q
            return 7*q*(a.Q-a.blocks*(a.Q-g)) > 8*a.Q
        lo,hi=-1,a.s**a.r
        while hi-lo>1:
            j=(lo+hi)//2
            if enough(j): hi=j
            else: lo=j
        self.budget=hi
        a.budget=hi
        a.G=a.count(a.s,0,hi)
        self.T=T=1<<(16*q*(n+1)*self.A-1).bit_length()
        self.pow=[1]
        while self.pow[-1]<T:
            self.pow.append(self.pow[-1]*q)
        self.unif=((T+2*q)//q,)*q

        # Cache only states at the last L digits of a tile. All other
        # positions are uniform and excluded from this table.
        @lru_cache(None)
        def weights(t,u,z,w,h):
            # t whole tiles after this one, prefix w of length h so far
            good=a.count(t,0,z)
            bad=a.count(t,u+1,z-(u+1)**a.r+u**a.r)
            rem=q**(a.L-h-1)
            masses=[]
            i0=w*q*rem
            k=bisect_left(a.good,i0)
            for j in range(q):
                k1=bisect_left(a.good,i0+(j+1)*rem)
                masses.append((k1-k)*good+(rem-k1+k)*bad)
                k=k1
            den=sum(masses)
            if den==0:raise ValueError("empty prefix")
            return tuple((T+2*q)*g//den for g in masses)
        self.weights=weights

    def _walk(self, message=None, word=None):
        a,n,q,T=self.a,self.n,self.q,self.T
        forward=message is not None
        s=message if forward else word
        if len(s)!=(self.input_length if forward else n) or not set(s)<=set(self.alphabet):
            raise ValueError("length or alphabet")
        k=0
        R=self.initial
        value=0
        if forward and self.prefix:
            value=int(message[:self.prefix],q)
            if value>=R:raise ValueError("reserved prefix")
            message=message[self.prefix:]
        record=[]
        out=[]
        u=w=0
        z=self.budget
        for i in range(n):
            j=i%a.a
            h=j%a.M-(a.M-a.L)
            in_window=i<n-a.suffix and h>=0
            if j==0: u,z=0,self.budget
            if in_window:
                if h==0:w=0
                weights=self.weights(a.s-1-j//a.M,u,z,w,h)
            else:
                weights=self.unif
            d=0
            while R*self.pow[d]<T:d+=1
            if forward:
                used=max(0,min(self.remaining-k,d))
                if used:
                    value=value*self.pow[used]+int(message[k:k+used],q)
                value*=self.pow[d-used]
            k+=d
            R*=self.pow[d]
            assert T<=R<q*T
            left=0
            choice=None if forward else int(word[i])
            for ch,weight in enumerate(weights):
                right=min(R,left+R*weight//T)
                if (left<=value<right if forward else choice==ch):
                    if left==right:raise ValueError("empty interval")
                    if forward:
                        value-=left
                        out.append(self.alphabet[ch])
                    else:
                        record.append((left,d))
                    R=right-left
                    break
                left=right
            else:
                raise ArithmeticError("incomplete partition")
            if in_window:
                w=w*q+ch
                if h+1==a.L:
                    idx=bisect_left(a.good,w)
                    if idx<len(a.good) and a.good[idx]==w:
                        u=0
                    else:
                        z-=(u+1)**a.r-u**a.r
                        u+=1
                        assert z>=0
        assert k>self.remaining
        if forward:return ''.join(out)
        return record,k,R

    def encode(self,message):
        return self._walk(message=message)

    def inverse(self,word):
        record,k,R=self._walk(word=word)
        z=0
        increment=False
        groups=[]
        for left,d in reversed(record):
            z,g=divmod(z+left,self.pow[d])
            drop=min(d,max(0,k-self.remaining))
            v,tail=divmod(g,self.pow[drop])
            if tail:increment=True
            if d>drop: groups.append(digits(v,d-drop,self.q))
            k-=d
        assert k==0 and 0<=z<self.initial
        msg=list(digits(z,self.prefix,self.q)+''.join(reversed(groups)))
        if increment:
            for i in range(self.input_length-1,-1,-1):
                if int(msg[i])+1==self.q:msg[i]='0'
                else:
                    msg[i]=str(int(msg[i])+1)
                    break
            else:raise ValueError("overflow")
        candidate=''.join(msg)
        if self.encode(candidate)!=word:raise ValueError("not in image")
        return candidate


def self_test():
    rng=Random(534971)
    for n,q,s in [(6,2,1),(6,3,1),(6,4,1),(12,2,2),(13,2,1)]:
        t=Interval(n,q,2,"deletion",block_tiles=s)
        image={}
        for seq in product(t.alphabet,repeat=n-1):
            u=''.join(seq)
            x=t.encode(u)
            assert x not in image
            image[x]=u
        for seq in product(t.alphabet,repeat=n):
            x=''.join(seq)
            try:u=t.inverse(x)
            except ValueError:u=None
            assert u==image.get(x)
        print("exhaustive",n,q,s,len(image),"inputs",q**n,"outputs")
    paths=zero=partial=0
    for n,q,c,model,s in [(150,4,2,"deletion",None),(150,4,3,"deletion",None),
                          (150,4,3,"mixed",None),(150,4,5,"mixed",None),
                          (240,2,3,"mixed",10),(549,4,3,"deletion",9),
                          (1033,3,3,"mixed",7),(2101,2,2,"insertion",14)]:
        t=Interval(n,q,c,model,block_tiles=s)
        a=t.a
        for z in range(100):
            u=(str(z)*(n-1) if z<q else ''.join(rng.choices(t.alphabet,k=n-1)))
            x=t.encode(u)
            assert t.inverse(x)==u
            for i in range(a.blocks):
                block=x[i*a.a:(i+1)*a.a]
                assert a.unrank(a.rank(block))==block
            # Independent large-integer endpoint calculation (test only).
            arr,k,R=t._walk(word=x)
            Z=h=0
            for l,d in arr:
                Z=Z*q**d+l
                zero+=int(d==0)
                partial+=int(h<n-1<h+d)
                h+=d
            P=q**(k-n+1)
            assert h==k and R<P and Z<=int(u,q)*P<Z+R
            paths+=1
        print("random + extremes",n,q,c,model,"blocks",a.blocks,"budget",t.budget,
              "allowed/block",round(a.G/a.Q,5),"T",t.T)
    print("paths",paths,"zero refills",zero,"straddles",partial)
    dense=refill=omitted=0
    for n,q,prefix,s in [(6,2,1,1),(6,3,2,1),(6,4,1,1),(12,2,3,2),(12,2,12,1),
                         (150,4,2,25),(240,2,4,10),(2161,3,7,30)]:
        t=Interval(n,q,2,"deletion",block_tiles=s,prefix=prefix)
        M=t.initial*q**t.remaining
        seen=set()
        messages=range(M) if n<=12 else [0,M-1]+[rng.randrange(M) for _ in range(100)]
        for i in messages:
            u=digits(i,n,q)
            x=t.encode(u)
            assert t.inverse(x)==u
            if n<=12:
                assert x not in seen
                seen.add(x)
            arr,k,R=t._walk(word=x)
            Z=h=0
            for l,d in arr:
                Z=Z*q**d+l
                refill+=int(h<t.remaining<h+d)
                h+=d
            P=q**(k-t.remaining)
            assert h==k and R<P and Z<=i*P<Z+R
            dense+=1
        if n<=12:
            for u in product(t.alphabet,repeat=n):
                x=''.join(u)
                try:msg=t.inverse(x)
                except ValueError:msg=None
                assert (msg is not None)==(x in seen)
                omitted+=int(msg is None)
        print("dense",n,q,prefix,"blocks",t.a.blocks,"budget",t.budget,"tested",len(messages))
    print("dense paths",dense,"unused short words",omitted,"straddles",refill)


if __name__=="__main__":
    self_test()

"""Differential VT interface used in the single deletion test."""
def checks(n,q):
    if n<=0 or not 2<=q<=4: raise ValueError("need n>0, q in 2..4")
    i=1
    pos=[]
    while i<n:
        pos.append(i)
        i*=q
    return pos+[n]


def difference(word,q):
    w=list(map(int,word))
    if not w or any(x>=q for x in w):raise ValueError("alphabet")
    return [(a-b)%q for a,b in zip(w,w[1:]+[0])]


def syndrome(word,q):
    return sum(i*c for i,c in enumerate(difference(word,q),1))%(q*len(word))


def encode(n,q,msg,target=0):
    pos=checks(n,q)
    if len(msg)!=n-len(pos) or not set(msg)<=set("0123"[:q]):
        raise ValueError("length or alphabet")
    free=iter(map(int,msg))
    reserved=set(pos)
    z=[0 if i in reserved else next(free) for i in range(1,n+1)]
    rem=(target-sum(i*c for i,c in enumerate(z,1)))%(q*n)
    z[-1],rem=divmod(rem,n)
    for i in pos[:-1]:
        rem,z[i-1]=divmod(rem,q)
    assert rem==0
    for i in range(n-2,-1,-1):
        z[i]=(z[i]+z[i+1])%q
    return ''.join(map(str,z))


def payload(word,q,target=0):
    n=len(word)
    reserved=set(checks(n,q))
    u=''.join(str(c) for i,c in enumerate(difference(word,q),1) if i not in reserved)
    if encode(n,q,u,target)!=word:raise ValueError("outside the encoder image")
    return u


def single(y,n,q,target=0):
    """Insert the missing symbol using the syndrome increment formula."""
    if len(y)==n:return y if syndrome(y,q)==target%(q*n) else None
    if len(y)!=n-1:return None
    z=difference(y,q) if y else []
    sy=sum(i*c for i,c in enumerate(z,1))
    delta=(target-sy)%(q*n)
    a=delta%q
    tail=sum(z)
    for i,c in enumerate(list(map(int,y))+[0]):
        r=(a-c)%q
        if tail+r+(i*q if i and r>z[i-1] else 0)==delta:
            return y[:i]+str(a)+y[i:]
        if i<len(z):tail-=z[i]
    return None

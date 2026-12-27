"""Exhaustive and randomized attacks on the deterministic premise."""
from itertools import product
from random import Random
from trace import recover, sufficient, Stats, parameters


def simulate(x, m, marked, model, rng, b):
    reads = []
    for i in range(m):
        out = []
        for j,a in enumerate(x):
            if j not in marked[i]:
                out.append(a)
                continue
            if model == "deletion":
                continue
            if model == "insertion":
                k = rng.randint(1,b)
                v = [rng.choice("0123") for _ in range(k)]
                v.insert(rng.randrange(k+1),a)
                out.extend(v)
            else:
                out.extend(rng.choice("0123") for _ in range(rng.randrange(b+2)))
        reads.append("".join(out))
    return reads


def verify(x, reads, flags, model, b=1):
    assert sufficient(x,flags,model,b)
    stats=Stats()
    ans=recover(reads,model,b,stats)
    assert ans==x,(x,ans,reads,flags,model,b)
    return stats.groups


def tests():
    count = many = 0
    for n in range(1,8):
        for t in product("01",repeat=n):
            x="".join(t)
            for j in range(n):
                for model, replacements in [
                    ("deletion",[""]),
                    ("insertion",[x[j]+a for a in "01"]+[a+x[j] for a in "01"]),
                    ("mixed",["","0","1","00","01","10","11"])]:
                    m=3 if model=="mixed" else 2
                    for repl in set(replacements):
                        for k in range(m):
                            reads=[x]*m
                            flags=[set() for _ in range(m)]
                            flags[k].add(j)
                            reads[k]=x[:j]+repl+x[j+1:]
                            verify(x,reads,flags,model)
                            count+=1
    print("short single-flag cases",count,flush=True)
    rng=Random(817)
    for i in range(1000):
        model=["deletion","insertion","mixed"][i%3]
        m=rng.choice([3,5,6]) if model=="mixed" else rng.choice([2,3,4])
        b=rng.choice([1,1,2,3])
        h,w,d,L=parameters(m,model,b)
        size=2*L+b
        step=(2*w+h+7)*size*6
        n=step*2+size*4+1
        alphabet=rng.choice(["01","0123"])
        x="".join(rng.choices(alphabet,k=n))
        marks=[set() for _ in range(m)]
        # Adversarial clusters in each of three well-separated regions.
        for center in (0, step, 2*step):
            pairs=rng.sample([(u,v+center) for u in range(m) for v in range(3*size)],h)
            for u,j in pairs:marks[u].add(j)
        if not sufficient(x,marks,model,b):
            continue
        reads=simulate(x,m,marks,model,rng,b)
        g=verify(x,reads,marks,model,b)
        many+=g>1
    print("multi-cluster premise cases with >1 full group",many,flush=True)
    assert many>=800
    # If two traces both lose the first letter, successful agreement
    # on a shorter word is not a certificate.
    assert recover(["110","110"],"deletion")=="110"
    assert not sufficient("0110",[{0},{0}],"deletion")
    print("outside-premise undetected failure confirmed")


if __name__=="__main__":
    tests()

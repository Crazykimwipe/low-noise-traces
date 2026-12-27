"""Digital held-out trace study. The deterministic variants are fixed in advance.

Usage: python trace_bench.py DIRECTORY. Runs use only the standard library.
"""
import csv
from collections import defaultdict
from itertools import product
from pathlib import Path
from random import Random
import statistics, sys, time
from trace import recover, sufficient, bma


def two_scs(a, b, n):
    """Lexicographically first shortest common supersequence with length <= n.

    A shortest solution exists for a deletion pair with known source length.
    Restrict DP to cells with drift between -(n-len(a)) and n-len(b).
    """
    # At cursor i in a and j in b, i-j in [-(n-len(a)), n-len(b)].
    lo,hi = -(n-len(a)), n-len(b)
    A,B=len(a),len(b)
    nxt={}
    go={}
    for i in range(A,-1,-1):
        cur={}
        for j in range(min(B,i-lo),max(0,i-hi)-1,-1):
            if i==A or j==B:
                cur[j]=A-i+B-j
            elif a[i]==b[j]:
                cur[j]=1+nxt.get(j+1,n+1)
            else:
                cost1=nxt.get(j,n+1)
                cost2=cur.get(j+1,n+1)
                cur[j]=1+min(cost1,cost2)
                go[i,j]=(cost1,a[i])<(cost2,b[j])
        nxt=cur
    if nxt.get(0,n+1)>n:return None
    i=j=0
    out=[]
    while i<A and j<B:
        if a[i]==b[j]:
            out.append(a[i])
            i+=1
            j+=1
        elif go[i,j]:
            out.append(a[i])
            i+=1
        else:
            out.append(b[j])
            j+=1
    return "".join(out)+a[i:]+b[j:]


def check_scs():
    # Brute dictionary ordered first by length and then by dictionary order.
    def subseq(x,y):
        it=iter(y)
        return all(a in it for a in x)
    words=["".join(s) for n in range(6) for s in product("01",repeat=n)]
    for a,b in product(words,repeat=2):
        expected=next((w for w in words if subseq(a,w) and subseq(b,w)),None)
        assert expected==two_scs(a,b,5),(a,b,expected,two_scs(a,b,5))


def channel(n,q,m,p,model,rng):
    letters="0123"[:q]
    x="".join(rng.choices(letters,k=n))
    reads=[]
    flags=[]
    for _ in range(m):
        a=[]
        pos=[]
        for j,c in enumerate(x):
            if rng.random()>=p:
                a.append(c)
                continue
            pos.append(j)
            event=model if model!="mixed" else rng.choice(("deletion","insertion","sub"))
            if event=="insertion":
                a.extend([rng.choice(letters),c])
            elif event=="sub":
                a.append(rng.choice(letters.replace(c,"")))
        flags.append(pos)
        reads.append("".join(a))
    return x,reads,flags


def plan():
    for n,q,m,model,pvals,count in [
        (150,4,2,"deletion",[.002,.005,.01,.02],400),
        (150,4,3,"deletion",[.002,.005,.01,.02],400),
        (150,4,2,"insertion",[.002,.005,.01,.02],400),
        (150,4,3,"mixed",[.002,.005,.01,.02],400),
        (150,4,5,"mixed",[.002,.005,.01,.02],400),
        (1024,2,2,"deletion",[.0005,.001,.002],120),
        (1024,2,3,"deletion",[.001,.002,.005],120),
        (1024,2,3,"mixed",[.0005,.001,.002],120),
    ]:
        for p in pvals:
            yield n,q,m,model,p,count


def benchmark(out):
    check_scs()
    start=time.monotonic()
    with (out/"traces.csv").open("w",encoding="utf8",newline="") as f:
        csvout=csv.writer(f)
        csvout.writerow("n q m model p seed trial marks premise method result elapsed_ns".split())
        for group,(n,q,m,model,p,trials) in enumerate(plan()):
            for i in range(trials):
                seed=810006+jump(group,i)
                x,reads,flags=channel(n,q,m,p,model,Random(seed))
                good=sufficient(x,flags,model)
                methods=["anchors"]
                if model=="deletion":
                    methods.append("bma")
                    if m==2:
                        methods.append("scs")
                cut=i%len(methods)
                for method in methods[cut:]+methods[:cut]:
                    t=time.perf_counter_ns()
                    if method=="anchors":
                        y=recover(reads, model)
                    elif method=="bma":
                        y=bma(reads,n)
                    else:
                        y=two_scs(*reads,n)
                    elapsed=time.perf_counter_ns()-t
                    if good and method=="anchors":
                        assert y==x
                    state=("correct" if y==x else "erasure" if y is None else
                           "wronglength" if len(y)!=n else "substitute")
                    csvout.writerow([n,q,m,model,p,seed,i,sum(map(len,flags)),int(good),method,state,elapsed])
            f.flush()
            print(n,q,m,model,p,trials,round(time.monotonic()-start,1),flush=True)


def jump(group,i):
    return group*10000+i


def tables(out):
    groups=defaultdict(lambda:defaultdict(list))
    with (out/"traces.csv").open(encoding="utf8") as f:
        for row in csv.DictReader(f):
            key=tuple(row[x] for x in ("n","q","m","model","p"))
            groups[key][row["method"]].append(row)
    text=["# Exact reconstruction of a random digital word", "",
          "Absolute counts of trials. A length mismatch can be rejected when n is known. The same-length wrong column counts undetected errors if only length is checked. BMA is a deletion-only next-symbol vote with fixed first-seen tie resolution. SCS is the lexicographically first shortest common supersequence of the deletion pair with an n-based diagonal band. Neither baseline is maximum likelihood. Times are medians from Python, in milliseconds.", "",
          "|n|q|m|channel|p|trials|premise|correct|erased|wrong length|same-length wrong|BMA correct|SCS correct|ms anchors / BMA / SCS|",
          "|--:|--:|--:|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|"]
    for group,by in groups.items():
        a=by["anchors"]
        counts=[sum(int(row["premise"]) for row in a)]
        counts.extend(sum(row["result"]==cat for row in a) for cat in ("correct","erasure","wronglength","substitute"))
        assert sum(counts[1:])==len(a)
        comp=[str(sum(r["result"]=="correct" for r in by[what])) if what in by else "-" for what in ("bma","scs")]
        times=[f"{statistics.median(int(r['elapsed_ns']) for r in by[what])/1e6:.3f}" if what in by else "-" for what in ("anchors","bma","scs")]
        text.append("|"+"|".join((*group,str(len(a)),*map(str,counts),*comp," / ".join(times)))+"|")
    (out/"traces.md").write_text("\n".join(text)+"\n",encoding="utf8")
    print("\n".join(text))


if __name__=="__main__":
    folder=Path(sys.argv[1])
    folder.mkdir(exist_ok=True,parents=True)
    if "--tables-only" not in sys.argv:
        benchmark(folder)
    tables(folder)

"""Linear-time worst-case-error reduction for one-sided unit noise.

See trace-transfer.tex and trace-helly.tex. This direct reference implementation
uses a sparse reachable-state graph and language witness search. Graph size
constants can be large. Optional node_cap raises rather than returning a guess.
"""
from itertools import product
from dataclasses import dataclass
from trace import aperiodic


@dataclass(frozen=True)
class Rule:
    m:int
    d:int
    H:int
    W:int
    L:int
    M:int
    B:int


def rule(m,d):
    if m<2 or d<0:raise ValueError("copies or budget")
    from math import comb
    nodes=[1]
    for s in range(1,d+1):
        nodes.append(sum(comb(s+j,j)*nodes[s-j] for j in range(1,s+1)))
    K=1+sum(nodes)
    H=m*(d+1)-1
    W=K*H+1
    L=2*H+1
    return Rule(m,d,H,W,L,2*L,2*W+H+1)


def advance(state,marks,ch,i,z):
    used,ages,tail=state
    for _ in range(marks):
        if len(ages)==z.m-1:
            used+=1
            if used>z.d:return None
            ages=()
        else:
            ages=ages+(-1,)
    if i%z.M>=z.M-z.L:tail+=ch
    if (i+1)%z.M==0:
        good=int(aperiodic(tail,2*z.H))
        ages=tuple(0 if a<0 else a+good for a in ages if a+good<=z.B)
        tail=""
    return used,ages,tail


def automaton(reads,n,q,d,up=False,node_cap=None):
    z=rule(len(reads),d)
    alph="0123"[:q]
    sizes=tuple(map(len,reads))
    if n<1 or not 2<=q<=4 or any(set(w)-set(alph) for w in reads):
        raise ValueError("parameters or alphabet")
    if any(not(n<=b<=2*n if up else b<=n) for b in sizes):return [],0,0
    cur={((0,)*z.m,(0,(),"")):0}
    graph=[]
    size=peak=0
    for i in range(n):
        layer=[[] for _ in cur]
        nxt={}
        size+=len(cur)
        if node_cap is not None and size>node_cap:raise MemoryError("node cap")
        peak=max(peak,len(cur))
        for (pos,st),src in cur.items():
            if up:
                letters=sorted(set(reads[0][pos[0]:pos[0]+2]))
            else:letters=alph
            for ch in letters:
                choices=[]
                for j,w in zip(pos,reads):
                    options=[]
                    if j<len(w) and w[j]==ch:options.append(1)
                    if not up:options.append(0)
                    elif j+2<=len(w) and ch in w[j:j+2]:options.append(2)
                    rem=n-1-i
                    choices.append([a for a in options if (rem if up else 0)<=len(w)-j-a<=(2 if up else 1)*rem])
                    if not choices[-1]:break
                if len(choices)<z.m or not choices[-1]:continue
                for lengths in product(*choices):
                    adv=advance(st,z.m-lengths.count(1),ch,i,z)
                    if adv is None:continue
                    new=tuple(j+a for j,a in zip(pos,lengths)),adv
                    dst=nxt.setdefault(new,len(nxt))
                    layer[src].append((ch,dst))
        if not nxt:return [],size,peak
        graph.append((layer,len(nxt)))
        cur=nxt
    return graph,size+len(cur),peak


def find(graph,z,up,q):
    """Return a path failing comparison to z, or None. z=None selects any."""
    if not graph:return None
    anyword=z is None
    if anyword:z=""
    size=len(z)
    if up and not anyword:
        table=[None]*(size+1)
        table[-1]=[size+1]*q
        for j in range(size-1,-1,-1):
            row=table[j+1].copy()
            row[int(z[j])]=j+1
            table[j]=row
    values=[0]
    back=[]
    for layer,width in graph:
        nxt=[None]*width
        parents=[None]*width
        for i,arcs in enumerate(layer):
            old=values[i]
            if old is None:continue
            for c,k in arcs:
                if anyword:v=0
                elif up:v=table[old][int(c)] if old<=size else old
                else:v=old+int(old<size and z[old]==c)
                if nxt[k] is None or (v>nxt[k] if up else v<nxt[k]):
                    nxt[k]=v
                    parents[k]=(i,c)
        back.append(parents)
        values=nxt
    for i,v in enumerate(values):
        if v is not None and (anyword or (v>size if up else v<size)):
            out=[]
            for layer in reversed(back):
                i,c=layer[i]
                out.append(c)
            return ''.join(reversed(out))
    return None


def covers(z,x,up,d,n):
    """At most 4**d branches. Only mismatching heads copy the output."""
    stack=[(0,0,0,[])]
    while stack:
        a,b,h,out=stack.pop()
        while a<len(z) and b<len(x) and z[a]==x[b]:
            out.append(z[a])
            a+=1
            b+=1
        if a==len(z) or b==len(x):
            rest=z[a:]+x[b:]
            if h+len(rest)<=2*d:
                s=''.join(out)+(rest if up else "")
                if (len(s)<=n+d if up else len(s)>=n-d):yield s
        elif h<2*d:
            stack.append((a+1,b,h+1,out+([z[a]] if up else [])))
            stack.append((a,b+1,h+1,out+([x[b]] if up else [])))


def reduce_traces(reads,n,q,d,up=False,node_cap=None):
    graph,size,peak=automaton(reads,n,q,d,up,node_cap)
    first=find(graph,None,up,q)
    calls=0
    def visit(z):
        nonlocal calls
        calls+=1
        x=find(graph,z,up,q)
        if x is None:return z
        for child in covers(z,x,up,d,n):
            assert len(child)>len(z) if up else len(child)<len(z)
            ans=visit(child)
            if ans is not None:return ans
        return None
    if first is None:return None,size,peak,calls
    ans=visit(first)
    assert ans is not None
    return ans,size,peak,calls


if __name__=="__main__":
    import argparse
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("reads",nargs="+")
    ap.add_argument("--n",type=int,required=True)
    ap.add_argument("--q",type=int,default=4)
    ap.add_argument("--d",type=int,default=1)
    ap.add_argument("--insertion",action="store_true")
    opts=ap.parse_args()
    s,nodes,peak,calls=reduce_traces(opts.reads,opts.n,opts.q,opts.d,opts.insertion)
    print("answer",s,"nodes",nodes,"peak layer width",peak,"search calls",calls)


"""Exhaust two-read binary pairs at n=2 and check tile invariance."""
from itertools import product
from test_transfer import outputs
from transfer import reduce_traces
from trace import aperiodic
def words(k):
    return [''.join(w) for w in product('01',repeat=k)]
for up in (False,True):
    obs=sum((words(k) for k in (range(2,5) if up else range(3))),[])
    outcomes={x:outputs(x,up) for x in words(2)}
    yes=no=0
    for pair in product(obs,repeat=2):
        allowed=[x for x,ys in outcomes.items() if all(y in ys for y in pair)
                 and sum(abs(2-len(y)) for y in pair)<2]
        z,*_=reduce_traces(pair,2,2,0,up)
        if allowed:
            assert allowed==[z]
            yes+=1
        else:
            assert z is None,(pair,z)
            no+=1
    print('insertion' if up else 'deletion','accepted',yes,'infeasible',no)
cases=0
for q,L in ((2,3),(3,3),(4,3),(2,7),(3,7)):
    for z in product(range(q),repeat=L):
        flags=set()
        for boundary in range(q):
            x=[boundary]
            for a in reversed(z):x.append((x[-1]+a)%q)
            flags.add(aperiodic(x[1:][::-1],L-1))
            cases+=1
        assert len(flags)==1
print('tile suffix and right boundary cases',cases)

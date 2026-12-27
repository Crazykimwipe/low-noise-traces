"""Exact low-noise reconstruction for several copies of a digital record.

Examples use digits, but the algorithm accepts strings over any fixed alphabet.
A string or None is returned. A non-None answer is guaranteed correct under the
paper's sparsity condition. Outside it, an external check may be necessary.
No laboratory workflow or nucleotide mapping is part of this software.
"""
from collections import Counter
from dataclasses import dataclass
import argparse


def aperiodic(w, d):
    return all(w[:-k] != w[k:] for k in range(1, d+1))


def anchors(seq, length, d, b):
    i = 0
    while i+length <= len(seq):
        if aperiodic(seq[i:i+length], 2*d):
            yield i+length
            i += length+b
        else:
            i += 1


class Trie:
    def __init__(self):
        self.nodes = [[0, "", {}]]

    def attach(self, prefix, chars):
        u = prefix
        for c in chars:
            edges = self.nodes[u][2]
            if c not in edges:
                edges[c] = len(self.nodes)
                self.nodes.append([u, c, {}])
            u = edges[c]
        return u

    def word(self, u):
        out = []
        while u:
            u, c, _ = self.nodes[u]
            out.append(c)
        return "".join(reversed(out))


def majority(votes):
    if not votes:
        return None
    w, c = Counter(votes).most_common(1)[0]
    return w if c*2 > len(votes) else None


def parameters(m, model, b):
    if m < 2 or b < 1 or model not in ("deletion", "insertion", "mixed"):
        raise ValueError("use m >= 2, b >= 1 and a supported model")
    h = (m-1)//2 if model == "mixed" else m-1
    d = b*h
    return h, 2*h+1, d, 2*d+1


@dataclass
class Stats:
    anchors: int = 0
    groups: int = 0
    trie_nodes: int = 1
    successful_steps: int = 0


def recover(reads, model="mixed", b=1, stats=None):
    """The deterministic algorithm; use no ground truth, lengths or error flags."""
    stats = Stats() if stats is None else stats
    m = len(reads)
    h, width, d, length = parameters(m, model, b)
    if not h:
        return reads[0]
    trie = Trie()
    ref = reads[0]
    end = tuple(map(len, reads))
    endings = list(anchors(ref, length, d, b))
    stats.anchors = len(endings)
    stats.groups = len(endings)//width
    states = [((0,)*m, 0)]*width

    def proposal(state, goal):
        if state is None:
            return None
        cut, prefix = state
        if goal is None:
            nxt = end
        else:
            token = ref[goal-length:goal]
            ahead = goal-cut[0]
            q = [goal]
            for a, read in zip(cut[1:], reads[1:]):
                # Compare at most 2*d+1 possible end positions.
                lo = max(a+length, a+ahead-d)
                hi = min(len(read), a+ahead+d)
                if lo > hi:
                    return None
                p = read.find(token, lo-length, hi)
                if p < 0:
                    return None
                # A second occurrence is impossible by the period test.
                q.append(p+length)
            nxt = tuple(q)
        gap = nxt[0]-cut[0]
        if any(z < a or abs((z-a)-gap)>d for a,z in zip(cut,nxt)):
            return None
        chunks = [w[a:z] for w,a,z in zip(reads,cut,nxt)]
        if model == "mixed":
            part = majority(chunks)
            if part is None:
                return None
        else:
            choose = max if model == "deletion" else min
            part = choose(chunks, key=len)
        return nxt, trie.attach(prefix, part)

    for i in range(0, stats.groups*width, width):
        states = [majority([proposal(a, g) for a in states]) for g in endings[i:i+width]]
        stats.successful_steps += sum(x is not None for x in states)
        if not any(states):
            stats.trie_nodes = len(trie.nodes)
            return None
    final = majority([proposal(a, None) for a in states])
    stats.trie_nodes = len(trie.nodes)
    return None if final is None else trie.word(final[1])


def sufficient(x, flags, model, b=1):
    """Test the proof's *sufficient* premise, never used for recovery.

    flags[i] is a list of zero-based source positions that are marked on copy i.
    Count repeated positions in different copies separately.
    """
    h, w, d, length = parameters(len(flags), model, b)
    coords = sorted(j for row in flags for j in row)
    if not h:
        return not coords
    size, cap = 2*length+b-1, 2*w+h+1
    count = [0]
    for start in range(0, len(x)-size+1, size):
        yy = x[start+size-length:start+size]
        count.append(count[-1]+int(aperiodic(yy, 2*d)))
    for i in range(len(coords)-h):
        left = (coords[i]+size-1)//size
        right = (coords[i+h]+1)//size
        if left >= right or count[right]-count[left] <= cap:
            return False
    return True


def bma(reads, n):
    """Bitwise majority alignment baseline for the deletion-only model."""
    pos = [0]*len(reads)
    out = []
    for _ in range(n):
        cur = [x[i] if i < len(x) else None for i,x in zip(pos,reads)]
        head = Counter(cur).most_common(1)[0][0]
        if head is None:
            return None
        out.append(head)
        pos = [i+int(x==head) for i,x in zip(pos,cur)]
    return "".join(out)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("model", choices=["deletion", "insertion", "mixed"])
    p.add_argument("reads", nargs="+")
    p.add_argument("--max-drift", type=int, default=1)
    a = p.parse_args()
    s = Stats()
    result = recover(a.reads, a.model, a.max_drift, s)
    print("ERASURE" if result is None else result)
    print(s)

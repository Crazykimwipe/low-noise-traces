"""Live prefix vote with a trie. No source length, channel rate or flags are inputs."""


def _choose(values, denominator):
    # A fixed number of proposals. Compare symbols or entire segments exactly.
    for candidate in values:
        if candidate is not None and 2*values.count(candidate) > denominator:
            return candidate
    return None


def _cuts(y, size, b):
    """Return greedy exclusive ends, leaving at least b letters between windows."""
    prev = -b
    for right in range(size, len(y)+1):
        if right-size < prev+b:
            continue
        token = y[right-size:right]
        if all(token[:t] != token[-t:] for t in range(1, size)):
            prev = right
            yield right


def recover(reads, model='mixed', b=1, *, fixed=False, history=None):
    """Return a string or None. fixed=True selects the earlier Vote rule.

    history is for short tests only. It materializes every prefix and may
    cost quadratic time and space. Normal decoding stores only trie nodes.
    """
    m = len(reads)
    if m < 2 or b < 1 or model not in ('mixed', 'deletion', 'insertion'):
        raise ValueError('invalid model or parameters')
    h = (m-1)//2 if model == 'mixed' else m-1
    if h == 0:
        return reads[0]
    w, d, size = 2*h+1, b*h, 2*b*h+1
    ends = tuple(map(len, reads))
    ref = reads[0]
    nodes = [(0, '', {})]

    def append(u, v):
        for ch in v:
            children = nodes[u][2]
            if ch not in children:
                children[ch] = len(nodes)
                nodes.append((u, ch, {}))
            u = children[ch]
        return u

    def word(u):
        out = []
        while u:
            parent, ch, _ = nodes[u]
            out.append(ch)
            u = parent
        return ''.join(reversed(out))

    def extend(state, goal):
        if state is None:
            return None
        left, prefix = state
        if goal is None:
            right = ends
        else:
            length = goal-left[0]
            token = ref[goal-size:goal]
            cuts = [goal]
            for j in range(1, m):
                center = left[j]+length
                low = max(left[j]+size, center-d)
                high = min(ends[j], center+d)
                if low > high:
                    return None
                hit = reads[j].find(token, low-size, high)
                if hit == -1:
                    return None
                cuts.append(hit+size)
            right = tuple(cuts)
        delta = right[0]-left[0]
        for i, j in zip(left, right):
            if i > j or abs(j-i-delta) > d:
                return None
        if model == 'mixed':
            parts = [s[i:j] for s, i, j in zip(reads, left, right)]
            part = _choose(parts, m)
            if part is None:
                return None
        else:
            choose = max if model == 'deletion' else min
            j = choose(range(m), key=lambda k: right[k]-left[k])
            part = reads[j][left[j]:right[j]]
        return right, append(prefix, part)

    def elect(states, goal):
        valid = [value for old in states if (value := extend(old, goal)) is not None]
        return _choose(valid, w if fixed else len(valid))

    def snapshot(states):
        if history is not None:
            history.append([None if e is None else (e[0], word(e[1])) for e in states])

    states = [((0,)*m, 0)]*w
    targets = []
    for end in _cuts(ref, size, b):
        targets.append(end)
        if len(targets) == w:
            states = [elect(states, goal) for goal in targets]
            snapshot(states)
            targets.clear()
            if not any(states):
                return None
    answer = elect(states, None)
    snapshot([answer])
    return None if answer is None else word(answer[1])

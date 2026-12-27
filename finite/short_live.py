"""Independent finite attacks on Live reconstruction, with and without a premise."""
from collections import Counter
from itertools import combinations, product
if __package__:
    from . import study
else:
    import study

if not __debug__:
    raise SystemExit("Run without -O. Assertions are required.")


def words(n):
    return map(''.join, product('01', repeat=n))


def valid_emissions(ch, model, b):
    if model == 'deletion':
        return ('', ch)
    return tuple(y for n in range(b+2) for y in words(n)
                 if model == 'mixed' or ch in y)


def check(ys, model, b, stats, x=None, marks=None):
    """Compare the new trie with a literal implementation and the previous code."""
    h = (len(ys)-1)//2 if model == 'mixed' else len(ys)-1
    live_path, old_path = [], []
    result = study.live(ys, model, b, history=live_path)
    old = study.recover(ys, model, b)
    assert study.live(ys, model, b, fixed=True, history=old_path) == old
    assert result == study.direct_vote(ys, model, h, relax=True, b=b)[0]
    assert old == study.direct_vote(ys, model, h, relax=False, b=b)[0]
    # Once Vote has no state, Live can still run for further groups.
    assert len(live_path) >= len(old_path)
    for before, after in zip(old_path, live_path):
        assert len(before) == len(after)
        for state, new in zip(before, after):
            if state is not None:
                assert new == state
                stats['preserved_states'] += 1
    assert old is None or old == result
    stats['trials'] += 1
    stats['old_answers'] += old is not None
    stats['filled'] += old is None and result is not None
    stats['full_group'] += bool(live_path and len(live_path[0]) > 1)
    if x is not None:
        # All marked-source families below meet the condition by construction.
        assert study.sufficient(x, marks, model, b)
        assert result == old == x, (ys, model, b, x, marks, result, old)
        stats['premise'] += 1


def exhaust(x, m, model, b, choices, stats):
    for slots in choices:
        flags = [[] for _ in range(m)]
        for k, j in slots:
            flags[j].append(k)
        options = [valid_emissions(x[k], model, b) for k, j in slots]
        for repl in product(*options):
            rows = [list(x) for _ in range(m)]
            for (k, j), part in zip(slots, repl):
                rows[j][k] = part
            check([''.join(row) for row in rows], model, b, stats, x, flags)


def short(stats):
    # No interval can contain B+1 complete good tiles at these lengths.
    # The premise is therefore equivalent to <= H marks, including no-ops.
    for model in ('deletion','insertion','mixed'):
        for h, b, nmax in ((1,1,5),(2,1,2),(1,2,3)):
            m = 2*h+1 if model == 'mixed' else h+1
            for n in range(nmax+1):
                slots = list(product(range(n), range(m)))
                patterns = [a for k in range(h+1) for a in combinations(slots,k)]
                for x in words(n):
                    exhaust(x, m, model, b, patterns, stats)
    for n in range(6):
        for x in words(n):
            check([x, x], 'mixed', 1, stats, x, [[], []])


def first_group(stats):
    # For H=b=1 the minimum length to fit three windows is 11.
    # The only possible starts then are 0,4,8. A binary triple is an
    # anchor precisely when its first and third symbols differ.
    for x in words(11):
        if any(x[i] == x[i+2] for i in (0,4,8)):
            continue
        for model, m in (('deletion',2),('insertion',2),('mixed',3)):
            patterns = [()] + [(s,) for s in product(range(11), range(m))]
            exhaust(x, m, model, 1, patterns, stats)


def separated(stats):
    # Exactly nine complete good tiles separate the two endpoint tiles.
    # At least nine good tiles are required for two marks when H=b=1.
    x = '001001'*11
    for model, m in (('deletion',2),('insertion',2),('mixed',3)):
        left = product((0,5), range(m))
        right = product((60,65), range(m))
        exhaust(x, m, model, 1, product(left, right), stats)


def arbitrary(stats):
    # No assumption that the tuple comes from any marked source.
    # Cover a full group and then an interior group-to-group transition.
    for n in range(13):
        ref = '0010'*2+'001'
        for y in words(n):
            for model in ('deletion','insertion'):
                check([ref, y], model, 1, stats)
            check([ref, y, ref], 'mixed', 1, stats)
    ref = '0010'*5+'001'
    for mid in words(11):
        y = ref[:6]+mid+ref[17:]
        for model in ('deletion','insertion'):
            check([ref,y], model, 1, stats)
        check([ref, y, ref], 'mixed', 1, stats)
    assert stats['filled'] > 0


def main():
    total = Counter()
    for suite in (short, first_group, separated, arbitrary):
        stats = Counter()
        suite(stats)
        total.update(stats)
        print('PASS', suite.__name__, dict(sorted(stats.items())), flush=True)
    print('TOTAL', dict(sorted(total.items())))


if __name__ == '__main__':
    main()

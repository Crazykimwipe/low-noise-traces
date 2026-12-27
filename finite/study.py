"""Paired tests for Section 6. CPython 3.12, standard library, no network."""
import argparse
import csv
import hashlib
import io
import json
import sys
from collections import Counter, defaultdict
from itertools import product
from pathlib import Path
from random import Random

HERE = Path(__file__).resolve().parent
CHECKS = HERE.parent / 'checks'
sys.path.insert(0, str(CHECKS))
from trace import Stats, bma, recover, sufficient
from trace_bench import channel, plan, two_scs
from shaping import Shaper
if __package__:
    from .live import recover as live
else:
    from live import recover as live

if not __debug__:
    raise SystemExit('Run without -O. These tests require assertions.')

STATES = ('correct', 'erasure', 'wronglength', 'substitute')
ALPHABET = '0123'
TRIALS = 400
PAIRED_SHA256 = '596bc27b12777e75cd2f5071fcf166025a2eedfc7f1410883a2c2de7037ae8b3'
ARMS = ('U', 'P', 'S')


def status(y, x):
    if y is None:
        return 'erasure'
    if y == x:
        return 'correct'
    return 'wronglength' if len(y) != len(x) else 'substitute'


def noise(seed, m, p, model):
    """Draw once, preserving all random calls used in trace_bench.channel."""
    r = Random(seed)
    source = ''.join(r.choices(ALPHABET, k=150))
    tape = []
    for _ in range(m):
        row = {}
        for j in range(150):
            if r.random() >= p:
                continue
            op = model if model != 'mixed' else r.choice(('deletion', 'insertion', 'sub'))
            rank = r.randrange(4) if op == 'insertion' else r.randrange(3) if op == 'sub' else 0
            row[j] = op, rank
        tape.append(row)
    return source, tape


def transmit(x, tape):
    def emit(c, event):
        if event is None:
            return c
        op, rank = event
        if op == 'deletion':
            return ''
        if op == 'insertion':
            return ALPHABET[rank] + c
        return ALPHABET.replace(c, '')[rank]
    return [''.join(emit(c, row.get(j)) for j, c in enumerate(x)) for row in tape]


def pair_control(a, b, deletion):
    """Full suffix LCS table. Recover a shortest supersequence or longest subsequence."""
    A, B = len(a), len(b)
    table = [[0] * (B+1) for _ in range(A+1)]
    for i in range(A-1, -1, -1):
        cur, nxt = table[i], table[i+1]
        for j in range(B-1, -1, -1):
            if a[i] == b[j]:
                cur[j] = 1 + nxt[j+1]
            else:
                cur[j] = nxt[j] if nxt[j] >= cur[j+1] else cur[j+1]
    i = j = 0
    out = []
    while i < A and j < B:
        if a[i] == b[j]:
            out.append(a[i])
            i += 1
            j += 1
            continue
        left, right = table[i+1][j], table[i][j+1]
        if left > right or (left == right and (not deletion or a[i] < b[j])):
            if deletion:
                out.append(a[i])
            i += 1
        else:
            if deletion:
                out.append(b[j])
            j += 1
    return ''.join(out) + (a[i:] + b[j:] if deletion else '')


def check_pair_control():
    def subseq(a, b):
        it = iter(b)
        return all(c in it for c in a)
    words = [''.join(s) for n in range(5) for s in product('01', repeat=n)]
    for a, b in product(words, repeat=2):
        sup = pair_control(a, b, True)
        sub = pair_control(a, b, False)
        assert sup == two_scs(a, b, len(a)+len(b))
        assert subseq(a, sup) and subseq(b, sup)
        assert subseq(sub, a) and subseq(sub, b)
        best = max(len(w) for w in words if subseq(w, a) and subseq(w, b))
        assert len(sub) == best and len(sup) == len(a)+len(b)-best


def heads(reads):
    """Plurality of current heads, including EOF. First copy present breaks ties."""
    idx = [0] * len(reads)
    out = []
    while True:
        cur = [y[i] if i < len(y) else None for i, y in zip(idx, reads)]
        letter = Counter(cur).most_common(1)[0][0]
        if letter is None:
            return ''.join(out)
        out.append(letter)
        idx = [i + (c == letter) for i, c in zip(idx, cur)]


def good(v):
    return all(v[:len(v)-i] != v[i:] for i in range(1, len(v)))


def inspect(x, flags, h):
    """Directly test each minimal interval spanning h+1 marks."""
    L = 2*h+1
    M = 2*L
    tiles = [j for j in range(0, len(x)-M+1, M) if good(x[j+L:j+M])]
    score = run = 0
    for j in range(0, len(x)-M+1, M):
        if j in tiles:
            run = 0
        else:
            score += (run+1)**(h+1) - run**(h+1)
            run += 1
    marks = sorted(i for row in flags for i in row)
    ok = all(sum(a <= t and t+M-1 <= b for t in tiles) > 2*(2*h+1)+h+1
             for a, b in zip(marks, marks[h:]))
    return score, len(tiles), ok


def direct_vote(reads, model, h, relax=False, b=1):
    """Replay with literal prefixes. Only the outer denominator may change."""
    if not h:
        return reads[0], 'answer'
    m, ref, w, d = len(reads), reads[0], 2*h+1, b*h
    size = 2*d+1
    cuts = []
    for end in range(size, len(ref)+1):
        if (not cuts or end-size >= cuts[-1]+b) and good(ref[end-size:end]):
            cuts.append(end)

    def vote(values):
        vals = [v for v in values if v is not None]
        if not vals:
            return None
        y, k = Counter(vals).most_common(1)[0]
        return y if 2*k > (len(vals) if relax else w) else None

    def propose(old, goal):
        if old is None:
            return None
        a, u = old
        if goal is None:
            c = list(map(len, reads))
        else:
            c = [goal]
            token = ref[goal-size:goal]
            for y, p in zip(reads[1:], a[1:]):
                mid = p + goal-a[0]
                found = [z for z in range(max(p+size, mid-d), min(len(y), mid+d)+1)
                         if y[z-size:z] == token]
                if not found:
                    return None
                assert len(found) == 1
                c.extend(found)
        if any(i > j or abs((j-i)-(c[0]-a[0])) > d for i, j in zip(a, c)):
            return None
        seg = [y[i:j] for y, i, j in zip(reads, a, c)]
        if model == 'mixed':
            part, k = Counter(seg).most_common(1)[0]
            if 2*k <= m:
                return None
        else:
            part = (max if model == 'deletion' else min)(seg, key=len)
        return tuple(c), u+part

    states = [((0,)*m, '')]*w
    for step in range(len(cuts)//w):
        states = [vote([propose(z, goal) for z in states])
                  for goal in cuts[w*step:w*(step+1)]]
        if not any(states):
            return None, 'interior'
    win = vote([propose(z, None) for z in states])
    return (None, 'terminal') if win is None else (win[1], 'answer')


def run():
    check_pair_control()
    legacy, paired = [], []
    for gid, (n, q, m, model, p, trials) in enumerate(plan()):
        if n == 150:
            assert trials == TRIALS and q == 4
            sh = Shaper(n, q, m, model)
            h = sh.r-1
            assert sh.blocks == 1 and sh.suffix == 0
            assert sh.count(sh.s, 0, sh.budget-1) < 4**149 <= sh.G
            if h == 1:
                assert (sh.s, len(sh.good), sh.S, sh.budget) == (25, 48, 64, 6)
            else:
                assert h == 2 and (sh.s, sh.budget) == (15, 4)
        for i in range(trials):
            seed = 810006+10000*gid+i
            x, ys, flags = channel(n, q, m, p, model, Random(seed))
            marks = sum(map(len, flags))
            prem = int(sufficient(x, flags, model))
            base = recover(ys, model)
            assert not prem or x == base
            methods = [('anchors', base)]
            if model == 'deletion':
                methods.append(('bma', bma(ys, n)))
                if m == 2:
                    methods.append(('scs', two_scs(*ys, n)))
            cut = i % len(methods)
            for method, y in methods[cut:]+methods[:cut]:
                legacy.append(dict(n=n, q=q, m=m, model=model, p=p, seed=seed, trial=i,
                                   marks=marks, premise=prem, method=method, result=status(y, x)))
            if n != 150:
                continue
            ux, tape = noise(seed, m, p, model)
            assert ux == x and [list(row) for row in tape] == flags
            assert transmit(x, tape) == ys
            message = x[:-1]
            encoded = sh.encode(message)
            assert sh.inverse(encoded) == message
            for arm, word in zip(ARMS, (x, message+'0', encoded)):
                reads = ys if arm == 'U' else transmit(word, tape)
                score, good_tiles, ok = inspect(word, flags, h)
                assert ok == sufficient(word, flags, model)
                if arm == 'S':
                    assert score <= sh.budget
                stats = Stats()
                result = recover(reads, model, stats=stats)
                assert arm != 'U' or result == base
                strict, stage = direct_vote(reads, model, h)
                assert strict == result and (not ok or strict == word)
                # CSV names 'loose' and 'strict' predate Live becoming the primary rule.
                loose = live(reads, model)
                replay, _ = direct_vote(reads, model, h, relax=True)
                assert replay == loose and (not ok or loose == word)
                assert strict is None or loose == strict
                if m == 2:
                    ctrl = 'scs' if model == 'deletion' else 'lcs'
                    other = pair_control(*reads, model == 'deletion')
                    if model == 'deletion':
                        assert other == two_scs(*reads, n)
                else:
                    ctrl, other = 'heads', heads(reads)
                paired.append(dict(group=gid, seed=seed, trial=i, model=model, m=m, p=p,
                                   arm=arm, marks=marks, S=score, good=good_tiles,
                                   windows=stats.anchors, groups=stats.groups, premise=int(ok),
                                   strict=status(strict, word), stage=stage, loose=status(loose, word),
                                   control=ctrl, baseline=status(other, word)))
        print('checked', gid, n, model, m, p, trials, flush=True)
    return legacy, paired


def packed(rows):
    f = io.StringIO(newline='')
    w = csv.DictWriter(f, list(rows[0]), lineterminator='\n')
    w.writeheader()
    w.writerows(rows)
    return f.getvalue()


def normalize(rows):
    return list(csv.DictReader(io.StringIO(packed(rows))))


def summaries(legacy, paired):
    groups = defaultdict(list)
    for row in legacy:
        groups[(int(row['seed'])-810006)//10000, row['method']].append(row)
    old, new = [], []
    for gid, (n, q, m, model, p, trials) in enumerate(plan()):
        a = groups[gid, 'anchors']
        assert len(a) == trials
        assert all(row['premise'] == '0' or row['result'] == 'correct' for row in a)
        def hits(method):
            rows = groups[gid, method]
            return sum(r['result'] == 'correct' for r in rows) if rows else ''
        old.append(dict(group=gid, n=n, q=q, model=model, m=m, p=p, trials=trials,
                        premise=sum(int(r['premise']) for r in a),
                        **{s: sum(r['result'] == s for r in a) for s in STATES},
                        bma=hits('bma'), scs=hits('scs')))
    blocks = defaultdict(list)
    for r in paired:
        blocks[int(r['group']), r['arm']].append(r)
    assert len(blocks) == 60
    for gid, (_, _, m, model, p, _) in enumerate(plan()):
        if (gid, 'U') not in blocks:
            continue
        for arm in ARMS:
            data = blocks[gid, arm]
            assert len(data) == TRIALS
            for i, r in enumerate(data):
                assert r['seed'] == str(810006+10000*gid+i) and r['trial'] == str(i)
                assert (r['model'], r['m'], r['p']) == (model, str(m), str(p))
                assert r['marks'] == groups[gid, 'anchors'][i]['marks']
                assert r['premise'] == '0' or r['strict'] == r['loose'] == 'correct'
                assert r['strict'] == 'erasure' or r['loose'] == r['strict']
                assert (r['stage'] == 'answer') == (r['strict'] != 'erasure')
                if arm == 'U':
                    v = groups[gid, 'anchors'][i]
                    assert r['strict'] == v['result'] and r['premise'] == v['premise']
            def successes(key, value='correct'):
                return sum(r[key] == value for r in data)
            def total(key):
                return sum(int(r[key]) for r in data)
            def diffs(a, b):
                return sum(x == 'correct' and y != 'correct' for x, y in zip(a, b))
            strict = [r['strict'] for r in data]
            loose = [r['loose'] for r in data]
            row = dict(group=gid, model=model, m=m, p=p, arm=arm, trials=len(data),
                       total_S=total('S'), total_good=total('good'), total_windows=total('windows'),
                       premise=total('premise'), correct=successes('strict'),
                       interior=successes('stage','interior'), terminal=successes('stage','terminal'),
                       length=successes('strict','wronglength'), wrong=successes('strict','substitute'),
                       control=data[0]['control'], baseline=successes('baseline'),
                       loose=successes('loose'), loose_wrong=successes('loose','substitute'),
                       loose_gain=diffs(loose,strict), loose_loss=diffs(strict,loose))
            for other in ('U', 'P'):
                alt = [r['strict'] for r in blocks[gid, other]]
                row['gain_'+other] = diffs(strict, alt)
                row['loss_'+other] = diffs(alt, strict)
            assert sum(row[k] for k in ('correct','interior','terminal','length','wrong')) == TRIALS
            new.append(row)
    return old, new


def table_rows(paired):
    expected = []
    for model in ('deletion', 'insertion', 'mixed'):
        data = [r for r in paired if r['model'] == model]
        good = [r for r in data if r['premise'] == '1']
        exact = sum(r['loose'] == 'correct' for r in data)
        wrong = sum(r['loose'] == 'substitute' for r in data)
        failures = sum(r['loose'] != 'correct' for r in good)
        assert not failures
        vals = [model[0].upper(), len(data), len(good), failures, exact, wrong]
        expected.append(' & '.join(map(str, vals)) + r' \\')
    return expected


def supplement_rows(old, paired):
    current = []
    previous = []
    for i in range(20):
        data = paired[3*i:3*i+3]
        u, _, s = data
        assert [r['arm'] for r in data] == list(ARMS)
        tag = u['model'][0].upper()+str(u['m'])
        values = [i, tag, f"{float(u['p']):.3f}"[1:]]
        for field in ('premise','correct','wrong','loose','loose_wrong','baseline'):
            values.append('/'.join(str(r[field]) for r in data))
        values.append(str(s['gain_P'])+'/'+str(s['loss_P']))
        current.append('| '+' | '.join(map(str, values))+' |')
    for r in old:
        tag = r['model'][0].upper()+str(r['m'])
        values = [r['group'], tag, r['p'], r['premise']]
        values.extend(r[state] for state in STATES)
        values.extend(r[k] if r[k] != '' else '—' for k in ('bma','scs'))
        previous.append('| '+' | '.join(map(str, values))+' |')
    return current, previous


def check_supplement(rows):
    text = (HERE/'SUPPLEMENT.md').read_text(encoding='utf-8-sig')
    expected = supplement_rows(rows['legacy-summary.csv'], rows['summary.csv'])
    for heading, want in zip(('## Paired results at length 150',
                              '## Original simulation, complete table'), expected):
        section = text.split(heading, 1)[1].split('\n##', 1)[0]
        table = [s.strip() for s in section.splitlines() if s.startswith('|')]
        assert len(table) == 2+len(want) and table[2:] == want, heading
        print('PASS', heading[3:], len(want), 'rows')


def check(legacy, paired):
    ref = json.loads((CHECKS/'reference.json').read_text(encoding='utf8'))
    body = packed(legacy).split('\n', 1)[1].encode('utf8')
    assert len(legacy) == ref['records'] and hashlib.sha256(body).hexdigest() == ref['sha256']
    assert len(paired) == 24000
    assert hashlib.sha256(packed(paired).encode("utf8")).hexdigest() == PAIRED_SHA256
    old, new = summaries(legacy, paired)
    assert len(old) == 29 and len(new) == 60
    return {'legacy.csv': legacy, 'paired.csv': paired,
            'legacy-summary.csv': old, 'summary.csv': new}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    options = ap.add_mutually_exclusive_group()
    options.add_argument('--write', action='store_true', help='regenerate the four CSVs here')
    options.add_argument('--table', type=Path, help='verify saved CSV summaries and the TeX table')
    args = ap.parse_args()
    if args.table:
        def read(name):
            with (HERE/name).open(encoding='utf8', newline='') as f:
                return list(csv.DictReader(f))
        rows = check(read('legacy.csv'), read('paired.csv'))
    else:
        rows = check(*map(normalize, run()))
    for name, vals in rows.items():
        path = HERE/name
        output = packed(vals)
        if args.write:
            path.write_bytes(output.encode('utf8'))
        else:
            assert path.read_text(encoding='utf8') == output, name
        print('PASS', name, len(vals), 'rows')
    check_supplement(rows)
    expected = table_rows(rows['paired.csv'])
    if args.table:
        text = args.table.read_text(encoding='utf-8-sig')
        actual = [' '.join(s.split()) for s in text.splitlines()
                  if s.strip().startswith(('D &', 'I &', 'M &'))]
        assert expected == actual, (expected, actual)
        print('PASS Table', len(actual), 'rows')
    else:
        print('\n'.join(expected))


if __name__ == '__main__':
    main()

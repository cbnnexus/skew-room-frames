"""Check a 14^4 array and its automorphisms from the definitions.
Python 3.8+, standard library. Run python -I -S check_14.py [frame_14_4.json].
D. R. Stinson, In the frame (2023), Definitions 1.2 and 1.3.
"""
import json
from pathlib import Path
import sys


def require(ok, *error):
    if not ok:
        raise ValueError(error)


def unique_keys(items):
    d = dict(items)
    require(len(d) == len(items), 'duplicate JSON key')
    return d


def verify(a, t):
    """Four consecutive holes of size t. Compare all multisets by sorting."""
    indices = range(4*t)
    require(type(a) is list and len(a) == 4*t, 'height')
    require(all(type(row) is list and len(row) == 4*t for row in a), 'width')
    pairs = []
    for r in indices:
        for c, cell in enumerate(a[r]):
            if r//t == c//t:
                require(cell is None, 'diagonal block', r, c)
            elif r < c:
                require((cell is None) != (a[c][r] is None), 'skew', r, c)
            if cell is not None:
                require(type(cell) is list and len(cell) == 2, 'shape', r, c)
                require(all(type(x) is int and x in indices for x in cell), 'label', r, c)
                x, y = sorted(cell)
                require(x//t != y//t, 'within-hole pair', r, c)
                pairs.append((x, y))
    for name, lines in [('row', a), ('column', zip(*a))]:
        for i, line in enumerate(lines):
            observed = sorted(x for cell in line if cell is not None for x in cell)
            require(observed == [j for j in indices if j//t != i//t], name, i)
    expected = ((x, y) for x in indices for y in range((x//t+1)*t, 4*t))
    pairs.sort()
    for i, pair in enumerate(pairs):
        require(pair == next(expected, None), 'pair multiset', i)
    require(next(expected, None) is None and len(pairs) == 6*t*t, 'pair count')
    return len(pairs)


def symmetry(a):
    tau, sigma = [], []
    for x in range(56):
        h, k = divmod(x, 14)
        e, b = divmod(k, 7)
        tau.append(14*h + 7*e + (b+1)%7)
        sigma.append(14*((h+1)%3 if h != 3 else 3) + 7*e + (2*b)%7)
    identity = tuple(range(56))
    group = {identity}
    todo = [identity]
    while todo:
        p = todo.pop()
        for g in (tau, sigma):
            q = tuple(g[x] for x in p)
            if q not in group:
                group.add(q)
                require(len(group) <= 21, 'closure')
                todo.append(q)
    require(len(group) == 21, 'order')
    for p in group:
        require(sorted(p) == list(identity), 'bijection')
        for r in identity:
            for c in identity:
                require((r//14 == c//14) == (p[r]//14 == p[c]//14), 'partition')
                source, image = a[r][c], a[p[r]][p[c]]
                require(sorted(p[x] for x in source or []) == sorted(image or []),
                        'symmetry', r, c)
    return len(group)


def inflate(a, s):
    """i+j and i+2j mod s. The caller checks the resulting array from scratch."""
    result = [[None]*(len(a)*s) for _ in range(len(a)*s)]
    for r, row in enumerate(a):
        for c, cell in enumerate(row):
            if cell is not None:
                x, y = cell
                for i in range(s):
                    for j in range(s):
                        result[r*s+i][c*s+j] = [s*x+(i+j)%s, s*y+(i+2*j)%s]
    return result


def controls(a):
    def reject(label, f, *args):
        try:
            f(*args)
        except ValueError as e:
            print('Rejected', label, e)
        else:
            raise RuntimeError('accepted ' + label)

    verify([list(col) for col in zip(*a)], 14)
    b = [row[:] for row in a]
    i, j = [k for k in range(56) if b[0][k] is not None][:2]
    old = b[0][i]
    for label, cell in [('deletion', None), ('boolean', [True, old[1]]),
                        ('same hole', [28, 29]), ('duplicate', b[0][j]),
                        ('outside', [56, 10])]:
        b[0][i] = cell
        reject(label, verify, b, 14)
    b[0][i] = old
    b[0][0] = old
    reject('filled hole', verify, b, 14)
    b[0][0] = None
    b[0][i], b[0][j] = b[0][j], b[0][i]
    reject('column defect', verify, b, 14)
    b = [row[:] for row in a]
    b[0], b[1] = b[1], b[0]
    reject('skew defect with valid line and pair counts', verify, b, 14)
    # A symbol relabeling within one hole still gives a frame.
    b = [[None if not v else [1-x if x < 2 else x for x in v] for v in row] for row in a]
    verify(b, 14)
    reject('broken group action', symmetry, b)
    reject('non-Latin even lift', verify, inflate(a, 2), 28)


def main(path):
    d = json.loads(Path(path).read_text(encoding='utf-8'), object_pairs_hook=unique_keys)
    require(type(d['t']) is int and d['t'] == 14 and type(d['u']) is int and d['u'] == 4
            and d['type'] == '14^4', 'type')
    require(d['holes'] == [list(range(i, i+14)) for i in range(0, 56, 14)]
            and all(type(x) is int for h in d['holes'] for x in h), 'partition')
    a = d['array']
    print('14^4 filled', verify(a, 14), 'group order', symmetry(a))
    controls(a)
    for s in (1, 3, 5, 7, 9, 11, 15):
        print('s', s, 't', 14*s, 'filled', verify(inflate(a, s), 14*s))
    print('ALL PASS')


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else Path(__file__).with_name('frame_14_4.json'))

"""Construct four-hole skew Room frames. Standard library only.
python -I -S four.py 22 26 34 38 46 62 --export out
See FOUR.md. A quadruple [r,c,x,y] puts the unordered pair {x,y} at (r,c).
"""
import argparse
import json
import math
from pathlib import Path


def check(condition, *reason):
    if not condition:
        raise ValueError(reason)


def audit(t, gap, entries):
    """Compare multisets directly. The last gap points per group form an extra hole."""
    points = range(4*t)
    def allowed(i, j):
        return i//t != j//t and min(i%t, j%t) < t-gap
    a = [[None]*(4*t) for _ in points]
    for r,c,x,y in entries:
        check(all(type(j) is int and j in points for j in (r,c,x,y)), 'label')
        check(a[r][c] is None and allowed(r,c) and allowed(x,y), 'cell',r,c)
        a[r][c] = [x,y]
    # Store cross-group pair multiplicities in an upper triangle.
    seen = [bytearray(4*t) for _ in points]
    for i in points:
        want = [j for j in points if allowed(i,j)]
        check(sorted(z for pair in a[i] if pair for z in pair) == want, 'row',i)
        check(sorted(z for row in a if row[i] for z in row[i]) == want, 'col',i)
        for j in want:
            check(bool(a[i][j]) != bool(a[j][i]), 'skew',i,j)
            if a[i][j]:
                x,y = sorted(a[i][j])
                check(not seen[x][y], 'repeated pair',x,y)
                seen[x][y] = 1
    for x in points:
        for y in range(x+1,4*t):
            check(seen[x][y] == allowed(x,y), 'missing or extra',x,y)
    return a


def blocks(v):
    """A TD(5,v). Last coordinate indexes the parallel classes."""
    if v in (4,8):
        # Binary polynomial basis modulo X^2+X+1 or X^3+X+1.
        def twice(y):
            return (y<<1) ^ (v+3 if y >= v//2 else 0)
        for x in range(v):
            for y in range(v):
                yield x,y,x^y,x^twice(y),x^twice(y)^y
    else:
        check(v >= 5 and math.gcd(v,6) == 1, 'unsupported TD', v)
        for x in range(v):
            for y in range(v):
                yield x,y,(x+y)%v,(x+2*y)%v,(x+3*y)%v


def parameters(t):
    check(t >= 6 and t%4 == 2, 'need t = 2 mod 4, t >= 6')
    if t%3 == 0 or t in (10,14):
        return 0,t
    n = (t-6)//4
    if n in (4,8) or n%2:
        return n,6
    if n == 10:
        return 8,14
    return n-3,18


def fill(e):
    if e in (10,14):
        yield from SEEDS[str(e)]
        return
    check(e%6 == 0 and e//6%2 == 1, 'bad filler')
    s = e//6
    for r,c,x,y in SEEDS['6']:
        for i in range(s):
            for j in range(s):
                yield s*r+i,s*c+j,s*x+(i+j)%s,s*y+(i+2*j)%s


def frame(t):
    v,e = parameters(t)
    if v:
        check(t == 4*v+e and 0 < e <= 2*v and e%2 == 0, 'parameters')
        for block in blocks(v):
            q = block[4]
            b = 6 if q < e//2 else 4
            mapping = [h*t+(4*block[h]+i if i<4 else 4*v+2*q+i-4)
                       for h in range(4) for i in range(b)]
            for entry in SEEDS['gap' if b==6 else '4']:
                yield tuple(mapping[i] for i in entry)
    mapping = [h*t+4*v+i for h in range(4) for i in range(e)]
    for entry in fill(e):
        yield tuple(mapping[i] for i in entry)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('sizes', type=int, nargs='*')
    p.add_argument('--export', type=Path)
    args = p.parse_args()
    for key,t,d in [('4',4,0),('gap',6,2),('6',6,0),('10',10,0),('14',14,0)]:
        audit(t,d,SEEDS[key])
        print('ingredient',key,'cells',len(SEEDS[key]),'PASS')
    if args.export:
        args.export.mkdir(parents=True,exist_ok=True)
    for t in args.sizes or [6,10,14,18,22,26,30,34,38,42,46,50,54,58,62,106]:
        a = audit(t,0,frame(t))
        print('t',t,'(v,e)',parameters(t),'filled',6*t*t,'PASS')
        if args.export:
            dest = args.export/f'frame_{t}_4.json'
            dest.write_text(json.dumps(dict(type=f'{t}^4',t=t,u=4,
                holes=[list(range(h*t,(h+1)*t)) for h in range(4)],array=a)),encoding='utf8')


# Full lists so the checker need not use any symmetry or search assumption.
SEEDS = json.loads(Path(__file__).with_name('four_seeds.json').read_text(encoding='utf8'))

if __name__ == '__main__':
    main()

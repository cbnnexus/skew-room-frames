#!/usr/bin/env python3
"""Independent check of the four-hole theorem of FOUR.md.

Written by Claude from the definitions, not from the finder's programs
(four.py was not read before this file was finished):

  * D. R. Stinson, In the frame, Bull. ICA 98 (2023), Definition 1.2 (Room
    frame of type t^u) and Definition 1.3 (skew);
  * the incomplete version used in FOUR.md (Chen and Zhu 1996, Section 3):
    some points of each hole are "marked", and two points are compatible
    when they lie in different holes and are not both marked.

Claim under test: a skew Room frame of type t^4 exists for every t >= 6 with
t = 2 (mod 4).

What this program does (standard library only):
  1. checks the five lists of four_seeds.json against the definition
     (4^4, the incomplete (6,2)^4, 6^4, 10^4, 14^4), with mutations that
     must be refused;
  2. compares the lists with the full arrays on file (10, and 6 and 14 if
     the published files are present) and checks the stated symmetries;
  3. rebuilds, with its own code, the construction of FOUR.md (five-column
     orthogonal array on Z_v or GF(4), GF(8); one small frame per row; one
     filler on the extra points) and odd inflation, and checks every
     resulting full array t^4 for t = 6, 10, ..., TMAX against Stinson's
     definition, plus extra (v, e) pairs and controls that must fail;
  4. checks the arithmetic of the case split for every t up to 10^7.

Usage:  python -I -S <this file> [TMAX=150] [--seeds four_seeds.json]
(about 10 seconds for TMAX = 150 and a few minutes for TMAX = 402).
Exit code 0 only if every test gives the expected answer.
"""
import json
import os
import sys
from math import gcd

U = 4


# --------------------------------------------------------------------------
# The definition
# --------------------------------------------------------------------------
def is_int(x):
    return type(x) is int


def check_frame(N, group, marked, placements):
    """Exact test of a skew (incomplete) Room frame.

    Points, rows, columns and symbols are 0..N-1.  group[p] is the hole of
    p; marked[p] says p belongs to the missing subframe.  p, q compatible:
    group[p] != group[q] and not (marked[p] and marked[q]).
    placements: iterable of (r, c, x, y): cell (r, c) holds the pair {x, y}.

    Tested, with nothing assumed about symmetry:
      (a) every entry is a plain integer in range, x != y, no cell twice;
      (b) a filled cell has compatible indices (so holes are empty), and
          for compatible r, c exactly one of (r, c), (c, r) is filled (skew,
          Definition 1.3: precisely one of the two cells is empty);
      (c) every filled cell holds a compatible pair, and every compatible
          unordered pair of symbols is in exactly one cell;
      (d) row s and column s hold each symbol compatible with s exactly once
          and no other symbol.
    With no marked point this is Definition 1.2 (1)-(5) with Definition 1.3.
    Returns (True, number of filled cells) or (False, reason).
    """
    if len(group) != N or len(marked) != N:
        return False, "bad group or marked table"
    cell = {}
    for pl in placements:
        if len(pl) != 4 or not all(is_int(z) for z in pl):
            return False, "placement is not four integers: %r" % (pl,)
        r, c, x, y = pl
        if not (0 <= r < N and 0 <= c < N and 0 <= x < N and 0 <= y < N):
            return False, "label out of range: %r" % (pl,)
        if x == y:
            return False, "cell (%d,%d) holds a repeated symbol" % (r, c)
        if (r, c) in cell:
            return False, "cell (%d,%d) filled twice" % (r, c)
        cell[(r, c)] = (x, y)

    def compat(p, q):
        return group[p] != group[q] and not (marked[p] and marked[q])

    # (b)
    for (r, c) in cell:
        if not compat(r, c):
            return False, "filled cell (%d,%d) in a hole or on two marked points" % (r, c)
    n_compat = 0
    for r in range(N):
        gr, mr = group[r], marked[r]
        for c in range(r + 1, N):
            if group[c] != gr and not (mr and marked[c]):
                n_compat += 1
                if ((r, c) in cell) == ((c, r) in cell):
                    return False, "skew fails at cells (%d,%d), (%d,%d)" % (r, c, c, r)
    if len(cell) != n_compat:
        return False, "filled cells %d, expected %d" % (len(cell), n_compat)
    # (c)
    seen = set()
    for (r, c), (x, y) in cell.items():
        if not compat(x, y):
            return False, "cell (%d,%d) holds an incompatible pair {%d,%d}" % (r, c, x, y)
        key = (x, y) if x < y else (y, x)
        if key in seen:
            return False, "pair {%d,%d} occurs twice" % key
        seen.add(key)
    if len(seen) != n_compat:
        return False, "distinct pairs %d, expected %d" % (len(seen), n_compat)
    # (d)
    row = [bytearray(N) for _ in range(N)]
    col = [bytearray(N) for _ in range(N)]
    for (r, c), (x, y) in cell.items():
        for z in (x, y):
            if row[r][z]:
                return False, "symbol %d twice in row %d" % (z, r)
            row[r][z] = 1
            if col[c][z]:
                return False, "symbol %d twice in column %d" % (z, c)
            col[c][z] = 1
    for s in range(N):
        rs, cs, gs, ms = row[s], col[s], group[s], marked[s]
        for x in range(N):
            want = 1 if (group[x] != gs and not (ms and marked[x])) else 0
            if rs[x] != want:
                return False, "row %d and symbol %d: found %d, expected %d" % (s, x, rs[x], want)
            if cs[x] != want:
                return False, "column %d and symbol %d: found %d, expected %d" % (s, x, cs[x], want)
    return True, len(cell)


def uniform(b, d=0):
    """Four consecutive holes of size b, the last d points of each marked."""
    N = U * b
    return N, [p // b for p in range(N)], [p % b >= b - d for p in range(N)]


def check_array(array, holes):
    """Stinson's definition on a full array (None or [x, y] per cell) with
    the holes given as lists of points."""
    N = len(array)
    group = [None] * N
    sizes = set()
    for h, hole in enumerate(holes):
        sizes.add(len(hole))
        for p in hole:
            if not is_int(p) or not 0 <= p < N or group[p] is not None:
                return False, "holes are not a partition"
            group[p] = h
    if None in group or len(sizes) != 1:
        return False, "holes are not a partition into equal parts"
    pl = []
    for r, line in enumerate(array):
        if not isinstance(line, list) or len(line) != N:
            return False, "row %d has the wrong length" % r
        for c, e in enumerate(line):
            if e is None:
                continue
            if not isinstance(e, list) or len(e) != 2:
                return False, "cell (%d,%d) is not a pair" % (r, c)
            pl.append((r, c, e[0], e[1]))
    return check_frame(N, group, [False] * N, pl)


# --------------------------------------------------------------------------
# The construction of FOUR.md, written again from its text
# --------------------------------------------------------------------------
def gf_mul(a, b, m, poly):
    """Product in GF(2^m), elements as bit masks, modulus poly."""
    r = 0
    while b:
        if b & 1:
            r ^= a
        b >>= 1
        a <<= 1
        if a >> m & 1:
            a ^= poly
    return r


def rows5(v):
    """The v*v rows (x, y, x+y, x+alpha*y, x+beta*y)."""
    if v in (4, 8):
        m, poly = (2, 0b111) if v == 4 else (3, 0b1011)
        return [(x, y, x ^ y, x ^ gf_mul(2, y, m, poly), x ^ gf_mul(3, y, m, poly))
                for x in range(v) for y in range(v)]
    return [(x, y, (x + y) % v, (x + 2 * y) % v, (x + 3 * y) % v)
            for x in range(v) for y in range(v)]


def is_oa(rows, v):
    """Every two of the five coordinates take every ordered pair once."""
    if len(rows) != v * v:
        return False
    for i in range(5):
        for j in range(i + 1, 5):
            if len({(r[i], r[j]) for r in rows}) != v * v:
                return False
    return True


def inflate(placements, b, s):
    """Odd inflation: cell (r, c) with {x, y} becomes the s by s block with
    {(x, i+j), (y, i+2j)} in position (i, j); point (p, i) of hole h gets
    the label s*p + i, so holes stay consecutive, of size b*s."""
    out = []
    for r, c, x, y in placements:
        for i in range(s):
            for j in range(s):
                out.append((s * r + i, s * c + j, s * x + (i + j) % s, s * y + (i + 2 * j) % s))
    return out


def assemble(v, e, seeds, rows=None):
    """t = 4v + e.  Hole h: ordinary points (a, j), a in 0..v-1, j in 0..3,
    label h*t + 4a + j; extra points (p, k), p in 0..e/2-1, k in 0..1,
    label h*t + 4v + 2p + k."""
    t = 4 * v + e
    if rows is None:
        rows = rows5(v)
    out = []
    four, gap = seeds["4"], seeds["gap"]
    for row in rows:
        q = row[4]
        if q < e // 2:
            def f(p, row=row, q=q):
                h, j = divmod(p, 6)
                return h * t + 4 * row[h] + j if j < 4 else h * t + 4 * v + 2 * q + (j - 4)
            src = gap
        else:
            def f(p, row=row):
                h, j = divmod(p, 4)
                return h * t + 4 * row[h] + j
            src = four
        for r, c, x, y in src:
            out.append((f(r), f(c), f(x), f(y)))
    if e == 18:
        filler = inflate(seeds["6"], 6, 3)
    else:
        filler = seeds[str(e)]

    def g(p):
        h, m = divmod(p, e)
        return h * t + 4 * v + m
    for r, c, x, y in filler:
        out.append((g(r), g(c), g(x), g(y)))
    return t, out


def allowed_v(v):
    return v in (4, 8) or (v >= 5 and gcd(v, 6) == 1)


def plan(t):
    """The case split of FOUR.md, section Coverage."""
    assert t >= 6 and t % 4 == 2
    if t % 3 == 0:
        s = t // 6
        assert s % 2 == 1 and 6 * s == t
        return ("inflate", s)
    if t in (10, 14):
        return ("direct", t)
    n = (t - 6) // 4
    assert 4 * n + 6 == t and n >= 4 and n % 3 != 0
    if n in (4, 8) or n % 2 == 1:
        v, e = n, 6
    elif n == 10:
        v, e = 8, 14
    else:
        assert n >= 14
        v, e = n - 3, 18
    assert allowed_v(v) and e in (6, 14, 18) and e <= 2 * v and 4 * v + e == t
    return ("assemble", v, e)


def build(t, seeds):
    p = plan(t)
    if p[0] == "inflate":
        return inflate(seeds["6"], 6, p[1])
    if p[0] == "direct":
        return [tuple(z) for z in seeds[str(t)]]
    return assemble(p[1], p[2], seeds)[1]


# --------------------------------------------------------------------------
# Tests
# --------------------------------------------------------------------------
FAILS = []


def expect(name, got, want=True, note=""):
    ok = (got == want)
    print("%-4s %s%s" % ("ok" if ok else "FAIL", name, ("  " + note) if note else ""))
    if not ok:
        FAILS.append(name)
    sys.stdout.flush()


def perm_order(p):
    q, k = list(p), 1
    ident = list(range(len(p)))
    while q != ident:
        q = [p[z] for z in q]
        k += 1
    return k


def orbits(placements, gens):
    """Orbit lengths of the set of placements (cell with its unordered pair)
    under the group generated by gens, or None if the set is not invariant."""
    def norm(r, c, x, y):
        return (r, c, min(x, y), max(x, y))
    S = {norm(*p) for p in placements}
    left, lengths = set(S), []
    while left:
        start = next(iter(left))
        orb, todo = {start}, [start]
        while todo:
            r, c, x, y = todo.pop()
            for g in gens:
                n = norm(g[r], g[c], g[x], g[y])
                if n not in S:
                    return None
                if n not in orb:
                    orb.add(n)
                    todo.append(n)
        left -= orb
        lengths.append(len(orb))
    return sorted(lengths)


def mutations(pl):
    """Damaged copies that must all be refused."""
    pl = [tuple(p) for p in pl]
    r, c, x, y = pl[0]
    out = {}
    out["first cell moved to its transpose"] = [(c, r, x, y)] + pl[1:]
    out["one placement deleted"] = pl[1:]
    out["one placement doubled"] = pl + [pl[0]]
    out["one symbol changed"] = [(r, c, x, (y + 1) % (max(max(p) for p in pl) + 1))] + pl[1:]
    out["a true/false label"] = [(r, c, x, True)] + pl[1:]
    # two cells of one row exchange their pairs
    for k in range(1, len(pl)):
        if pl[k][0] == r:
            r2, c2, x2, y2 = pl[k]
            m = list(pl)
            m[0], m[k] = (r, c, x2, y2), (r2, c2, x, y)
            out["two pairs exchanged within a row"] = m
            break
    # two cells of one column exchange their pairs
    for k in range(1, len(pl)):
        if pl[k][1] == c:
            r2, c2, x2, y2 = pl[k]
            m = list(pl)
            m[0], m[k] = (r, c, x2, y2), (r2, c2, x, y)
            out["two pairs exchanged within a column"] = m
            break
    # the whole array transposed is still a frame: not a mutation.
    return out


def main(argv):
    tmax = 150
    seeds_path = "four_seeds.json"
    args = list(argv)
    while args:
        a = args.pop(0)
        if a == "--seeds":
            seeds_path = args.pop(0)
        else:
            tmax = int(a)
    here = os.path.dirname(os.path.abspath(seeds_path))
    with open(seeds_path, "r", encoding="utf-8") as fh:
        seeds = json.load(fh)
    expect("seed file has exactly the five lists", sorted(seeds), sorted(["4", "gap", "6", "10", "14"]))

    print("\n== 1. The five lists against the definition ==")
    spec = [("4", 4, 0, 96), ("gap", 6, 2, 192), ("6", 6, 0, 216), ("10", 10, 0, 600), ("14", 14, 0, 1176)]
    for key, b, d, count in spec:
        N, group, marked = uniform(b, d)
        ok, info = check_frame(N, group, marked, seeds[key])
        expect("list %s: skew %sframe, holes %d, marked %d" % (key, "incomplete " if d else "", b, d),
               (ok, info), (True, count), "%s filled cells" % (info,))
        for name, bad in mutations(seeds[key]).items():
            ok2, why = check_frame(N, group, marked, bad)
            expect("  list %s refused: %s" % (key, name), ok2, False, str(why)[:70])
    # the incomplete list is not a complete frame, and the marked points matter
    N, group, marked = uniform(6, 0)
    expect("list gap is refused as a complete 6^4", check_frame(N, group, marked, seeds["gap"])[0], False)
    N, group, marked = uniform(6, 2)
    expect("list 6 is refused as an incomplete (6,2)^4", check_frame(N, group, marked, seeds["6"])[0], False)

    print("\n== 2. Files on record and stated symmetries ==")
    def from_file(path):
        with open(path, "r", encoding="utf-8") as fh:
            d = json.load(fh)
        ok, info = check_array(d["array"], d["holes"])
        cells = {(r, c, min(e), max(e)) for r, line in enumerate(d["array"]) for c, e in enumerate(line) if e is not None}
        return ok, info, cells, d["holes"]
    def as_set(pl):
        return {(r, c, min(x, y), max(x, y)) for r, c, x, y in pl}
    for key, rel in (("10", "solutions/frame_10_4_z33.json"), ("10", "frame_10_4.json"),
                     ("6", "release/skew-room-frames/frame_6_4.json"), ("6", "frame_6_4.json"),
                     ("14", "release/skew-room-frames/frame_14_4.json"), ("14", "frame_14_4.json"),
                     ("14", "solutions/skew_room_frame_14_4_f21.json")):
        path = os.path.join(here, rel)
        if not os.path.exists(path):
            continue
        ok, info, cells, holes = from_file(path)
        b = int(key)
        consecutive = holes == [list(range(b * h, b * h + b)) for h in range(U)]
        expect("%s: full array passes Definition 1.2 and 1.3" % rel, ok, True, str(info))
        expect("%s: same cells as list %s, holes consecutive" % (rel, key), (cells == as_set(seeds[key]), consecutive), (True, True))
    # size 10: group of order 15
    A = list(range(40))
    B = list(range(40))
    for h in range(3):
        for a in range(2):
            for bb in range(5):
                A[10 * h + 5 * a + bb] = 10 * h + 5 * a + (bb + 1) % 5
        for m in range(10):
            B[10 * h + m] = 10 * ((h + 1) % 3) + m
    for cyc in ((30, 31, 32), (33, 34, 35), (36, 37, 38)):
        for i in range(3):
            B[cyc[i]] = cyc[(i + 1) % 3]
    expect("size 10: generators have orders 5 and 3 and commute",
           (perm_order(A), perm_order(B), [A[B[z]] for z in range(40)] == [B[A[z]] for z in range(40)]), (5, 3, True))
    expect("size 10: invariant, 40 orbits of 15 cells", orbits(seeds["10"], [A, B]), [15] * 40)
    # gap: order 4
    C = list(range(24))
    for h in range(4):
        for j in range(4):
            C[6 * h + j] = 6 * h + (j + 1) % 4
        C[6 * h + 4], C[6 * h + 5] = 6 * h + 5, 6 * h + 4
    expect("gap: invariant under the order-4 map, 48 orbits of 4 cells", (perm_order(C), orbits(seeds["gap"], [C])), (4, [4] * 48))

    print("\n== 3. Orthogonal arrays, inflation, assembly ==")
    for v in (4, 5, 7, 8, 11, 13, 17, 19, 23, 25, 29, 31, 35, 49, 55, 77, 121):
        expect("five columns, every two orthogonal, v = %d" % v, is_oa(rows5(v), v) and allowed_v(v))
    for v in (6, 9, 10, 12, 15):
        expect("  control: residues modulo %d do not give it" % v, is_oa([(x, y, (x + y) % v, (x + 2 * y) % v, (x + 3 * y) % v)
                                                                   for x in range(v) for y in range(v)], v), False)
    for key, b, ss in (("6", 6, (1, 3, 5, 7, 9)), ("14", 14, (3, 5)), ("10", 10, (3, 5)), ("4", 4, (3, 5, 7))):
        for s in ss:
            N, group, marked = uniform(b * s)
            ok, info = check_frame(N, group, marked, inflate(seeds[key], b, s))
            expect("inflation of list %s by %d gives %d^4" % (key, s, b * s), ok, True, str(info))
    N, group, marked = uniform(12)
    expect("  control: the same formula with the even factor 2 is refused", check_frame(N, group, marked, inflate(seeds["6"], 6, 2))[0], False)
    # every admissible (v, e) for small v, not only the ones the case split uses
    for v in (4, 5, 7, 8, 11, 13):
        for e in (6, 14, 18):
            if e > 2 * v:
                continue
            t, pl = assemble(v, e, seeds)
            N, group, marked = uniform(t)
            ok, info = check_frame(N, group, marked, pl)
            expect("assembly v = %d, e = %d gives %d^4" % (v, e, t), (ok, info), (True, 6 * t * t), "%s cells" % (info,))
    # controls that must fail
    for v, e, why in ((5, 14, "e > 2v"), (4, 14, "e > 2v"), (7, 18, "e > 2v")):
        t, pl = assemble(v, e, seeds)
        N, group, marked = uniform(t)
        expect("  control: v = %d, e = %d (%s) is refused" % (v, e, why), check_frame(N, group, marked, pl)[0], False)
    for v in (6, 9):
        rows = [(x, y, (x + y) % v, (x + 2 * y) % v, (x + 3 * y) % v) for x in range(v) for y in range(v)]
        t, pl = assemble(v, 6, seeds, rows)
        N, group, marked = uniform(t)
        expect("  control: residues modulo %d with e = 6 are refused" % v, check_frame(N, group, marked, pl)[0], False)
    t, pl = assemble(5, 6, seeds)
    N, group, marked = uniform(t)
    bad = dict(seeds)
    bad["gap"] = seeds["6"]
    expect("  control: complete 6^4 in place of the incomplete frame is refused", check_frame(N, group, marked, assemble(5, 6, bad)[1])[0], False)
    for name, m in mutations(pl).items():
        expect("  control on 26^4 refused: %s" % name, check_frame(N, group, marked, m)[0], False)

    print("\n== 4. Every t = 2 (mod 4) from 6 to %d, built by the case split ==" % tmax)
    done = []
    for t in range(6, tmax + 1, 4):
        pl = build(t, seeds)
        N, group, marked = uniform(t)
        ok, info = check_frame(N, group, marked, pl)
        expect("%d^4 by %s" % (t, " ".join(str(z) for z in plan(t))), (ok, info), (True, 6 * t * t), "%s cells" % (info,))
        done.append(t)
    print("\n== 5. The case split covers every t = 2 (mod 4), 6 <= t <= 10^7 ==")
    bad_t = None
    kinds = {}
    for t in range(6, 10 ** 7 + 1, 4):
        try:
            p = plan(t)
        except AssertionError:
            bad_t = t
            break
        if p[0] == "assemble":
            k = "assemble e=%d" % p[2]
            if 4 * p[1] + p[2] != t or not allowed_v(p[1]) or p[2] > 2 * p[1]:
                bad_t = t
                break
        elif p[0] == "inflate":
            k = "inflate"
            if 6 * p[1] != t or p[1] % 2 != 1:
                bad_t = t
                break
        else:
            k = "direct"
        kinds[k] = kinds.get(k, 0) + 1
    expect("case split valid for all 2,499,999 sizes", bad_t, None, str(sorted(kinds.items())))

    print()
    if FAILS:
        print("FAILED: %d test(s): %s" % (len(FAILS), "; ".join(FAILS)))
        return 1
    print("ALL TESTS GAVE THE EXPECTED ANSWER (sizes built and checked: %d, from %d to %d)" % (len(done), done[0], done[-1]))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))

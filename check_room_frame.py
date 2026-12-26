#!/usr/bin/env python3
"""check_room_frame.py -- exact checker for (skew) Room frames of type t^u.

Written from the definitions in D. R. Stinson, "In the frame", Bull. ICA 98 (2023) 60-89:

  Definition 1.2.  S a set of tu symbols partitioned into u sets S_1..S_u of size t.
  A Room frame of type t^u is a tu x tu array F such that
    1. rows and columns of F are indexed by S,
    2. every cell is empty or contains an unordered pair of symbols of S,
    3. the subarrays S_i x S_i are empty (the holes),
    4. if s in S_i, then row s and column s each contain every symbol of S \\ S_i exactly once,
    5. the unordered pairs occurring in F are precisely the pairs {x,y} with x,y in
       different S_i's, each in exactly one cell.
  Definition 1.3.  F is skew if for all r,s not in the same S_i precisely one of F(r,s),
  F(s,r) is empty.
  Definitions 2.1, 2.2 (frame starters in G \\ H, orthogonal, skew-orthogonal), G = Z_g cyclic,
  H = the subgroup of order t (the multiples of u = g/t).

Standard library only.  Symbols are the integers 0..tu-1 and row/column k of the array is
row/column of symbol k.  Usage:

  python -I -S check_room_frame.py                (everything below, on the files of this repository)
  python -I -S check_room_frame.py --selftest
  python -I -S check_room_frame.py --starters starters_t5.json
  python -I -S check_room_frame.py --frame frame_6_4.json [--inflate 3,5,7,9]
  python -I -S check_room_frame.py --export DIR   (writes the five 5t x 5t arrays as DIR/frame_<t>_5.json)

Exit code 0 only if every requested check passes.
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def _is_int(x):
    return type(x) is int  # bool is refused


def check_room_frame(array, holes, skew=True):
    """Exact test of Definition 1.2 (and 1.3 when skew=True).  Returns (ok, message)."""
    if not isinstance(holes, (list, tuple)) or len(holes) == 0:
        return False, "holes: not a non-empty list"
    u = len(holes)
    if not isinstance(holes[0], (list, tuple)) or len(holes[0]) == 0:
        return False, "holes: first hole is not a non-empty list"
    t = len(holes[0])
    n = t * u
    hole_of = {}
    for i, h in enumerate(holes):
        if not isinstance(h, (list, tuple)) or len(h) != t:
            return False, "holes: hole %d does not have %d symbols" % (i, t)
        for s in h:
            if not _is_int(s):
                return False, "holes: symbol %r is not an integer" % (s,)
            if s < 0 or s >= n:
                return False, "holes: symbol %r outside 0..%d" % (s, n - 1)
            if s in hole_of:
                return False, "holes: symbol %d listed twice" % s
            hole_of[s] = i
    if len(hole_of) != n:
        return False, "holes: do not partition 0..%d" % (n - 1)
    hole = [hole_of[s] for s in range(n)]

    if not isinstance(array, (list, tuple)) or len(array) != n:
        return False, "array: not %d rows" % n
    for r in range(n):
        if not isinstance(array[r], (list, tuple)) or len(array[r]) != n:
            return False, "array: row %d does not have %d cells" % (r, n)

    filled = [[False] * n for _ in range(n)]
    rowcnt = [[0] * n for _ in range(n)]
    colcnt = [[0] * n for _ in range(n)]
    seen = set()
    nfilled = 0
    for r in range(n):
        row = array[r]
        for c in range(n):
            cell = row[c]
            if cell is None:
                continue
            if not isinstance(cell, (list, tuple)) or len(cell) != 2:
                return False, "cell (%d,%d): not empty and not a pair" % (r, c)
            x, y = cell[0], cell[1]
            if not _is_int(x) or not _is_int(y):
                return False, "cell (%d,%d): non-integer symbol" % (r, c)
            if x < 0 or x >= n or y < 0 or y >= n:
                return False, "cell (%d,%d): symbol out of range" % (r, c)
            if x == y:
                return False, "cell (%d,%d): pair of equal symbols" % (r, c)
            if hole[r] == hole[c]:
                return False, "cell (%d,%d): filled cell inside a hole" % (r, c)
            if hole[x] == hole[y]:
                return False, "cell (%d,%d): pair {%d,%d} inside one hole" % (r, c, x, y)
            key = (x, y) if x < y else (y, x)
            if key in seen:
                return False, "pair {%d,%d} occurs in two cells" % key
            seen.add(key)
            filled[r][c] = True
            rowcnt[r][x] += 1
            rowcnt[r][y] += 1
            colcnt[c][x] += 1
            colcnt[c][y] += 1
            nfilled += 1

    for s in range(n):
        for x in range(n):
            want = 0 if hole[x] == hole[s] else 1
            if rowcnt[s][x] != want:
                return False, "row %d holds symbol %d %d times, wanted %d" % (s, x, rowcnt[s][x], want)
            if colcnt[s][x] != want:
                return False, "column %d holds symbol %d %d times, wanted %d" % (s, x, colcnt[s][x], want)

    missing = 0
    for x in range(n):
        for y in range(x + 1, n):
            if hole[x] != hole[y] and (x, y) not in seen:
                missing += 1
    if missing:
        return False, "%d pairs from different holes occur in no cell" % missing
    expected = t * t * u * (u - 1) // 2
    if nfilled != expected or len(seen) != expected:
        return False, "filled cells %d, wanted %d" % (nfilled, expected)

    if skew:
        for r in range(n):
            for c in range(r + 1, n):
                if hole[r] != hole[c] and filled[r][c] == filled[c][r]:
                    return False, "not skew at cells (%d,%d),(%d,%d): %s" % (
                        r, c, c, r, "both filled" if filled[r][c] else "both empty")
    return True, "%sRoom frame of type %d^%d: side %d, %d filled cells" % (
        "skew " if skew else "", t, u, n, nfilled)


def check_frame_starter(pairs, g, u):
    """Definition 2.1 in G = Z_g with H = uZ_g (order g/u)."""
    if g % u:
        return False, "u does not divide g"
    t = g // u
    want = (g - t) // 2
    if not isinstance(pairs, (list, tuple)) or len(pairs) != want:
        return False, "starter: %s pairs, wanted %d" % (len(pairs) if isinstance(pairs, (list, tuple)) else "?", want)
    elems = [0] * g
    diffs = [0] * g
    for p in pairs:
        if not isinstance(p, (list, tuple)) or len(p) != 2 or not _is_int(p[0]) or not _is_int(p[1]):
            return False, "starter: bad pair %r" % (p,)
        x, y = p
        if not (0 <= x < g and 0 <= y < g):
            return False, "starter: element out of range in %r" % (p,)
        elems[x] += 1
        elems[y] += 1
        diffs[(x - y) % g] += 1
        diffs[(y - x) % g] += 1
    for z in range(g):
        want_z = 0 if z % u == 0 else 1
        if elems[z] != want_z:
            return False, "starter: element %d occurs %d times, wanted %d" % (z, elems[z], want_z)
        if diffs[z] != want_z:
            return False, "starter: difference %d occurs %d times, wanted %d" % (z, diffs[z], want_z)
    return True, "frame starter"


def starters_to_frame(S1, S2, g, u, skew=True):
    """Definitions 2.1/2.2, then the array: pair {x_i+k, y_i+k} goes in row k, column k+a_i,
    a_i = y_i - v_i.  The array is afterwards tested from Definition 1.2/1.3 by itself.
    Returns (ok, message, array, holes, adders)."""
    for name, S in (("S1", S1), ("S2", S2)):
        ok, msg = check_frame_starter(S, g, u)
        if not ok:
            return False, name + ": " + msg, None, None, None
    by_diff = {}
    for (a, b) in S2:
        by_diff[(b - a) % g] = (a, b)
        by_diff[(a - b) % g] = (b, a)
    adders = []
    for (x, y) in S1:
        uu, vv = by_diff[(y - x) % g]
        a = (y - vv) % g
        if (x - uu) % g != a:
            return False, "internal: translate mismatch", None, None, None
        adders.append(a)
    for a in adders:
        if a % u == 0:
            return False, "orthogonality 1 fails: adder %d lies in H" % a, None, None, None
    if len(set(adders)) != len(adders):
        return False, "orthogonality 2 fails: repeated adder", None, None, None
    if skew:
        both = set(adders) | set((-a) % g for a in adders)
        if len(both) != 2 * len(adders) or both != set(z for z in range(g) if z % u):
            return False, "not skew-orthogonal: adders and negatives are not exactly G \\ H", None, None, None
    array = [[None] * g for _ in range(g)]
    for (x, y), a in zip(S1, adders):
        for k in range(g):
            r, c = k, (k + a) % g
            if array[r][c] is not None:
                return False, "cell (%d,%d) filled twice" % (r, c), None, None, None
            array[r][c] = [(x + k) % g, (y + k) % g]
    holes = [[z for z in range(g) if z % u == j] for j in range(u)]
    return True, "skew-orthogonal frame starters" if skew else "orthogonal frame starters", array, holes, adders


def same_pairs(A, B):
    return sorted(tuple(sorted(p)) for p in A) == sorted(tuple(sorted(p)) for p in B)


# ---------------------------------------------------------------- inflation

def mols_pair(s):
    """Two orthogonal Latin squares of side s, tested here before use."""
    if s % 2 == 1:
        L1 = [[(i + j) % s for j in range(s)] for i in range(s)]
        L2 = [[(i + 2 * j) % s for j in range(s)] for i in range(s)]
    elif s == 4:
        m2 = [0, 2, 3, 1]  # multiplication by a primitive element of GF(4)
        L1 = [[i ^ j for j in range(4)] for i in range(4)]
        L2 = [[i ^ m2[j] for j in range(4)] for i in range(4)]
    else:
        raise ValueError("no built-in MOLS of side %d" % s)
    full = set(range(s))
    for L in (L1, L2):
        for i in range(s):
            assert set(L[i]) == full and set(L[j][i] for j in range(s)) == full
    assert len(set((L1[i][j], L2[i][j]) for i in range(s) for j in range(s))) == s * s
    return L1, L2


def inflate(array, holes, s):
    """Symbol x becomes x*s+k (k in 0..s-1); the filled cell (r,c) = {x,y} becomes the s x s
    block with {x*s+L1[i][j], y*s+L2[i][j]} in cell (r*s+i, c*s+j); empty cells stay empty."""
    L1, L2 = mols_pair(s)
    n = len(array)
    big = [[None] * (n * s) for _ in range(n * s)]
    for r in range(n):
        for c in range(n):
            cell = array[r][c]
            if cell is None:
                continue
            x, y = cell
            for i in range(s):
                for j in range(s):
                    big[r * s + i][c * s + j] = [x * s + L1[i][j], y * s + L2[i][j]]
    return big, [[x * s + k for x in h for k in range(s)] for h in holes]


# ---------------------------------------------------------------- self-test

def _controls(array, holes, label):
    """Damaged copies of a valid skew frame; every one must be refused."""
    import copy
    n = len(array)
    hole = {}
    for i, h in enumerate(holes):
        for s in h:
            hole[s] = i
    cells = [(r, c) for r in range(n) for c in range(n) if array[r][c] is not None]
    bad = []
    r0, c0 = cells[0]
    A = copy.deepcopy(array); A[c0][r0] = A[r0][c0]; A[r0][c0] = None
    bad.append(("cell moved to its transpose", A))
    A = copy.deepcopy(array); A[r0][c0] = None
    bad.append(("cell deleted", A))
    A = copy.deepcopy(array); A[r0][r0] = list(array[r0][c0]); A[r0][c0] = None
    bad.append(("cell moved into a hole", A))
    # swap the contents of two filled cells of one row (keeps the row, breaks columns)
    rr = [c for c in range(n) if array[r0][c] is not None]
    A = copy.deepcopy(array); A[r0][rr[0]], A[r0][rr[1]] = A[r0][rr[1]], A[r0][rr[0]]
    bad.append(("two cells of a row swapped", A))
    # exchange one symbol between two cells of a row (keeps rows and columns counts of the row)
    A = copy.deepcopy(array)
    A[r0][rr[0]] = [array[r0][rr[0]][0], array[r0][rr[1]][1]]
    A[r0][rr[1]] = [array[r0][rr[1]][0], array[r0][rr[0]][1]]
    bad.append(("symbols exchanged between two cells", A))
    A = copy.deepcopy(array); A[r0][c0] = [A[r0][c0][0], True]
    bad.append(("bool symbol", A))
    A = [list(row) for row in zip(*array)]
    okT, _ = check_room_frame(A, holes, skew=True)
    if not okT:
        return False, label + ": the transpose of a skew frame was refused"
    for name, A in bad:
        ok, msg = check_room_frame(A, holes, skew=True)
        if ok:
            return False, "%s: control '%s' was accepted" % (label, name)
        ok2, _ = check_room_frame(A, holes, skew=False)
        if ok2:
            return False, "%s: control '%s' was accepted as a non-skew frame" % (label, name)
    return True, "%s: transpose accepted, %d damaged copies refused" % (label, len(bad))


def _nonskew_control():
    """Search Z_11 (type 1^11) for orthogonal starters that are not skew: the frame must pass
    with skew=False and fail with skew=True."""
    g = 11
    starters = []

    def rec(d, used, cur):
        if d == 6:
            starters.append(list(cur))
            return
        for x in range(1, g):
            y = (x + d) % g
            if y == 0 or x in used or y in used:
                continue
            used.add(x); used.add(y); cur.append([x, y])
            rec(d + 1, used, cur)
            cur.pop(); used.discard(x); used.discard(y)

    rec(1, set(), [])
    for i in range(len(starters)):
        for j in range(len(starters)):
            if i == j:
                continue
            ok, msg, arr, holes, adders = starters_to_frame(starters[i], starters[j], g, g, skew=False)
            if not ok:
                continue
            ok_s, _, _, _, _ = starters_to_frame(starters[i], starters[j], g, g, skew=True)
            if ok_s:
                continue
            a, m1 = check_room_frame(arr, holes, skew=False)
            b, m2 = check_room_frame(arr, holes, skew=True)
            if a and not b:
                return True, "non-skew Room frame 1^11 from Z_11 starters %d,%d: accepted without skew, refused with skew (%s)" % (i, j, m2)
            return False, "non-skew control: frame=%s skew=%s" % (a, b)
    return False, "non-skew control: no example found"


def selftest():
    ok_all = True
    ex = [
        ("Stinson Ex 2.1, 2^5 in Z_10", 10, 5,
         [[3, 4], [7, 9], [8, 1], [2, 6]], [[6, 7], [1, 3], [9, 2], [4, 8]]),
        ("Stinson Ex 2.2, 1^7 in Z_7", 7, 7,
         [[3, 4], [2, 5], [1, 6]], [[2, 3], [5, 1], [6, 4]]),
        ("Stinson Ex 2.3, 3^5 in Z_15", 15, 5,
         [[1, 2], [9, 11], [3, 6], [8, 12], [13, 4], [7, 14]],
         [[2, 3], [11, 13], [9, 12], [4, 8], [1, 7], [14, 6]]),
    ]
    for name, g, u, S1, S2 in ex:
        ok, msg, arr, holes, adders = starters_to_frame(S1, S2, g, u, skew=True)
        if ok:
            ok, msg = check_room_frame(arr, holes, skew=True)
        print("  %-32s %s  %s" % (name, "PASS" if ok else "FAIL", msg))
        ok_all &= ok
        if ok:
            ok2, msg2 = _controls(arr, holes, name)
            print("    %s  %s" % ("PASS" if ok2 else "FAIL", msg2))
            ok_all &= ok2
            if g == 15:
                for s in (3, 4, 5):
                    big, bh = inflate(arr, holes, s)
                    ok3, msg3 = check_room_frame(big, bh, skew=True)
                    print("    inflation by %d: %s  %s" % (s, "PASS" if ok3 else "FAIL", msg3))
                    ok_all &= ok3
    # a starter pair that is not orthogonal must be refused
    ok, msg, _, _, _ = starters_to_frame(ex[1][3], ex[1][3], 7, 7, skew=True)
    print("  S1 with itself (adder 0)         %s  %s" % ("PASS" if not ok else "FAIL", msg))
    ok_all &= (not ok)
    ok, msg = _nonskew_control()
    print("  %s  %s" % ("PASS" if ok else "FAIL", msg))
    ok_all &= ok
    return ok_all


# ---------------------------------------------------------------- the files of this repository

def check_u5_file(path):
    data = json.load(open(path, "r", encoding="utf-8"))
    ok_all = True
    types = []
    for e in data:
        t, u, g, mu = e["t"], e["u"], e["g"], e["mu"]
        S1, S2 = e["S1"], e["S2"]
        notes = []
        ok = (u == 5 and g == t * u and all(_is_int(v) for v in (t, u, g, mu)))
        msg = "bad parameters"
        if ok:
            ok, msg, arr, holes, adders = starters_to_frame(S1, S2, g, u, skew=True)
        if ok:
            ok, msg = check_room_frame(arr, holes, skew=True)
        if ok:
            mult = same_pairs([[(mu * x) % g, (mu * y) % g] for x, y in S1], S2)
            notes.append("S2 = mu*S1: %s" % mult)
            notes.append("mu=%d: mu mod 5 = %d, mu mod t = %d, mu^2 mod g = %d" % (mu, mu % 5, mu % t, (mu * mu) % g))
            claim_ok = mult and mu % 5 == 4 and mu % t == 1
            notes.append("S2 = mu*S1 with mu = -1 mod 5 and 1 mod t: %s" % ("holds" if claim_ok else "DOES NOT HOLD"))
            ok = ok and claim_ok
        print("  %-6s %s  %s%s" % ("%d^%d" % (t, u), "PASS" if ok else "FAIL", msg, ("; " + "; ".join(notes)) if notes else ""))
        ok_all &= ok
        types.append((t, u))
    return ok_all, types


def z3_symmetry(array, holes):
    """Is x -> x+6 mod 18 on 0..17, with some permutation of 18..23, an automorphism?"""
    n = len(array)
    if n != 24 or [sorted(h) for h in holes] != [list(range(6 * i, 6 * i + 6)) for i in range(4)]:
        return None, "holes are not 0-5, 6-11, 12-17, 18-23"
    sig = {x: (x + 6) % 18 for x in range(18)}
    for r in range(18):
        for c in range(18):
            cell = array[r][c]
            if cell is None:
                continue
            img = array[sig[r]][sig[c]]
            if img is None:
                return False, "cell (%d,%d) filled but its image is empty" % (r, c)
            for x in cell:
                if x >= 18:
                    lo = [y for y in cell if y < 18][0]
                    hi = [y for y in img if y >= 18]
                    if len(hi) != 1 or sig[lo] not in img:
                        return False, "image of cell (%d,%d) does not match" % (r, c)
                    if sig.get(x, hi[0]) != hi[0]:
                        return False, "no consistent action on 18..23"
                    sig[x] = hi[0]
    if sorted(sig) != list(range(24)) or sorted(sig.values()) != list(range(24)):
        return False, "action on 18..23 is not a permutation"
    for r in range(24):
        for c in range(24):
            cell = array[r][c]
            img = array[sig[r]][sig[c]]
            if (cell is None) != (img is None):
                return False, "not an automorphism at (%d,%d)" % (r, c)
            if cell is not None and sorted(sig[x] for x in cell) != sorted(img):
                return False, "not an automorphism at (%d,%d)" % (r, c)
    return True, "automorphism of order 3: x -> x+6 mod 18, and on 18..23: %s" % (
        {x: sig[x] for x in range(18, 24)},)


def check_frame_file(path, inflate_by=()):
    d = json.load(open(path, "r", encoding="utf-8"))
    array, holes = d["array"], d["holes"]
    ok, msg = check_room_frame(array, holes, skew=True)
    print("  %s  %s" % ("PASS" if ok else "FAIL", msg))
    if not ok:
        return False
    t, u = len(holes[0]), len(holes)
    c2, m2 = _controls(array, holes, "%d^%d" % (t, u))
    print("  %s  %s" % ("PASS" if c2 else "FAIL", m2))
    ok &= c2
    if t == 6 and u == 4:
        z, zm = z3_symmetry(array, holes)
        print("  symmetry of order 3: %s  %s" % ({True: "holds", False: "DOES NOT HOLD", None: "not tested"}[z], zm))
        ok &= (z is True)
    for s in inflate_by:
        big, bh = inflate(array, holes, s)
        o, m = check_room_frame(big, bh, skew=True)
        print("  inflation by %d: %s  %s" % (s, "PASS" if o else "FAIL", m))
        ok &= o
    return ok


def export(outdir):
    """Writes each five-hole frame as a full array, after testing it from the definition."""
    data = json.load(open(os.path.join(HERE, "starters_t5.json"), "r", encoding="utf-8"))
    if not os.path.isdir(outdir):
        os.makedirs(outdir)
    ok_all = True
    for e in data:
        ok, msg, arr, holes, adders = starters_to_frame(e["S1"], e["S2"], e["g"], e["u"], skew=True)
        if ok:
            ok, msg = check_room_frame(arr, holes, skew=True)
        if ok:
            path = os.path.join(outdir, "frame_%d_%d.json" % (e["t"], e["u"]))
            rows = ",\n".join("    " + json.dumps(r) for r in arr)
            with open(path, "w", encoding="utf-8", newline="\n") as f:
                f.write('{\n  "type": "%d^%d",\n  "t": %d,\n  "u": %d,\n  "holes": %s,\n  "array": [\n%s\n  ]\n}\n' % (
                    e["t"], e["u"], e["t"], e["u"], json.dumps(holes), rows))
            msg += "; written to " + path
        print("  %-6s %s  %s" % ("%d^%d" % (e["t"], e["u"]), "PASS" if ok else "FAIL", msg))
        ok_all &= ok
    return ok_all


def main(argv):
    ok = True
    mode = argv[1] if len(argv) > 1 else "--all"
    if mode in ("-h", "--help"):
        print(__doc__)
        return 0
    if mode not in ("--all", "--selftest", "--starters", "--frame", "--export") or (
            mode in ("--starters", "--frame", "--export") and len(argv) < 3):
        print(__doc__)
        return 2
    if mode == "--export":
        print("Export")
        ok &= export(argv[2])
    if mode in ("--selftest", "--all"):
        print("Self-test")
        ok &= selftest()
    if mode == "--starters" or mode == "--all":
        path = argv[2] if mode == "--starters" else os.path.join(HERE, "starters_t5.json")
        print("Starter pairs in " + path)
        o, types = check_u5_file(path)
        ok &= o
        if mode == "--all":
            want = [(17, 5), (19, 5), (23, 5), (29, 5), (31, 5)]
            same = sorted(types) == want
            print("  the file holds exactly 17^5, 19^5, 23^5, 29^5, 31^5: %s" % same)
            ok &= same
    if mode == "--frame" or mode == "--all":
        path = argv[2] if mode == "--frame" else os.path.join(HERE, "frame_6_4.json")
        inf = (3, 4, 5, 7, 9, 11)
        if mode == "--frame":
            inf = ()
            if "--inflate" in argv:
                inf = tuple(int(v) for v in argv[argv.index("--inflate") + 1].split(","))
        print("Frame in " + path)
        ok &= check_frame_file(path, inf)
    print("ALL PASS" if ok else "SOMETHING FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))

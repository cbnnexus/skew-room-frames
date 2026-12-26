#!/usr/bin/env python3
r"""
Standalone exact verifier for uniform skew Room frames of type t^u
and skew-orthogonal frame starter pairs (S1, S2) in finite abelian groups G \ H.

Definitions (Stinson 2023, 'In the frame', BICA 98, Definitions 1.2, 1.3, 2.1, 2.2):
  A Room frame of type t^u on a symbol set S of size n = t*u partitioned into
  u holes H_0, ..., H_{u-1} of size t is an n x n array F indexed by S such that:
    1. Every cell F[r][c] is either empty (None) or an unordered pair {x, y}
       of two distinct symbols x, y in S.
    2. For each hole H_i, the subarray H_i x H_i is completely empty.
    3. For each s in H_i, row s and column s each contain every symbol in
       S \ H_i exactly once (and no symbol from H_i).
    4. Every unordered pair {x, y} with x, y in different holes occurs in
       exactly one cell of F, and no pair with x, y in the same hole occurs.
  F is SKEW if in addition:
    5. For all r, c in S belonging to different holes, precisely one of
       F[r][c] and F[c][r] is non-empty (and the other is empty).

Usage:
  python -I -S verify_skew_room_frame.py --selftest
  python -I -S verify_skew_room_frame.py --starters file.json
  python -I -S verify_skew_room_frame.py --frame file.json
"""

from __future__ import annotations
import json
import sys
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple


def _is_strict_int(x: Any) -> bool:
    return isinstance(x, int) and not isinstance(x, bool)


def verify_skew_room_frame(
    array: Sequence[Sequence[Optional[Sequence[int]]]],
    holes: Sequence[Sequence[int]],
    require_skew: bool = True,
) -> Tuple[bool, str, Dict[str, Any]]:
    """
    Exact raw-definition verifier for a (skew) Room frame of type t^u.

    Parameters
    ----------
    array : n x n nested sequence of None or 2-element sequences [x, y] of strict ints.
            Rows and columns are indexed by symbols in canonical index order 0..n-1,
            OR if `holes` uses arbitrary strict ints we map via sorted symbol list?
            Wait: Definition 1.2 indexes rows and columns by S. We enforce that
            S = {0, 1, ..., n-1} so row r and column r correspond to symbol r directly,
            which makes skewness F(r, c) vs F(c, r) unambiguous and exact.
    holes : list of u lists, each of length t, partitioning {0, 1, ..., n-1}.
    require_skew : if True, enforces Definition 1.3 (skewness).

    Returns (ok, message, stats).
    """
    if not isinstance(holes, (list, tuple)) or len(holes) == 0:
        return False, "holes must be a non-empty list of holes", {}

    u = len(holes)
    if not isinstance(holes[0], (list, tuple)) or len(holes[0]) == 0:
        return False, "each hole must be a non-empty list of integers", {}
    t = len(holes[0])
    n = t * u

    hole_of: Dict[int, int] = {}
    for hi, h in enumerate(holes):
        if not isinstance(h, (list, tuple)) or len(h) != t:
            return False, f"hole {hi} has size {len(h) if isinstance(h, (list, tuple)) else 'invalid'}, expected uniform t={t}", {}
        for s in h:
            if not _is_strict_int(s):
                return False, f"non-integer symbol {s!r} in hole {hi}", {}
            if s < 0 or s >= n:
                return False, f"symbol {s} out of range 0..{n-1}", {}
            if s in hole_of:
                return False, f"duplicate symbol {s} across holes", {}
            hole_of[s] = hi

    if len(hole_of) != n:
        return False, f"holes cover {len(hole_of)} symbols, expected {n}", {}

    if not isinstance(array, (list, tuple)) or len(array) != n:
        return False, f"array has {len(array) if isinstance(array, (list, tuple)) else 'invalid'} rows, expected {n}", {}

    for r in range(n):
        row = array[r]
        if not isinstance(row, (list, tuple)) or len(row) != n:
            return False, f"row {r} has invalid length, expected {n}", {}

    expected_pairs = u * (u - 1) * t * t // 2
    row_seen = [bytearray(n) for _ in range(n)]
    col_seen = [bytearray(n) for _ in range(n)]
    pair_seen: Dict[Tuple[int, int], Tuple[int, int]] = {}
    filled_count = 0

    for r in range(n):
        hr = hole_of[r]
        row = array[r]
        rseen = row_seen[r]
        for c in range(n):
            cell = row[c]
            hc = hole_of[c]
            if hr == hc:
                if cell is not None:
                    return False, f"hole cell ({r}, {c}) in hole {hr} is non-empty: {cell!r}", {}
                continue

            if cell is None:
                continue

            if not isinstance(cell, (list, tuple)) or len(cell) != 2:
                return False, f"cell ({r}, {c}) must be None or a 2-element pair, got {cell!r}", {}
            x, y = cell[0], cell[1]
            if not (_is_strict_int(x) and _is_strict_int(y)):
                return False, f"cell ({r}, {c}) contains non-integer symbol: {cell!r}", {}
            if not (0 <= x < n and 0 <= y < n):
                return False, f"cell ({r}, {c}) symbol out of range: {cell!r}", {}
            if x == y:
                return False, f"cell ({r}, {c}) has repeated symbol {x}", {}
            if hole_of[x] == hole_of[y]:
                return False, f"cell ({r}, {c}) has intra-hole pair ({x}, {y}) in hole {hole_of[x]}", {}
            if hole_of[x] == hr or hole_of[y] == hr:
                return False, f"cell ({r}, {c}) contains symbol from row's own hole {hr}: {cell!r}", {}
            if hole_of[x] == hc or hole_of[y] == hc:
                return False, f"cell ({r}, {c}) contains symbol from col's own hole {hc}: {cell!r}", {}

            if rseen[x] or rseen[y]:
                return False, f"row {r} repeats symbol in cell ({r}, {c}): {cell!r}", {}
            rseen[x] = 1
            rseen[y] = 1

            cseen = col_seen[c]
            if cseen[x] or cseen[y]:
                return False, f"col {c} repeats symbol in cell ({r}, {c}): {cell!r}", {}
            cseen[x] = 1
            cseen[y] = 1

            pair = (x, y) if x < y else (y, x)
            if pair in pair_seen:
                return False, f"pair {pair} duplicated at {pair_seen[pair]} and ({r}, {c})", {}
            pair_seen[pair] = (r, c)
            filled_count += 1

    # Check every row and column contains every outside-hole symbol exactly once
    for s in range(n):
        hs = hole_of[s]
        rseen = row_seen[s]
        cseen = col_seen[s]
        for sym in range(n):
            want = 0 if hole_of[sym] == hs else 1
            if rseen[sym] != want:
                return False, f"row {s} symbol {sym} count {rseen[sym]} != {want}", {}
            if cseen[sym] != want:
                return False, f"col {s} symbol {sym} count {cseen[sym]} != {want}", {}

    if filled_count != expected_pairs or len(pair_seen) != expected_pairs:
        return False, f"filled cell count {filled_count} / unique pairs {len(pair_seen)} != expected {expected_pairs}", {}

    # Check skewness (Definition 1.3)
    skew_ok = True
    skew_violations = 0
    first_skew_err = ""
    for r in range(n):
        hr = hole_of[r]
        for c in range(r + 1, n):
            if hr == hole_of[c]:
                continue
            f_rc = array[r][c] is not None
            f_cr = array[c][r] is not None
            if f_rc == f_cr:
                skew_ok = False
                skew_violations += 1
                if not first_skew_err:
                    state = "both filled" if f_rc else "both empty"
                    first_skew_err = f"skew violation at ({r}, {c}) and ({c}, {r}): {state}"

    stats = {
        "t": t,
        "u": u,
        "side": n,
        "filled_cells": filled_count,
        "unique_cross_hole_pairs": len(pair_seen),
        "skew": skew_ok,
        "skew_violations": skew_violations,
    }
    if require_skew and not skew_ok:
        return False, first_skew_err, stats
    return True, f"PASS {'skew ' if require_skew else ''}Room frame of type {t}^{u} (side {n}, {filled_count} pairs)", stats


def verify_and_expand_cyclic_starters(
    t: int,
    u: int,
    S1: Sequence[Sequence[int]],
    S2: Sequence[Sequence[int]],
    require_skew: bool = True,
) -> Tuple[bool, str, Optional[List[List[Optional[Tuple[int, int]]]]], Optional[List[List[int]]], Dict[str, Any]]:
    r"""
    Verify a pair of (skew-)orthogonal frame starters (S1, S2) in Z_{tu} \ u*Z_{tu},
    where H = {0, u, 2u, ..., (t-1)u} has order t and index u (type t^u),
    then expand to the full (tu) x (tu) array and verify with verify_skew_room_frame().
    """
    if not (_is_strict_int(t) and _is_strict_int(u) and t >= 1 and u >= 4):
        return False, f"invalid (t, u) = ({t}, {u})", None, None, {}
    g = t * u
    if (g - t) % 2 != 0:
        return False, f"t(u-1) = {g-t} is odd", None, None, {}
    m = (g - t) // 2

    def check_starter(S: Sequence[Sequence[int]], name: str) -> Tuple[bool, str, Dict[int, Tuple[int, int]]]:
        if len(S) != m:
            return False, f"{name} has {len(S)} pairs, expected {m}", {}
        seen_el = set()
        by_diff: Dict[int, Tuple[int, int]] = {}
        for idx, p in enumerate(S):
            if not isinstance(p, (list, tuple)) or len(p) != 2:
                return False, f"{name}[{idx}] invalid pair {p!r}", {}
            a, b = p[0], p[1]
            if not (_is_strict_int(a) and _is_strict_int(b)):
                return False, f"{name}[{idx}] non-int {p!r}", {}
            a %= g
            b %= g
            if a % u == 0 or b % u == 0:
                return False, f"{name}[{idx}] element in H: ({a}, {b})", {}
            if a == b:
                return False, f"{name}[{idx}] identical elements", {}
            if a in seen_el or b in seen_el:
                return False, f"{name}[{idx}] repeated element in ({a}, {b})", {}
            seen_el.add(a)
            seen_el.add(b)
            d1 = (b - a) % g
            d2 = (a - b) % g
            if d1 % u == 0:
                return False, f"{name}[{idx}] difference in H: {d1}", {}
            if d1 == d2:
                return False, f"{name}[{idx}] order-2 difference {d1}", {}
            if d1 in by_diff or d2 in by_diff:
                return False, f"{name}[{idx}] repeated difference {d1}/{d2}", {}
            by_diff[d1] = (a, b)
            by_diff[d2] = (b, a)
        if len(seen_el) != 2 * m or len(by_diff) != 2 * m:
            return False, f"{name} incomplete coverage", {}
        return True, "ok", by_diff

    ok1, msg1, d1 = check_starter(S1, "S1")
    if not ok1:
        return False, msg1, None, None, {}
    ok2, msg2, d2 = check_starter(S2, "S2")
    if not ok2:
        return False, msg2, None, None, {}

    adders: List[int] = []
    adder_set = set()
    matched: List[Tuple[int, int, int]] = []  # (x, y, a) with {x+a, y+a} in S2
    seen_canonical_diff = set()
    for diff, (x, y) in d1.items():
        cd = min(diff, g - diff)
        if cd in seen_canonical_diff:
            continue
        seen_canonical_diff.add(cd)
        u_el, v_el = d2[diff]
        a = (u_el - x) % g
        assert (v_el - y) % g == a
        if a % u == 0:
            return False, f"adder {a} is in H for pair ({x}, {y})", None, None, {}
        if a in adder_set:
            return False, f"duplicate adder {a}", None, None, {}
        adder_set.add(a)
        adders.append(a)
        matched.append((x, y, a))

    if require_skew:
        for a in adders:
            if (g - a) % g in adder_set:
                return False, f"adder not skew: both {a} and {(g - a) % g} appear", None, None, {}

    # Expand to g x g array: cell (r, (r - a) % g) gets {(x + r) % g, (y + r) % g}
    array: List[List[Optional[Tuple[int, int]]]] = [[None] * g for _ in range(g)]
    for r in range(g):
        for x, y, a in matched:
            c = (r - a) % g
            if array[r][c] is not None:
                return False, f"cell collision at ({r}, {c})", None, None, {}
            array[r][c] = ((x + r) % g, (y + r) % g)

    holes = [[c + k * u for k in range(t)] for c in range(u)]
    ok, msg, stats = verify_skew_room_frame(array, holes, require_skew=require_skew)
    stats["adders"] = adders
    return ok, msg, array, holes, stats


def verify_and_expand_abelian_starters(
    moduli: Sequence[int],
    H_elems: Sequence[Tuple[int, ...]],
    S1: Sequence[Sequence[Tuple[int, ...]]],
    S2: Sequence[Sequence[Tuple[int, ...]]],
    require_skew: bool = True,
) -> Tuple[bool, str, Dict[str, Any]]:
    """
    Verify skew-orthogonal frame starters in a general finite abelian group
    G = Z_{m_0} x ... x Z_{m_{k-1}} with subgroup H = H_elems, expand to the
    full |G| x |G| array, and verify with verify_skew_room_frame().
    """
    from itertools import product

    elems = list(product(*(range(m) for m in moduli)))
    idx_of = {e: i for i, e in enumerate(elems)}
    H_set = set(tuple(e) for e in H_elems)
    g = len(elems)
    h = len(H_set)
    assert g % h == 0
    u = g // h

    def add(a: Tuple[int, ...], b: Tuple[int, ...]) -> Tuple[int, ...]:
        return tuple((x + y) % m for x, y, m in zip(a, b, moduli))

    def sub(a: Tuple[int, ...], b: Tuple[int, ...]) -> Tuple[int, ...]:
        return tuple((x - y) % m for x, y, m in zip(a, b, moduli))

    # Build coset partition
    seen = set()
    holes: List[List[int]] = []
    for e in elems:
        if e in seen:
            continue
        coset = sorted(idx_of[add(e, z)] for z in H_set)
        for z in H_set:
            seen.add(add(e, z))
        holes.append(coset)

    m_pairs = (g - h) // 2
    if len(S1) != m_pairs or len(S2) != m_pairs:
        return False, f"wrong starter size", {}

    d1: Dict[Tuple[int, ...], Tuple[Tuple[int, ...], Tuple[int, ...]]] = {}
    for x, y in S1:
        x, y = tuple(x), tuple(y)
        d1[sub(y, x)] = (x, y)
        d1[sub(x, y)] = (y, x)
    d2: Dict[Tuple[int, ...], Tuple[Tuple[int, ...], Tuple[int, ...]]] = {}
    for x, y in S2:
        x, y = tuple(x), tuple(y)
        d2[sub(y, x)] = (x, y)
        d2[sub(x, y)] = (y, x)

    if len(d1) != g - h or len(d2) != g - h:
        return False, "incomplete differences", {}

    matched = []
    seen_d = set()
    zero = tuple(0 for _ in moduli)
    for diff, (x, y) in d1.items():
        if diff in seen_d:
            continue
        seen_d.add(diff)
        seen_d.add(sub(zero, diff))
        u_el, v_el = d2[diff]
        a = sub(u_el, x)
        matched.append((x, y, a))

    array: List[List[Optional[Tuple[int, int]]]] = [[None] * g for _ in range(g)]
    for r in elems:
        ri = idx_of[r]
        for x, y, a in matched:
            ci = idx_of[sub(r, a)]
            if array[ri][ci] is not None:
                return False, f"collision at ({ri}, {ci})", {}
            array[ri][ci] = (idx_of[add(x, r)], idx_of[add(y, r)])

    ok, msg, stats = verify_skew_room_frame(array, holes, require_skew=require_skew)
    return ok, msg, stats


def run_selftest() -> bool:
    print("Running verify_skew_room_frame selftest...")

    # 1. Stinson (2023) Example 2.1: type 2^5 in Z_10 \ {0, 5}
    ex21_s1 = [(3, 4), (7, 9), (8, 1), (2, 6)]
    ex21_s2 = [(6, 7), (1, 3), (9, 2), (4, 8)]
    ok, msg, arr21, holes21, _ = verify_and_expand_cyclic_starters(2, 5, ex21_s1, ex21_s2, require_skew=True)
    assert ok, f"Example 2.1 failed: {msg}"
    print("  [PASS] Stinson Example 2.1 (2^5, Z_10):", msg)

    # 2. Stinson (2023) Example 2.2: type 1^7 in Z_7 \ {0}
    ex22_s1 = [(3, 4), (2, 5), (1, 6)]
    ex22_s2 = [(2, 3), (5, 1), (6, 4)]
    ok, msg, _, _, _ = verify_and_expand_cyclic_starters(1, 7, ex22_s1, ex22_s2, require_skew=True)
    assert ok, f"Example 2.2 failed: {msg}"
    print("  [PASS] Stinson Example 2.2 (1^7, Z_7):", msg)

    # 3. Stinson (2023) Example 2.3: type 3^5 in Z_15 \ {0, 5, 10} (general skew-orthogonal, NOT strong!)
    ex23_s1 = [(1, 2), (9, 11), (3, 6), (8, 12), (13, 4), (7, 14)]
    ex23_s2 = [(2, 3), (11, 13), (9, 12), (4, 8), (1, 7), (14, 6)]
    ok, msg, arr23, holes23, _ = verify_and_expand_cyclic_starters(3, 5, ex23_s1, ex23_s2, require_skew=True)
    assert ok, f"Example 2.3 failed: {msg}"
    print("  [PASS] Stinson Example 2.3 (3^5, Z_15):", msg)

    # 4. Stinson (2023) Example 2.4: type 4^4 in (Z_4 x Z_4) \ {(0,0),(0,2),(2,0),(2,2)}
    ex24_s1 = [
        ((1, 1), (3, 2)), ((3, 0), (3, 1)), ((2, 1), (3, 3)),
        ((0, 3), (1, 3)), ((1, 0), (2, 3)), ((0, 1), (1, 2)),
    ]
    ex24_s2 = [
        ((1, 2), (3, 3)), ((1, 3), (1, 0)), ((1, 1), (2, 3)),
        ((3, 1), (0, 1)), ((2, 1), (3, 0)), ((3, 2), (0, 3)),
    ]
    H24 = [(0, 0), (0, 2), (2, 0), (2, 2)]
    ok, msg, _ = verify_and_expand_abelian_starters((4, 4), H24, ex24_s1, ex24_s2, require_skew=True)
    assert ok, f"Example 2.4 failed: {msg}"
    print("  [PASS] Stinson Example 2.4 (4^4, Z_4 x Z_4):", msg)

    # 5. Realistic negative control: Stinson (2022, Table 2) strong non-skew starter of type 6^5 in Z_30
    nonskew_s1 = [
        (3, 4), (26, 28), (9, 12), (17, 21), (8, 14), (16, 23),
        (19, 27), (2, 11), (18, 29), (1, 13), (24, 7), (22, 6),
    ]
    nonskew_s2 = [((-x) % 30, (-y) % 30) for (x, y) in nonskew_s1]
    ok_ord, msg_ord, arr_ns, holes_ns, stats_ns = verify_and_expand_cyclic_starters(
        6, 5, nonskew_s1, nonskew_s2, require_skew=False
    )
    assert ok_ord, f"Ordinary 6^5 Room frame should pass require_skew=False: {msg_ord}"
    assert not stats_ns["skew"], "Ordinary 6^5 Room frame should have skew=False"
    ok_sk, msg_sk, _ = verify_skew_room_frame(arr_ns, holes_ns, require_skew=True)
    assert not ok_sk, "Non-skew 6^5 Room frame MUST fail require_skew=True!"
    print("  [PASS] Negative control 1 (valid non-skew 6^5 Room frame rejected):", msg_sk)

    # 6. Synthetic negative controls on Example 2.3 (15x15 array)
    assert arr23 is not None and holes23 is not None

    def copy_arr(a):
        return [list(row) for row in a]

    # NC2: move one pair to its transpose cell (breaks skewness, breaks row/col)
    a2 = copy_arr(arr23)
    # Find a filled cell (r, c)
    fr, fc = next((r, c) for r in range(15) for c in range(15) if a2[r][c] is not None)
    a2[fc][fr] = a2[fr][fc]
    a2[fr][fc] = None
    ok, msg, _ = verify_skew_room_frame(a2, holes23, require_skew=True)
    assert not ok
    print("  [PASS] Negative control 2 (cell moved to transpose):", msg)

    # NC3: duplicate cell into hole
    a3 = copy_arr(arr23)
    a3[0][0] = (1, 2)
    ok, msg, _ = verify_skew_room_frame(a3, holes23, require_skew=True)
    assert not ok
    print("  [PASS] Negative control 3 (filled hole cell):", msg)

    # NC4: delete a cell
    a4 = copy_arr(arr23)
    a4[fr][fc] = None
    ok, msg, _ = verify_skew_room_frame(a4, holes23, require_skew=True)
    assert not ok
    print("  [PASS] Negative control 4 (deleted cell):", msg)

    # NC5: swap two symbols inside two filled cells in same row (breaks column & pair)
    a5 = copy_arr(arr23)
    filled_in_row = [c for c in range(15) if a5[fr][c] is not None]
    c1, c2 = filled_in_row[0], filled_in_row[1]
    x1, y1 = a5[fr][c1]
    x2, y2 = a5[fr][c2]
    a5[fr][c1] = (x1, x2)
    a5[fr][c2] = (y1, y2)
    ok, msg, _ = verify_skew_room_frame(a5, holes23, require_skew=True)
    assert not ok
    print("  [PASS] Negative control 5 (symbol swap in row):", msg)

    # NC6: boolean entry
    a6 = copy_arr(arr23)
    a6[fr][fc] = (True, 2)
    ok, msg, _ = verify_skew_room_frame(a6, holes23, require_skew=True)
    assert not ok
    print("  [PASS] Negative control 6 (bool label):", msg)

    # NC7: relabeling invariance on Example 2.3 (apply random permutation to rows, cols, symbols, holes)
    perm = [(7 * i + 3) % 15 for i in range(15)]
    inv = [0] * 15
    for i, p in enumerate(perm):
        inv[p] = i
    a7 = [[None] * 15 for _ in range(15)]
    for r in range(15):
        for c in range(15):
            if arr23[r][c] is not None:
                x, y = arr23[r][c]
                a7[perm[r]][perm[c]] = (perm[x], perm[y])
    holes7 = [[perm[s] for s in h] for h in holes23]
    ok, msg, _ = verify_skew_room_frame(a7, holes7, require_skew=True)
    assert ok, f"Relabeled Example 2.3 failed: {msg}"
    print("  [PASS] Relabeling invariance on Example 2.3:", msg)

    print("ALL SELFTESTS PASSED.")
    return True


def main() -> int:
    args = sys.argv[1:]
    if not args or args[0] == "--selftest":
        return 0 if run_selftest() else 1
    if args[0] == "--starters" and len(args) == 2:
        with open(args[1], "r", encoding="utf-8") as f:
            data = json.load(f)
        items = data if isinstance(data, list) else [data]
        all_ok = True
        for item in items:
            t = item["t"]
            u = item["u"]
            ok, msg, _, _, stats = verify_and_expand_cyclic_starters(
                t, u, item["S1"], item["S2"], require_skew=True
            )
            print(f"[{t}^{u}] {'PASS' if ok else 'FAIL'}: {msg}")
            if not ok:
                all_ok = False
        return 0 if all_ok else 1
    if args[0] == "--frame" and len(args) == 2:
        with open(args[1], "r", encoding="utf-8") as f:
            data = json.load(f)
        ok, msg, stats = verify_skew_room_frame(data["array"], data["holes"], require_skew=True)
        print(f"{'PASS' if ok else 'FAIL'}: {msg}")
        return 0 if ok else 1
    print("Usage: verify_skew_room_frame.py [--selftest | --starters FILE | --frame FILE]")
    return 2


if __name__ == "__main__":
    sys.exit(main())

# Skew Room frames with five holes of sizes 17, 19, 23, 29 and 31 and four holes of sizes 6 and 14

Christopher Nelson · Multitude Observatory - Multipass AI LLC · [ORCID](https://orcid.org/0009-0008-1359-2574)

Let S be a set of tu symbols partitioned into u sets S_1, ..., S_u of size t. A Room frame of type t^u is a tu x tu array F, with rows and columns indexed by S, in which every cell is empty or holds an unordered pair of symbols, the subarrays S_i x S_i (the holes) are empty, row s and column s each hold every symbol outside the set S_i containing s exactly once, and the pairs that occur are exactly the pairs of symbols from different sets, each in one cell. The frame is skew if, for all r and s that are not in the same S_i, exactly one of the cells F(r, s) and F(s, r) is empty.

Theorem 1.4 of [D. R. Stinson, In the frame, Bulletin of the ICA 98 (2023), 60–89](https://bica.the-ica.org/Volumes/98/Reprints/BICA2022-38-Reprint.pdf) states that a skew Room frame of type t^u exists if and only if u ≥ 4, t(u − 1) is even and (t, u) is not (1, 5) or (2, 4), with the following possible exceptions:

1. u = 4 and t ≡ 2 (mod 4);
2. u = 5 and t in {17, 19, 23, 29, 31}.

The five starter pairs below settle every case in item 2. For four holes, the two arrays and the inflation proof give every positive odd multiple of 6 or 14 as a hole size. Among the possible exceptions in item 1, this leaves t >= 10 congruent to 2 modulo 4 and divisible by neither 3 nor 7, starting with 10, 22, 26, 34 and 38. We make no claim of priority.

| Type | Side | Filled cells | File | Given as |
|---|---:|---:|---|---|
| 17^5 | 85 | 2,890 | `starters_t5.json` | two skew-orthogonal frame starters in Z_85, S2 = 69 · S1 |
| 19^5 | 95 | 3,610 | `starters_t5.json` | two skew-orthogonal frame starters in Z_95, S2 = 39 · S1 |
| 23^5 | 115 | 5,290 | `starters_t5.json` | two skew-orthogonal frame starters in Z_115, S2 = 24 · S1 |
| 29^5 | 145 | 8,410 | `starters_t5.json` | two skew-orthogonal frame starters in Z_145, S2 = 59 · S1 |
| 31^5 | 155 | 9,610 | `starters_t5.json` | two skew-orthogonal frame starters in Z_155, S2 = 94 · S1 |
| 6^4 | 24 | 216 | `frame_6_4.json` | the full 24 x 24 array |
| 14^4 | 56 | 1,176 | `frame_14_4.json` | the full 56 x 56 array |

## Reproduction

Run both commands from this directory with Python 3.8 or later. Each uses only the standard library and ends with `ALL PASS`.

```sh
python -I -S check_room_frame.py
python -I -S check_14.py
```

`check_room_frame.py` tests an array against the definition above, point by point: the holes partition the symbols, every filled cell holds two different symbols from two different holes and lies outside the holes, every row and every column holds each symbol outside its own hole exactly once, every pair of symbols from different holes occurs in exactly one cell, and for every r and c in different holes exactly one of the cells (r, c) and (c, r) is filled. Run without arguments it

1. tests itself: it accepts the frames of Examples 2.1, 2.2 and 2.3 of the paper cited and their transposes, accepts a Room frame of type 1^11 that is not skew only when the skew test is switched off, and refuses damaged copies of every frame (a cell moved to its transpose, a cell deleted, a cell moved into a hole, two cells of a row swapped, symbols exchanged between two cells, a symbol that is not an integer);
2. for each of the five entries of `starters_t5.json`, tests that S1 and S2 are frame starters and skew-orthogonal (the definitions are recalled below), develops the 5t x 5t array and tests that array against the definition;
3. tests the array of `frame_6_4.json` against the definition, and its symmetry of order 3;
4. inflates that array by s = 3, 4, 5, 7, 9 and 11 and tests the resulting arrays of types 18^4, 24^4, 30^4, 42^4, 54^4 and 66^4 against the definition.

`check_14.py` checks the 14^4 array directly, verifies all 21 elements of the subgroup below and checks the full inflated arrays for s = 1, 3, 5, 7, 9, 11 and 15. Its controls include a row swap that preserves all line and pair counts but breaks skewness. The earlier checkers can also test the new array with `--frame frame_14_4.json`.

`python -I -S check_room_frame.py --export frames` writes the five 5t x 5t arrays as `frames/frame_17_5.json`, ..., `frames/frame_31_5.json`, in the format of `frame_6_4.json`.

`verify_skew_room_frame.py` is a second checker, written separately from the same definitions. `python -I -S verify_skew_room_frame.py --starters starters_t5.json` and `python -I -S verify_skew_room_frame.py --frame frame_6_4.json` run it on the two files, and it accepts the exported arrays as well.

## The five-hole frames

Let G = Z_5t and let H be its subgroup of order t, the multiples of 5. A frame starter in G \ H is a set of 2t pairs {x_i, y_i} whose elements are the elements of G \ H, each once, and whose differences ±(x_i − y_i) are the elements of G \ H, each once. Two frame starters S1 = {{x_i, y_i}} and S2 = {{u_i, v_i}}, numbered so that y_i − x_i = v_i − u_i, are orthogonal if the adders a_i = y_i − v_i are different and lie outside H, and skew-orthogonal if in addition the adders and their negatives are exactly the elements of G \ H (Definitions 2.1 and 2.2 of the paper cited, and the paragraph after Example 2.4).

The array has rows and columns indexed by G, and its holes are the five cosets of H, the residue classes modulo 5. For every i and every k in G, the cell in row k and column k + a_i holds the pair {x_i + k, y_i + k}. Row k then holds the pairs of S1 + k and column c the pairs of S2 + c. The array is unchanged when k is added to every row, column and symbol.

Each entry of `starters_t5.json` gives `t`, `u` = 5, `g` = 5t, the pairs `S1` and `S2`, and `mu`. In all five, S2 = mu · S1, where mu is the unit of Z_5t with mu ≡ −1 (mod 5) and mu ≡ 1 (mod t), so mu^2 = 1. The choice S2 = −S1 (a strong frame starter) is not available: no strong frame starter of type t^5 exists for odd t (Theorem 1.10 in [D. R. Stinson, Some new results on skew frame starters in cyclic groups, arXiv:2211.12367](https://arxiv.org/abs/2211.12367), where it is attributed to earlier work).

## The frame of type 6^4

`frame_6_4.json` gives `holes`, the four sets {0, ..., 5}, {6, ..., 11}, {12, ..., 17}, {18, ..., 23}, and `array`, a list of 24 rows of 24 cells; `array[r][c]` is `null` or the pair in row r and column c. The permutation that sends x to x + 6 (mod 18) for x ≤ 17 and acts on the last hole as (18 19 20)(21 22 23) maps the frame to itself, when applied to rows, columns and symbols together.

## The frame of type 14^4

`frame_14_4.json` uses the same array convention with holes 0-13, 14-27, 28-41 and 42-55. Write a point as 14h + 7e + a, with h in {0, 1, 2, 3}, e in {0, 1} and a modulo 7. The following two permutations generate a group of order 21 preserving the array when applied to the row, column and both symbols together.

* Add 1 to a.
* Double a and apply the cycle (0 1 2) to h, fixing hole 3.

The first permutation has order 7 and the second has order 3. Conjugation by the second squares the first. The 21 products of a power of the first followed by a power of the second are distinguished by their action on the holes and on a.

## Inflation for both four-hole frames

Let F be a skew Room frame of type t^u and let L1, L2 be two orthogonal Latin squares of side s on {0, ..., s − 1}. Replace every symbol x by the s symbols (x, k), and every hole by the set of copies of its symbols. For every filled cell (r, c) of F, holding {x, y} with x written first, put the pair {(x, L1(i, j)), (y, L2(i, j))} in the cell ((r, i), (c, j)), for all i and j. All other cells are empty. The result is a skew Room frame of type (st)^u:

* a cell ((r, i), (c, j)) is filled exactly when the cell (r, c) of F is. So the holes are empty, and for (r, i) and (c, j) in different holes exactly one of the cells ((r, i), (c, j)) and ((c, j), (r, i)) is filled, because exactly one of (r, c) and (c, r) is filled in F;
* a symbol x outside the hole of r lies in exactly one cell (r, c) of row r of F. In row (r, i) the s cells that come from it hold (x, L1(i, j)) or (x, L2(i, j)) for j = 0, ..., s − 1, which is every copy of x once, because every row of a Latin square holds every entry once. The same holds for columns, because every column of a Latin square holds every entry once;
* the pair {x, y} lies in exactly one cell of F, and the s^2 cells that come from it hold {(x, a), (y, b)} for (a, b) = (L1(i, j), L2(i, j)), which is every (a, b) once, because L1 and L2 are orthogonal.

[Chen and Zhu, *On the existence of skew Room frames of type t^u*, Theorem 3.1](https://combinatorialpress.com/article/ars/Volume%20043/volume-43-paper-5.pdf#page=6) state skew inflation. Stinson's Theorem 2.3 states the ordinary version.

For odd s take L1(i, j) = i + j and L2(i, j) = i + 2j modulo s. Each line is a permutation because 2 is invertible. The outputs a, b determine j = b - a and i = 2a - b, proving orthogonality. This gives t ≡ 6 (mod 12) from the first frame and t ≡ 14 (mod 28) from the second. The families overlap at t ≡ 42 (mod 84).

## Files

* `starters_t5.json`: for each of the five types, `type`, `t`, `u`, `g`, `mu` and the two starters `S1`, `S2` as lists of pairs.
* `frame_6_4.json` and `frame_14_4.json` contain the two four-hole frames as `holes` and `array`.
* `check_14.py` checks the size-14 frame, the subgroup and sample inflations.
* `check_room_frame.py`: the check from the definition described above, with its self-test, the development of the starters and the inflation.
* `verify_skew_room_frame.py`: the second checker.

## Scope

The seven finite certificates and the inflation argument give the cases described above. The checks are exhaustive Python counts. The conclusion for u >= 5 uses Stinson's Theorem 1.4 together with the five starter pairs. The four-hole family remains incomplete here.

**Project credit** - [Christopher Nelson](https://orcid.org/0009-0008-1359-2574), Multitude Observatory - Multipass AI LLC. AI sessions produced the constructions, code, documentation and checks. Gemini found the five starter pairs and the size-6 frame and wrote `verify_skew_room_frame.py`. Claude checked those six constructions with `check_room_frame.py` and found the size-14 frame. GPT independently checked the size-14 frame and its inflation with `check_14.py`. This collection has no external peer review.

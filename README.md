# Skew Room frames with five holes of sizes 17, 19, 23, 29 and 31 and with four holes of every size congruent to 2 modulo 4 from 6 on

Christopher Nelson · Multitude Observatory - Multipass AI LLC · [ORCID](https://orcid.org/0009-0008-1359-2574)

Let S be a set of tu symbols partitioned into u sets S_1, ..., S_u of size t. A Room frame of type t^u is a tu x tu array F, with rows and columns indexed by S, in which every cell is empty or holds an unordered pair of symbols, the subarrays S_i x S_i (the holes) are empty, row s and column s each hold every symbol outside the set S_i containing s exactly once, and the pairs that occur are exactly the pairs of symbols from different sets, each in one cell. The frame is skew if, for all r and s that are not in the same S_i, exactly one of the cells F(r, s) and F(s, r) is empty.

Theorem 1.4 of [D. R. Stinson, In the frame, Bulletin of the ICA 98 (2023), 60–89](https://bica.the-ica.org/Volumes/98/Reprints/BICA2022-38-Reprint.pdf) states that a skew Room frame of type t^u exists if and only if u ≥ 4, t(u − 1) is even and (t, u) is not (1, 5) or (2, 4), with the following possible exceptions:

1. u = 4 and t ≡ 2 (mod 4);
2. u = 5 and t in {17, 19, 23, 29, 31}.

The five starter pairs below settle every case in item 2. For four holes, [FOUR.md](FOUR.md) proves that a skew Room frame of type t^4 exists for every t ≥ 6 with t ≡ 2 (mod 4), which is every case in item 1 (type 2^4 does not exist and the theorem already excludes it). The proof uses three arrays found by computer, of types 6^4, 10^4 and 14^4, one incomplete frame of type (6, 2)^4, a frame of the known type 4^4, and two constructions stated by Chen and Zhu in 1996 (inflation, and filling a transversal design with incomplete frames), each proved again in a few lines. With Theorem 1.4 as printed, no possible exception is left: a skew Room frame of type t^u exists if and only if u ≥ 4, t(u − 1) is even and (t, u) is not (1, 5) or (2, 4). We make no claim of priority, and nothing here has been reviewed outside this project.

| Type | Side | Filled cells | File | Given as |
|---|---:|---:|---|---|
| 17^5 | 85 | 2,890 | `starters_t5.json` | two skew-orthogonal frame starters in Z_85, S2 = 69 · S1 |
| 19^5 | 95 | 3,610 | `starters_t5.json` | two skew-orthogonal frame starters in Z_95, S2 = 39 · S1 |
| 23^5 | 115 | 5,290 | `starters_t5.json` | two skew-orthogonal frame starters in Z_115, S2 = 24 · S1 |
| 29^5 | 145 | 8,410 | `starters_t5.json` | two skew-orthogonal frame starters in Z_145, S2 = 59 · S1 |
| 31^5 | 155 | 9,610 | `starters_t5.json` | two skew-orthogonal frame starters in Z_155, S2 = 94 · S1 |
| 6^4 | 24 | 216 | `frame_6_4.json` | the full 24 x 24 array |
| 14^4 | 56 | 1,176 | `frame_14_4.json` | the full 56 x 56 array |
| 10^4 | 40 | 600 | `frame_10_4.json` | the full 40 x 40 array |
| (6, 2)^4, incomplete | 24 | 192 | `four_seeds.json`, list `gap` | the filled cells |
| t^4, t ≡ 2 (mod 4), t ≥ 6 | 4t | 6t^2 | `four.py` | built from the lists in `four_seeds.json` |

## Reproduction

Run both commands from this directory with Python 3.8 or later. Each uses only the standard library and ends with `ALL PASS`.

```sh
python -I -S check_room_frame.py
python -I -S check_14.py
```

For the four-hole theorem, run

```sh
python -I -S check_four_holes.py
python -I -S four.py
```

The first ends with `ALL TESTS GAVE THE EXPECTED ANSWER` and the second prints `PASS` on every line.

`check_room_frame.py` tests an array against the definition above, point by point: the holes partition the symbols, every filled cell holds two different symbols from two different holes and lies outside the holes, every row and every column holds each symbol outside its own hole exactly once, every pair of symbols from different holes occurs in exactly one cell, and for every r and c in different holes exactly one of the cells (r, c) and (c, r) is filled. Run without arguments it

1. tests itself: it accepts the frames of Examples 2.1, 2.2 and 2.3 of the paper cited and their transposes, accepts a Room frame of type 1^11 that is not skew only when the skew test is switched off, and refuses damaged copies of every frame (a cell moved to its transpose, a cell deleted, a cell moved into a hole, two cells of a row swapped, symbols exchanged between two cells, a symbol that is not an integer);
2. for each of the five entries of `starters_t5.json`, tests that S1 and S2 are frame starters and skew-orthogonal (the definitions are recalled below), develops the 5t x 5t array and tests that array against the definition;
3. tests the array of `frame_6_4.json` against the definition, and its symmetry of order 3;
4. inflates that array by s = 3, 4, 5, 7, 9 and 11 and tests the resulting arrays of types 18^4, 24^4, 30^4, 42^4, 54^4 and 66^4 against the definition.

`check_14.py` checks the 14^4 array directly, verifies all 21 elements of the subgroup below and checks the full inflated arrays for s = 1, 3, 5, 7, 9, 11 and 15. Its controls include a row swap that preserves all line and pair counts but breaks skewness. The earlier checkers can also test the new array with `--frame frame_14_4.json`.

`check_four_holes.py` was written from the definitions, separately from `four.py`. It tests the five lists of `four_seeds.json` against the definition (the incomplete one against the definition with marked points, below) and refuses seven kinds of damaged copy of each; compares the lists with the three full arrays and tests the symmetries stated below; builds the arrays of the proof with its own code and tests the full array of type t^4 against the definition for every t ≡ 2 (mod 4) from 6 to 150 (`python -I -S check_four_holes.py 402` goes to 402, 100 sizes, in a few minutes); tests twelve further parameter pairs of the construction; and runs controls that must fail and do (too many extra points, residues modulo 6 or 9 in place of an orthogonal array, a complete frame in place of the incomplete one, inflation by 2). It also confirms that the case split of the proof is valid for every size up to 10^7.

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

## Four holes of every size t ≡ 2 (mod 4), t ≥ 6

[FOUR.md](FOUR.md) has the full proof. In outline:

* **Odd multiples of 6** come from `frame_6_4.json` by the inflation above.
* **Sizes 10 and 14** are the arrays `frame_10_4.json` and `frame_14_4.json`.
* **Every other size** is t = 4v + e with e in {6, 14, 18}, e ≤ 2v, and v equal to 4, 8 or a number at least 5 that is coprime to 6. Take the v^2 rows (x, y, x + y, x + ay, x + by) over the residues modulo v with a = 2, b = 3, or over the field of order 4 or 8 with a, b two different elements other than 0 and 1; every two of the five coordinates take every ordered pair once (a transversal design TD(5, v)). Each hole gets 4v ordinary points, four for each value of its coordinate, and e extra points in e/2 pairs. A row whose fifth coordinate is less than e/2 receives a copy of the incomplete frame of type (6, 2)^4 on its sixteen ordinary points and the eight extra points of that number; every other row receives a frame of type 4^4 on its sixteen ordinary points. A frame of type e^4 on the extra points finishes the array (for e = 18, the size-6 frame inflated by 3). This is Theorem 3.7 of [Chen and Zhu](https://combinatorialpress.com/article/ars/Volume%20043/volume-43-paper-5.pdf#page=7) with k = 4 and m = 4. The ingredients are what is supplied here; their last section says that for t ≡ 2 (mod 4), apart from the nonexistence of type 2^4, nothing was known.
* With n = (t − 6)/4, which is at least 4 and not divisible by 3 in the cases that are left: v = n and e = 6 when n is odd or n is 4 or 8; v = 8 and e = 14 when n = 10; v = n − 3 and e = 18 for even n ≥ 14.

An incomplete frame of type (6, 2)^4 has four holes of six points, the last two points of each hole marked. Two points are compatible if they lie in different holes and are not both marked. A cell with incompatible indices is empty, and of the two cells (r, c) and (c, r) with compatible indices exactly one is filled; every filled cell holds a compatible pair and every compatible pair lies in exactly one cell; row r and column r hold every symbol compatible with r exactly once and no other. This is a skew incomplete frame in the sense of Chen and Zhu, with the eight marked points as the extra hole. With no marked points it is the definition of a skew Room frame.

`four_seeds.json` holds five lists of filled cells [r, c, x, y] (cell (r, c) holds {x, y}), on four consecutive holes: `4` (type 4^4, a type known since 1981), `gap` (the incomplete frame, holes of 6), `6`, `10` and `14` (the same cells as the three full arrays).

The frame of type 10^4 (`frame_10_4.json`, holes 0-9, 10-19, 20-29, 30-39) is preserved by a group of order 15 with 40 orbits of 15 filled cells. Write a point of the first three holes as 10h + 5a + b with b modulo 5. One generator adds 1 to b and fixes every point of the last hole. The other applies the cycle (0 1 2) to h and acts on the last hole as (30 31 32)(33 34 35)(36 37 38), fixing 39. The incomplete frame is preserved by the map of order 4 that cycles the first four points of every hole and exchanges the last two, with 48 orbits of 4 filled cells.

## Files

* `starters_t5.json`: for each of the five types, `type`, `t`, `u`, `g`, `mu` and the two starters `S1`, `S2` as lists of pairs.
* `frame_6_4.json`, `frame_10_4.json` and `frame_14_4.json` contain the three four-hole frames as `holes` and `array`.
* `FOUR.md`: the proof for four holes. `four_seeds.json`: its five lists. `four.py`: builds and tests the array of type t^4 for any t ≡ 2 (mod 4), t ≥ 6 (`python -I -S four.py 22 26 --export out` writes them).
* `check_four_holes.py`: the separate check of the four-hole theorem described above.
* `check_14.py` checks the size-14 frame, the subgroup and sample inflations.
* `check_room_frame.py`: the check from the definition described above, with its self-test, the development of the starters and the inflation.
* `verify_skew_room_frame.py`: the second checker.

## Scope

The finite certificates are checked by exhaustive Python counts. The statement for all four-hole sizes rests on those certificates and on the written proof in `FOUR.md`, which two AI sessions of different model families have gone through and which the rebuilt arrays up to t = 402 sample; it has not been formalized or read by a referee. The conclusion that no exception is left uses Stinson's Theorem 1.4 as printed for everything else. We searched arXiv and the web for the same cases and found nothing, but could not search MathSciNet or zbMATH, so we make no claim of priority.

**Project credit** - [Christopher Nelson](https://orcid.org/0009-0008-1359-2574), Multitude Observatory - Multipass AI LLC. AI sessions produced the constructions, code, documentation and checks. Gemini found the five starter pairs and the size-6 frame and wrote `verify_skew_room_frame.py`. Claude checked those six constructions with `check_room_frame.py` and found the size-14 frame. GPT independently checked the size-14 frame and its inflation with `check_14.py`, found the size-10 frame and the incomplete frame, and wrote the proof for all four-hole sizes (`FOUR.md`, `four.py`). Claude checked that proof and its data with `check_four_holes.py`. This collection has no external peer review.

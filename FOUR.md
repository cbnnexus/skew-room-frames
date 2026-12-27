# Skew Room frames with four equal holes of every size congruent to 2 modulo 4 from 6 onward

**Claim.** For every integer t ≥ 6 with t ≡ 2 (mod 4), there exists a skew Room frame of type t^4.

The problem is item 1 of Theorem 1.4 in [Stinson, In the frame, BICA 98 (2023), p. 65](https://bica.the-ica.org/Volumes/98/Reprints/BICA2022-38-Reprint.pdf). We use Definitions 1.2 and 1.3 there. The assembly is the k = 4 case of Theorems 3.6 and 3.7 of [Chen and Zhu, Ars Combinatoria 43 (1996), pp. 65–79](https://combinatorialpress.com/article/ars/Volume%20043/volume-43-paper-5.pdf#page=7). The ingredients, proof and parameter choices below suffice without a general existence theorem for transversal designs.

## Certificates

Partition 4b points into four consecutive groups of b, numbered from zero. Mark the last d points of each group. Call two points compatible if they are in different groups and at most one is marked. A skew incomplete frame with parameters (b,d) has the following properties.

* A cell with incompatible indices is empty. For each compatible pair of indices exactly one order is filled.
* Every filled cell contains an unordered compatible pair of symbols. Each compatible pair occurs once in the whole array.
* Row r and column r each contain exactly once each symbol compatible with r, and no others.

For d = 0 these are exactly the ordinary requirements for a skew Room frame. In each list the labels in group h run from bh through bh+b−1. Each quadruple (r,c,x,y) denotes the placement of {x,y} in cell (r,c). The lists in `four_seeds.json` are full certificates. The function `audit` in `four.py` tests the three properties directly, without assuming any symmetry.

| List | b | d | Filled cells |
|---|---:|---:|---:|
| 4 | 4 | 0 | 96 |
| gap | 6 | 2 | 192 |
| 6 | 6 | 0 | 216 |
| 10 | 10 | 0 | 600 |
| 14 | 14 | 0 | 1,176 |

The lists for sizes 6 and 14 use the previously checked arrays in [skew-room-frames](https://github.com/cbnnexus/skew-room-frames/tree/eae84374acd1947da22f04493d1b45a280720f7d). The key ingredient is the second list. It can also be obtained from 48 representatives by simultaneous translation within each group, cycling the first four points and swapping the last two. The marked points across the four groups need no internal design at this stage.

The size-10 frame has 40 orbits of filled cells under a group of order 15. In groups 0, 1 and 2, write each point as 10h + 5a + b, with h the group, a in {0,1} and 0 ≤ b < 5. One generator adds 1 to b modulo 5 and fixes group 3 pointwise. The other cycles h through 0, 1, 2 and acts on group 3 by (30 31 32)(33 34 35)(36 37 38), fixing 39. Apply each permutation to rows, columns and symbols simultaneously. The generators commute. The search used one binary variable per admissible orbit of placements, with exact cover constraints for unordered index pairs, unordered symbol pairs, row-symbol incidences and column-symbol incidences. Checking the list itself requires no solver.

We will also use odd multiples of 6. Replace each filled cell (r,c) with pair {x,y} by an s by s block with entry {(x,i+j),(y,i+2j)} in position (i,j), working modulo the positive odd integer s. Replace empty cells by empty blocks. Both expressions permute every line and their joint map is invertible by subtraction. Thus all copies of each symbol occur once per required line, every pair of copies occurs once for each base pair and the block support preserves skewness. This also follows from Chen and Zhu, Theorem 3.1.

## Assembly

Let v be 4, 8 or an integer at least 5 coprime to 6. Take one tuple for each of the v² ordered pairs (x,y)

    (x, y, x+y, x+αy, x+βy).

For v coprime to 6 use residues modulo v with α = 2 and β = 3. For v = 4, 8 use the field of order v with α = X and β = X+1 in the polynomial basis modulo X²+X+1 or X³+X+1 over the binary field, respectively. Both polynomials have degree at most three and no binary root, so are irreducible. In each construction every projection onto two coordinates is a bijection. In the ring case the determinants are units among ±1, ±2, ±3. In the field case the slopes 0, 1, X, X+1 are distinct, with y as the remaining coordinate.

Choose e in {6,14,18} with e ≤ 2v. Each of the four groups will have 4v ordinary points, indexed by a coordinate value and a label 0 through 3, plus e additional points, in pairs indexed by 0 through e/2 − 1. Number tuple coordinates from 0 to 4. In each group h from 0 to 3, select the four ordinary points whose coordinate value is the tuple entry at position h. Write q for the fifth coordinate, using integer labels 0 through v − 1.

* If q < e/2, include the two additional points indexed by q in each group as marked points and insert the (6,2) incomplete frame.
* Otherwise insert the size-4 frame on the selected ordinary points.

Inserting a frame means copying its filled cells alone, using the same labeling of the selected points for rows, columns and symbols. Finally insert a single skew frame of type e^4 on all the additional points. The size-18 filler uses the size-6 array with s = 3.

To verify assembly, consider a pair from two different groups. Two ordinary points occur together in just one tuple by the two-coordinate property. One ordinary point and one additional point also occur together in just one tuple, this time by pairing the ordinary coordinate with the fifth coordinate. Two additional points are never compatible in a tuple and are covered together exactly by the filler. Thus each cross-group pair is compatible in exactly one ingredient. This argument applies equally to the two cell indices, to the two symbols and to either line index and a symbol. In particular no placements collide, exactly one of the two transposed cells is filled, symbol pairs have multiplicity one, and each required symbol occurs once in each required row and column. No ingredient uses a within-group pair. This proves existence at t = 4v+e.

## Coverage

If 3 divides t, then t is an odd multiple of 6 and inflation applies. For t = 10 or 14 use the corresponding certificate directly. In all remaining cases let n = (t−6)/4. Since 3 does not divide t, 3 does not divide n. The direct certificates take care of n = 1 and 2, so n ≥ 4 remains.

| Condition | v | e |
|---|---:|---:|
| n = 4 or 8 | n | 6 |
| n odd, n ≥ 5 | n | 6 |
| n = 10 | 8 | 14 |
| n even, n ≥ 14 | n−3 | 18 |

These cases exhaust n because 6 and 12 are divisible by 3. In the last line n−3 is odd, coprime to 3 and at least 11. In each line v is allowed, e ≤ 2v and 4v+e = t. This proves the claim.

## Reproduction and limits

Run `python -I -S four.py` to check the five ingredients and sample completed arrays or `python -I -S four.py 22 26 34 38 46 62 --export out` to save arrays. The script uses quadratic space in t. The finite checks and the argument above together give the result. Sample arrays alone would not establish universal coverage. We make no claim of priority.

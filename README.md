# Erdős #213: neither Kreisel–Kurz heptagon has an eighth integral point with distances up to 10^10

Erdős Problem #213 asks whether, for every n ≥ 4, there are n points in the plane, no three on a line and no
four on a circle, with all pairwise distances integers. The largest known examples have seven points (Kreisel and
Kurz, Discrete Comput. Geom. 39 (2008) 786–790, arXiv:0804.1303): one of diameter 22,270 (their matrix (1)) and
one of diameter 66,810 (their matrix (2)), both of characteristic 2002.

**Result.** Let H be either of the two published Kreisel–Kurz heptagons (distance matrices in
`hepta22270.json` and `heptagon66810/hepta66810.json`). There is no point P in the plane, P ∉ H, whose distances
to all seven points of H are integers between 1 and 10^10. No general-position condition is imposed on P, so this
also excludes placements with collinear triples or concyclic quadruples.

The rest of this README describes the 22,270 heptagon in detail; the 66,810 heptagon was treated with the same
programs (section "Second heptagon" below).

This raises the bound of the August 2026 Erdős Problem a Day result
(erdosproblemaday.com/day/213-fixed-heptagon-nonextension-96000: the same statement up to 96,000) by a factor of
about 10^5 and adds the second known heptagon. Like that result, it concerns fixed heptagons: an eight-point set
need not contain a copy of either, so it gives no lower bound for the diameter of an eight-point set and does not settle n = 8. (A Lean proof
claimed on 13 Dec 2026 by Peilin Liu, github.com/peilinliu66-dev/jsp-000197-lean, gives a non-explicit uniform
bound on such sets; it says nothing about n = 8.)

## Method

Put the anchors A, B (vertices 0 and 1, |AB| = d = 22,270) at (0,0) and (d,0), and let a = |PA|, b = |PB|.

1. *P off the line AB.* Then P, A, B is a nondegenerate triangle of the integral point set H ∪ {P}. All
   nondegenerate triangles of a planar integral point set have the same squarefree characteristic (Kemnitz;
   used by Kreisel and Kurz), here 2002. With u = a + b and v = |a − b|, Heron gives
   16·area² = (u² − d²)(d² − v²), so this must be 2002·s². Equivalently the squarefree core of
   (u − d)(u + d) equals the core of 2002·(d − v)(d + v). `ext2.cpp` computes the core of every (d − v)(d + v),
   0 ≤ v < d, stores them in a table, and runs a segmented sieve over u ≤ 2·10^10 to get the core of
   (u − d)(u + d); each match with u ≡ v (mod 2) and 1 ≤ b ≤ a ≤ 10^10 gives a candidate (a, b) (and (b, a)).
   This yields 14,338 ordered pairs (`candidates_ab_1e10.txt.gz`), i.e. 28,676 candidate points (two sides of
   the line).
   `check.py` places each candidate exactly (x = (a² − b² + d²)/(2d), y² = a² − x², all coordinates in
   ℚ(√2002)) and tests the other five distances with exact rational arithmetic. None is integral at all five.
2. *P on the line AB.* Then P = (x, 0) with x an integer, d − 10^10 ≤ x ≤ 10^10, x ≠ 0, d: 19,999,977,729
   positions. `line.c` checks each with exact 128-bit integer arithmetic (2d·|PQ_j|² must be 2d times a square).
   No position has more than four integral distances. In fact the line case holds with no bound at all:
   an integral distance from (x, 0) to vertex j forces (R − X)(R + X) = N_j = 4d²·D0j² − n_j² > 0, so only
   finitely many x qualify for each vertex (1, 25, 0, 25, 1 for j = 2..6; none for vertex 4), and the maximum
   over all x is 4, reached only at x = 11,135 = d/2 (`check_reviewer/linefull.py`).

Closest misses: apart from the vertices of H themselves, the best candidate point has integer distances to six
of the seven vertices: a = 17,816, b = 22,794, and 11,397, 11,832, 8,908, 17,748 to vertices 3, 4, 5, 6 (the
squared distance to vertex 2 is 31,113,124, not a square). With those six vertices it forms a 7-point integral
set that is not in general position (three collinear triples and three concyclic quadruples; `near.py`). This
point is simply the reflection of vertex 0 through vertex 5 (a = 2·8,908), so it is not a real near-solution.
Among all 28,676 candidate points: 28,492 have 2 integral distances, 166 have 3, 12 have 4, and none has 5 or 7
(besides that reflected point and the vertices of H, which have 6).

## Checks

- At the 96,000 bound the programs reproduce the published counts exactly: 1,017 unordered anchor triangles
  (2,034 ordered pairs), 4,068 coordinate candidates and 169,729 positions on the anchor line.
- `ext.cpp`, a second candidate generator (full smallest-prime-factor table instead of a segmented sieve, separate
  core arithmetic), gives the same pair list at 10^7 (6,833 pairs) and at 10^8 (9,259 pairs); the 10^10 list
  restricted to a, b ≤ 10^8 equals the 10^8 list and restricted to 96,000 has 2,034 pairs.
- `check.py` first rebuilds the coordinates from the distance matrix and verifies all 21 distances of H exactly.
- A blind reviewer wrote separate programs (`check_reviewer/`): `bf.c` brute-forces every (u, v) and tests
  16·area² = 2002·s² directly (double filter, exact 128-bit confirmation); it gives exactly the package's pairs
  at 96,000 (2,034), 10^6 (4,421) and 7·10^6 (6,435). `bf2.c` repeats this exactly on two windows near
  u ≈ 2·10^10, again identical. `mycheck.py` places all 28,676 points by 90-digit trilateration and confirms
  no point has seven integral distances. All 35 triangles of H have characteristic 2002.
- In the version that produced the logs (`logs/ext2_as_run.cpp`) the product of two cores could wrap around
  64 bits for u above about 4·10^9. That can only create false candidates, never hide one (a true match has
  core below 2002·d² < 10^12), and every listed pair was checked exactly. `ext2.cpp` now saturates instead.
- The line positions add up to 2·10^10 − d − 1 over the 8 chunks (`logs/l_*.txt`).

## Second heptagon (diameter 66,810)

Matrix (2) of Kreisel–Kurz, copied from arXiv:0804.1303 into `heptagon66810/hepta66810.json`. Checked here: all
35 four-point Cayley–Menger determinants vanish (planar), all 35 triangles have characteristic 2002, no triangle
is degenerate and no quadruple satisfies Ptolemy's equality (general position). Anchors: vertices 0 and 1,
d = 66,810.

- Off the anchor line: 28,980 ordered pairs (a, b) with a, b ≤ 10^10 (57,960 candidate points,
  `heptagon66810/candidates_ab_1e10.txt.gz`); none has all seven distances integral. The only non-vertex
  candidates with six integral distances, (a, b) = (44,370, 34,680) and (80,580, 64,770), are not in general
  position with the six vertices they fit (collinear triples and a concyclic quadruple; `heptagon66810/near.py`).
- On the anchor line: all 19,999,933,189 integer positions d − 10^10 ≤ x ≤ 10^10 checked, maximum 4 integral
  distances; by the divisor argument of `check_reviewer/linefull.py` the maximum over all x is 4 (only at
  x = 33,405 = d/2).
- Checks: at 10^6 the segmented generator `ext2.cpp`, the full-table generator `ext.cpp` and the reviewer's
  brute force `check_reviewer/bf.c` give the same 6,946 pairs; the 10^10 list restricted to 10^6 is the same list.

Reproduce with `heptagon66810/jobs.txt` (same programs, d = 66,810, matrix file `h2.txt`), then
`python3 check.py heptagon66810/hepta66810.json p.txt 10000000000`.

## Second session (independent recheck, 24 Dec 2026)

A separate Claude session, on another machine and with its own short programs (not the package's), checked:

- both distance matrices: exact coordinates in ℚ(√2002) reproduce all 21 distances of each heptagon;
- every listed pair (14,338 and 28,980) satisfies the Heron/characteristic condition, and, placing each candidate on both
  sides of the anchor line with exact rational arithmetic, the candidate points have these numbers of integral distances:
  first heptagon, 28,492 points with 2, 166 with 3, 12 with 4, one with 6 (the reflected vertex above), and 7 only at the
  five non-anchor vertices of H; second heptagon, 56,859 with 2, 1,073 with 3, 20 with 4, one with 5, the two points
  with 6 named above, and 7 only at its five non-anchor vertices;
- an independent brute force over all (u, v) with a, b ≤ 200,000 gives exactly the listed pairs in that range for both
  heptagons (2,825 and 3,451 ordered pairs).

It did not rerun the sweep to 10^10 or the anchor-line scan, so completeness above 200,000 rests on the programs above.

## Reproduce

```
g++ -O3 ext2.cpp -o ext2 && gcc -O3 line.c -o line -lm
cat jobs.txt | xargs -P4 -I{} sh -c "{}"     # 16 candidate chunks + 8 line chunks, about 20 min on 4 cores
cat e_*.txt > p.txt && python3 check.py hepta22270.json p.txt 10000000000
```

Tools: Claude Opus (Anthropic) wrote and ran the programs. No human check is claimed.

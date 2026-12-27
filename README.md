# The largest 5-arc in PG(2,11): m₅(2,11) = 43

Calculations and writing were done with the help of AI Assistant (2026-12-26/27). Korean version: [README.ko.md](README.ko.md).

## Result

PG(2,11) has no set of 44 points, and no set of 45 points, with at most 5 points on every line. Since (43,5)-arcs are known, **m₅(2,11) = 43** (previously 43–45). Equivalent forms:

- there are no linear [44,3,39]₁₁ and [45,3,40]₁₁ codes (both would meet the Griesmer bound), so n₁₁(3,39) = 45 and n₁₁(3,40) = 46;
- PG(2,11) has no 7-fold blocking set of 88 or 89 points; the smallest 7-fold blocking set has 90 points. In particular Ball's lower bound |B| ≥ (t+1)p for t-fold blocking sets in PG(2,p) with t > p/2 is not attained for t = 7, p = 11.

| statement | programs | status |
|---|---|---|
| no (45,5)-arc | A, B, D (three programs, two of them fully independent) | all cases, 0 solutions |
| no (44,5)-arc | D (full search, 120 jobs); B on 30 sampled subtrees | all cases, 0 solutions |

**Previous state.** Ball's table of bounds (updated 2026-12-14) lists m₅(2,11) ∈ {43,44,45}. Braun (JCMCC 124, 2025) showed that a (44,5)-arc would have trivial automorphism group. A. Al-Ogaidi's Sussex thesis conjectures that no (44,5)- or (45,5)-arc exists and bounds the number of 5-secants of a (45,5)-arc. A search on 2026-12-26 (Ball's table, the Bayreuth arc tables, the papers above, general web search) found no claim settling the value; Zenodo and arXiv could not be searched directly from here. Not peer reviewed.

## Common setting

Let K be an (n,5)-arc with n ∈ {44, 45}, and e(L) = 5 − |L∩K| the excess of a line.

**0. Counting.** Through a point of K the excesses add to LO = 49 − n (4 for n = 45, 5 for n = 44); through a point outside K they add to HI = LO + 11 (15, resp. 16). So every point of K lies on at least seven 5-secants.

**1. Case split.** Put a 5-secant ℓ at infinity. S = ℓ∩K is a 5-subset of ℓ; PGL(2,11) has two orbits on 5-subsets (sizes 132 and 660, `cases.py`): S = {0,1,2,3,4} (case 0) or S = {0,1,2,3,5} (case 1), in slope coordinates with 11 = vertical.

**2. Projection formulation.** For each of the 12 directions D record the excess vector e_D of its 11 affine lines. For D ∈ S: entries ≤ 4, sum LO. For D ∉ S: entries ≤ 5, sum HI. At every affine point the 12 values add to LO (point of K) or HI. K gives such a choice; the searches show none exists.

**3. Normalisation.** Homotheties and translations fix ℓ pointwise; the first chosen direction of S is normalised under c ↦ λc + b, the second under translations.

**4. Mod-11 filter.** Since HI ≡ LO (mod 11), Σ_D e_D(line through Q) is constant mod 11. Writing e_D(c) = Σ_j b_{D,j} c^j, this holds iff Σ_D b_{D,j} ℓ_D^j = 0 for every degree j = 1..10 (ℓ_D = y − s x, or x for the vertical direction).

## The three programs

- **A** (`srcA/arcsA2.c`) and **B** (`srcB/arcsB.c`) fix the 12 directions one at a time (S first). A tests the residual against the annihilator of the line-indicator space (121 coordinates, sorted keys); B uses the degree-j conditions (hash keys). Opposite direction orders and normal forms. Used for n = 45.
- **D** (`srcD/arcsD.c`) fixes the five directions of S as B does, then refutes the remaining seven directions at once. With r = 7 directions open: for j ≥ 6 the forms ℓ_D^j are independent, so every b_{D,j} is determined and each open direction must take a vector with these coefficients (looked up in a sorted index, cut by the caps e_D(c) ≤ min over the line of HI − value); for j = 5 the coefficients form a one-parameter family p + t·k; for j = 4 a two-parameter family p' + s·k1 + u·k2, so each candidate fixes a line of cells (s,u); for every cell where all seven directions still have candidates, point-sum bounds are checked and the remaining degrees 1..3 are matched by meet-in-the-middle; every survivor is checked exactly.
- **Symmetry in D (n = 44).** The type of a direction of S is its vector up to c ↦ λc + b. Among all flags (point P of K, 5-secant through P) choose one whose type is largest in a fixed order (30 types, ordered by orbit size); put that 5-secant at infinity with P as the first direction, and require every other direction of S to have type ≤ that type. The pairs (S, P) up to PGL(2,11) give four subcases: S = {0,1,2,3,4} with P = 4 (the stabiliser of S is transitive on S), and S = {0,1,2,3,5} with P = 0, 1 or 2 (orbits {0}, {1,5}, {2,3}). This reduces the refuted configurations from 246.8 million to 98.0 million.

## Results

| search | configurations refuted | solutions | time |
|---|---|---|---|
| n = 45, A, both cases | — | 0 | 31 + 40 min (4 processes) |
| n = 45, B, both cases | — | 0 | 29 + 31 min |
| n = 45, D, flag mode, 4 subcases | 497,384 | 0 | about 3 min |
| n = 44, D, flag mode, 4 subcases × 30 types | 97,986,508 | 0 | about 5 h (4 processes) |

Node counts of the n = 45 runs are in `logs/summary.txt`; per-job outputs of the n = 44 run in `logs/run44.txt` and totals in `logs/summary44.txt`.

## Checks

- **n = 45:** three programs. A and B are independent (different filters, orders and normal forms); D shares B's first five levels and is independent below. All report no solution; node counts agree where the programs make the same choices.
- **n = 44, cross-check:** on 30 sampled subtrees (15 in case 0, 15 in case 1; parts 0, 544, 1088, 100, 800, 1500 of 1632), B (direction-by-direction search) and D give identical counts down to depth 5 (453,388 configurations) and both find no solution (`logs/crosscheck44_B_vs_D.txt`).
- **Positive controls:** (i) a known (56,6)-arc (internal points of a conic plus one conic point) with decoys and full domains: A, B, D each recover exactly the planted arc (`control/controls_log.txt`); (ii) for D's seven-open-direction path, random greedy (39,5)-arcs planted with 200 decoys in each direction of S and the full set of 13,429,405 vectors in the seven other directions: the planted arc is found in all three seeds (`control/controls5_log.txt`).

## Limits

- Computational proof; verified by independent programs, sampled cross-checks and controls; no proof certificate.
- The n = 44 case was searched in full by one program (D); B confirms it only on samples, because B would need about 340 CPU-hours.
- The n = 45 runs of A and B were made with earlier builds of the same sources (before the option for several parts per process and the speed changes in A), which do not change the search; the n = 44 run used exactly `srcD/arcsD.c`.
- Not peer reviewed.

## Reproduce

```
python3 cases.py
mkdir -p bin logs/run44
gcc -O3 -o bin/arcsA srcA/arcsA2.c ; gcc -O3 -o bin/arcsB srcB/arcsB.c ; gcc -O3 -o bin/arcsD srcD/arcsD.c -lm
for p in 0 1 2 3; do NPART=4 PART=$p bin/arcsA 0 1 2 3 4; done      # n = 45, A (and 0 1 2 3 5)
bin/arcsB 0 1 2 3 4 ; bin/arcsB 0 1 2 3 5                          # n = 45, B
FLAG=1 BND=2 bin/arcsD 0 1 2 3 4                                   # n = 45, D (and 1 2 3 5 0, 0 2 3 5 1, 0 1 3 5 2)
xargs -P 4 -L 1 sh srcD/job44.sh < srcD/jobs44.txt                 # n = 44, D: 120 jobs (about 5 h on 4 cores)
sh control/run_controls.sh ; python3 control/make_ctrl5.py 1       # controls (see control/*.txt for the D control runs)
python3 summarize.py .
```

## References

- S. Ball, Table of bounds on three dimensional linear codes or (n,r)-arcs in PG(2,q), web.mat.upc.edu/simeon.michael.ball/codebounds.html (2026-12-14).
- S. Ball, Multiple blocking sets and arcs in finite planes, J. London Math. Soc. 54 (1996), no. 3, 581.
- M. Braun, On the automorphism group of putative (n,r)-arcs in PG(2,11) and PG(2,13), J. Combin. Math. Combin. Comput. 124 (2025) 745–751.
- A. Al-Ogaidi, The Desarguesian projective plane of order eleven and related codes, PhD thesis, University of Sussex.
- M. Braun, A. Kohnert, A. Wassermann, Construction of (n,r)-arcs in PG(2,q), Innov. Incidence Geom. 1 (2005) 133–141.

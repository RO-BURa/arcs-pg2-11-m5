# No (45,5)-arc in PG(2,11): m₅(2,11) ≤ 44

Calculations and writing were done with the help of AI Assistant (2026-12-26). Korean version: [README.ko.md](README.ko.md).

## Result

PG(2,11) has no set of 45 points with at most 5 points on every line. Hence **m₅(2,11) ∈ {43, 44}** (previously 43–45). Equivalent forms:

- there is no linear [45,3,40]₁₁ code (it would meet the Griesmer bound 40 + 4 + 1 = 45), so n₁₁(3,40) = 46;
- there is no 7-fold blocking set of 88 points in PG(2,11), so Ball's lower bound |B| ≥ (t+1)p for t-fold blocking sets in PG(2,p) with t > p/2 is not attained for t = 7, p = 11 (that size would be 88).

The value 44 (a (44,5)-arc, i.e. a [44,3,39]₁₁ code) is still open.

**Previous state.** Ball's table of bounds (updated 2026-12-14) lists m₅(2,11) ∈ {43,44,45}. Braun (JCMCC 124, 2025) showed that a (44,5)-arc would have trivial automorphism group. A. Al-Ogaidi's Sussex thesis conjectures that no (44,5)- or (45,5)-arc exists and bounds the number of 5-secants of a (45,5)-arc. A search on 2026-12-26 (Ball's table, arXiv, Zenodo, GitHub, the Bayreuth arc tables, the papers above) found no claim settling the value. Not peer reviewed.

## Proof outline

Let K be a (45,5)-arc and e(L) = 5 − |L∩K| the excess of a line.

**0. Counting.** Through a point of K the 12 lines carry 44 further points, so their excesses add to 4; through a point outside K they add to 60 − 45 = 15. In particular every point of K lies on at least eight 5-secants.

**1. Case split.** Put a 5-secant ℓ at infinity. S = ℓ∩K is a 5-subset of ℓ, and PGL(2,11) (induced on ℓ by its stabiliser) has two orbits on 5-subsets, of sizes 132 and 660 (`cases.py`). With the points of ℓ labelled by slopes 0..10 and ∞: S = {0,1,2,3,4} (case 0) or S = {0,1,2,3,5} (case 1).

**2. Projection formulation.** For each of the 12 directions D record the excesses e_D of its 11 affine lines. For D ∈ S the line ℓ has excess 0, so e_D has entries ≤ 4 and sum 4 (1,001 vectors); for D ∉ S, entries ≤ 5 and sum 15 (2,268,332 vectors). Every affine point Q lies on exactly one line of each direction, and by step 0 the 12 values e_D(line through Q) add up to 4 if Q ∈ K and 15 otherwise. So K gives a choice of vectors for which every affine point gets 4 or 15. The search shows that no such choice exists.

**3. Normalisation.** Homotheties and translations of AG(2,11) fix every point of ℓ. The first direction of S that is chosen is normalised under c ↦ λc + b on its intercepts, the second under translations c ↦ c + b.

**4. Exhaustive search.** The directions of S are fixed first, then the other seven. Because 15 ≡ 4 (mod 11), the sum over all directions of the functions Q ↦ e_D(line through Q) is constant mod 11; a partial choice is kept only if the residual lies (mod 11) in the span of the functions the open directions can still contribute. Values above 15 are cut. No case has a solution.

| Case | S | solutions | nodes (A) | nodes (B) | wall time A (4 processes) | wall time B (1 process) |
|---|---|---|---|---|---|---|
| 0 | {0,1,2,3,4} | 0 | 2,916,904,354 | 2,920,769,878 | 31 min | 29 min |
| 1 | {0,1,2,3,5} | 0 | 2,918,054,416 | 2,914,755,213 | 40 min | 31 min |

## Toward 44 (not settled)

The same search for a (44,5)-arc (values 5 or 16; vectors of S-directions sum 5, 2,992 of them; other directions sum 16, 3,334,474) was timed on its first branch: about 75 CPU-seconds per depth-2 node and about 8,160 such nodes per case, so roughly 170 CPU-hours per case. Two reductions were tried and do not bring it near a few hours: (i) taking a line of largest excess (external line, or a 1-secant when there is none) at infinity and normalising by the largest pattern type over all 12 directions costs more than 10 CPU-minutes for a single type out of 2,931; (ii) choosing the 5-secant and the point of S with the largest pattern type, together with the stabiliser of S, gains only about a factor 2.5. Note that, by the result above, every point outside a (44,5)-arc lies on a 5-secant (otherwise it could be added).

## Checks

- **Two programs.** `srcA/arcsA2.c` tests the span with an annihilator of the line-indicator space of AG(2,11) (121 coordinates), sorted keys and binary search; directions of S in increasing order, then the others in increasing order; it keeps the lexicographically largest normal form and also cuts points that can no longer reach 15. `srcB/arcsB.c` works with the interpolation coefficients b_{D,j} of each excess vector: the sum is constant mod 11 iff Σ_D b_{D,j} ℓ_D^j = 0 for every degree j = 1..10, and the open directions span a known subspace of the degree-j forms; keys go into hash tables; directions in decreasing order; it keeps the lexicographically smallest normal form. Both report no solution in both cases. Their node counts coincide at depths 0–5 in case 0 and at depths 0–4 in case 1 (the levels where the two programs make the same choices up to a relabelling) and differ slightly below, as expected from the different orders.
- **Positive control** (`control/`): a known (56,6)-arc (internal points of a conic plus one conic point) gives the same projection problem with values 5 or 16 on a 6-secant. Planted among 300 decoy vectors per direction (three seeds), and with the full set of vectors for the six directions of S or for three other directions, both programs return exactly one solution, the planted arc (12 runs, `control/controls_log.txt`).
- Logs of every run are in `logs/` (`summary.txt` from `summarize.py`). In A the work is split at depth 2, so each of the 4 parts walks depths 0–1 again; that is why A shows 4 and 48 nodes there.

## Limits

- The argument is a computation, verified by two programs and by re-running; no proof certificate is produced.
- The runs of case 0 (A, B) and case 1 (B) were made with builds before the option for several parts per process (`PARTS`) and the speed changes in A's key computation were added; these changes do not affect the search. The checksums in `CHECK.txt` are of the final sources.
- Not peer reviewed.

## Reproduce

```
python3 cases.py                                    # the two cases
mkdir -p bin && gcc -O3 -o bin/arcsA srcA/arcsA2.c && gcc -O3 -o bin/arcsB srcB/arcsB.c
for p in 0 1 2 3; do NPART=4 PART=$p bin/arcsA 0 1 2 3 4; done      # case 0, A; likewise 0 1 2 3 5
bin/arcsB 0 1 2 3 4 ; bin/arcsB 0 1 2 3 5                          # B (about 30 min each)
sh control/run_controls.sh                          # positive controls
python3 summarize.py .                              # totals from logs/
```

Requirements: a C compiler and Python 3.

## References

- S. Ball, Table of bounds on three dimensional linear codes or (n,r)-arcs in PG(2,q), web.mat.upc.edu/simeon.michael.ball/codebounds.html (2026-12-14).
- S. Ball, Multiple blocking sets and arcs in finite planes, J. London Math. Soc. 54 (1996), no. 3, 581.
- M. Braun, On the automorphism group of putative (n,r)-arcs in PG(2,11) and PG(2,13), J. Combin. Math. Combin. Comput. 124 (2025) 745–751.
- A. Al-Ogaidi, The Desarguesian projective plane of order eleven and related codes, PhD thesis, University of Sussex.
- M. Braun, A. Kohnert, A. Wassermann, Construction of (n,r)-arcs in PG(2,q), Innov. Incidence Geom. 1 (2005) 133–141.

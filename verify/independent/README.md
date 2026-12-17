# Independent checks

These programs were written separately from the replay code. They recompute the main steps of the proof from the raw data.
Use the srg environment (Python 3.12, NumPy, SymPy) with PARI/GP 2.15 on PATH and a C compiler.
- `REPLAY` is the scratch directory printed by `run.sh`. It holds the `pointsN` files with the stored basis M.
- `CATALOGUE` is the folder with the Chenevier–Taïbi files `a.gz` and `b.gz`.

| Step | Command | Result |
|---|---|---|
| Lemma 5.1 | `python theta_indep.py` | j=0 counts (32508, 378, 216, 2184, 131544, 9072, 63504, 6048); j=2 vector as stated; j=4 implies Y = 3(P−Q). Uses full q-series and target weights 16, 18, 20, 22, 26. |
| Neighbor convention | `CATALOGUE=... python conv_check.py 12 1` | 12 random empty-root-system entries of file b: the lattice built from (d,x,t) is isometric (PARI `qfisom`) to the Gram matrix supplied in the catalogue, with minimum 3. |
| Determinant nine | `bash d9.sh 8` | Every extracted lattice is rebuilt. Its characteristic norm-6 vectors are found as the short vectors of 2N + Zc. The full slice system (centering, tightness, (3I+B)z = 3·1, Σz = 189) is tested by rank modulo 1,000,003 for both orders. `logs/d9.txt`: 89,366 lattices, all slices of size 315; inconsistent except at file-b lines 610978, 611391, 613992, 613993, 614918 (both orders). |
| Consistent orders | `gp -q slice.gp st2.gp cons5/dump.gp cons5/five.gp`, then `gp -q cons5/uniq.gp`, `python cons5/zo.py *.sys` | `logs/cons5.txt`. The ten exceptional systems are consistent over Q (ranks 315, 315, 315, 293, 314). For 610978, 611391, 613992 the rational solution is unique and not 0/1. CP-SAT finds no 0/1 solution in any of the ten, with presolve on and off. |
| Rank-30 extraction and completeness | `CATALOGUE=... bash extract_check/run.sh` | `logs/extract_check.txt`. A pseudorandom sample of 19,971 lattices of file a and 5,137 of file b: the number of characteristic norm-6 lines computed by PARI (short vectors of 2N + Zc) equals that of the replay enumerator on every lattice (0/1/2 lines: 23,262/1,746/100); all 100 two-line lattices are in the extract. The BV invariants of all 82,323,107 empty-root entries are pairwise distinct. |
| Rank-28 inputs | `python r28_indep.py` | `logs/r28_indep.txt`. For all 36 inputs: det 1, minimum 3, 1120 + 2240 lines recomputed by exact PARI enumeration and equal to the supplied V; no characteristic vector of norm 4; 36 distinct fingerprints; T2 = T4 = 0; own S satisfies the T6 identity in 400 random multilinear tests. |
| Stored basis | `REPLAY=... python theirbasis.py N` | U = VM exactly, Mᵀ G⁻¹ M equals the stored D′, D′ ≡ I (mod 3), Uᵀ U = 1440 D′; writes own S and U. |
| Quadratic ranks | `python xlgen.py N 0 0 {nopolar,polar} xl_N.bin paper`, then `./xlelim xl_N.bin ROWS 31087 30681 q_N.txt` | `logs/xl_ranks.txt`. All 51,563 rows of the family (51,969 with the mod-9 rows for 37 and 38). Rank and quadratic rank are identical to the table for inputs 1, 4, 23, 31, 33, 36, 37, 38. |
| Enumerations | `python psprep.py q_N.txt 13 ps.in; ./psplit ps.in ps.out; python solcheck.py N ps.out` (prefix 15 for 37) | Projective solutions / size 1092 / moment: 4: 157/68/0; 23: 0/0/0; 31: 82012/22848/0; 33: 224/0/0; 37: 36400/0/0; 38: 0/0/0. |
| Input 36 | `REPLAY=... python check36_fast.py` | The forms have rank 14 and their squares lie in the span. Of the 3^14 vectors, 3,149,280 have size 1092; none passes the 28 diagonal moments. |

Compile with `gcc -O3 -march=native -fopenmp xlelim.c -o xlelim` and `gcc -O3 psplit.c -o psplit`.
`xlelim` needs about 0.5 GB for 51,563 rows.

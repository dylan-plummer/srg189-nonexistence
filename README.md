# There is no strongly regular graph with parameters (189, 60, 27, 15)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25336374.svg)](https://doi.org/10.5281/zenodo.25336374)

Dylan Plummer and Anton Kovaľ. Version 1.0, 17 December 2026. Archived at [doi:10.5281/zenodo.25336374](https://doi.org/10.5281/zenodo.25336374). Preprint: [`note/note.pdf`](note/note.pdf).

## Result

- **There is no strongly regular graph with parameters (189, 60, 27, 15)**, and hence none with the complementary
  parameters (189, 128, 82, 96) (Theorem 1.1). Both sets were open in
  [Brouwer's table](https://aeb.win.tue.nl/graphs/srg/srgtab151-200.html), with the comment "pg(8,15,6)?" on the
  complementary row.
- Consequently there is **no partial geometry pg(8, 15, 6)**, and no pg(15, 8, 6) (Corollary 1.2).

## Method

- The 189 vertex vectors in the 28-dimensional eigenspace generate, through their differences, an even lattice L with no
  roots (Lemma 3.1). Its discriminant form forces det L = 9 or 36 (Proposition 2.2).
- **det L = 9.** Two orthogonal vectors of norm 3 glue L to a unimodular lattice N of rank 30 and minimum 3.
  - N has exactly two characteristic lines of norm 6, which recover the glue vectors (Lemma 4.2). The vertex vectors
    then lie in a slice of 315 norm-3 vectors.
  - The centering, tightness and neighborhood equations on that slice have no 0/1 solution in any of the
    82,323,107 lattices of the Chenevier–Taïbi classification
    ([arXiv:2601.19780](https://arxiv.org/abs/2601.19780), Theorem B).
- **det L = 36.** Contracting harmonic coset theta series against small root lattices fixes the short shells of L* and
  their moments (Lemma 5.1). This gives an exact fourth-moment identity (Corollary 5.2).
  - Modulo 3, the identity becomes quartic equations for a hyperplane in one of the 36 general unimodular lattices of
    rank 28 without roots (Bacher–Venkov).
  - A tensor identity of these lattices lowers the degree (Lemma 6.1).
  - Linearization over F_3 and a short enumeration leave no solution (Proposition 6.2).

## Verify

```sh
sha256sum -c verify/SHA256SUMS
OMP_NUM_THREADS=8 ./verify_all.sh             # saved rank-30 extracts; about 1.5 hours
OMP_NUM_THREADS=8 ./verify_all.sh catalogue   # also regenerate the extracts from the full catalogue (a.gz, b.gz)
```

The full catalogue (two files, about 3.2 GB) is not included. Download it once from the
[Chenevier–Taïbi data](https://olitb.net/pro/uni29/):

```sh
mkdir -p catalogue; origin=https://olitb.net/pro/uni29/lattices/odd_uni
curl -fL "$origin/X30_no1_empty_trivaut.gz" -o catalogue/a.gz
curl -fL "$origin/X30_no1_empty_A1_A2_nontrivaut.gz" -o catalogue/b.gz
```

Requirements: 64-bit Linux, Bash, GNU coreutils, gzip, a C++17 compiler with OpenMP, and Python 3.10+ with NumPy and
SymPy (zlib headers for the catalogue scan). The independent checks also need PARI/GP 2.15.

| path | contents |
|---|---|
| `verify/run.sh` | driver; builds the C++ programs and writes intermediates to a fresh temporary directory |
| `verify/roots.py`, `verify/coef.py` | shell data of A2, A2(2), D4, E6 from Cartan matrices; the three rational systems of Lemma 5.1 (ranks 8, 7, 6) |
| `verify/rank30/` | `a.txt.gz`, `b.txt.gz`: the 89,366 catalogue lattices with two characteristic lines of norm 6 (file line, d, t, line count, x, both lines times d); `scan.sh`, `prep30.cpp`, `search30.cpp` regenerate them from the catalogue; `axes30.cpp`, `check.sh` solve the slices; `witness.py`, `witness.txt`: the seven left certificates over F_101 |
| `verify/rank28/` | `l*.npz`: Gram matrix G and the 3360 doubled norm-3 lines V of E* for the 36 general lattices (`sources.txt`: the 38 Allombert–Chenevier records, skipping the exceptional 34 and 35); `prepare.py`, `minimum.cpp` certify the inputs; `symm.py`, `polar.py` the tensor identities and mod-9 rows; `xl.cpp` the elimination; `audit.py`, `split.py`, `split.cpp`, `endcheck.py`, `small.py`, `direct36.cpp` the enumerations; `crosscheck.py` an optional rerun in reversed coordinate order |
| `verify/logs/` | recorded output of the original run (`scan.txt`: the full catalogue scan) |
| `verify/independent/` | separately written checks of Lemma 5.1, the neighbor convention, every determinant-9 slice (rank test mod 1,000,003; exact and 0/1 checks of the ten consistent orders), the rank-28 inputs and tensor identities, every quadratic rank, every enumeration and input 36; see its [README](verify/independent/README.md) |
| `note/figures/fig_roadmap.tikz` | Figure 1 |

## Sources

- Rank 30: the classification of [Chenevier and Taïbi](https://arxiv.org/abs/2601.19780) (Theorem B: 82,323,107
  classes with empty root system and no norm-1 vectors) and their [neighbor data](https://olitb.net/pro/uni29/).
  - File a is `X30_no1_empty_trivaut`.
  - File b is the empty-root-system entries of `X30_no1_empty_A1_A2_nontrivaut`.
  - The extracts in `verify/rank30` are derived from these files.
- Rank 28: Bacher and Venkov (Monogr. Enseign. Math. 37, 2001) and
  [Martinet's guide](https://jamartin.perso.math.cnrs.fr/Lattices/webunimododd.pdf), Theorem 3 and Proposition 4.
  - The starting representatives came from the
    [tables of Allombert and Chenevier](https://gaetan.chenevier.perso.math.cnrs.fr/unimodular_lattices/index_uni_II.html)
    (`L28.gz`, SHA-256 `cfd4479419a042a331c7067b0f3bd3583bc512a05f53093672c7bb93103d2462`).
  - Only the integer Gram matrices and vectors are used, and they are certified independently of their source.

## Credit

GPT 6.3 Astra (OpenAI) found the proof and wrote a first note and the programs in `verify/`. Claude Opus 5.5 (Anthropic)
audited the proof, wrote the independent checks in `verify/independent/` and drafted the note.

A. Kovaľ contributed the lattice method and the ledger of attempts from which this work started. He checked the hand proof
and the rank-28 computation independently, from the text and data files only, with Claude Fable (the proof) and Claude
Opus 5.5 (the rank-28 programs). The rank-30 computation was run only on D. Plummer's side, with the two sets of programs
in `verify/rank30/` and `verify/independent/`.

## License

[CC BY 4.0](LICENSE). The rank-30 extracts are derived from the Chenevier–Taïbi catalogue; please cite their work as well.

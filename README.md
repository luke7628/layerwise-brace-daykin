# A sharp layerwise Brace–Daykin theorem for multiply intersecting families

**Sen Han** · sen.han@student.unsw.edu.au · ORCID [0009-0003-8602-7457](https://orcid.org/0009-0003-8602-7457)

[Project page](https://luke7628.github.io/layerwise-brace-daykin/) · [Paper (PDF)](paper/layerwise-brace-daykin.pdf) ([LaTeX source](paper/source/layerwise-brace-daykin.tex)) · arXiv: *to be added* · Zenodo DOI: [10.5281/zenodo.25435390](https://doi.org/10.5281/zenodo.25435390)

This repository contains the code, the outputs and the figures for the paper. "Brace–Daykin" refers to the covering theorem of A. Brace and D. E. Daykin, *Bull. Aust. Math. Soc.* 5 (1971) 197–202, on multiply intersecting families. It is unrelated to braces in the sense of Rump (Yang–Baxter equation) and to the Ahlswede–Daykin four-functions inequality. The proofs in the paper do not depend on any computation. The programs here check the ingredients of the proof independently, using exact integer arithmetic.

## The result

Let $n=r+s$ with $r\ge 2$ and $s\ge 1$. Fix an $(r+1)$-set $B\subseteq[n]$, and let the Brace–Daykin family be $\mathcal{BD}_r=\lbrace F\subseteq[n]: |F\cap B|\ge r\rbrace$.

**Theorem.** $\mathcal{BD}_r$ maximises the $p$-biased measure among all non-trivial $r$-wise intersecting families on $[n]$, simultaneously for every $p\in[0,1]$, if and only if $n\le\lfloor(5r+2)/3\rfloor$. In this range every such family $\mathcal F$ satisfies the layerwise bound

$$|\mathcal F^{(n-t)}|\le\binom{s-1}{t}+(r+1)\binom{s-1}{t-1}\qquad\text{for all } t,$$

and so $\mu_p(\mathcal F)\le p^r(r+1-rp)$.

The paper also proves the following:
- uniqueness for $r\ge3$ and an exception at $r=2$;
- optimality under every exchangeable distribution;
- the maximum, with all extremal families, for non-trivial uniform families;
- the sharp range $n\le\lfloor(5k-3)/3\rfloor$ for the Engbers–Erey bound on independent sets in hypergraphs.

The threshold is the Erdős–Gallai switch point for the complements of size two.

## Repository layout

```
code/       exact checkers (Python 3; standard library, plus networkx for one script)
results/    outputs of the runs reported in the paper (Python 3.11.9)
figures/    TikZ sources and vector PDFs of Figures 1–5
docs/       project page (GitHub Pages)
paper/      the manuscript: PDF and LaTeX source (preprint of 20 December 2026)
```

## Notation

The paper writes n = r + s, d = s − 1 and b = r + 1. A complex K on [n] has maximum saving e(K) ≤ d. The target is B_t = C(d,t) + b·C(d,t−1), taken at b = ⌈3(d+1)/2⌉.

## Scripts

### `code/verify_bd_proof.py`

Standard library only. Runtime is about 20 s.

| Check | What is verified | In the paper (revision 0.3) |
|---|---|---|
| A | For every candidate set F ⊆ [2d+1] with 2 ≤ \|F\| ≤ d, d ≤ 9 (349,416 sets): the residue-class rows partition [m] and save d+1. "All rows lie in the principal shifted ideal of F" holds exactly when the walk criterion fails. The survivor counts equal the formula, using walk counts from a direct dynamic program, and do not exceed B_t. | Lemma 5.1 (forced packing), Lemma 5.3 (first passage), Proposition 5.4 |
| B | For d ≤ 4, the exact saving of every principal shifted ideal. | sharpness of Lemma 5.1; top layer, Lemma 4.2 |
| C | First-passage counts equal C((j+1)ℓ, j)/(j+1) for 0 ≤ j ≤ 14 and 1 ≤ ℓ ≤ 14 with word length (j+1)ℓ ≤ 60 (127 of the 210 pairs; longer words are skipped). | Corollary 3.7 (cycle lemma) |
| D | For all 1 ≤ k < d ≤ 600: the final layer inequality; the closed forms of D_2 and their partial sums; D_k(k) = k − 1; D_k(d) ≤ 0 for k ≥ 3; the jump inequality and the ratio bound 4(2k+1)/((k+1)(k+2)) ≤ 7/5 (checked for k, m ≤ 80); necessity at b − 1. Also: the direct sum E_k(d) equals the recursion for d ≤ 150. | Lemmas 6.1–6.3, eq. (4)–(5), Proposition 7.1 |
| E | 292 random complexes with n = b + d (d = 2, 3, 4). Shifting keeps the face numbers and does not increase e. The deletion/support dichotomy holds, and f_t ≤ B_t. | Lemmas 3.4, 4.1, Theorem 3.3 |

Some JSON keys use the labels of an earlier proof sketch:

| JSON key | Paper |
|---|---|
| `formula5` | Proposition 5.4 |
| `closed_forms_6` | eq. (4) |
| recursion (7) | Lemma 6.2 |
| `ineq_8` | Lemma 6.3 |
| `ratio_bound_9` | the ratio bound in the proof of Lemma 6.3 |
| criterion (3) | the conclusion of Lemma 5.1 |

### `code/check_bd_corollaries.py`

Requires networkx. Runtime is about 2 s. It checks:

- the threshold form r ≥ ⌈3s/2⌉ − 1 ⟺ n ≤ ⌊(5r+2)/3⌋;
- the Erdős–Gallai switch point;
- μ_p(BD_r) = p^r(r+1−rp);
- the top-layer lemma by brute force (maximum cliques), including the forced sunflower;
- non-triviality of the uniform layers of BD_r;
- the 1-skeleton of the BD complex being the Erdős–Gallai extremal graph.

These cover Corollaries 1.2–1.4 and Remark 1.6.

### `code/check_bd.py`

Standard library only. Runtime is about 6 s. This is a second, separately written checker of the row criterion, the counting formula and the layer bounds: it covers 474,891 candidate sets for d ≤ 9, and the formulas for d ≤ 150. Run it with

```
python code/check_bd.py --enumerate-d 9 --formula-d 150
```

### `code/BD_referee_checks.py`

Standard library only. Runtime is about 25–35 s (35.2 s for the run in `results/`). Written by the author for revision 0.2; the name refers to checks prepared for refereeing, not to a referee. Its comments use the numbering of that draft: its Proposition 4.4 is Proposition 5.4 and its Lemma 5.2 is Lemma 6.2 of the current paper. It checks the following:

- the double sum directly, through d = 600;
- all shifted complexes with saving at most d, for the parameter pairs printed in its output (for d = 4 on nine points there are 224,559), giving the maximal layer vectors used in Table 1;
- inverse shifts, up to relabelling of the receiving and sending vertices (Proposition 8.2);
- the voting constructions through n = 12 (Corollary 9.2).

Its output is in `results/BD_referee_checks.txt`.

## Where each number in the paper comes from

| Statement in the paper | File and field |
|---|---|
| App. A: 349,416 subsets of [2d+1] of sizes 2 to d, for 2 ≤ d ≤ 9 | `results/verify_bd_proof.json`, `checks.A_row_forcing.candidates` |
| App. A: 1,972 of them have maximum at most d+1 | These are the t-subsets of [d+1], so the count is Σ_{d=2}^{9} (2^{d+1} − d − 3) = 1,972. The script counts them inside `survivors` without printing them separately |
| App. A: survivor counts agree with Proposition 5.4 | `checks.A_row_forcing.rows[*]`: `survivors` = `formula5` ≤ `B_t` (13,466 in total) |
| App. A: dynamic programme for Corollary 3.7 | `checks.C_cycle_lemma_j<=14_l<=14_len<=60` |
| App. A: bounds and recurrence of Section 6 up to d = 600 | `checks.D_exact_sweep`; also `results/BD_referee_checks.txt` (direct sums through d = 600) |
| App. A: 292 random complexes | `checks.E_random_complexes.runs[*].complexes` (200 + 80 + 12) |
| App. A, Table 1 last row: 224,559 shifted complexes on nine points, exact maxima 36, 35, 21, 6 | `results/BD_referee_checks.txt`, line `d=4 n=9 shifted=224559 frontier=...` |
| Table 1 rows 1–2 for t = 2, 3, 4: B_t(4) = 38, 52, 33 and the support bound 36, 50, 29 | `checks.A_row_forcing.rows` with d = 4: `B_t` and `survivors` |
| Table 1 for t = 5: B_5(4) = 8 and the bound 6 | B_5(4) = 8 by the formula. The bound 6 is Lemma 4.2, which is proved in the paper; the computational check `4_top_layer` in `results/check_bd_corollaries.json` covers only d ≤ 3. The exact maximum on nine points is 6, from the frontier in `results/BD_referee_checks.txt` |
| The two forms of the threshold in Theorem 1.1, Remark 1.6, the μ_p formula, Corollary 1.4 | `results/check_bd_corollaries.json`, checks 1, 2, 3 and 5 |

A fresh clone reproduces every file in `results/` exactly, apart from the runtime, the output path and line endings (checked on 2026-12-20 with Python 3.11.9 and networkx 3.6.1). The committed outputs were produced on Windows and have CRLF line endings, so on Linux or macOS compare them with `diff --strip-trailing-cr`. Each JSON file records the SHA-256 of the script that produced it.

## Reproduce

```
python -m pip install -r requirements.txt
python code/verify_bd_proof.py results/verify_bd_proof.json 9 600 1
python code/check_bd_corollaries.py results/check_bd_corollaries.json
python code/check_bd.py --enumerate-d 9 --formula-d 150 > results/check_bd_d9_f150.log
python code/BD_referee_checks.py > results/BD_referee_checks.txt
```

The first two scripts open their output with mode `"x"` and will not overwrite an existing file. Move or delete the files in `results/` before re-running.

The results in `results/` were produced with Python 3.11.9 and networkx 3.6.1. All checks report `all_ok: true`. `SHA256SUMS.txt` lists the checksums of the code, the results, the figures and the paper.

## Figures

`figures/Figure_k.tex` is the TikZ source of Figure k. To rebuild a figure, run `pdflatex Figure_k.tex` inside `figures/`. The figures are:

1. the parameter range;
2. the structure of the proof;
3. the two candidate graphs in the Erdős–Gallai theorem;
4. the residue-class packing;
5. the first-passage walks.

## Citation

```bibtex
@misc{Han2026LayerwiseBD,
  author = {Sen Han},
  title  = {A sharp layerwise {B}race--{D}aykin theorem for multiply intersecting families},
  year   = {2026},
  note   = {Preprint, version 3},
  url    = {https://github.com/luke7628/layerwise-brace-daykin}
}
```

## License

MIT, see [`LICENSE`](LICENSE). The files in `docs/assets/katex/` are [KaTeX](https://katex.org) 0.16.11, used under its own MIT licence ([`docs/assets/katex/LICENSE`](docs/assets/katex/LICENSE)).

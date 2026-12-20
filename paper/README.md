# Paper

[`layerwise-brace-daykin.pdf`](layerwise-brace-daykin.pdf): *A sharp layerwise Brace–Daykin theorem for multiply intersecting families*, Sen Han. Preprint (version 3), 20 December 2026, 32 pages. It includes the author's declaration on the use of generative AI.

Version 3 corrects two conditions in the informal guide (Section 2.4: the case e(K−1) = d; Section 2.7: the ratio bound needs m ≥ 2), states precisely where the conjecture of O'Neill and Verstraëte is confirmed, adds the infinite family (r, k, n) = (3u, 4u, 5u), restricts Problem 9.1 to r ≥ 3, and adds the formula for r = 2 and the solved case (r, s) = (3, 3) in Section 9.1. The theorems and their proofs are unchanged.

Version 2 revises the account of earlier results (Section 1.1 and 1.3), adds Theorem 1.1(iii) (beyond the threshold no single family is optimal for every p), relates Corollary 1.4 to the conjecture of O'Neill and Verstraëte, adds the equality case to Theorem 1.5, and states the coverage of the random tests in Appendix A. The mathematical results of version 1 are unchanged.

This is the full manuscript: all definitions, statements and proofs, and Appendix A on the computational checks. The section "Where each number in the paper comes from" in the [main README](../README.md) maps each computed number in the paper to a file in `results/`.

[`source/layerwise-brace-daykin.tex`](source/layerwise-brace-daykin.tex) is the LaTeX source of the same preprint. It is easier to read for checking formulas, and it compiles to identical pages: run `pdflatex layerwise-brace-daykin.tex` three times inside `paper/source/`. The figures are read from `figures/`, and `elsarticle.cls` (LPPL) is included.

SHA-256 of the PDF: `2feecd99607e0975a4b0cdcf72942af622322ade495913e96979fd8b99fb191b`

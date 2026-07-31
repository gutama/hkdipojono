# arXiv submission guide

## Upload file

Upload `arxiv_submission.tar.gz`, generated with:

```bash
./build_paper.sh
./make_arxiv_package.sh
```

The archive contains the two top-level PDFLaTeX documents, the compiled main
bibliography, the BibTeX database, and the six PDF figures used by the main
manuscript. The packaging script compiles both documents from a clean
extraction and rejects unresolved references or citations.

The filenames place the main manuscript before the Supplemental Material when
arXiv assembles multiple TeX outputs in alphanumeric order. Both sources set
`\pdfoutput=1` and use the same TeX engine.

## Submission metadata

- **Primary category:** `quant-ph`
- **Title:** Operator-centric Clifford algebra for variational eigensolvers
  and finite-shot adaptive selection
- **Authors:** Ginanjar Utama; Hermawan Kresno Dipojono
- **Comments:** 9 pages plus 3 pages Supplemental Material; 6 figures
- **Report number:** leave blank unless an institutional report number exists
- **Journal reference:** leave blank until a journal publication exists
- **DOI:** leave blank until a journal or archival DOI exists

### Abstract

We develop a sparse operator-centric realization of $n$-qubit variational
quantum algorithms in the complex Clifford algebra
$\mathrm{Cl}(2n,\mathbb{C}) \cong M(2^n,\mathbb{C})$. Density operators,
gates, observables, channels, fermionic modes, and adaptive-selection
observables are represented in one Pauli-word algebra, with the Jordan--Wigner
map providing the exact bridge to anticommuting Clifford generators. We
distinguish general Pauli-word rotations from Spin-group rotors and formulate
the familiar odd-$Y$ restriction for real-state adaptive ansatzes as an exact
transpose-parity statement: for real Hamiltonians and real states, every
candidate Pauli word containing an even number of $Y$ factors has zero ADAPT
gradient, while odd-$Y$ rotations preserve the real sector. For the critical
open transverse-field Ising chain, a depth-three Hamiltonian variational
ansatz gives relative energy errors $4.84\times10^{-5}$,
$2.19\times10^{-3}$, and $3.67\times10^{-3}$ for $n=4,5,6$. A compact local
ADAPT pool is exact at $n=4$ but leaves residual errors at larger sizes; a
systematic contiguous three-local odd-$Y$ pool reaches relative errors below
$1.3\times10^{-12}$ for $n\leq6$. In 100-seed finite-shot tests at $n=4$,
fixed-shot selection succeeds in $0/100$ runs, whereas uniform escalation and
confidence-bound racing each succeed in $84/100$ runs; racing lowers median
shots by $34\%$. We claim no asymptotic speedup over matrix methods. The
contribution is a corrected algebraic formulation, a density-operator
derivation and implementation of the real-sector pool filter, and a
reproducible study of measurement-limited adaptive selection.

## Final checks in the arXiv interface

1. Confirm the processed PDF contains the main manuscript followed by the
   Supplemental Material and that all six figures render.
2. Confirm the title, author order, and abstract match the PDF.
3. Select a license deliberately and confirm it is compatible with the
   intended journal submission and institutional requirements.
4. Confirm the public repository link resolves:
   <https://github.com/gutama/hkdipojono>.
5. Confirm author affiliations, ORCID identifiers, funding, and
   acknowledgments with both authors before announcing the submission.

Official arXiv guidance:

- <https://info.arxiv.org/help/submit_tex.html>
- <https://info.arxiv.org/help/submit/index.html>
- <https://info.arxiv.org/help/policies/format_requirements.html>

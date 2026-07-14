# PRA revision package

This package accompanies the manuscript **“Operator-centric Clifford algebra for variational eigensolvers and finite-shot adaptive selection.”**

## What changed

The revision corrects the multi-qubit Clifford/Pauli dictionary and narrows the claims to what is proved and tested:

- Jordan–Wigner strings are explicit; local Pauli operators are not identified directly with anticommuting Clifford generators.
- Pauli words are related to **phase-normalized Hermitian blades**, not raw blades without phase.
- `pauli_rotation` is the primary API. A Pauli-word exponential is called a Spin rotor only for a bivector generator; `rotor` remains a compatibility alias.
- The former “Y-parity grading” is stated correctly as **transpose parity** under an anti-automorphism.
- The shared-parameter gradient explanation uses the spectrum of the aggregate generator, not an incorrect noncommutation argument.
- ADAPT hardware ranking is described as measurement of commutator observables on the current state, not as measurement-free selection.
- Variational energies are described as upper bounds on the ground-state energy.
- Purity and variational tests now reconstruct and check the actual final state.
- Finite-shot selection supports fixed, uniform-escalation, and confidence-bound racing policies with a base-independent shot ceiling.
- Exact benchmarks cover `n=4,5,6`; finite-shot claims use 100 seeds and Wilson intervals.

## Files

- `clifford_rotor_adapt_vqe_paper.tex/pdf` — PRA-format main manuscript.
- `supplemental_material.tex/pdf` — verification matrix, exact parameters/sequences, and distribution summaries.
- `references.bib` — revised bibliography.
- `ga_qc_operator_improved.py` — sparse Pauli-word/Clifford algebra kernel.
- `vqe_tfim_rotor_better.py` — HVA VQE and analytic shared-parameter gradients.
- `adapt_vqe_noisy_better_v2.py` — exact and finite-shot ADAPT selection.
- `adapt_vqe_tfim.py` — compatibility facade for the maintained ADAPT implementation.
- `review_noisy_better.py` — adversarial statistical and algorithmic regression tests.
- `pra_experiments.py` — restartable manuscript experiment and figure pipeline.
- `paper_results/` — raw and processed JSON/CSV data.
- `paper_assets/` — manuscript figures in PDF and PNG formats.

## Environment

The code requires Python 3.10 or later and NumPy, SciPy, and Matplotlib. Install with:

```bash
python -m pip install -r requirements.txt
```

The manuscript results were generated with Python 3.13.5, NumPy 2.3.5, SciPy 1.17.0, and Matplotlib 3.10.8.

## Validation

```bash
./run_validation.sh
```

The script runs the algebra kernel, HVA checks, finite-shot ADAPT checks, and the adversarial review battery. It sets BLAS thread counts to one for deterministic resource use.

## Reproduce numerical results

The full 100-seed shot study is computationally longer than the deterministic stages. Run each stage separately so completed data are persisted and peak memory remains bounded:

```bash
./run_experiments.sh
```

Equivalent commands:

```bash
python pra_experiments.py --stage hva
python pra_experiments.py --stage adapt
python pra_experiments.py --stage shots --workers 8
python pra_experiments.py --stage figures
```

Use `--quick` for smoke testing. The full raw per-seed output is `paper_results/shot_raw.json`.

## Build the PDFs

```bash
./build_paper.sh
```

The script compiles the RevTeX manuscript and supplemental material. It uses `bibtex.original` as a fallback on systems where the `bibtex` alternative is unavailable.

## Submission notes

The validated code and data are maintained in the private repository
[`gutama/hkdipojono`](https://github.com/gutama/hkdipojono) during peer review.
Before publication, create an immutable public tag, archive that release with a
DOI, replace the provisional Code and Data Availability wording with the final
tag and DOI, and verify funding, affiliation, and ORCID metadata.

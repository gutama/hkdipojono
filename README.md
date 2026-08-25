# Operator-centric Clifford algebra for variational eigensolvers

Public replication package for the manuscript **“Operator-centric Clifford
algebra for variational eigensolvers and finite-shot adaptive selection.”**

Repository: <https://github.com/gutama/hkdipojono>

## Scope

The project implements an operator-centric realization of variational quantum
algorithms in the complex Clifford algebra
`Cl(2n, C) ≅ M(2^n, C)`. The numerical backend stores operators as sparse
Pauli-word expansions and uses the Jordan–Wigner map as the exact bridge to
anticommuting Clifford generators.

The implementation and manuscript distinguish:

- Pauli words from phase-normalized Hermitian Clifford blades;
- general Pauli-word rotations from bivector-generated Spin rotors;
- Spin rotors from the quantum-information Clifford group; and
- transpose parity from an associative algebra grading.

The replication study covers the open transverse-field Ising chain for
`n = 4, 5, 6`, exact and finite-shot ADAPT selection, three shot-allocation
strategies, and invariant-based regression tests. It does not claim an
asymptotic speedup over matrix methods.

## Repository contents

- `clifford_rotor_adapt_vqe_paper.tex` and `.pdf` — main manuscript.
- `supplemental_material.tex` and `.pdf` — verification matrix, exact
  parameters and sequences, and distribution summaries.
- `ga_qc_operator_improved.py` — sparse Pauli-word/Clifford algebra kernel.
- `msta_bridge.py` — exact dictionary from the kernel to the real
  multiparticle spacetime algebra `Cl(n, 3n)`.
- `msta_dirac.py` — relativistic eigenproblems in that algebra: the free
  Dirac particle as a two-qubit Pauli operator.
- `vqe_tfim_rotor_better.py` — HVA VQE and analytic shared-parameter
  gradients.
- `adapt_vqe_noisy_better_v2.py` — exact and finite-shot ADAPT selection.
- `adapt_vqe_tfim.py` — compatibility facade for the maintained ADAPT
  implementation.
- `review_noisy_better.py` — adversarial statistical and algorithmic tests.
- `pra_experiments.py` — restartable experiment and figure pipeline.
- `paper_results/` — raw and processed JSON/CSV results.
- `paper_assets/` — manuscript figures in PDF and PNG formats.
- `make_arxiv_package.sh` and `ARXIV_SUBMISSION.md` — reproducible arXiv
  source packaging and submission metadata.

## Environment

Python 3.10 or later is required, together with NumPy, SciPy, and Matplotlib.

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

The committed manuscript results were generated with Python 3.13.5,
NumPy 2.3.5, SciPy 1.17.0, and Matplotlib 3.10.8.

## Validate the implementation

```bash
./run_validation.sh
```

The validation suite checks the sparse algebra against dense matrices,
Jordan–Wigner anticommutation, Hermiticity and trace identities, final-state
purity, the variational bound, analytic gradients, deterministic seed replay,
and finite-shot selection behavior. BLAS thread counts are fixed to one for
deterministic resource use.

## Reproduce the numerical results

Run the restartable stages separately so completed outputs are retained:

```bash
python pra_experiments.py --stage hva
python pra_experiments.py --stage adapt
python pra_experiments.py --stage shots --workers 8
python pra_experiments.py --stage figures
```

The full finite-shot study uses 100 seeds per configuration. Use `--quick` for
a smoke test. The raw per-seed output is
`paper_results/shot_raw.json`.

The convenience wrapper runs the same stages:

```bash
./run_experiments.sh
```

## Build the manuscript

A TeX installation containing REVTeX 4.2, PDFLaTeX, and BibTeX is required.

```bash
./build_paper.sh
```

This builds the main manuscript and Supplemental Material PDFs.

## Prepare the arXiv source

```bash
./build_paper.sh
./make_arxiv_package.sh
```

The packaging script creates `arxiv_submission.tar.gz`, includes only the
source files needed by arXiv, and verifies both documents from a clean
extraction. Submission metadata and the final upload checklist are recorded in
`ARXIV_SUBMISSION.md`.

## Multiparticle spacetime algebra

`msta_bridge.py` provides an exact, verified dictionary between the
complexified kernel and the *real* multiparticle spacetime algebra
`Cl(n, 3n)` of Doran, Lasenby, and Gull. It constructs the configuration-space
generators, the relative bivectors, the correlator idempotent
`E = ∏ ½(1 − J⁰Jᵃ)`, and the shared imaginary `J = EJ⁰` with `J² = −E`, so the
unit imaginary of the Pauli-word kernel becomes a geometric object rather than
a formal scalar.

Each Pauli word maps to a pair of versors acting by simultaneous left and
right multiplication on the correlated spinor ideal,

```
Ŵψ = L_W ψ R_W,   L_W = ∏ σᵃ_{k_a},   R_W = ∏ σᵃ_3   (occupied sites only)
```

with a complex coefficient `x + iy` becoming `x + yJ`. Because `R_W` depends
only on the *support* of the word, the existing sparse Pauli-word storage is
already an MSTA representation under this reading; no new data structure is
needed.

```bash
python msta_bridge.py              # n ≤ 3
python msta_bridge.py --max-n 4    # adds n = 4, roughly half a minute
```

The suite verifies the Clifford relations, the correlator identities, the
dimension of the ideal, the action of every one of the `4^n` Pauli words
against dense matrices, gates, rotors, the Born rule, the density multivector,
the critical TFIM ground-state energy, and CHSH.

Two structural results are worth noting. Single-qubit rotations reduce to
one-sided multiplication by a genuine bivector rotor
`exp(−θ iʲσʲ_k / 2)`, which removes the Pauli-rotation/Spin-rotor mismatch of
the complexified formulation. Entangling gates provably cannot: left
multiplication carries only `2^{n+1}` real parameters against `4^n` for
`U(2^n)`, so a gate is a versor *pair*, not a single multivector. The
"one algebra element per object" uniformity that `Cl(2n, C)` gives to channels
and Kraus sets is therefore not inherited.

## Relativistic eigenproblems

`msta_dirac.py` uses the same algebra with its full spacetime content rather
than only the relative (Pauli) subalgebra. The correlated ideal built from the
*complete* even subalgebra of each `Cl(1,3)` copy carries `4^n` complex
dimensions — n Dirac spinors — so **one Dirac particle costs two qubits**, the
extra one being the particle/antiparticle index. In the basis fixed there the
free Dirac Hamiltonian is exactly four Pauli words,

```
H = α·p + βm = p_x XX + p_y XY + p_z XZ + m ZI
```

so a relativistic mode drops straight into the `Cl(2n, C)` kernel.

MSTA does not produce a new spectrum: a free Dirac particle has eigenvalues
`±√(m² + p²)` in any formalism. What changes is *what the eigenvector is*:

| quantity | geometric content |
|---|---|
| eigenvalue `E = m cosh α` | `α` is the boost rapidity |
| `\|p\| = m sinh α`, `v = tanh α = \|p\|/E` | same rotor |
| eigenvector `ψ = L = exp(α p̂/2)` | the **boost rotor itself** |
| twofold degeneracy | right multiplication `L → LR` by a spatial rotor, i.e. spin |
| the `−E` eigenvector `ψ = L̃σ₃` | the **reversed** boost |

Solving the eigenproblem and finding the Lorentz transformation that carries
the particle's rest frame to its momentum are the same computation.

```bash
python msta_dirac.py
```

The suite verifies bivector classification and `R R̃ = 1`, the ideal
dimensions, the Dirac algebra and the standard Dirac representation, the STA
momentum-space equation `pψ = mψγ₀`, the spectrum and all three eigenvector
families above, the current `J = ψγ₀ψ̃ = p/m` with `J² = 1`, the
Pauli–Lubanski orthogonality `s·J = 0`, and the two-particle spectrum
`±E₁ ± E₂` on four qubits.

Two results are worth singling out. The non-relativistic qubit ideal of
`msta_bridge` is **not closed under boosts** — boosting a spin state mixes in
an antiparticle component of exactly `sinh(α/2)` — while the Dirac ideal is
closed under independent Lorentz rotors on every particle. And the negative-
energy eigenvector has a *future*-pointing current with reversed momentum,
because a rotor sandwich cannot reverse time orientation; the
Feynman–Stückelberg reading falls out of the algebra rather than being imposed.

The two-particle result is kinematic. A genuinely interacting relativistic
two-body equation with one common time is a hard open problem, and nothing
here addresses it.

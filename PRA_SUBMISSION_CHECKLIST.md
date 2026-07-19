# PRA submission checklist

## Completed in this revision

- Correct Jordan–Wigner realization of the Clifford generators.
- Phase-normalized Hermitian blade basis.
- Correct distinction among Pauli rotations, Spin rotors, and the quantum-information Clifford group.
- Exact transpose-parity ADAPT selection theorem and proof.
- Correct shared-parameter gradient derivation and code verification.
- Fast sparse Pauli conjugation and coefficient-intersection expectations.
- Correct final-state purity and variational upper-bound tests.
- Compact and systematic local-three operator-pool comparison for `n=4,5,6`.
- Fixed-shot, uniform cumulative, and racing finite-shot baselines at a common ceiling.
- Independent ceiling sweep, 100 seeds per configuration, Wilson confidence intervals, and raw per-seed records.
- PRA-format main manuscript, supplemental material, figures, and restartable reproduction scripts.
- Public code and data availability statement linked to the repository.
- Reproducible arXiv source-package builder and clean-extraction compile check.

## Confirm before uploading to APS

1. Confirm final author affiliation wording, ORCID identifiers, funding statement, and any acknowledgments.
2. Create a versioned Git tag for the submitted source state; optionally archive that release with a DOI.
3. Run `run_validation.sh`, `build_paper.sh`, and `make_arxiv_package.sh` in a clean environment or continuous-integration job tied to that tag.
4. Verify every bibliography entry against Crossref, the publisher page, or arXiv metadata during final proofing.
5. Upload the main PDF, Supplemental Material PDF, source archive, bibliography, and figure files through the APS submission system.
6. Keep the scope claims unchanged unless additional hardware noise, optimizer shot noise, or larger-system evidence is added.

## Likely referee questions already addressed

- **Is Clifford algebra producing an asymptotic speedup?** No; the paper explicitly disclaims this.
- **Are even-grade exponentials always rotors?** No; only bivector-generated cases are identified as Spin rotors.
- **Is Y parity an algebra grading?** No; it is transpose parity under an anti-automorphism.
- **Does the theorem guarantee pool expressivity?** No; the compact/local-three comparison demonstrates the distinction.
- **Is monotone descent evidence of noise robustness?** No; the paper states that exact reoptimization guarantees it structurally.
- **Are the statistical intervals simultaneous guarantees?** No; the limitations section states winner bias and multiple-comparison limitations.

"""Compatibility entry point for exact ADAPT-VQE.

The maintained implementation lives in :mod:`adapt_vqe_noisy_better_v2`.  This
module keeps the earlier public imports working while removing outdated claims
about barren-plateau immunity, Spin rotors, and measurement-free hardware
selection.  Operator ranking is exact in this entry point; on hardware the same
commutator observables must be estimated from repeated circuit preparation and
Pauli measurements.
"""

from __future__ import annotations

from adapt_vqe_noisy_better_v2 import (
    AdaptResult,
    AdaptStep,
    PoolOp,
    adapt_energy_and_gradient,
    adapt_state,
    adapt_vqe,
    g_exact_from_words,
    qubit_pool,
    selection_gradient,
    selection_observable,
    word_expectations,
)

__all__ = [
    "AdaptResult",
    "AdaptStep",
    "PoolOp",
    "adapt_energy_and_gradient",
    "adapt_state",
    "adapt_vqe",
    "g_exact_from_words",
    "qubit_pool",
    "selection_gradient",
    "selection_observable",
    "word_expectations",
]


def main() -> None:
    """Run a small exact critical-TFIM demonstration."""
    for family in ("zyz", "local3"):
        result = adapt_vqe(
            4,
            1.0,
            1.0,
            max_ops=20,
            eps=1e-9,
            pool_family=family,
            verbose=True,
        )
        print(
            f"{family}: E={result.energy:.12f}, rel.err={result.rel_error:.3e}, "
            f"F={result.fidelity:.9f}, ops={len(result.labels)}, "
            f"purity={result.purity:.12f}, stop={result.stopped_reason}"
        )


if __name__ == "__main__":
    main()

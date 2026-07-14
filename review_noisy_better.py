"""Adversarial regression tests for finite-shot ADAPT-VQE.

The tests target failure modes relevant to the manuscript: cumulative sampling,
statistical stopping order, reproducibility, purity/variational invariants,
fixed-ceiling experiments, racing cost, and the expressivity difference between
compact and systematic odd-Y pools.
"""
from __future__ import annotations

import math
import statistics
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from adapt_vqe_noisy_better_v2 import (
    CandidateAccumulator,
    adapt_state,
    adapt_vqe,
    adapt_vqe_noisy,
    qubit_pool,
    selection_gradient,
    selection_observable,
    word_expectations,
)
from ga_qc_operator_improved import purity
from vqe_tfim_rotor_better import tfim_hamiltonian


def check(name: str, ok: bool) -> None:
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}")
    if not ok:
        raise SystemExit(name)


n, J, h = 4, 1.0, 1.0
H, _, _ = tfim_hamiltonian(n, J, h)
pool = qubit_pool(n, periodic_context=False, family="zyz")
rho_t = adapt_state(n, [pool[3].generator, pool[7].generator], (0.4, -0.7))

print("== R1: cumulative accumulator matches a single batch ==")
lab, P = pool[5].label, pool[5].generator
G = selection_observable(H, P)
entries = word_expectations(rho_t, G)
g_true = selection_gradient(H, rho_t, P)
reps, N1, N2 = 2000, 96, 160
rng = np.random.default_rng(3)
inc, single = [], []
for _ in range(reps):
    a = CandidateAccumulator(lab, P, G, list(entries))
    a.add_shots(N1, rng)
    a.add_shots(N2, rng)
    inc.append(a.estimate()[0])
    b = CandidateAccumulator(lab, P, G, list(entries))
    b.add_shots(N1 + N2, rng)
    single.append(b.estimate()[0])
probe = CandidateAccumulator(lab, P, G, list(entries))
probe.add_shots(N1 + N2, rng)
_, sigma_oracle, sigma_empirical = probe.estimate()
check(
    "incremental estimator is unbiased",
    abs(statistics.fmean(inc) - g_true) < 4 * sigma_oracle / math.sqrt(reps),
)
check(
    "incremental and single-batch standard deviations agree",
    0.92 < statistics.stdev(inc) / statistics.stdev(single) < 1.08,
)
check(
    "pseudocount uncertainty remains calibrated",
    0.75 < sigma_empirical / sigma_oracle < 1.30,
)

print("== R2: exact paths preserve purity and the variational upper-bound property ==")
for family, max_ops in (("zyz", 12), ("local3", 20)):
    res = adapt_vqe(n, J, h, max_ops=max_ops, eps=1e-8, pool_family=family)
    pmap = {op.label: op.generator for op in qubit_pool(n, periodic_context=False, family=family)}
    state = adapt_state(n, [pmap[x] for x in res.labels], res.theta)
    check(f"{family}: E >= E0", res.energy >= res.E0 - 1e-9)
    check(f"{family}: final state is pure", abs(purity(state) - 1.0) < 1e-8)

print("== R3: statistical significance precedes the deterministic threshold ==")
no_rank = adapt_vqe_noisy(
    n,
    J,
    h,
    shots=64,
    rng=np.random.default_rng(9),
    max_ops=8,
    max_factor=32,
    require_rank_resolution=False,
    selection_strategy="uniform",
)
min_one_batch = 64 * sum(len(selection_observable(H, op.generator).terms) for op in pool)
check(
    "signal-only mode still escalates beyond one batch when needed",
    no_rank.total_shots > min_one_batch or no_rank.stopped_reason == "no statistically resolvable gradient",
)
check("signal-only mode remains variational", no_rank.energy >= no_rank.E0 - 1e-9)

print("== R4: racing retains accuracy while reducing measurements ==")
seed = 42
uniform = adapt_vqe_noisy(
    n,
    J,
    h,
    shots=128,
    rng=np.random.default_rng(seed),
    max_ops=8,
    max_shots_per_word=4096,
    selection_strategy="uniform",
)
racing = adapt_vqe_noisy(
    n,
    J,
    h,
    shots=128,
    rng=np.random.default_rng(seed),
    max_ops=8,
    max_shots_per_word=4096,
    selection_strategy="racing",
)
check("uniform and racing both reach relative error < 1e-3", uniform.rel_error < 1e-3 and racing.rel_error < 1e-3)
check("racing uses fewer shots in the regression seed", racing.total_shots < uniform.total_shots)
check("both final states remain pure", abs(uniform.purity - 1) < 1e-8 and abs(racing.purity - 1) < 1e-8)

print("== R5: a fixed shot ceiling is independent of the base budget ==")
for base in (32, 128, 512):
    res = adapt_vqe_noisy(
        n,
        J,
        h,
        shots=base,
        rng=np.random.default_rng(100 + base),
        max_ops=3,
        max_factor=10_000,
        max_shots_per_word=2048,
        selection_strategy="uniform",
    )
    check(
        f"base={base}: no step exceeds the 2048-shot ceiling",
        all(step.shots_per_word <= 2048 for step in res.record),
    )

print("== R6: fixed seeds are exactly reproducible ==")
a1 = adapt_vqe_noisy(n, J, h, shots=64, rng=np.random.default_rng(77), max_ops=6)
a2 = adapt_vqe_noisy(n, J, h, shots=64, rng=np.random.default_rng(77), max_ops=6)
check(
    "labels, parameters, energy, and shot count match",
    a1.labels == a2.labels
    and a1.theta == a2.theta
    and a1.energy == a2.energy
    and a1.total_shots == a2.total_shots,
)

print("== R7: systematic local3 pool repairs compact-pool stagnation at n=5 ==")
compact = adapt_vqe(5, J, h, max_ops=20, eps=1e-9, pool_family="zyz")
local3 = adapt_vqe(5, J, h, max_ops=20, eps=1e-9, pool_family="local3")
check("compact pool shows a nonzero residual error", compact.rel_error > 1e-6)
check("local3 pool reaches near numerical accuracy", local3.rel_error < 1e-10)

print("== R8: input validation ==")
for bad in (0, -5):
    try:
        adapt_vqe_noisy(n, J, h, shots=bad)
        ok = False
    except ValueError:
        ok = True
    check(f"shots={bad} rejected", ok)
try:
    adapt_vqe_noisy(n, J, h, shots=32, selection_strategy="unknown")
    ok = False
except ValueError:
    ok = True
check("unknown selection strategy rejected", ok)

print("\nAdversarial review battery passed.")

"""Reproduce the numerical results for the PRA-oriented manuscript revision.

The script separates three questions:
1. deterministic HVA accuracy and active Pauli support versus system size;
2. exact ADAPT expressivity for a compact Z-dressed pool and a systematic
   contiguous local-three odd-Y pool;
3. finite-shot operator ranking at fixed shot ceilings, including a fixed-shot
   baseline, uniform cumulative escalation, and confidence-bound racing.

Outputs are written to ``paper_assets/`` and ``paper_results/``.  The default
100-seed robustness runs are intended for the manuscript.  Use ``--quick`` for
smoke tests.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import asdict
import json
import math
import os
from pathlib import Path
import statistics
import time
from typing import Any

import numpy as np

from adapt_vqe_noisy_better_v2 import adapt_state, adapt_vqe, adapt_vqe_noisy, qubit_pool
from ga_qc_operator_improved import purity
from vqe_tfim_rotor_better import optimize_vqe

ROOT = Path(__file__).resolve().parent
ASSET_DIR = ROOT / "paper_assets"
RESULT_DIR = ROOT / "paper_results"


def wilson_interval(successes: int, total: int, z: float = 1.959963984540054) -> tuple[float, float]:
    """Wilson score interval for a binomial proportion."""
    if total <= 0:
        return (math.nan, math.nan)
    p = successes / total
    den = 1.0 + z * z / total
    center = (p + z * z / (2.0 * total)) / den
    half = z * math.sqrt(p * (1.0 - p) / total + z * z / (4.0 * total * total)) / den
    return max(0.0, center - half), min(1.0, center + half)


def _hva_sequence_task(args: tuple[int, int]) -> list[dict[str, Any]]:
    """Run a deterministic depth-continuation sequence for one system size."""
    n, maxiter = args
    rows: list[dict[str, Any]] = []
    theta0: tuple[float, ...] = (0.1, 0.1)
    for p in (1, 2, 3):
        if p > 1:
            theta0 = previous_theta + (0.05, 0.05)
        started = time.perf_counter()
        result, _, _, _, _ = optimize_vqe(n, 1.0, 1.0, p, theta0=theta0, maxiter=maxiter)
        row = asdict(result)
        row["n"] = n
        row["wall_seconds"] = time.perf_counter() - started
        row["theta0"] = list(theta0)
        row["theta"] = list(result.theta)
        row["start_protocol"] = "depth-continuation" if p > 1 else "cold"
        rows.append(row)
        previous_theta = result.theta
    return rows


def run_hva_scaling(workers: int, quick: bool) -> list[dict[str, Any]]:
    """Run deterministic depth continuation for n=4,5,6."""
    # Sequential execution avoids process/BLAS oversubscription and bounds memory.
    maxiter = 80 if quick else 180
    rows: list[dict[str, Any]] = []
    for n in (4, 5, 6):
        rows.extend(_hva_sequence_task((n, maxiter)))
    rows.sort(key=lambda r: (r["n"], r["p"], r["energy"]))
    return rows

def summarize_hva(rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    out = []
    for n in sorted({r["n"] for r in rows}):
        for p in sorted({r["p"] for r in rows if r["n"] == n}):
            group = [r for r in rows if r["n"] == n and r["p"] == p]
            best = min(group, key=lambda r: r["energy"])
            best = dict(best)
            best["number_of_starts"] = len(group)
            best["median_relative_error_across_starts"] = statistics.median(
                r["rel_error"] for r in group
            )
            out.append(best)
    return out


def run_exact_adapt(quick: bool) -> list[dict[str, Any]]:
    rows = []
    for n in (4, 5, 6):
        for family in ("zyz", "local3"):
            if quick and n == 6 and family == "local3":
                continue
            pool = qubit_pool(n, periodic_context=False, family=family)
            max_ops = len(pool) if family == "zyz" else 20
            started = time.perf_counter()
            result = adapt_vqe(
                n,
                1.0,
                1.0,
                max_ops=max_ops,
                eps=1e-7,
                pool=pool,
            )
            mapping = {op.label: op.generator for op in pool}
            rho = adapt_state(n, [mapping[label] for label in result.labels], result.theta)
            rows.append(
                {
                    "n": n,
                    "family": family,
                    "pool_size": len(pool),
                    "operators": len(result.labels),
                    "labels": list(result.labels),
                    "theta": list(result.theta),
                    "energy": result.energy,
                    "relative_error": result.rel_error,
                    "fidelity": result.fidelity,
                    "purity": purity(rho),
                    "final_state_support": rho.nnz(),
                    "stopped_reason": result.stopped_reason,
                    "wall_seconds": time.perf_counter() - started,
                }
            )
    return rows


def _shot_task(config: dict[str, Any]) -> dict[str, Any]:
    seed = int(config["seed"])
    started = time.perf_counter()
    result = adapt_vqe_noisy(
        4,
        1.0,
        1.0,
        shots=int(config["base_shots"]),
        rng=np.random.default_rng(seed),
        max_ops=8,
        eps=1e-7,
        sigma_mult=3.0,
        max_factor=100_000,
        max_shots_per_word=int(config["ceiling"]),
        selection_strategy=str(config["strategy"]),
        require_rank_resolution=True,
        pool_family="zyz",
    )
    near = [step.near_optimal for step in result.record]
    ambiguous = [step.ambiguous for step in result.record]
    return {
        **config,
        "relative_error": result.rel_error,
        "fidelity": result.fidelity,
        "energy": result.energy,
        "E0": result.E0,
        "purity": result.purity,
        "total_shots": result.total_shots,
        "operators": len(result.labels),
        "labels": list(result.labels),
        "stopped_reason": result.stopped_reason,
        "near_optimal_fraction": sum(near) / len(near) if near else math.nan,
        "ambiguous_fraction": sum(ambiguous) / len(ambiguous) if ambiguous else math.nan,
        "wall_seconds": time.perf_counter() - started,
    }


def run_shot_experiments(workers: int, quick: bool) -> list[dict[str, Any]]:
    seeds = 8 if quick else 100
    configs: list[dict[str, Any]] = []
    # Strategy comparison with a common base and common ceiling.
    for strategy in ("fixed", "uniform", "racing"):
        for seed_index in range(seeds):
            configs.append(
                {
                    "experiment": "strategy",
                    "strategy": strategy,
                    "base_shots": 128,
                    "ceiling": 4096,
                    "seed_index": seed_index,
                    "seed": 1_000_000 + 10_000 * ("fixed", "uniform", "racing").index(strategy) + seed_index,
                }
            )
    # Ceiling sweep at fixed base, eliminating the base/ceiling confound.
    for ceiling in (512, 2048, 8192):
        for seed_index in range(seeds):
            configs.append(
                {
                    "experiment": "ceiling",
                    "strategy": "racing",
                    "base_shots": 64,
                    "ceiling": ceiling,
                    "seed_index": seed_index,
                    "seed": 2_000_000 + 10_000 * (512, 2048, 8192).index(ceiling) + seed_index,
                }
            )
    rows: list[dict[str, Any]] = []
    with ProcessPoolExecutor(max_workers=workers) as ex:
        futures = [ex.submit(_shot_task, cfg) for cfg in configs]
        for fut in as_completed(futures):
            rows.append(fut.result())
    rows.sort(key=lambda r: (r["experiment"], r["strategy"], r["ceiling"], r["seed_index"]))
    return rows


def summarize_shots(rows: list[dict[str, Any]], threshold: float = 1e-3) -> list[dict[str, Any]]:
    keys = sorted({(r["experiment"], r["strategy"], r["base_shots"], r["ceiling"]) for r in rows})
    out = []
    for experiment, strategy, base, ceiling in keys:
        group = [
            r
            for r in rows
            if (r["experiment"], r["strategy"], r["base_shots"], r["ceiling"])
            == (experiment, strategy, base, ceiling)
        ]
        success = sum(r["relative_error"] < threshold for r in group)
        lo, hi = wilson_interval(success, len(group))
        errors = sorted(r["relative_error"] for r in group)
        shots = sorted(r["total_shots"] for r in group)
        out.append(
            {
                "experiment": experiment,
                "strategy": strategy,
                "base_shots": base,
                "ceiling": ceiling,
                "runs": len(group),
                "successes": success,
                "success_rate": success / len(group),
                "success_ci_low": lo,
                "success_ci_high": hi,
                "median_relative_error": statistics.median(errors),
                "q25_relative_error": float(np.quantile(errors, 0.25)),
                "q75_relative_error": float(np.quantile(errors, 0.75)),
                "median_total_shots": statistics.median(shots),
                "q25_total_shots": float(np.quantile(shots, 0.25)),
                "q75_total_shots": float(np.quantile(shots, 0.75)),
                "median_operators": statistics.median(r["operators"] for r in group),
                "mean_near_optimal_fraction": statistics.fmean(
                    r["near_optimal_fraction"] for r in group if math.isfinite(r["near_optimal_fraction"])
                ),
                "mean_ambiguous_fraction": statistics.fmean(
                    r["ambiguous_fraction"] for r in group if math.isfinite(r["ambiguous_fraction"])
                ),
                "all_pure": all(abs(r["purity"] - 1.0) < 1e-8 for r in group),
                "all_variational": all(r["energy"] >= r["E0"] - 1e-8 for r in group),
            }
        )
    return out


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    import csv

    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        path.write_text("")
        return
    fields = sorted({k for row in rows for k in row})
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        for row in rows:
            writer.writerow({k: json.dumps(v) if isinstance(v, (list, dict, tuple)) else v for k, v in row.items()})


def make_figures(hva: list[dict[str, Any]], adapt: list[dict[str, Any]], shots: list[dict[str, Any]]) -> None:
    import matplotlib.pyplot as plt

    ASSET_DIR.mkdir(parents=True, exist_ok=True)

    # HVA scaling.
    fig, ax = plt.subplots(figsize=(5.2, 3.5))
    for n in (4, 5, 6):
        group = [r for r in hva if r["n"] == n]
        ax.plot([r["p"] for r in group], [r["rel_error"] for r in group], marker="o", label=fr"$n={n}$")
    ax.set_yscale("log")
    ax.set_xlabel("HVA depth $p$")
    ax.set_ylabel("relative energy error")
    ax.set_xticks((1, 2, 3))
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(ASSET_DIR / "hva_scaling.pdf")
    fig.savefig(ASSET_DIR / "hva_scaling.png", dpi=220)
    plt.close(fig)

    # Exact ADAPT pool comparison.
    fig, ax = plt.subplots(figsize=(5.2, 3.5))
    for family, label in (("zyz", "compact Z-dressed"), ("local3", "contiguous local-three")):
        group = sorted((r for r in adapt if r["family"] == family), key=lambda r: r["n"])
        ax.plot([r["n"] for r in group], [r["relative_error"] for r in group], marker="o", label=label)
    ax.set_yscale("log")
    ax.set_xlabel("qubit number $n$")
    ax.set_ylabel("exact-ADAPT relative energy error")
    ax.set_xticks((4, 5, 6))
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(ASSET_DIR / "adapt_pool_scaling.pdf")
    fig.savefig(ASSET_DIR / "adapt_pool_scaling.png", dpi=220)
    plt.close(fig)

    strategy_rows = {r["strategy"]: r for r in shots if r["experiment"] == "strategy"}
    strategy = [strategy_rows[name] for name in ("fixed", "uniform", "racing")]
    names = [r["strategy"] for r in strategy]
    rates = [100 * r["success_rate"] for r in strategy]
    lower = [100 * max(0.0, r["success_rate"] - r["success_ci_low"]) for r in strategy]
    upper = [100 * max(0.0, r["success_ci_high"] - r["success_rate"]) for r in strategy]
    fig, ax = plt.subplots(figsize=(5.2, 3.5))
    ax.bar(names, rates, yerr=np.array([lower, upper]), capsize=4)
    ax.set_ylim(0, 105)
    ax.set_ylabel(r"success rate, $\epsilon_E<10^{-3}$ (\%)")
    ax.set_xlabel("selection policy")
    fig.tight_layout()
    fig.savefig(ASSET_DIR / "adapt_strategy_success.pdf")
    fig.savefig(ASSET_DIR / "adapt_strategy_success.png", dpi=220)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(5.2, 3.5))
    ax.bar(names, [r["median_total_shots"] / 1e6 for r in strategy])
    ax.set_ylabel("median total shots (million)")
    ax.set_xlabel("selection policy")
    fig.tight_layout()
    fig.savefig(ASSET_DIR / "adapt_strategy_cost.pdf")
    fig.savefig(ASSET_DIR / "adapt_strategy_cost.png", dpi=220)
    plt.close(fig)

    ceiling = sorted((r for r in shots if r["experiment"] == "ceiling"), key=lambda r: r["ceiling"])
    fig, ax = plt.subplots(figsize=(5.2, 3.5))
    ax.errorbar(
        [r["ceiling"] for r in ceiling],
        [100 * r["success_rate"] for r in ceiling],
        yerr=np.array(
            [
                [100 * max(0.0, r["success_rate"] - r["success_ci_low"]) for r in ceiling],
                [100 * max(0.0, r["success_ci_high"] - r["success_rate"]) for r in ceiling],
            ]
        ),
        marker="o",
        capsize=4,
    )
    ax.set_xscale("log", base=2)
    ax.set_ylim(0, 105)
    ax.set_xlabel("shot ceiling per Pauli word")
    ax.set_ylabel(r"success rate, $\epsilon_E<10^{-3}$ (\%)")
    fig.tight_layout()
    fig.savefig(ASSET_DIR / "adapt_ceiling_success.pdf")
    fig.savefig(ASSET_DIR / "adapt_ceiling_success.png", dpi=220)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(5.2, 3.5))
    ax.plot([r["ceiling"] for r in ceiling], [r["median_total_shots"] / 1e6 for r in ceiling], marker="o")
    ax.set_xscale("log", base=2)
    ax.set_yscale("log")
    ax.set_xlabel("shot ceiling per Pauli word")
    ax.set_ylabel("median total shots (million)")
    fig.tight_layout()
    fig.savefig(ASSET_DIR / "adapt_ceiling_cost.pdf")
    fig.savefig(ASSET_DIR / "adapt_ceiling_cost.png", dpi=220)
    plt.close(fig)


def _load_json(name: str) -> list[dict[str, Any]]:
    path = RESULT_DIR / name
    if not path.exists():
        raise FileNotFoundError(f"missing {path}; run the corresponding stage first")
    return json.loads(path.read_text())


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--quick", action="store_true")
    parser.add_argument("--workers", type=int, default=min(8, os.cpu_count() or 1))
    parser.add_argument(
        "--stage",
        choices=("all", "hva", "adapt", "shots", "figures"),
        default="all",
        help="Run one stage. Separate stages bound peak memory and make long runs restartable.",
    )
    args = parser.parse_args()

    ASSET_DIR.mkdir(parents=True, exist_ok=True)
    RESULT_DIR.mkdir(parents=True, exist_ok=True)

    hva_best: list[dict[str, Any]] | None = None
    adapt_rows: list[dict[str, Any]] | None = None
    shot_summary: list[dict[str, Any]] | None = None

    if args.stage in {"all", "hva"}:
        print("[HVA] deterministic scaling")
        hva_all = run_hva_scaling(args.workers, args.quick)
        hva_best = summarize_hva(hva_all)
        (RESULT_DIR / "hva_all.json").write_text(json.dumps(hva_all, indent=2))
        (RESULT_DIR / "hva_best.json").write_text(json.dumps(hva_best, indent=2))
        write_csv(RESULT_DIR / "hva_all_starts.csv", hva_all)
        write_csv(RESULT_DIR / "hva_best.csv", hva_best)

    if args.stage in {"all", "adapt"}:
        print("[ADAPT] exact pool scaling")
        adapt_rows = run_exact_adapt(args.quick)
        (RESULT_DIR / "exact_adapt.json").write_text(json.dumps(adapt_rows, indent=2))
        write_csv(RESULT_DIR / "exact_adapt.csv", adapt_rows)

    if args.stage in {"all", "shots"}:
        print("[SHOTS] finite-shot robustness")
        shot_raw = run_shot_experiments(args.workers, args.quick)
        shot_summary = summarize_shots(shot_raw)
        (RESULT_DIR / "shot_raw.json").write_text(json.dumps(shot_raw, indent=2))
        (RESULT_DIR / "shot_summary.json").write_text(json.dumps(shot_summary, indent=2))
        write_csv(RESULT_DIR / "shot_raw.csv", shot_raw)
        write_csv(RESULT_DIR / "shot_summary.csv", shot_summary)

    if args.stage == "figures":
        hva_best = _load_json("hva_best.json")
        adapt_rows = _load_json("exact_adapt.json")
        shot_summary = _load_json("shot_summary.json")

    # The all stage writes figures after every dataset has been persisted. For a
    # restartable workflow, run --stage figures after separate stage commands.
    if args.stage in {"all", "figures"}:
        assert hva_best is not None and adapt_rows is not None and shot_summary is not None
        make_figures(hva_best, adapt_rows, shot_summary)

    if args.stage == "all":
        payload = {
            "protocol": {
                "quick": args.quick,
                "workers": args.workers,
                "success_threshold": 1e-3,
                "finite_shot_runs_per_configuration": 8 if args.quick else 100,
                "exact_adapt_gradient_threshold": 1e-7,
            },
            "hva_best": hva_best,
            "exact_adapt": adapt_rows,
            "shot_summary": shot_summary,
        }
        (RESULT_DIR / "pra_results.json").write_text(json.dumps(payload, indent=2))

    print(f"completed stage: {args.stage}")


if __name__ == "__main__":
    main()

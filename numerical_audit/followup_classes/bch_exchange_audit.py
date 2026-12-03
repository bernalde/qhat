#!/usr/bin/env python3
"""Freeze and replay exact complete-class BCH orders in the QHAT audit."""

import os

for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ[variable] = "1"
os.environ.setdefault("MPLCONFIGDIR", "/tmp/qhat-class-mpl")
os.environ.setdefault("NUMBA_CACHE_DIR", "/tmp/qhat-class-numba")

import argparse
import importlib.metadata
import json
from math import isfinite
from pathlib import Path
import resource
import shutil
import subprocess
import sys
from time import perf_counter, process_time

import numpy as np

from qhat.analysis import benchmark_b2_active_spaces_matrix_free as evolution
from qhat.numerical_audit import reference_tools as ref
from qhat.numerical_audit.run_frozen_audit import evolve, object_sha, physical_metrics, sha, write

from bch_exchange_search import PairCache, bch_coefficients, improve, l1
from bch_order_supplement import block, records
from exact_blocks import add_into, internally_commuting, number_commutator


HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
METHODS = (
    "class_lex", "class_bch_l1", "class_bch_l1_adjacent_best",
    "class_bch_l1_insertion", "class_bch_l1_all_pairs",
)
NEW_SEARCHES = dict(zip(METHODS[2:], ("adjacent", "insertion", "exchange")))


def read(path):
    return json.loads(path.read_text())


def flattened(blocks, order):
    return [[word, str(coefficient)] for i in order for word, coefficient in blocks[i].items()]


def capture_sources(output):
    paths = [
        HERE / name for name in (
            "bch_exchange_audit.py", "bch_exchange_search.py", "bch_order_supplement.py",
            "exact_blocks.py", "recheck_saved.py",
        )
    ]
    paths += [
        ROOT / path for path in (
            "analysis/benchmark_b2_active_spaces_matrix_free.py", "analysis/state_metrics.py",
            "numerical_audit/reference_tools.py", "numerical_audit/run_frozen_audit.py",
        )
    ]
    hashes = {}
    for source in paths:
        relative = source.relative_to(ROOT)
        destination = output / "source_snapshot" / relative
        destination.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(source, destination)
        hashes[str(relative)] = sha(destination)
    return hashes


def prepare_case(case, args):
    design_source = args.parent_run / f"{case}.design.json"
    state_source = args.parent_run / f"{case}.states.npz"
    adjacent_source = args.adjacent_run / f"{case}.bch_design.json"
    archived = read(adjacent_source)
    design = read(design_source)
    input_hashes = {
        "parent_design_sha256": sha(design_source),
        "parent_states_sha256": sha(state_source),
        "archived_adjacent_design_sha256": sha(adjacent_source),
    }
    for key in ("parent_design_sha256", "parent_states_sha256"):
        if archived[key] != input_hashes[key]:
            raise ValueError(f"{case}: historical adjacent inputs differ from the comparison archive.")

    blocks = [block(raw) for raw in design["blocks"]["class"]]
    total = block(design["coefficients"])
    denominator = int(design["denominator"])
    if denominator <= 0 or object_sha(records(total)) != design["target_sha256"]:
        raise ValueError(f"{case}: invalid denominator or retained-target hash.")
    reconstructed = {}
    for generator in blocks:
        if not internally_commuting(generator) or number_commutator(generator):
            raise ValueError(f"{case}: invalid complete-class block.")
        add_into(reconstructed, generator)
    if reconstructed != total or len(total) != sum(map(len, blocks)):
        raise ValueError(f"{case}: blocks do not partition the retained Pauli words.")

    lex = design["orders"]["class_lex"]
    historical = archived["order"]
    labels = list(range(len(blocks)))
    if lex != labels or sorted(historical) != labels:
        raise ValueError(f"{case}: invalid class lexicographic or historical adjacent order.")

    start_cpu, start_wall = process_time(), perf_counter()
    cache = PairCache.build(blocks)
    initial = bch_coefficients(cache, lex)
    setup = {
        "cpu_seconds": process_time() - start_cpu,
        "wall_seconds": perf_counter() - start_wall,
        "cached_nonzero_block_pairs": len(cache.pairs),
        "cached_coefficients": sum(map(len, cache.pairs.values())),
        "distinct_complete_masks": cache.distinct_masks,
    }
    if not cache.distinct_masks:
        raise ValueError(f"{case}: the complete-class audit requires distinct homogeneous masks.")
    historical_coefficients = bch_coefficients(cache, historical)
    if historical_coefficients != block(archived["final_B_coefficients"]) or (
        initial != block(archived["initial_B_coefficients"])
    ):
        raise ValueError(f"{case}: historical exact coefficient maps differ from reconstruction.")

    selected = {
        "class_lex": (lex, initial, {"stop_reason": "fixed_order"}),
        "class_bch_l1": (historical, historical_coefficients, {
            "stop_reason": "archived_two_pass_order",
            "candidate_evaluations": 2 * max(0, len(blocks) - 1),
            "complete_sweeps": 2, "moves": archived["accepted_swaps"],
        }),
    }
    for name, mode in NEW_SEARCHES.items():
        result = improve(
            cache, lex, initial, mode, max_moves=args.max_moves,
            max_evaluations=args.max_evaluations, search_cpu_seconds=args.search_cpu_seconds,
        )
        start_verify_cpu, start_verify_wall = process_time(), perf_counter()
        if sorted(result.order) != labels or bch_coefficients(cache, result.order) != result.coefficients:
            raise RuntimeError(f"{case}/{name}: invalid permutation or final BCH coefficient map.")
        verification_cpu = process_time() - start_verify_cpu
        verification_wall = perf_counter() - start_verify_wall
        selected[name] = (result.order, result.coefficients, {
            "stop_reason": result.stop_reason, "moves": result.moves,
            "candidate_evaluations": result.candidate_evaluations,
            "complete_sweeps": result.complete_sweeps,
            "search_cpu_seconds": result.search_cpu_seconds,
            "search_wall_seconds": result.search_wall_seconds,
            "constructor_cpu_seconds": setup["cpu_seconds"] + result.search_cpu_seconds + verification_cpu,
            "constructor_wall_seconds": setup["wall_seconds"] + result.search_wall_seconds + verification_wall,
            "verification_cpu_seconds": verification_cpu,
            "verification_wall_seconds": verification_wall,
        })

    steps = [100, 50, 200] if case == "HCN_s1.00" else [100]
    planned = []
    info = {}
    for name, (order, coefficients, trace) in selected.items():
        schedule_hash = object_sha(flattened(blocks, order))
        if name == "class_lex" and design["schedule_sha256"][name] != schedule_hash:
            raise ValueError(f"{case}: class lexicographic schedule hash differs from the archive.")
        design["orders"][name] = order
        design["schedule_sha256"][name] = schedule_hash
        design["pauli_rotations_per_step"][name] = len(total)
        final_norm = l1(coefficients)
        info[name] = {
            **trace,
            "order": order, "schedule_sha256": schedule_hash,
            "bch_l1_integer": str(final_norm), "bch_l1": final_norm / denominator**2,
            "bch_l1_relative_to_lex": final_norm / l1(initial) if initial else None,
            "final_B_coefficients": records(coefficients),
        }
        planned.extend({
            "ordering": name, "T": 1.0, "steps": r,
            "role": "equal_steps" if r == 100 else "convergence",
        } for r in steps)
    design["planned_runs"] = planned
    design_path = args.output / f"{case}.design.json"
    trace_path = args.output / f"{case}.bch_exchange.json"
    write(design_path, design)
    write(trace_path, {
        "case": case, "target_sha256": design["target_sha256"], **input_hashes,
        "denominator": str(denominator), "initial_B_coefficients": records(initial),
        "cache_setup": setup, "methods": info,
    })
    print(f"FROZEN {case}", flush=True)
    return {"design_sha256": sha(design_path), "trace_sha256": sha(trace_path)}


def propagate_case(case, args, frozen):
    design_path = args.output / f"{case}.design.json"
    trace_path = args.output / f"{case}.bch_exchange.json"
    state_path = args.parent_run / f"{case}.states.npz"
    if sha(design_path) != frozen["design_sha256"] or sha(trace_path) != frozen["trace_sha256"]:
        raise RuntimeError(f"{case}: frozen ordering changed before propagation.")
    design, trace = read(design_path), read(trace_path)
    if sha(state_path) != trace["parent_states_sha256"]:
        raise RuntimeError(f"{case}: saved reference input changed before propagation.")

    blocks = [block(raw) for raw in design["blocks"]["class"]]
    denominator = int(design["denominator"])
    n = design["n_qubits"]
    keys = sorted({word for raw in design["blocks"]["parent"] for word in block(raw)})
    all_terms = evolution.compile_ordered_terms(keys, dict.fromkeys(keys, 1.0), n, 0.0)
    states, reduced, _ = ref.affine_space(all_terms, design["affine_basis_indices"][0])
    if list(map(int, states)) != design["affine_basis_indices"]:
        raise RuntimeError(f"{case}: affine closure changed.")
    unit = dict(zip(keys, reduced))
    number = np.array([int(s).bit_count() == design["electrons"] for s in states])
    sector = set(map(int, evolution.spin_sector_basis_indices(n, design["electrons"])))
    spin = np.array([int(s) in sector for s in states])
    with np.load(state_path) as archive:
        saved = {name: archive[name] for name in ("initial", "exact", "exact_dense")}

    terms = {}
    for name in METHODS:
        flat = flattened(blocks, design["orders"][name])
        if object_sha(flat) != design["schedule_sha256"][name]:
            raise RuntimeError(f"{case}/{name}: emitted word order changed.")
        terms[name] = [
            (int(coefficient) / denominator * unit[word][0], *unit[word][1:])
            for word, coefficient in flat
        ]

    rows = []
    for run in design["planned_runs"]:
        name, steps, role = run["ordering"], run["steps"], run["role"]
        start_cpu, start_wall = process_time(), perf_counter()
        approximate = evolve(saved["initial"], terms[name], run["T"], steps)
        wall_seconds, cpu_seconds = perf_counter() - start_wall, process_time() - start_cpu
        row = {
            "case": case, **run,
            "target_sha256": design["target_sha256"],
            "schedule_sha256": design["schedule_sha256"][name],
            "pauli_rotations": steps * len(terms[name]),
            "bch_l1": trace["methods"][name]["bch_l1"],
            "seconds": wall_seconds, "propagation_cpu_seconds": cpu_seconds,
            **physical_metrics(saved["exact"], approximate, number, spin),
        }
        write(args.output / f"{case}.{name}.r{steps}.{role}.json", row)
        saved[f"{name}__r{steps}__{role}"] = approximate
        rows.append(row)
    np.savez_compressed(args.output / f"{case}.states.npz", **saved)
    print(f"REPLAYED {case} {len(rows)}", flush=True)
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--parent-run", required=True, type=Path)
    parser.add_argument("--adjacent-run", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--case", action="append", help="Repeat to select a subset of frozen cases.")
    parser.add_argument("--max-moves", default=20, type=int)
    parser.add_argument("--max-evaluations", type=int)
    parser.add_argument("--search-cpu-seconds", type=float)
    parser.add_argument("--prepare-only", action="store_true")
    args = parser.parse_args()

    parent_manifest = args.parent_run / "manifest.json"
    adjacent_manifest = args.adjacent_run / "manifest.json"
    available = read(parent_manifest)["cases"]
    adjacent = read(adjacent_manifest)
    if adjacent["parent_manifest_sha256"] != sha(parent_manifest):
        parser.error("The archived adjacent manifest refers to a different parent comparison.")
    cases = args.case or available
    if len(set(cases)) != len(cases) or set(cases) - set(available) or set(cases) - set(adjacent["cases"]):
        parser.error("Select distinct cases that exist in both archives.")
    if args.max_moves < 0 or (args.max_evaluations is not None and args.max_evaluations < 0):
        parser.error("Move and evaluation caps must be nonnegative.")
    cpu = args.search_cpu_seconds
    if cpu is not None and (not isfinite(cpu) or cpu <= 0):
        parser.error("CPU allowance must be positive and finite.")

    resource.setrlimit(resource.RLIMIT_AS, (6 * 1024**3, 6 * 1024**3))
    args.output.mkdir(parents=True, exist_ok=False)
    source_hashes = capture_sources(args.output)
    expected_rows = len(METHODS) * (len(cases) + 2 * ("HCN_s1.00" in cases))
    write(args.output / "manifest.json", {
        "version": "complete-class-bch-exchange-audit-v1",
        "cases": cases, "methods": list(METHODS), "expected_rows": expected_rows,
        "parent_manifest_sha256": sha(parent_manifest), "adjacent_manifest_sha256": sha(adjacent_manifest),
        "git_head_before_run": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
        "python": sys.version,
        "packages": {name: importlib.metadata.version(name) for name in ("numpy", "scipy", "openfermion", "numba")},
        "source_sha256": source_hashes,
        "limits_per_case_and_new_search": {
            "max_moves": args.max_moves, "max_evaluations": args.max_evaluations,
            "search_cpu_seconds": cpu,
        },
        "search_scope": "Common setup, then per-arm search allowance. In-flight sweeps may exceed an allowance. Discard an over-budget candidate.",
        "score_convention": "Signed BCH sum in chronological list order, with imaginary unit and dyadic denominator squared removed.",
        "prepare_only": args.prepare_only,
    })
    frozen = {case: prepare_case(case, args) for case in cases}
    write(args.output / "frozen_schedules.json", frozen)
    if args.prepare_only:
        return

    rows = []
    for case in cases:
        rows.extend(propagate_case(case, args, frozen[case]))
    if len(rows) != expected_rows:
        raise RuntimeError("Incomplete audit.")
    for source, digest in source_hashes.items():
        if sha(ROOT / source) != digest:
            raise RuntimeError(f"Source changed during audit: {source}.")
    write(args.output / "results.json", rows)
    write(args.output / "completion.json", {
        "status": "complete", "rows": len(rows), "max_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
    })


if __name__ == "__main__":
    main()

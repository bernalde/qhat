#!/usr/bin/env python3
"""Benchmark cold exact BCH commutators and queries of the same cache."""

import os

THREAD_VARIABLES = ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS")
if __name__ == "__main__":
    for variable in THREAD_VARIABLES:
        os.environ[variable] = "1"

import argparse
from collections import defaultdict
import gc
import hashlib
import importlib.metadata
from itertools import combinations
import json
from pathlib import Path
import platform
from random import Random
import resource
from statistics import median
import subprocess
import sys
from time import perf_counter_ns, process_time_ns

from bch_exchange_search import (
    Coefficients,
    PairCache,
    bch_coefficients,
    direct_exchange_scores,
    exchange_scores,
    l1,
)
from exact_blocks import add_into, from_symplectic, symplectic


HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
SEED = 20261203
ORDER_NAMES = ("class_lex", "archived_adjacent", "seeded_permutation")
MEASURED_SOURCES = (
    "numerical_audit/followup_classes/bch_pair_benchmark.py",
    "numerical_audit/followup_classes/bch_exchange_search.py",
    "numerical_audit/followup_classes/exact_blocks.py",
    "analysis/fermionic_coefficients.py",
)


def packed_pair_cache(blocks: list[Coefficients]) -> PairCache:
    """Prepare masks once, reject commuting words, and consolidate packed outputs."""
    terms = [tuple((*symplectic(word), coefficient) for word, coefficient in block.items()) for block in blocks]
    masks = [{x for x, _, _, _ in block} for block in terms]
    distinct = all(len(mask) == 1 for mask in masks) and len(set().union(*masks)) == len(terms)
    pairs = {}
    for i, j in combinations(range(len(terms)), 2):
        accumulated = defaultdict(int)
        right = terms[j]
        for ax, az, ay, ac in terms[i]:
            doubled = 2 * ac
            for bx, bz, by, bc in right:
                left_parity = (az & bx).bit_count() & 1
                if not (((ax & bz).bit_count() + left_parity) & 1):
                    continue
                x, z = ax ^ bx, az ^ bz
                # P(x,z) = i^y X^x Z^z. Reordering Z^az past X^bx
                # supplies the 2*left_parity phase for the ordered product.
                phase = ay + by - (x & z).bit_count() + 2 * left_parity
                weight = doubled * bc
                accumulated[x, z] += -weight if phase & 2 else weight
        reduced = {from_symplectic(x, z): value for (x, z), value in accumulated.items() if value}
        if reduced:
            pairs[i, j] = reduced
    return PairCache(len(terms), pairs, distinct)


def orient_nonzero_pairs(cache: PairCache, order: list[int]) -> Coefficients:
    """Refresh the signed BCH polynomial using positions and only nonzero pairs."""
    position = [0] * len(order)
    for i, label in enumerate(order):
        position[label] = i
    coefficients: Coefficients = {}
    for (a, b), pair in cache.pairs.items():
        add_into(coefficients, pair, 1 if position[a] < position[b] else -1)
    return coefficients


def measure(operation, *arguments):
    gc.collect()
    was_enabled = gc.isenabled()
    gc.disable()
    try:
        cpu, wall = process_time_ns(), perf_counter_ns()
        result = operation(*arguments)
        elapsed = {"cpu_ns": process_time_ns() - cpu, "wall_ns": perf_counter_ns() - wall}
    finally:
        (gc.enable if was_enabled else gc.disable)()
    return result, elapsed


def summarize(samples):
    summary = {"samples": samples}
    for name in ("cpu_ns", "wall_ns"):
        values = [sample[name] for sample in samples]
        summary[name] = {"min": min(values), "median": median(values), "max": max(values)}
    return summary


def build_cold(builder, blocks):
    # Do not let a previous build leave populated input or output Pauli lookup tables.
    symplectic.cache_clear()
    from_symplectic.cache_clear()
    return measure(builder, blocks)


def best_exchange(scores):
    return min(scores.items(), key=lambda item: (item[1], item[0]))


def score_sweep(cache, order, current, scorer):
    scores = scorer(cache, order, current)
    return scores, best_exchange(scores)


def cache_size_bytes(cache):
    """Shallow CPython object sizes of the cache graph, counting aliases once."""
    seen = set()

    def size(value):
        identity = id(value)
        if identity in seen:
            return 0
        seen.add(identity)
        total = sys.getsizeof(value)
        if isinstance(value, dict):
            return total + sum(size(key) + size(item) for key, item in value.items())
        if isinstance(value, tuple):
            return total + sum(map(size, value))
        if isinstance(value, PairCache):
            return total + size(vars(value))
        return total

    return size(cache)


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    return json.loads(path.read_text())


def source_hashes():
    return {name: sha256(ROOT / name) for name in MEASURED_SOURCES}


def git_state():
    head = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()
    dirty = subprocess.check_output(["git", "status", "--porcelain"], cwd=ROOT, text=True)
    return head, bool(dirty)


def package_version(name):
    try:
        return importlib.metadata.version(name)
    except importlib.metadata.PackageNotFoundError:
        return None


def cpu_model():
    system = Path("/proc/cpuinfo")
    if system.is_file():
        for line in system.read_text().splitlines():
            if line.startswith("model name"):
                return line.partition(":")[2].strip()
    return platform.processor() or "unknown"


def benchmark_case(case, comparison, adjacent, repetitions):
    design_path = comparison / f"{case}.design.json"
    adjacent_path = adjacent / f"{case}.bch_design.json"
    design, archived = read(design_path), read(adjacent_path)
    if sha256(design_path) != archived["parent_design_sha256"]:
        raise ValueError(f"{case}: distinct archived input designs.")
    blocks = [
        {tuple(map(tuple, word)): int(value) for word, value in raw}
        for raw in design["blocks"]["class"]
    ]
    count = len(blocks)
    labels = list(range(count))
    shuffled = labels.copy()
    Random(SEED).shuffle(shuffled)
    orders = dict(zip(ORDER_NAMES, (design["orders"]["class_lex"], archived["order"], shuffled)))
    if count < 2 or any(sorted(order) != labels for order in orders.values()):
        raise ValueError(f"{case}: invalid complete-class schedule.")
    candidates = count * (count - 1) // 2

    generation = {"reference": [], "packed": []}
    query = {
        name: {"orientation_all_pairs": [], "orientation_nonzero_pairs": [], "score_sweep": []}
        for name in orders
    }
    builders = {"reference": PairCache.build, "packed": packed_pair_cache}
    orientation_methods = {
        "orientation_all_pairs": bch_coefficients,
        "orientation_nonzero_pairs": orient_nonzero_pairs,
    }
    for repetition in range(repetitions):
        caches = {}
        variants = ("reference", "packed") if repetition % 2 == 0 else ("packed", "reference")
        for variant in variants:
            caches[variant], sample = build_cold(builders[variant], blocks)
            generation[variant].append(sample)
        packed = caches["packed"]
        if caches["reference"] != packed:
            raise AssertionError(f"{case}: prepared kernel differs from the reference cache.")
        del caches
        if not packed.distinct_masks:
            raise ValueError(f"{case}: optimized score benchmark requires distinct flip masks.")

        # Both orientation algorithms read exactly the same cache object and
        # neither leaves a result live during the next timing. Keep the scorer's
        # input construction fixed as the timed orientation order alternates.
        orientation_order = tuple(orientation_methods)
        if repetition % 2:
            orientation_order = orientation_order[::-1]
        for name, order in orders.items():
            for method in orientation_order:
                oriented, elapsed = measure(orientation_methods[method], packed, order)
                query[name][method].append(elapsed)
                del oriented
            current = bch_coefficients(packed, order)
            result, elapsed = measure(score_sweep, packed, order, current, exchange_scores)
            query[name]["score_sweep"].append(elapsed)
            del result, current
        del packed

    # Verify after all repetitions. The direct archived-order comparison is
    # timed separately once and uses the same input as the batched validation.
    reference, packed = PairCache.build(blocks), packed_pair_cache(blocks)
    orders_results = {}
    for name, order in orders.items():
        current = bch_coefficients(packed, order)
        original = bch_coefficients(reference, order)
        if current != original or orient_nonzero_pairs(packed, order) != current:
            raise AssertionError(f"{case}/{name}: oriented BCH coefficient maps differ.")
        scores, (positions, delta) = score_sweep(packed, order, current, exchange_scores)
        if len(scores) != candidates or scores != exchange_scores(reference, order, original):
            raise AssertionError(f"{case}/{name}: invalid complete candidate score table.")
        orders_results[name] = {
            "order": order, "best_positions_zero_based": positions,
            "best_score_change_integer": str(delta), "bch_l1_integer": str(l1(current)),
        }
        if name == "archived_adjacent":
            if l1(current) != int(archived["final_l1_integer"]):
                raise AssertionError(f"{case}: historical unchanged score could not be recovered.")
            (direct, _), direct_timing = measure(score_sweep, packed, order, current, direct_exchange_scores)
            if scores != direct:
                raise AssertionError(f"{case}: batched scores differ from the direct candidate shifts.")

    term_counts = list(map(len, blocks))
    return {
        "case": case,
        "input_design_sha256": sha256(design_path),
        "adjacent_design_sha256": sha256(adjacent_path),
        "blocks": count,
        "pauli_words": sum(term_counts),
        "block_pairs_visited_per_build": candidates,
        "pauli_word_pairs_visited_per_build": sum(a * b for a, b in combinations(term_counts, 2)),
        "nonzero_block_pairs": len(packed.pairs),
        "cached_coefficients": sum(map(len, packed.pairs.values())),
        "cache_reachable_python_bytes": cache_size_bytes(packed),
        "generation": {name: summarize(samples) for name, samples in generation.items()},
        "orders": {
            name: {
                **orders_results[name],
                **{stage: summarize(samples) for stage, samples in query[name].items()},
            }
            for name in orders
        },
        "archived_direct_score_sweep_one_sample": direct_timing,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--parent-run", type=Path, default=HERE / "results" / "comparison")
    parser.add_argument("--adjacent-run", type=Path, default=HERE / "results" / "bch_supplement")
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--case", action="append", help="Repeat to benchmark a subset of archived cases.")
    parser.add_argument("--repeats", type=int, default=5)
    args = parser.parse_args()
    if args.repeats < 1 or args.output.exists():
        parser.error("Use a positive repeat count and a new output path.")

    manifest_path = args.parent_run / "manifest.json"
    adjacent_path = args.adjacent_run / "manifest.json"
    parent_sha = sha256(manifest_path)
    parent, adjacent = read(manifest_path), read(adjacent_path)
    cases = args.case or parent["cases"]
    if parent_sha != adjacent["parent_manifest_sha256"] or (
        len(set(cases)) != len(cases) or set(cases) - set(parent["cases"])
        or set(cases) - set(adjacent["cases"])
    ):
        parser.error("Choose distinct cases from the two matching archives.")

    # Match the existing class-audit limit for the largest fixed fixtures.
    resource.setrlimit(resource.RLIMIT_AS, (6 * 1024**3, 6 * 1024**3))
    head, dirty = git_state()
    affinity = sorted(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else None
    result = {
        "version": "bch-pair-benchmark-v2",
        "parent_manifest_sha256": parent_sha, "adjacent_manifest_sha256": sha256(adjacent_path),
        "source_sha256": source_hashes(),
        "git_head": head, "git_dirty": dirty,
        "python": sys.version, "platform": platform.platform(), "cpu": cpu_model(),
        "cpu_affinity": affinity,
        "cpu_affinity_count": len(affinity) if affinity is not None else None,
        "dependencies": {name: package_version(name) for name in ("numpy", "openfermion")},
        "thread_environment": {name: os.environ.get(name) for name in THREAD_VARIABLES},
        "seed": SEED, "repetitions": args.repeats,
        "units": "nanoseconds (per-process CPU and elapsed wall clocks), bytes for reachable cache size",
        "scope": (
            "Clear input/output Pauli lookup caches before each cold pair build. "
            "Collect Python cyclic garbage before each timer and pause cyclic GC inside it. "
            "Alternate builders and orientation methods. Use one packed cache for both "
            "orientation methods across three orders per repetition. "
            "The score sweep enumerates endpoint choices and selects the minimum candidate. "
            "Exclude parsing, imports, provenance, exact equality checks, and propagation from timers. "
            "Reachable Python cache data excludes scratch maps, input, runtime library, and cache-building peaks."
        ),
        "cases": [],
    }
    for case in cases:
        row = benchmark_case(case, args.parent_run, args.adjacent_run, args.repeats)
        result["cases"].append(row)
        print(
            f"{case}: {row['block_pairs_visited_per_build']} block pairs; "
            f"{row['nonzero_block_pairs']} nonzero; "
            f"reference {row['generation']['reference']['cpu_ns']['median'] / 1e6:.2f} ms; "
            f"packed {row['generation']['packed']['cpu_ns']['median'] / 1e6:.2f} ms",
            flush=True,
        )
    if source_hashes() != result["source_sha256"]:
        raise RuntimeError("Benchmark source changed during timing.")
    final_head, result["git_dirty_at_end"] = git_state()
    if final_head != head:
        raise RuntimeError("Benchmark revision changed during timing.")
    with args.output.open("x") as output:
        json.dump(result, output, indent=2, allow_nan=False)
        output.write("\n")


if __name__ == "__main__":
    main()

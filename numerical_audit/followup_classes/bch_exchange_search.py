"""Exact endpoint exchanges and insertions for the signed BCH Pauli L1 score."""

from collections import defaultdict
from dataclasses import dataclass
from itertools import accumulate, combinations
from math import inf, isfinite
from time import perf_counter, process_time

from exact_blocks import add_into, commutator, symplectic


Word = tuple[tuple[int, str], ...]
Coefficients = dict[Word, int]
ScoreTable = dict[tuple[int, int], int]
EMPTY: Coefficients = {}


@dataclass(frozen=True)
class PairCache:
    """Store commutators divided by i, with the input denominator squared omitted."""

    size: int
    pairs: dict[tuple[int, int], Coefficients]
    distinct_masks: bool

    @classmethod
    def build(cls, blocks: list[Coefficients]) -> "PairCache":
        masks = [{symplectic(word)[0] for word in block} for block in blocks]
        distinct = all(len(mask) == 1 for mask in masks)
        distinct = distinct and len(set().union(*masks)) == len(blocks)
        pairs = {}
        for a, b in combinations(range(len(blocks)), 2):
            result = commutator(blocks[a], blocks[b])
            if result:
                pairs[a, b] = result
        return cls(len(blocks), pairs, distinct)

    def oriented(self, a: int, b: int) -> tuple[Coefficients, int]:
        """Return the cached coefficients and sign for the commutator of a then b."""
        if a < b:
            return self.pairs.get((a, b), EMPTY), 1
        return self.pairs.get((b, a), EMPTY), -1

    def accumulate(self, target: Coefficients, a: int, b: int, factor: int) -> None:
        values, orientation = self.oriented(a, b)
        add_into(target, values, factor * orientation)


def bch_coefficients(cache: PairCache, order: list[int]) -> Coefficients:
    """Signed coefficient map for written order, which is the reverse of playback order."""
    total: Coefficients = {}
    for a, b in combinations(order, 2):
        cache.accumulate(total, a, b, 1)
    return total


def l1(coefficients: Coefficients) -> int:
    return sum(map(abs, coefficients.values()))


def score_change(current: Coefficients, shift: Coefficients, factor: int = 1) -> int:
    change = 0
    for word, coefficient in shift.items():
        prior = current.get(word, 0)
        change += abs(prior + factor * coefficient) - abs(prior)
    return change


def exchange_update(cache: PairCache, order: list[int], i: int, j: int) -> Coefficients:
    """Sum the commutator shifts for all pairs reversed by exchanging i and j."""
    difference: Coefficients = {}
    left, right = order[i], order[j]
    cache.accumulate(difference, left, right, -2)
    for middle in order[i+1:j]:
        cache.accumulate(difference, left, middle, -2)
        cache.accumulate(difference, middle, right, -2)
    return difference


def direct_exchange_scores(cache: PairCache, order: list[int], current: Coefficients) -> ScoreTable:
    """Reference scorer for any block list, including repeated or mixed flip masks."""
    return {
        (i, j): score_change(current, exchange_update(cache, order, i, j))
        for i, j in combinations(range(len(order)), 2)
    }


def exchange_scores(cache: PairCache, order: list[int], current: Coefficients) -> ScoreTable:
    """Score all exchanges with scalar prefixes and exact shared-word corrections."""
    if not cache.distinct_masks:
        return direct_exchange_scores(cache, order, current)

    size = len(order)
    individual = [[0] * size for _ in order]
    by_word = defaultdict(list)
    for i, j in combinations(range(size), 2):
        coefficients, sign = cache.oriented(order[i], order[j])
        total = 0
        for word, coefficient in coefficients.items():
            shift = -2 * sign * coefficient
            prior = current.get(word, 0)
            single = abs(prior + shift) - abs(prior)
            total += single
            by_word[word].append((i, j, shift, single))
        individual[i][j] = individual[j][i] = total

    prefix = [list(accumulate(row, initial=0)) for row in individual]
    scores = {
        (i, j): individual[i][j] + prefix[i][j] - prefix[i][i+1]
        + prefix[j][j] - prefix[j][i+1]
        for i, j in combinations(range(size), 2)
    }

    # For a fixed word, distinct flip masks make the contributing pairs a
    # matching. Entries are ordered by their first endpoint. Only the outer
    # endpoints of two non-nested entries can flip both simultaneously.
    for word, entries in by_word.items():
        old = current.get(word, 0)
        absolute_old = abs(old)
        for (i, j, u, single_u), (_, l, v, single_v) in combinations(entries, 2):
            if j < l:
                scores[i, l] += abs(old + u + v) - absolute_old - single_u - single_v
    return scores


def adjacent_scores(cache: PairCache, order: list[int], current: Coefficients) -> ScoreTable:
    scores = {}
    for i, (a, b) in enumerate(zip(order, order[1:])):
        coefficients, sign = cache.oriented(a, b)
        scores[i, i+1] = score_change(current, coefficients, -2 * sign)
    return scores


def insertion_scores(cache: PairCache, order: list[int], current: Coefficients) -> ScoreTable:
    """Score removing i and inserting at j, across either direction."""
    scores = {}
    size = len(order)
    for i, moving in enumerate(order):
        for step, stop in ((-1, -1), (1, size)):
            # With distinct masks every crossing of the moving block touches
            # a different output mask. Otherwise update the scratch map after
            # each crossing to account for reuse of a Pauli word.
            scratch = current if cache.distinct_masks else current.copy()
            change = 0
            for j in range(i + step, stop, step):
                crossed = order[j]
                a, b = (moving, crossed) if step > 0 else (crossed, moving)
                coefficients, sign = cache.oriented(a, b)
                change += score_change(scratch, coefficients, -2 * sign)
                if not cache.distinct_masks:
                    add_into(scratch, coefficients, -2 * sign)
                scores[i, j] = change
    return scores


def insertion_update(cache: PairCache, order: list[int], i: int, j: int) -> Coefficients:
    difference: Coefficients = {}
    moving = order[i]
    if i < j:
        for crossed in order[i+1:j+1]:
            cache.accumulate(difference, moving, crossed, -2)
    else:
        for crossed in order[j:i]:
            cache.accumulate(difference, crossed, moving, -2)
    return difference


@dataclass
class SearchResult:
    order: list[int]
    coefficients: Coefficients
    moves: list[dict]
    candidate_evaluations: int
    complete_sweeps: int
    stop_reason: str
    search_cpu_seconds: float
    search_wall_seconds: float


def improve(
    cache: PairCache, starting_order: list[int], starting_coefficients: Coefficients,
    mode: str, *, max_moves: int, max_evaluations: int | None = None,
    search_cpu_seconds: float | None = None,
) -> SearchResult:
    """Best strict move per sweep, with deterministic ties and whole-sweep limits."""
    scorers = {"adjacent": adjacent_scores, "insertion": insertion_scores, "exchange": exchange_scores}
    scorer = scorers[mode]
    if sorted(starting_order) != list(range(cache.size)):
        raise ValueError("Starting order is not a block permutation.")
    if max_moves < 0 or (max_evaluations is not None and max_evaluations < 0):
        raise ValueError("Move and evaluation caps must be nonnegative.")
    if search_cpu_seconds is not None and (
        not isfinite(search_cpu_seconds) or search_cpu_seconds <= 0
    ):
        raise ValueError("CPU allowance must be positive and finite.")

    started_cpu, started_wall = process_time(), perf_counter()
    order = starting_order.copy()
    current = starting_coefficients.copy()
    score = l1(current)
    size = len(order)
    per_sweep = {
        "adjacent": max(0, size - 1), "insertion": size * (size - 1),
        "exchange": size * (size - 1) // 2,
    }[mode]
    cpu_limit = inf if search_cpu_seconds is None else search_cpu_seconds
    moves = []
    evaluations = sweeps = 0
    while per_sweep:
        if len(moves) == max_moves:
            reason = "move_cap"
            break
        if max_evaluations is not None and evaluations + per_sweep > max_evaluations:
            reason = "evaluation_cap"
            break
        if process_time() - started_cpu >= cpu_limit:
            reason = "cpu_cap"
            break

        scores = scorer(cache, order, current)
        evaluations += len(scores)
        sweeps += 1
        (i, j), delta = min(scores.items(), key=lambda item: (item[1], item[0]))
        if process_time() - started_cpu > cpu_limit:
            reason = "cpu_cap"
            break
        if delta >= 0:
            reason = "no_improving_move"
            break

        update = insertion_update if mode == "insertion" else exchange_update
        difference = update(cache, order, i, j)
        if score_change(current, difference) != delta:
            raise RuntimeError("Selected move did not reproduce its scored BCH change.")
        if process_time() - started_cpu > cpu_limit:
            reason = "cpu_cap"
            break
        moves.append({
            "positions": [i, j],
            "labels": [order[i], order[j]],
            "score_change_integer": str(delta),
            "old_score_integer": str(score),
            "new_score_integer": str(score + delta),
        })
        if mode == "insertion":
            order.insert(j, order.pop(i))
        else:
            order[i], order[j] = order[j], order[i]
        add_into(current, difference)
        score += delta
    else:
        reason = "no_improving_move"

    return SearchResult(
        order, current, moves, evaluations, sweeps, reason,
        process_time() - started_cpu, perf_counter() - started_wall,
    )

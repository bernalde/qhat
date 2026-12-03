"""Exact signed BCH exchange and insertion checks on toy and frozen QHAT designs."""

from itertools import combinations, permutations
import json
from pathlib import Path
import unittest
from unittest.mock import patch

from bch_exchange_search import (
    PairCache,
    adjacent_scores,
    bch_coefficients,
    direct_exchange_scores,
    exchange_scores,
    exchange_update,
    improve,
    insertion_scores,
    l1,
)
from exact_blocks import add_into, commutator


RESULTS = Path(__file__).resolve().parent / "results"
COLLISION_BLOCKS = [
    {((0, "Z"), (1, "Z")): 1}, {((0, "X"),): 1},
    {((1, "X"),): 1}, {((0, "Y"), (1, "Y")): -1},
]


def blocks_from(path):
    raw = json.loads(path.read_text())["blocks"]["class"]
    return [{tuple(map(tuple, word)): int(value) for word, value in entry} for entry in raw]


def exact_l1(blocks, order):
    """Reconstruct the full BCH polynomial by freshly commuting every ordered pair."""
    result = {}
    for a, b in combinations(order, 2):
        add_into(result, commutator(blocks[a], blocks[b]))
    return l1(result)


class BCHExchangeTests(unittest.TestCase):
    def verify_toy_moves(self, blocks):
        cache = PairCache.build(blocks)
        for layout in permutations(range(len(blocks))):
            order = list(layout)
            current = bch_coefficients(cache, order)
            score = exact_l1(blocks, order)
            self.assertEqual(l1(current), score)
            exchange = exchange_scores(cache, order, current)
            self.assertEqual(exchange, direct_exchange_scores(cache, order, current))
            adjacent = adjacent_scores(cache, order, current)
            self.assertEqual(set(adjacent), {(i, i+1) for i in range(len(order) - 1)})
            for (i, j), delta in adjacent.items():
                other = order.copy()
                other[i], other[j] = other[j], other[i]
                self.assertEqual(delta, exact_l1(blocks, other) - score)
            insertion = insertion_scores(cache, order, current)
            for (i, j), delta in exchange.items():
                other = order.copy()
                other[i], other[j] = other[j], other[i]
                self.assertEqual(delta, exact_l1(blocks, other) - score)
            for (i, j), delta in insertion.items():
                other = order.copy()
                other.insert(j, other.pop(i))
                self.assertEqual(delta, exact_l1(blocks, other) - score)

    def test_shared_word_cancellation_and_nested_pairs(self):
        # For this order, [0,1] cancels [2,3] on YZ and [0,2] cancels
        # [1,3] on ZY. Both corrections belong to exchange (0,3).
        blocks = COLLISION_BLOCKS
        cache = PairCache.build(blocks)
        self.assertTrue(cache.distinct_masks)
        initial = bch_coefficients(cache, [0, 1, 2, 3])
        self.assertEqual(initial, {})
        scores = exchange_scores(cache, [0, 1, 2, 3], initial)
        self.assertEqual(scores[0, 3], 0)
        self.assertEqual(scores[0, 1], 4)
        # Includes orders in which same-word contributions are nested and only
        # the outer entry flips, and insertions across multiple partners.
        self.verify_toy_moves(blocks)

    def test_general_fallback_with_repeated_and_mixed_masks(self):
        blocks = [
            {((0, "X"),): 2}, {((0, "X"), (1, "Z")): 3},
            {((0, "Z"),): 1, ((0, "Y"),): -4}, {((1, "X"),): 2},
        ]
        fixtures = {
            "repeated and mixed": blocks,
            # Every block is homogeneous, but the first two share a mask.
            "repeated only": [blocks[0], blocks[1], blocks[3]],
            # Two masks across two blocks, so a cardinality check alone passes.
            "mixed with equal cardinality": [blocks[2], {((0, "X"),): 3}],
        }
        for description, fixture in fixtures.items():
            with self.subTest(description=description):
                self.assertFalse(PairCache.build(fixture).distinct_masks)
                self.verify_toy_moves(fixture)

    def test_trivial_lists_and_whole_sweep_count_caps(self):
        z = {((0, "Z"),): 1}
        for blocks in ([], [z], [z, z, z]):
            cache = PairCache.build(blocks)
            order = list(range(len(blocks)))
            for mode in ("adjacent", "insertion", "exchange"):
                with self.subTest(size=len(blocks), mode=mode):
                    outcome = improve(cache, order, {}, mode, max_moves=2)
                    self.assertEqual(outcome.stop_reason, "no_improving_move")
                    self.assertEqual(outcome.order, order)
                    self.assertEqual(outcome.moves, [])

        cache = PairCache.build([z, z, z])
        order = [0, 1, 2]
        outcome = improve(cache, order, {}, "exchange", max_moves=2, max_evaluations=2)
        self.assertEqual(outcome.stop_reason, "evaluation_cap")
        self.assertEqual(outcome.candidate_evaluations, 0)
        outcome = improve(cache, order, {}, "exchange", max_moves=0)
        self.assertEqual(outcome.stop_reason, "move_cap")

    def test_improving_ties_use_the_first_pair_even_with_reordered_scores(self):
        x, y = ((0, "X"),), ((0, "Y"),)
        blocks = [{x: 1}, {y: 1}, {x: -1}]
        cache = PairCache.build(blocks)
        order = [0, 1, 2]
        current = bch_coefficients(cache, order)
        # Written order X, Y, -X gives BCH 4iZ. Either adjacent exchange gives zero.
        scores = exchange_scores(cache, order, current)
        self.assertEqual(scores, {(0, 1): -4, (0, 2): 0, (1, 2): -4})
        reversed_scores = dict(reversed(tuple(scores.items())))
        with patch("bch_exchange_search.exchange_scores", return_value=reversed_scores):
            result = improve(cache, order, current, "exchange", max_moves=1)
        self.assertEqual(result.moves[0]["positions"], [0, 1])
        self.assertEqual(result.moves[0]["score_change_integer"], "-4")
        self.assertEqual(result.order, [1, 0, 2])
        self.assertEqual(result.coefficients, {})

    def test_cpu_cap_discards_an_improving_move_before_and_after_update(self):
        # The distinct-mask scorer handles all six trials without materializing
        # exchange_update. A call therefore identifies the selected move check.
        cache = PairCache.build(COLLISION_BLOCKS)
        self.assertTrue(cache.distinct_masks)
        order = [0, 3, 1, 2]
        current = bch_coefficients(cache, order)
        self.assertEqual(min(exchange_scores(cache, order, current).values()), -8)
        for phase, times, calls in (
            ("after scoring", [0, 0, 2, 2], 0),
            ("after candidate update", [0, 0, 0, 2, 2], 1),
        ):
            with self.subTest(phase=phase):
                with (
                    patch("bch_exchange_search.process_time", side_effect=times),
                    patch("bch_exchange_search.exchange_update", wraps=exchange_update) as update,
                ):
                    result = improve(cache, order, current, "exchange", max_moves=2, search_cpu_seconds=1)
                self.assertEqual(update.call_count, calls)
                self.assertEqual(result.stop_reason, "cpu_cap")
                self.assertEqual(result.candidate_evaluations, 6)
                self.assertEqual(result.complete_sweeps, 1)
                self.assertEqual(result.moves, [])
                self.assertEqual(result.order, order)
                self.assertEqual(result.coefficients, current)

    def test_accepted_adjacent_and_both_directions_of_insertion(self):
        x, y, z = ((0, "X"),), ((0, "Y"),), ((0, "Z"),)
        blocks = [{x: 1}, {y: 1}, {z: 1}, {x: -1, y: 1}]
        cases = (
            ("adjacent", [0, 1, 2], [0, 1], [1, 0, 2], 0, [{x: 1}, {y: 1}, {x: -1}]),
            ("insertion", [0, 1, 2, 3], [0, 2], [1, 2, 0, 3], 2, blocks),
            ("insertion", [0, 2, 1, 3], [3, 0], [3, 0, 2, 1], 2, blocks),
        )
        for mode, order, positions, expected_order, expected_score, fixture in cases:
            with self.subTest(mode=mode, positions=positions):
                cache = PairCache.build(fixture)
                initial = bch_coefficients(cache, order)
                result = improve(cache, order, initial, mode, max_moves=1)
                self.assertEqual(len(result.moves), 1)
                self.assertEqual(result.moves[0]["positions"], positions)
                self.assertEqual(result.order, expected_order)
                self.assertEqual(bch_coefficients(cache, result.order), result.coefficients)
                self.assertEqual(l1(result.coefficients), expected_score)
                self.assertEqual(l1(result.coefficients), exact_l1(fixture, expected_order))
                self.assertLess(l1(result.coefficients), l1(initial))

    def test_archived_sweeps_and_following_a_committed_long_exchange(self):
        cases = json.loads((RESULTS / "comparison" / "manifest.json").read_text())["cases"]
        self.assertEqual(len(cases), 8)
        for case in cases:
            with self.subTest(case=case):
                blocks = blocks_from(RESULTS / "comparison" / f"{case}.design.json")
                archived = json.loads((RESULTS / "bch_supplement" / f"{case}.bch_design.json").read_text())
                order = archived["order"]
                cache = PairCache.build(blocks)
                self.assertTrue(cache.distinct_masks)
                current = bch_coefficients(cache, order)
                self.assertEqual(l1(current), int(archived["final_l1_integer"]))
                scores = exchange_scores(cache, order, current)
                self.assertEqual(scores, direct_exchange_scores(cache, order, current))
                self.assertEqual(len(scores), len(blocks) * (len(blocks) - 1) // 2)
                (i, j), expected = min(scores.items(), key=lambda item: (item[1], item[0]))
                changed = order.copy()
                changed[i], changed[j] = changed[j], changed[i]
                self.assertEqual(l1(bch_coefficients(cache, changed)) - l1(current), expected)
                if case == "SiH4_s1.00":
                    self.assertEqual((i, j), (51, 114))
                    self.assertLess(expected, 0)
                    result = improve(cache, order, current, "exchange", max_moves=2)
                    self.assertEqual(result.moves[0]["positions"], [i, j])
                    self.assertEqual(result.moves[0]["score_change_integer"], str(expected))
                    self.assertEqual(result.complete_sweeps, 2)
                    self.assertEqual(result.candidate_evaluations, 2 * len(scores))
                    next_map = bch_coefficients(cache, changed)
                    next_scores = exchange_scores(cache, changed, next_map)
                    self.assertEqual(next_scores, direct_exchange_scores(cache, changed, next_map))
                    next_pair, next_delta = min(next_scores.items(), key=lambda item: (item[1], item[0]))
                    self.assertLess(next_delta, 0)
                    self.assertEqual(result.moves[1]["positions"], list(next_pair))
                    self.assertEqual(result.moves[1]["score_change_integer"], str(next_delta))
                    self.assertEqual(result.coefficients, bch_coefficients(cache, result.order))


if __name__ == "__main__":
    unittest.main()

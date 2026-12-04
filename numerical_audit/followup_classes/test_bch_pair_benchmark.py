"""Exact coefficient and sign checks for the optional packed benchmark kernel."""

import gc
import importlib
from itertools import permutations, product
import os
import unittest
from unittest.mock import patch

import bch_pair_benchmark
from bch_exchange_search import PairCache, bch_coefficients, exchange_scores
from bch_pair_benchmark import orient_nonzero_pairs, packed_pair_cache


class PackedPairBenchmarkTests(unittest.TestCase):
    def test_import_leaves_thread_environment_to_the_caller(self):
        variables = {name: "13" for name in bch_pair_benchmark.THREAD_VARIABLES}
        with patch.dict(os.environ, variables):
            importlib.reload(bch_pair_benchmark)
            self.assertEqual({name: os.environ[name] for name in variables}, variables)

    def test_measure_pauses_gc_and_restores_it_even_on_failure(self):
        def fail_while_paused():
            self.assertFalse(gc.isenabled())
            raise RuntimeError("test failure")

        original = gc.isenabled()
        try:
            for enabled in (True, False):
                with self.subTest(enabled=enabled):
                    (gc.enable if enabled else gc.disable)()
                    with self.assertRaisesRegex(RuntimeError, "test failure"):
                        bch_pair_benchmark.measure(fail_while_paused)
                    self.assertEqual(gc.isenabled(), enabled)
        finally:
            (gc.enable if original else gc.disable)()

    def test_all_two_qubit_word_products_match_reference(self):
        words = [tuple((q, p) for q, p in enumerate(labels) if p != "I")
                 for labels in product("IXYZ", repeat=2)]
        # Alternate integer coefficient signs and include weights beyond 64 bits.
        blocks = [{word: (-1)**i * (2**70 + i)} for i, word in enumerate(words)]
        self.assertEqual(packed_pair_cache(blocks), PairCache.build(blocks))

    def test_packing_preserves_cancellations_and_mixed_masks(self):
        z_sum = {((0, "Z"),): 1, ((1, "Z"),): 1}
        hopping = {((0, "X"), (1, "X")): 2, ((0, "Y"), (1, "Y")): 2}
        mixed = {((0, "X"),): -3, ((1, "Z"),): 4}
        blocks = [z_sum, hopping, mixed, {}]
        reference = PairCache.build(blocks)
        packed = packed_pair_cache(blocks)
        self.assertEqual(packed, reference)
        self.assertNotIn((0, 1), packed.pairs)
        self.assertFalse(packed.distinct_masks)
        for layout in permutations(range(len(blocks))):
            order = list(layout)
            current = orient_nonzero_pairs(packed, order)
            original = bch_coefficients(reference, order)
            self.assertEqual(current, original)
            self.assertEqual(exchange_scores(packed, order, current), exchange_scores(reference, order, original))

    def test_order_changes_reuse_a_distinct_complete_class_cache(self):
        blocks = [
            {((0, "Z"), (1, "Z")): 1}, {((0, "X"),): 1},
            {((1, "X"),): 1}, {((0, "Y"), (1, "Y")): -1},
        ]
        packed = packed_pair_cache(blocks)
        self.assertTrue(packed.distinct_masks)
        reference = PairCache.build(blocks)
        self.assertEqual(reference, packed)
        for layout in permutations(range(len(blocks))):
            order = list(layout)
            current = orient_nonzero_pairs(packed, order)
            original = bch_coefficients(reference, order)
            self.assertEqual(current, original)
            self.assertEqual(exchange_scores(packed, order, current), exchange_scores(reference, order, original))
        self.assertEqual(packed, reference)


if __name__ == "__main__":
    unittest.main()

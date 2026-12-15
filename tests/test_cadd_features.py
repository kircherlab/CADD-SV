import importlib.util
import random
import unittest


@unittest.skipUnless(
    all(importlib.util.find_spec(name) for name in ("numpy", "pandas", "pysam")),
    "requires the preprocessing environment",
)
class CaddFeatureTests(unittest.TestCase):
    def test_feature_order_and_missing_values(self):
        from caddsv.workflow.scripts.rule_cadd_features import aggregate_features

        self.assertEqual(aggregate_features([]), ["."] * 32)
        records = [
            "chrY\t0\t1\t.\t2\t-3\t.\t5",
            "chrY\t1\t2\t-1\t4\t2\t-1",
        ]
        expected = [0.0, -1.0, 4.0, 6.0, -3.0, 2.0, 5.0, -1.0, 0.0, 1.0, 5.0, 5.0, 5.0]
        self.assertEqual(aggregate_features(records), expected + ["."] * 19)

    def test_matches_full_column_reductions_across_blocks(self):
        import numpy as np
        from caddsv.workflow.scripts.rule_cadd_features import BLOCK_SIZE, aggregate_features

        rng = random.Random(17)
        records = []
        columns = [[] for _ in range(12)]
        for row in range(2 * BLOCK_SIZE + 31):
            fields = []
            for i in range(12 if row % 7 else 5):
                value = rng.uniform(-100, 100)
                columns[i].append(value)
                fields.append(str(value))
            records.append("chr1\t0\t1\t" + "\t".join(fields))
            if row + 1 in (BLOCK_SIZE - 1, BLOCK_SIZE, BLOCK_SIZE + 1, 2 * BLOCK_SIZE + 31):
                expected = []
                for i, column in enumerate(columns):
                    if i in (0, 1, 10, 11):
                        expected.extend((max(column), sum(column)))
                    else:
                        expected.extend((min(column), max(column), np.sum(np.abs(column))))
                with self.subTest(rows=row + 1):
                    self.assertEqual(aggregate_features(iter(records)), expected)

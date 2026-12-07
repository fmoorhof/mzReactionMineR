import unittest

import pandas as pd

from python.matrix_enrichment import build_enrichment_matrices


class BuildEnrichmentMatricesTests(unittest.TestCase):
    def test_applies_cutoffs_against_maximum_nc_and_omits_controls(self):
        area_matrix = pd.DataFrame(
            [
                ["nc_1", "NC", 10.0, 0.0, None],
                ["nc_2", "NC", 8.0, 0.0, None],
                ["sample_10x", "E1", 100.0, 1.0, 5.0],
                ["sample_5x", "E2", 50.0, 0.0, 20.0],
                ["sample_below", "E3", 25.0, 0.0, 30.0],
                ["unmapped", None, 100.0, 1.0, 10.0],
            ],
            columns=["sample", "enzyme", "compound_a", "compound_b", "no_nc_reference"],
        )

        matrices = build_enrichment_matrices(area_matrix)

        self.assertEqual(
            list(matrices),
            ["area_10x_NC", "area_5x_NC"],
        )
        ten_x = matrices["area_10x_NC"].set_index("sample")
        self.assertEqual(ten_x.loc["sample_10x", "compound_a"], 100.0)
        self.assertEqual(ten_x.loc["sample_10x", "compound_b"], 1.0)
        self.assertEqual(ten_x.loc["sample_10x", "no_nc_reference"], 5.0)
        self.assertNotIn("nc_1", ten_x.index)
        self.assertNotIn("unmapped", ten_x.index)

        five_x = matrices["area_5x_NC"].set_index("sample")
        self.assertEqual(five_x.loc["sample_5x", "compound_a"], 50.0)
        self.assertTrue(pd.isna(five_x.loc["sample_below", "compound_a"]))


if __name__ == "__main__":
    unittest.main()

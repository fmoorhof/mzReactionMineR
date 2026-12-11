import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import match_pools


class MatchPoolsCliTests(unittest.TestCase):
    def test_filtered_directory_returns_csv_files_in_sorted_order(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            folder = Path(temp_dir)
            (folder / "plate_b.csv").touch()
            (folder / "plate_a.CSV").touch()
            (folder / "notes.txt").touch()
            (folder / "nested").mkdir()
            (folder / "nested" / "ignored.csv").touch()

            self.assertEqual(
                [path.name for path in match_pools._collect_filtered_files(None, folder)],
                ["plate_a.CSV", "plate_b.csv"],
            )

    def test_default_workbook_keeps_input_stem(self):
        filtered = Path("EGL20261105_plate 1,5,9,13 P_full_feature_table.csv")

        self.assertEqual(
            match_pools._default_xlsx_path(filtered, Path("data/purines/DataMatrix")),
            Path("data/purines/DataMatrix/EGL20261105_plate 1,5,9,13 P_full_feature_table.xlsx"),
        )

    def test_batch_processes_each_csv_into_a_named_workbook(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            folder = Path(temp_dir)
            (folder / "plate_b.csv").touch()
            (folder / "plate_a.csv").touch()
            out_dir = folder / "data-matrices"

            with (
                patch.object(sys, "argv", [
                    "match_pools.py",
                    "--filtered-dir",
                    str(folder),
                    "--out-dir",
                    str(out_dir),
                ]),
                patch.object(match_pools, "_read_pools", return_value=object()),
                patch.object(match_pools, "_read_plate_subpools", return_value={}),
                patch.object(match_pools, "_read_plate_sample_lookup", return_value={}),
                patch.object(match_pools, "_process_filtered_file") as process_file,
            ):
                match_pools.main()

            self.assertEqual(
                [
                    (call.kwargs["filtered_path"].name, call.kwargs["out_xlsx"].name)
                    for call in process_file.call_args_list
                ],
                [("plate_a.csv", "plate_a.xlsx"), ("plate_b.csv", "plate_b.xlsx")],
            )


if __name__ == "__main__":
    unittest.main()

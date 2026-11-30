"""Regression coverage for the Figure 5 input population."""

from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import pandas as pd

from PublicScripts.DDALipidomics.Figure5 import prepare_lipids


class TestFigure5(unittest.TestCase):
    def test_defaults_to_confirmed_ids_in_selected_datasets(self):
        names = ["LPE 16:0", "LPE 17:0", "LPE 18:0", "LPE 19:0", "LPE 20:0"]
        source = pd.DataFrame({
            "Dataset": ["Stellar", "Stellar", "Stellar", "Stellar", "OTOT"],
            "Ontology": ["LPE"] * len(names),
            "Metabolite name": names,
            "Overall Match Status": [True, False, "Provisional", None, True],
        })
        with TemporaryDirectory() as directory:
            path = Path(directory) / "annotations.csv"
            source.to_csv(path, index=False)
            lipids, _, _ = prepare_lipids(path, ["Stellar"])
            all_lipids, _, _ = prepare_lipids(path, ["Stellar"], all_ids=True)

        self.assertEqual(lipids["Metabolite name"].tolist(), names[:1])
        self.assertEqual(all_lipids["Metabolite name"].tolist(), names[:4])


if __name__ == "__main__":
    unittest.main()

from pathlib import Path
import sys

# Make the package available when running this script directly.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

import pandas as pd
from PublicScripts.DDALipidomics.DDA_Matching import exclude_curated_lipids, sm_sum_composition
from PublicScripts.Lipids.Lipid_DDA_Dataset_Compare import get_number_of_datasets, write_dfs_to_excel

topdir = Path(r"Z:\Group Share\Annika\Stellar\Untargeted DDA\Final Results\DDA Pipeline")
input_file = topdir / "Combined_DDA_RT_Corrected.csv"
if not input_file.is_file():
    input_file = topdir / "Old" / input_file.name
    print(f"Using archived corrected retention times: {input_file}")

# Validate the reported names before transferring annotations between datasets.
df = exclude_curated_lipids(pd.read_csv(input_file))
names = df["Metabolite name"].fillna("").astype(str)
if names.ne(sm_sum_composition(df, names)).any():
    raise ValueError("The corrected input still contains detailed SM names. Rerun steps 1 and 2.")

df["Ontology"] = df["Ontology"].replace({
    # Combine these as Cer
    "Cer_ADS": "Cer",
    "Cer_AP": "Cer",
    "Cer_AS": "Cer",
    "Cer_EODS": "Cer",
    "Cer_EOS": "Cer",
    "Cer_NDS": "Cer",
    "Cer_NP": "Cer",
    "Cer_NS": "Cer",
    "CerP": "Cer",

    # Combine these as HexCer
    "AHexCer": "HexCer",
    "SHexCer": "HexCer",
    "HexCer_HDS": "HexCer",
    "HexCer_HS": "HexCer",
    "HexCer_NDS": "HexCer",
    "HexCer_NS": "HexCer",
})

df = get_number_of_datasets(df, namecol="Metabolite name")
write_dfs_to_excel(df, filename=topdir / "Combined_DDA_Full.xlsx")

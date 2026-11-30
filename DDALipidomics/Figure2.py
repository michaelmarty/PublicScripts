"""Save Figure 2's Venn diagram of accepted, matched lipid annotations.

The workbook supplies the same matched names used in the coverage analyses.
Set MPLBACKEND=Agg to render without an interactive window.
"""

import os
from pathlib import Path

import matplotlib

matplotlib.use(os.environ.get("MPLBACKEND", "WxAgg"))
import matplotlib.pyplot as plt
import pandas as pd

from Figure3 import DATASET_LABELS, datasets, input_file, prepare_overlap, topdir
from PublicScripts.DDALipidomics.DDA_Matching import CROSS_DATASET_RT_TOLERANCE
from PublicScripts.Lipids.Lipid_DDA_Dataset_Compare import venn_diagram


INPUT_FILE = Path(topdir) / input_file
OUTPUT_DIR = INPUT_FILE.parent / "Final Figures"


def plot_overlap(overlap):
    if overlap.empty:
        raise ValueError("No confirmed lipids in the five manuscript datasets.")
    fig, ax = plt.subplots(figsize=(3.25, 3.6))
    venn_diagram(
        overlap,
        sets=[DATASET_LABELS[name] for name in datasets],
        ax=ax,
        number_fontsize=8,
        legend_fontsize=8,
        legend_loc="upper center",
        legend_bbox_to_anchor=(0.5, 0.0),
        legend_ncol=2,
    )
    # The Venn patches fit within the unit square; remove the helper's margins.
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    fig.tight_layout(pad=0.3)
    return fig


if __name__ == "__main__":
    source = pd.read_excel(INPUT_FILE, sheet_name="Sheet1")
    overlap = prepare_overlap(source)
    figure = plot_overlap(overlap)
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    for extension in ["png", "pdf"]:
        output_path = OUTPUT_DIR / f"Figure2.{extension}"
        figure.savefig(output_path, dpi=600, bbox_inches="tight", pad_inches=0.04)
        print(f"Saved {output_path}")
    shared = overlap.drop_duplicates("Metabolite name")["Dataset Count"].eq(len(datasets)).sum()
    notes = (
        "Figure 2. Overlap of accepted lipid annotations across five datasets. "
        f"{shared} matched lipid names were present in all five datasets.\n\n"
        "Methods\n\n"
        "The positive- and negative-mode naming step within each dataset used a 0.2 min "
        "retention-time tolerance. After RT alignment and fragment validation, a sum-only "
        "feature inherited the detailed name of the closest accepted peak from another dataset "
        "with the same sum composition and a detailed chain assignment "
        f"within {CROSS_DATASET_RT_TOLERANCE:g} min corrected RT. Sphingomyelins were "
        "counted at sum-composition level. Each resulting name counted once per dataset.\n"
    )
    (OUTPUT_DIR / "Figure2_caption_and_methods.txt").write_text(notes, encoding="utf-8")
    if matplotlib.get_backend().casefold() != "agg":
        plt.show(block=True)

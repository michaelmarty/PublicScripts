"""Cross-dataset lipid identities for the DDA figures and analyses.

Stage 1 uses 0.2 min for within-dataset polarity matching. Here, after
fragment validation, accepted sum-only peaks can take the closest compatible
chain assignment within 0.5 min corrected RT from another dataset.
SM is reported at sum-composition level because its fragment rules support class identity.
"""

import numpy as np
import pandas as pd


MATCHED_NAME = "Matched lipid name"
MATCH_RT_GAP = "Annotation transfer RT gap (min)"
CROSS_DATASET_RT_TOLERANCE = 0.5
RT_COLUMN = "Average Rt(min)"
TRUE_VALUES = (True, "TRUE", "True", "true", 1, "1")
SM_CLASSES = ("SM", "ASM")
EXCLUDED_CL = "CL 72:5|CL 34:2_38:3"


def canonical_lipid_name(value):
    """Normalize unordered chains while preserving positional annotations."""
    base, separator, detail = value.partition("|")
    detail = detail.strip()
    if not separator or not detail:
        return base.strip()
    headgroup, space, chains = detail.partition(" ")
    if space and "_" in chains and "/" not in chains:
        detail = headgroup + " " + "_".join(sorted(chains.split("_")))
    return base.strip() + "|" + detail


def exclude_curated_lipids(frame):
    """Remove the curated cardiolipin annotation from DDA input rows."""
    cardiolipins = frame["Ontology"].astype("string").str.strip().str.upper().eq("CL").fillna(False)
    names = frame["Metabolite name"].fillna("").astype(str)
    names = names.str.split().str.join(" ").map(canonical_lipid_name)
    return frame.loc[~(cardiolipins & names.eq(EXCLUDED_CL))].copy()


def match_accepted_lipids(source):
    """Keep reported names and record the accepted cross-dataset identities."""
    result = source.copy()
    names = result["Metabolite name"].fillna("").astype(str).str.split().str.join(" ")
    names = sm_sum_composition(result, names.map(canonical_lipid_name))
    datasets = result["Dataset"].fillna("").astype(str).str.strip().str.casefold()
    times = pd.to_numeric(result[RT_COLUMN], errors="coerce").astype(float)
    accepted = result["Overall Match Status"].isin(TRUE_VALUES)
    if "Validation Status" in result:
        accepted &= result["Validation Status"].astype(str).str.strip().str.casefold().ne("provisional")
    usable = accepted & names.ne("") & datasets.ne("") & np.isfinite(times) & times.ge(0)
    observations = pd.DataFrame({"Name": names, "Dataset": datasets, "RT": times})
    observations["Sum composition"] = names.str.partition("|")[0]
    matched = names.to_numpy(copy=True)
    gaps = np.full(len(result), np.nan)
    observations = observations.reset_index(drop=True).loc[usable.to_numpy()]

    for composition, group in observations.groupby("Sum composition"):
        donors = group.loc[group["Name"].ne(composition)]
        if donors.empty:
            continue
        for index, dataset, time in group.loc[group["Name"].eq(composition), ["Dataset", "RT"]].itertuples():
            distances = donors["RT"].sub(time).abs()
            candidate_distances = distances.loc[
                donors["Dataset"].ne(dataset) & distances.le(CROSS_DATASET_RT_TOLERANCE + 1e-12)
            ]
            if not candidate_distances.empty:
                closest = candidate_distances.idxmin()
                matched[index] = donors.at[closest, "Name"]
                gaps[index] = candidate_distances.at[closest]

    result[MATCHED_NAME] = matched
    result[MATCH_RT_GAP] = gaps
    accepted_names = result.loc[accepted, [MATCHED_NAME, "Dataset"]]
    counts = accepted_names.groupby(MATCHED_NAME)["Dataset"].nunique()
    result["Dataset Count"] = result[MATCHED_NAME].map(counts).fillna(0).astype(int)
    return result


def sm_sum_composition(source, names):
    """Keep the SM sum composition without carrying forward a chain assignment."""
    sm = source["Ontology"].fillna("").astype(str).str.strip().str.upper().isin(SM_CLASSES)
    return names.mask(sm, names.str.partition("|")[0].str.strip())


def analysis_lipid_names(source, allow_raw=False):
    """Read the shared identity, with exact reported names for raw inputs."""
    if MATCHED_NAME in source:
        return sm_sum_composition(source, source[MATCHED_NAME].fillna("").astype(str))
    if allow_raw and "Overall Match Status" not in source:
        names = source["Metabolite name"].fillna("").astype(str).map(canonical_lipid_name)
        return sm_sum_composition(source, names)
    raise ValueError(
        "Missing matched lipid names. Regenerate the input with "
        "3_DDA_dereplicate.py and LipidChecker.py."
    )

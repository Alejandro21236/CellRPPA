#!/usr/bin/env python3

import os
from pathlib import Path
import pandas as pd
import numpy as np

# -------------------------------
# 1. CONFIG
# -------------------------------

BASE_DIR = Path("/fs/scratch/PAS2942/Alejandro/RPPA-BRCA")

# These must match the peptide_target column values in your TSVs.
# You can tweak/expand as needed after inspecting one full file.
PATHWAY_MARKERS = {
    "PI3K_AKT": [
        "AKT",
        "AKT_pS473",
        "AKT_pT308",
        "GSK3_pS21_S9",
        "PRAS40_pT246",
        "S6_pS235_S236",
        "4EBP1_pT37T46",
        "4EBP1_pS65",
        "TSC2_pT1462",
        "PTEN",
    ],
    "MAPK_ERK": [
        "ERK1_2_pT202_Y204",
        "MEK1_pS217_S221",
        "RAF_pS338",
        "p90RSK_pT359_S363",
    ],
    "mTOR": [
        "mTOR_pS2448",
        "S6_pS235_S236",
        "4EBP1",
        "4EBP1_pT37T46",
        "4EBP1_pS65",
    ],
    "DDR": [
        "ATM_pS1981",
        "CHK2_pT68",
        "H2AX_pS139",
        "53BP1",
        "p53_pS15",
    ],
    "EMT": [
        "E_CADHERIN",
        "N_CADHERIN",
        "VIMENTIN",
        "FIBRONECTIN",
        "BETA_CATENIN",
    ],
    "Proliferation": [
        "CYCLIN_B1",
        "CYCLIN_E1",
        "Rb_pS807_S811",
        "KI67",
    ],
    "Apoptosis": [
        "BCL2",
        "BAX",
        "CASPASE7_cleavedD198",
        "CASPASE3_cleavedD175",
        "XIAP",
    ],
}

PEPTIDE_COL = "peptide_target"
VALUE_COL = "protein_expression"


# -------------------------------
# 2. LOAD ALL SAMPLES → MATRIX
# -------------------------------

def load_all_samples(base_dir: Path) -> pd.DataFrame:
    """
    Walk subdirs in base_dir. Each subdir name is a file_id (UUID).
    Each contains one TSV with columns including peptide_target, protein_expression.
    Returns: DataFrame [n_samples x n_proteins], index=file_id, columns=peptide_target.
    """
    rows = []
    file_ids = []

    for subdir in sorted(base_dir.iterdir()):
        if not subdir.is_dir():
            continue

        file_id = subdir.name
        tsvs = list(subdir.glob("*.tsv"))
        if len(tsvs) == 0:
            print(f"[WARN] No TSV in {subdir}")
            continue
        if len(tsvs) > 1:
            print(f"[WARN] Multiple TSVs in {subdir}, using {tsvs[0].name}")

        tsv_path = tsvs[0]

        try:
            df = pd.read_csv(tsv_path, sep="\t")
        except Exception as e:
            print(f"[ERROR] reading {tsv_path}: {e}")
            continue

        # Check expected columns
        if PEPTIDE_COL not in df.columns or VALUE_COL not in df.columns:
            print(f"[ERROR] {tsv_path} missing {PEPTIDE_COL}/{VALUE_COL}")
            print("Cols:", df.columns.tolist())
            continue

        # build dict: peptide_target -> protein_expression
        # if duplicates exist, mean them
        sample_vec = (
            df.groupby(PEPTIDE_COL)[VALUE_COL]
            .mean()
            .to_dict()
        )

        rows.append(sample_vec)
        file_ids.append(file_id)

    if not rows:
        raise RuntimeError("No valid samples found.")

    mat = pd.DataFrame(rows)
    mat.index = file_ids
    return mat


# -------------------------------
# 3. Z-SCORE PROTEINS & BUILD PATHWAY SCORES
# -------------------------------

def compute_pathway_scores(df_prot: pd.DataFrame) -> pd.DataFrame:
    """
    df_prot: [samples x proteins] raw expression.
    1) z-score each protein across samples
    2) average markers per pathway → pathway activity per sample.
    """
    # z-score proteins across samples
    df_z = df_prot.copy()
    df_z = (df_z - df_z.mean(axis=0)) / df_z.std(axis=0, ddof=0)

    # build pathway score matrix
    pathway_df = pd.DataFrame(index=df_z.index)

    for pathway, markers in PATHWAY_MARKERS.items():
        present = [m for m in markers if m in df_z.columns]
        if len(present) == 0:
            print(f"[WARN] No markers for pathway {pathway} found in data.")
            pathway_df[pathway] = np.nan
        else:
            pathway_df[pathway] = df_z[present].mean(axis=1)

    pathway_df.index.name = "file_id"
    return pathway_df


def main():
    print("[INFO] Loading RPPA samples...")
    df_prot = load_all_samples(BASE_DIR)
    print(f"[INFO] Protein matrix shape: {df_prot.shape}")  # (n_samples, n_proteins)

    print("[INFO] Computing pathway scores...")
    df_pathways = compute_pathway_scores(df_prot)

    out_path = BASE_DIR / "rppa_brca_pathway_scores.csv"
    df_pathways.reset_index().to_csv(out_path, index=False)
    print(f"[INFO] Saved pathway scores to: {out_path}")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3

import pandas as pd
from pathlib import Path

# Paths (adjust if needed)
RPPA_PATH = Path("/fs/scratch/PAS2942/Alejandro/datasets/RPPA-BRCA/rppa_brca_pathway_scores.csv")
SHEET_PATH = Path("/fs/scratch/PAS2942/Alejandro/datasets/RPPA-BRCA/gdc_sample_sheet.2025-11-14.tsv")
OUT_PATH = Path("/fs/scratch/PAS2942/Alejandro/datasets/RPPA-BRCA/rppa_brca_pathway_scores_with_caseid.csv")

# Load RPPA pathway scores
df_rppa = pd.read_csv(RPPA_PATH)

# Load GDC sample sheet
df_sheet = pd.read_csv(SHEET_PATH, sep="\t")

# Normalize column names
df_sheet = df_sheet.rename(columns={
    "File ID": "file_id",
    "Case ID": "case_id"
})

# Merge on file_id
df_merged = df_rppa.merge(
    df_sheet[["file_id", "case_id"]],
    on="file_id",
    how="left"
)

# Save result
df_merged.to_csv(OUT_PATH, index=False)

print(f"[INFO] Saved merged file to: {OUT_PATH}")

# Sanity check report
missing = df_merged['case_id'].isna().sum()
print(f"[INFO] Missing Case IDs: {missing} out of {len(df_merged)} samples")

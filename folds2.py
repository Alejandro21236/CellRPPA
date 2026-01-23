#!/usr/bin/env python3
import pandas as pd
from sklearn.model_selection import KFold, train_test_split
import os

# -------------------- CONFIG --------------------
input_csv = "RPPA.csv"
output_dir = "./folds"
n_splits = 5
val_ratio = 0.2
random_state = 42

# embeddings directory – adjust if needed
embd_dir = "/fs/scratch/PAS2942/Users/AbdulRehman/ResearchProjects/genemutations/brca_dataset"

os.makedirs(output_dir, exist_ok=True)

# -------------------- LOAD DATA --------------------
df = pd.read_csv(input_csv)
df.columns = df.columns.str.strip()

# build lookup for .npy files
npy_files = [f for f in os.listdir(embd_dir) if f.endswith(".npy")]

def make_embedding_path(slide_filename: str) -> str:
    if pd.isna(slide_filename):
        return ""
    base = os.path.splitext(str(slide_filename).strip())[0]  # drop .svs
    for f in npy_files:
        if f.startswith(base):
            return os.path.join(embd_dir, f)
    return ""  # no match

# construct the damn column here
df["embeddings_filename"] = df["slide_filename"].apply(make_embedding_path)

# optional: drop rows with no embedding
df = df[df["embeddings_filename"] != ""].reset_index(drop=True)

# Ensure unique patient list
patients = df["case_id"].unique()

# -------------------- 5-FOLD SPLIT --------------------
kf = KFold(n_splits=n_splits, shuffle=True, random_state=random_state)

for fold, (train_idx, test_idx) in enumerate(kf.split(patients)):
    train_patients = patients[train_idx]
    test_patients = patients[test_idx]

    train_patients_sub, val_patients_sub = train_test_split(
        train_patients,
        test_size=val_ratio,
        random_state=random_state
    )

    train_df = df[df["case_id"].isin(train_patients_sub)].reset_index(drop=True)
    val_df   = df[df["case_id"].isin(val_patients_sub)].reset_index(drop=True)
    test_df  = df[df["case_id"].isin(test_patients)].reset_index(drop=True)

    train_df.to_csv(os.path.join(output_dir, f"fold{fold}_train.csv"), index=False)
    val_df.to_csv(  os.path.join(output_dir, f"fold{fold}_val.csv"),   index=False)
    test_df.to_csv( os.path.join(output_dir, f"fold{fold}_test.csv"),  index=False)

    print(f"✅ Fold {fold}: {len(train_df)} train, {len(val_df)} val, {len(test_df)} test samples saved.")

print("All regression folds created successfully!")

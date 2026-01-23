# CellRPPA: Protein Cascade Prediction from H&E Histopathology

This repository contains research code accompanying the study **“Predicting Protein Cascade Expression from H&E Images”**.  
The goal of this project is to predict **multi-protein cascade activity** (apoptosis and DNA damage response) from whole-slide H&E histopathology using both **patch-level Vision Transformers** and **cell-level modeling**.

This code is provided for **methodological transparency and reproducibility** and is not intended as a polished software package.

---

## Relationship to PathRosetta

This repository **builds directly on the PathRosetta framework** developed by AI4Path.

Implementation details for:
- data preprocessing
- patch extraction
- model architecture conventions
- training protocols

should be referenced from the official PathRosetta repository:

👉 https://github.com/AI4Path-Lab/PathRosetta

This repository contains **task-specific adaptations** for RPPA-based cascade prediction and cell-level modeling.

---

## What Runs Out of the Box

✅ **Patch-level ViT pipeline is fully runnable**, assuming paths are updated to match your environment.  
⚠️ **Cell-level modeling (CellRPPA)** is research-grade and requires additional dependencies (cell segmentation, embeddings) as described in PathRosetta.

Some file paths are **hard-coded for an HPC environment** and must be modified before execution.

---

## Repository Structure and File Descriptions

### `rppa_vit2.py`
Main training script for **patch-level Vision Transformer regression**.  
- Loads ViT-S/16 embeddings
- Trains fold-wise regression models
- Predicts pathway-level protein cascade scores

This script is **fully runnable** after updating input/output paths.

---

### `CellRPPA.py`
Cell-level cascade prediction model inspired by **CellEcoNet**.  
- Operates on cell embeddings
- Constructs cell-level graphs
- Performs regression on aggregated protein cascade scores

This script is provided for **research transparency** and requires:
- precomputed cell embeddings
- segmentation outputs
- graph construction utilities

---

### `mymodel.py`
Model definitions used by the CellRPPA pipeline.  
Includes:
- regression heads
- lightweight wrapper modules

---

### `processs.py`
Utility script for:
- constructing RPPA pathway scores
- z-scoring protein expression
- defining apoptosis and DDR cascades

Used to generate **ground-truth labels** for training.

---

### `merge_rppa_caseid.py`
Helper script to merge RPPA protein expression data with TCGA case identifiers.  
Ensures correct 1:1 mapping between:
- RPPA samples
- whole-slide images

---

### `rppa2.sh`
Example SLURM submission script for training on an HPC cluster.  
Includes:
- environment setup
- GPU allocation
- training command

Paths are **environment-specific** and must be edited before use.

---
### ' SUS.R'
GO and KEGG analysis.
## Data Requirements

This code assumes access to:
- TCGA-BRCA whole-slide images
- RPPA protein expression data
- pre-extracted image patches or embeddings

All datasets used in the associated study are **public and anonymized**.

---
**Mydataset.py**
This script constructs a slide-level dataset by aligning whole-slide images with precomputed embedding files. Given a CSV containing case identifiers and slide filenames, it locates corresponding .npy embedding files using filename prefixes, filters out samples without available embeddings, and outputs a cleaned dataset with explicit embedding file references. The script enforces patient-level consistency and is intended as a preprocessing step prior to model training or cross-validation.

Key functions

Matches WSI filenames to embedding files using shared prefixes

Removes samples without valid embeddings

Produces a standardized CSV for downstream modeling

**Folds2.py**
Creates the folds for model eval.

## Notes on Reproducibility

- This repository prioritizes **scientific reproducibility**, not turnkey execution.
- Some paths are intentionally left explicit to reflect the original experimental setup.
- Users are expected to adapt paths and infrastructure details to their system.

---

## License

No license has been specified yet.  
If you intend to reuse or extend this code, please contact the authors.

---

## Citation

If you use this code in academic work, please cite the associated manuscript and the PathRosetta framework.


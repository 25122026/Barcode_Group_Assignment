[README.md](https://github.com/user-attachments/files/36559517/README.md)
# Pearson correlation clustering of barcodes

Python script that groups barcodes (referred to as "species" in the code) whose abundance profiles across drug treatments are correlated. Barcodes are clustered by hierarchical clustering on a distance derived from the Pearson correlation coefficient, and the tree is cut at a user-defined distance threshold.

> Associated publication: *Authors, "Title", Journal, Year. DOI: to be completed*

## What the script does

1. **Loading and filtering**: reads a tab-separated table of normalised barcode counts and keeps only barcodes that are present (value > 0) in at least a minimum fraction of the conditions (`seuil_presence_min`, default 0.005, i.e. 0.5 %).
2. **Transformation** (optional): applies `log(x + 1)` to the counts (`appliquer_log`).
3. **Pearson correlation**: computes the correlation matrix between barcodes, then the distance `d = 1 - r`.
4. **Hierarchical clustering**: average linkage (UPGMA) on the distance matrix, then the tree is cut at `d = seuil_cophenet_distance` (default 0.7) to define the groups.
5. **Outputs**: group assignments, group sizes and a dendrogram.

## Input

A tab-separated file (`.csv` with `\t` separator):

| | barcode_1 | barcode_2 | ... |
|---|---|---|---|
| condition_1 | 0 | 12.5 | ... |
| condition_2 | 3.1 | 0 | ... |

- **Rows**: conditions / drug treatments (first column = row names, used as index).
- **Columns**: barcodes.
- **Values**: normalised counts.

The file used in the study is `norm-contro-moy-shortdrug_clean_T.csv` (the `_T` suffix indicates the transposed table, barcodes in columns).

## Output

Written in the folder `dossier_sortie`:

| File | Content |
|---|---|
| `groupes_especes_clusters_pearson.csv` | One row per barcode: `Espece` (barcode name) and `Groupe_Cluster` (group number) |
| `resume_nombre_especes_par_cluster_pearson.csv` | One row per group: `Groupe_Cluster`, `Nombre_Especes` (number of barcodes), `Pourcentage_Total` (share of the barcodes kept after filtering), sorted by decreasing size |
| `dendrogramme_especes_pearson.png` | Dendrogram (300 dpi) with the cut-off shown as a red dashed line; leaf labels are hidden above 100 barcodes |

## Parameters

Edit the `CONFIGURATION` block at the top of the script:

| Variable | Default | Meaning |
|---|---|---|
| `fichier_entree` | `Y:/norm-contro-moy-shortdrug_clean_T.csv` | Path to the input table |
| `dossier_sortie` | `Y:/clusterPEAR` | Output folder (created if missing) |
| `seuil_presence_min` | `0.005` | Minimum fraction of conditions where a barcode must be > 0 |
| `appliquer_log` | `True` | Apply `log(x + 1)` before computing correlations |
| `seuil_cophenet_distance` | `0.7` | Distance at which the tree is cut |

### Choosing the threshold

The cut-off is expressed as a **distance** (`1 - r`), not as a correlation. With average linkage, a threshold of `0.7` creates groups whose members have, on average, a Pearson `r` of about 0.3 or more. To obtain groups with an average `r` of about 0.7, set `seuil_cophenet_distance = 0.3`.

## Requirements

- Python 3.14.2
- numpy, pandas, scipy, matplotlib

```bash
pip install numpy pandas scipy matplotlib
```

## Usage

```bash
clusterHiePEARSON.py
```

Replace `script_name.py` with the name of the script in this repository, after adjusting the paths in the configuration block.

## License

See the `LICENSE` file.



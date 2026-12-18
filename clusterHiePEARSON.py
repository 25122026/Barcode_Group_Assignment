##
## on barcode count file showing drug treatment in fonction of barcodes,
## generate group of barcodes if coefficient of Pearson correletion >0.7 between each.


import os
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import dendrogram, fcluster, linkage
from scipy.spatial.distance import squareform

# ==============================================================================
# 1. CONFIGURATION
# ==============================================================================
fichier_entree = r"Y:/norm-contro-moy-shortdrug_clean_T.csv"
dossier_sortie = r"Y:/clusterPEAR"

seuil_presence_min = 0.005
appliquer_log = True  #  log(x + 1)

seuil_cophenet_distance = (
    0.7  
)

# ==============================================================================
# 2. FILTER  TRANSFORMATION
# ==============================================================================
df = pd.read_csv(fichier_entree, index_col=0, sep="\t")
df_filtre = df.loc[:, (df > 0).mean() >= seuil_presence_min]
noms_especes = df_filtre.columns

# Transformation log1p (log(x+1))
if appliquer_log:
    donnees_analyse = np.log1p(df_filtre)
else:
    donnees_analyse = df_filtre.copy()

# ==============================================================================
# 3. PEARSON
# ==============================================================================
r_pearson = np.corrcoef(donnees_analyse.values.T)
r_pearson = (r_pearson + r_pearson.T) / 2
distance_matrix = 1 - r_pearson
np.fill_diagonal(distance_matrix, 0)
distance_matrix = np.clip(distance_matrix, 0, 2)
condensed_distance = squareform(distance_matrix)

# ==============================================================================
# 4. CLUSTERING
# ==============================================================================
Z = linkage(condensed_distance, method="average")
clusters = fcluster(Z, t=seuil_cophenet_distance, criterion="distance")

df_clusters = pd.DataFrame(
    {"Espece": noms_especes, "Groupe_Cluster": clusters}
).sort_values(by="Groupe_Cluster")

nombre_groupes = df_clusters["Groupe_Cluster"].nunique()

# ==============================================================================
# 5. BARCODES PER CLUSTER
# ==============================================================================
df_resume = (
    df_clusters.groupby("Groupe_Cluster")
    .size()
    .reset_index(name="Nombre_Especes")
)

df_resume.sort_values(by="Nombre_Especes", ascending=False, inplace=True)

df_resume["Pourcentage_Total"] = (
    (df_resume["Nombre_Especes"] / len(noms_especes)) * 100
).round(2)

# ==============================================================================
# 6. FILES and DENDROGRAMME
# ==============================================================================
os.makedirs(dossier_sortie, exist_ok=True)

fichier_groupes_csv = os.path.join(
    dossier_sortie, "groupes_especes_clusters_pearson.csv"
)
df_clusters.to_csv(fichier_groupes_csv, index=False)

fichier_resume_csv = os.path.join(
    dossier_sortie, "resume_nombre_especes_par_cluster_pearson.csv"
)
df_resume.to_csv(fichier_resume_csv, index=False)


print("Génération du dendrogramme...")
plt.figure(figsize=(14, 7))
plt.title(
    f"Dendrogramme des espèces - Pearson (Seuil = {seuil_cophenet_distance})"
)
plt.xlabel("Espèces")
plt.ylabel("Distance (1 - Pearson r)")

dendrogram(
    Z,
    labels=noms_especes,
    leaf_rotation=90,
    leaf_font_size=6,
    color_threshold=seuil_cophenet_distance,
    no_labels=len(noms_especes) > 100,
)

plt.axhline(
    y=seuil_cophenet_distance, color="r", linestyle="--", label="Seuil de coupure"
)
plt.legend()
plt.tight_layout()

fichier_dendrogramme = os.path.join(
    dossier_sortie, "dendrogramme_especes_pearson.png"
)
plt.savefig(fichier_dendrogramme, dpi=300)
plt.close()

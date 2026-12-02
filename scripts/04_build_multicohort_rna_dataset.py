import pandas as pd
import numpy as np
from pathlib import Path
import warnings
import time

warnings.simplefilter(action='ignore', category=FutureWarning)
warnings.simplefilter(action='ignore', category=RuntimeWarning)

print("--- 04 : MÉGA-FUSION MULTICOHORTE SÉCURISÉE (GSE + CBIOPORTAL) ---")
temps_global_debut = time.time()

# =========================
# 1. CHEMINS ABSOLUS
# =========================
ROOT = Path(__file__).resolve().parents[1]
DATA_PROCESSED = ROOT / "data_processed"

FICHIER_RNA_91061 = DATA_PROCESSED / "2_BULK_RNA_expression_GSE91061_symboles.csv"
FICHIER_RNA_78220 = DATA_PROCESSED / "2_BULK_RNA_expression_GSE78220_nettoyee.csv"
FICHIER_CLINIQUE = DATA_PROCESSED / "1_CLINIQUE_MULTICOHORTE_nettoyee.csv"

FICHIERS_CBIO = {
    "CBIO_GIDE": DATA_PROCESSED / "15_CBIO_GIDE_2019_clean.csv",
    "CBIO_UCLA": DATA_PROCESSED / "15_CBIO_UCLA_2016_clean.csv",
    "CBIO_DFCI": DATA_PROCESSED / "15_CBIO_DFCI_2019_clean.csv",
    "CBIO_LIU": DATA_PROCESSED / "15_CBIO_LIU_2019_clean.csv",
}

FICHIER_SORTIE_ML = DATA_PROCESSED / "3_DATASET_RNA_MULTICOHORTE_ML_READY.csv"


# =========================
# 2. FONCTION DE NORMALISATION OPTIMISÉE
# =========================
def normalize_to_zscore(df, nom_dataset):
    t0 = time.time()
    print(f"  [{nom_dataset}] Identification des gènes...")
    gene_cols = [c for c in df.columns if
                 c not in ["patient_id", "sample_id", "study", "response", "response_binary", "survival_event"]]

    print(f"  [{nom_dataset}] Nettoyage des infinis sur {len(gene_cols)} gènes...")
    df[gene_cols] = df[gene_cols].replace([np.inf, -np.inf], np.nan).fillna(0)

    print(f"  [{nom_dataset}] Calcul vectorisé du Z-Score (rapide)...")
    # Optimisation mathématique pure (100x plus rapide que .apply)
    means = df[gene_cols].mean(axis=0)
    stds = df[gene_cols].std(axis=0, ddof=0).replace(0, 1)  # Remplacer std de 0 par 1 pour éviter div/0
    df[gene_cols] = (df[gene_cols] - means) / stds

    print(f"  [{nom_dataset}] Sécurité : colmatage des NaN...")
    df[gene_cols] = df[gene_cols].fillna(0)

    t1 = time.time()
    print(f"  [{nom_dataset}] ✓ Terminé en {t1 - t0:.1f} secondes.\n")
    return df


# =========================
# 3. PRÉPARATION GSE
# =========================
print(">> ÉTAPE 1 : TRAITEMENT DES COHORTES GSE")
df_91061 = pd.read_csv(FICHIER_RNA_91061)
df_91061 = normalize_to_zscore(df_91061, "GSE91061")
df_91061["study"] = "GSE91061"
df_91061["sample_id"] = df_91061["patient_id"].astype(str).str.strip().str.replace('"', '', regex=False)

df_78220 = pd.read_csv(FICHIER_RNA_78220)
df_78220 = normalize_to_zscore(df_78220, "GSE78220")
df_78220["study"] = "GSE78220"
df_78220["sample_id"] = df_78220["patient_id"].astype(str).str.strip().str.replace('"', '', regex=False)

print("  -> Ajout de la clinique Multicohorte...")
df_clin = pd.read_csv(FICHIER_CLINIQUE)
df_clin["patient_id"] = df_clin["patient_id"].astype(str).str.strip().str.replace('"', '', regex=False)

df_gse = pd.concat([df_91061, df_78220], ignore_index=True)
df_gse = pd.merge(df_gse, df_clin, on=["patient_id", "study"], how="inner")
df_gse = df_gse.dropna(subset=["survival_event"])
df_gse["response_binary"] = df_gse["survival_event"].astype(int)
print(f"  ✓ Cohortes GSE prêtes : {df_gse.shape[0]} patients.\n")

# =========================
# 4. PRÉPARATION CBIOPORTAL
# =========================
print(">> ÉTAPE 2 : CHARGEMENT DES COHORTES CBIOPORTAL (Déjà en Z-Score)")
cbio_dfs = []
for nom, chemin in FICHIERS_CBIO.items():
    if chemin.exists():
        t0 = time.time()
        df_temp = pd.read_csv(chemin, low_memory=False)
        df_temp = df_temp.dropna(subset=["response_binary"])
        df_temp["response_binary"] = df_temp["response_binary"].astype(int)
        cbio_dfs.append(df_temp)
        t1 = time.time()
        print(f"  ✓ {nom} chargé : {df_temp.shape[0]} patients ({t1 - t0:.1f} sec)")

df_cbio = pd.concat(cbio_dfs, ignore_index=True)
print(f"  ✓ Total cBioPortal prêt : {df_cbio.shape[0]} patients.\n")

# =========================
# 5. GÈNES COMMUNS
# =========================
print(">> ÉTAPE 3 : INTERSECTION DES GÈNES")
genes_gse = set([c for c in df_gse.columns if
                 c not in ["patient_id", "sample_id", "study", "response", "response_binary", "survival_event"]])
genes_cbio = set([c for c in df_cbio.columns if
                  c not in ["patient_id", "sample_id", "study", "response", "response_binary", "survival_event",
                            "treatment", "expression_format", "dataset_role"]])

genes_communs = sorted(list(genes_gse & genes_cbio))
print(f"  ✓ Nombre de gènes conservés (communs à tous) : {len(genes_communs)}\n")

# =========================
# 6. MÉGA-FUSION
# =========================
print(">> ÉTAPE 4 : MÉGA-FUSION FINALE")
colonnes_finales = ["sample_id", "study", "response_binary"] + genes_communs

print("  -> Découpage et assemblage...")
df_gse_final = df_gse[colonnes_finales].copy()
df_cbio_final = df_cbio[colonnes_finales].copy()

df_mega_fusion = pd.concat([df_gse_final, df_cbio_final], ignore_index=True)

print("  -> Filet de sécurité (Colmatage des NaN finaux)...")
df_mega_fusion = df_mega_fusion.fillna(0)

print(f"  -> Sauvegarde du fichier lourd ({FICHIER_SORTIE_ML.name})...")
df_mega_fusion.to_csv(FICHIER_SORTIE_ML, index=False)

temps_global_fin = time.time()
print(f"\n✅ MÉGA-FUSION TERMINÉE EN {temps_global_fin - temps_global_debut:.1f} SECONDES !")
print(f"Dimensions finales (Patients, Colonnes) : {df_mega_fusion.shape}")
print("\nRépartition finale des patients :")
print(df_mega_fusion["study"].value_counts())
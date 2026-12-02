from pathlib import Path
import pandas as pd
import numpy as np
import time
import warnings

warnings.simplefilter(action='ignore', category=FutureWarning)
warnings.simplefilter(action='ignore', category=RuntimeWarning)

print("--- 19 : FUSION PSEUDO-BULK SINGLE-CELL ML-READY (CORRIGÉE & BAVARDE) ---")
temps_global_debut = time.time()

# -----------------------------
# CHEMINS
# -----------------------------
# Sécurisation du chemin absolu pour éviter les erreurs FileNotFoundError
ROOT = Path(__file__).resolve().parents[1]
DATA_PROCESSED = ROOT / "data_processed"

MAIN_ML_FILE = DATA_PROCESSED / "3_DATASET_RNA_MULTICOHORTE_ML_READY.csv"
MENDELEY_FILE = DATA_PROCESSED / "17_MENDELEY_RNA_PSEUDOBULK_LOGCPM.csv"
GSE_EXPR_FILE = DATA_PROCESSED / "18_GSE120575_PSEUDOBULK_TPM_READY.csv"

OUT_FUSION = DATA_PROCESSED / "19_SINGLE_CELL_PSEUDOBULK_ML_READY_FULL.csv"


def normalize_sample_id(value):
    if pd.isna(value):
        return None
    return str(value).strip().replace(" ", "_")


def apply_zscore(df, gene_cols, dataset_name):
    """Applique un Z-Score robuste par gène avec suivi du temps."""
    t0 = time.time()
    print(f"  [{dataset_name}] Nettoyage des infinis sur {len(gene_cols)} gènes...")
    df[gene_cols] = df[gene_cols].replace([np.inf, -np.inf], np.nan).fillna(0)

    print(f"  [{dataset_name}] Calcul vectorisé du Z-Score (rapide)...")
    means = df[gene_cols].mean(axis=0)
    stds = df[gene_cols].std(axis=0, ddof=0).replace(0, 1)  # Remplace std 0 par 1 pour éviter div/0
    df[gene_cols] = (df[gene_cols] - means) / stds

    print(f"  [{dataset_name}] Colmatage final des NaN...")
    df[gene_cols] = df[gene_cols].fillna(0)
    t1 = time.time()
    print(f"  [{dataset_name}] ✓ Z-Score terminé en {t1 - t0:.2f} sec.\n")
    return df


def main():
    print(">> ÉTAPE 1 : LECTURE DE L'ALIGNEMENT (DATASET PRINCIPAL)")
    df_main = pd.read_csv(MAIN_ML_FILE, nrows=0)
    # On gère le fait que 'biopsy_time' puisse ne plus y être suite au dernier nettoyage
    metadata_cols_main = ["patient_id", "study", "response", "survival_event", "response_binary", "biopsy_time"]
    main_genes = [c for c in df_main.columns if c not in metadata_cols_main]
    print(f"  ✓ {len(main_genes)} gènes identifiés dans le dataset Bulk.\n")

    print(">> ÉTAPE 2 : CHARGEMENT ET PRÉPARATION MENDELEY")
    t0_mend = time.time()
    df_mendeley = pd.read_csv(MENDELEY_FILE)
    df_mendeley['sample_id'] = df_mendeley['sample_id'].apply(normalize_sample_id)
    df_mendeley['dataset_source'] = 'MENDELEY'

    metadata_cols_mendeley = ['study', 'sample_id', 'patient_id', 'response', 'response_binary', 'n_cells',
                              'expression_format', 'dataset_role', 'dataset_source']
    gene_cols_mendeley = [c for c in df_mendeley.columns if c not in metadata_cols_mendeley]
    print(
        f"  -> {df_mendeley.shape[0]} patients et {len(gene_cols_mendeley)} gènes chargés ({time.time() - t0_mend:.2f} sec).")

    # Alignement Z-Score pour Mendeley
    df_mendeley = apply_zscore(df_mendeley, gene_cols_mendeley, "MENDELEY")

    print(">> ÉTAPE 3 : CHARGEMENT ET PRÉPARATION GSE120575")
    t0_gse = time.time()
    df_gse = pd.read_csv(GSE_EXPR_FILE)
    df_gse['sample_id'] = df_gse['sample_id'].apply(normalize_sample_id)
    df_gse['dataset_source'] = 'GSE120575'

    metadata_cols_gse = ['sample_id', 'patient_id', 'response', 'response_binary', 'dataset_role', 'notes',
                         'dataset_source']
    gene_cols_gse = [c for c in df_gse.columns if c not in metadata_cols_gse]
    print(
        f"  -> {df_gse.shape[0]} patients et {len(gene_cols_gse)} gènes chargés en TPM brut ({time.time() - t0_gse:.2f} sec).")

    print("  [GSE120575] Application Log2(TPM + 1)...")
    df_gse[gene_cols_gse] = np.log2(df_gse[gene_cols_gse].fillna(0) + 1)
    df_gse = apply_zscore(df_gse, gene_cols_gse, "GSE120575")

    print(">> ÉTAPE 4 : INTERSECTION ET MÉGA-FUSION SINGLE-CELL")
    common_genes = sorted(list(set(gene_cols_mendeley) & set(gene_cols_gse) & set(main_genes)))
    print(f"  ✓ {len(common_genes)} gènes communs trouvés entre les 3 sources.")

    metadata_to_keep = ['sample_id', 'response', 'response_binary', 'dataset_source']
    meta_mendeley = [c for c in metadata_to_keep if c in df_mendeley.columns]
    meta_gse = [c for c in metadata_to_keep if c in df_gse.columns]

    print("  -> Découpage et assemblage final...")
    df_mendeley_sel = df_mendeley[meta_mendeley + common_genes].copy()
    df_gse_sel = df_gse[meta_gse + common_genes].copy()

    df_fusion = pd.concat([df_mendeley_sel, df_gse_sel], axis=0, ignore_index=True)
    df_fusion['response_binary'] = pd.to_numeric(df_fusion['response_binary'], errors='coerce')

    print(f"  -> Sauvegarde du fichier lourd ({OUT_FUSION.name})...")
    df_fusion.to_csv(OUT_FUSION, index=False)

    temps_global_fin = time.time()
    print(f"\n✅ FUSION SINGLE-CELL TERMINÉE EN {temps_global_fin - temps_global_debut:.1f} SECONDES !")
    print(
        f"Dimensions finales : {df_fusion.shape[0]} patients, {df_fusion.shape[1]} colonnes (dont {len(common_genes)} gènes).")


if __name__ == "__main__":
    main()
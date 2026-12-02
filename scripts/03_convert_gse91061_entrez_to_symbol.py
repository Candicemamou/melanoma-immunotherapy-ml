import pandas as pd
from pathlib import Path
import warnings

# Ignorer les futurs warnings de pandas sur les groupby
warnings.simplefilter(action='ignore', category=FutureWarning)

print("--- 03 : CONVERSION GSE91061 : ENTREZ ID -> GENE SYMBOL ---")

# =========================
# 1. CHEMINS ABSOLUS (CORRIGÉS)
# =========================
ROOT = Path(__file__).resolve().parents[1]
FICHIER_RNA = ROOT / "data_processed" / "2_BULK_RNA_expression_GSE91061_nettoyee.csv"

# NOUVEAU CHEMIN VERS L'ARCHIVE GZIP OFFICIELLE
FICHIER_MAPPING = ROOT / "data_raw" / "9606.protein.aliases.v12.0.txt.gz"
FICHIER_SORTIE = ROOT / "data_processed" / "2_BULK_RNA_expression_GSE91061_symboles.csv"

# =========================
# 2. CHARGEMENT RNA GSE91061
# =========================
print("Lecture du fichier RNA GSE91061...")
if not FICHIER_RNA.exists():
    raise FileNotFoundError(f"Fichier introuvable : {FICHIER_RNA}")

df_rna = pd.read_csv(FICHIER_RNA)
print("Dimensions RNA initiales :", df_rna.shape)

df_rna["patient_id"] = df_rna["patient_id"].astype(str).str.strip()
gene_cols = [col for col in df_rna.columns if col != "patient_id"]
df_rna.columns = df_rna.columns.astype(str)
gene_cols = [str(col) for col in gene_cols]

# =========================
# 3. CHARGEMENT MAPPING STRING
# =========================
print("Lecture du fichier de mapping STRING compressé...")
if not FICHIER_MAPPING.exists():
    raise FileNotFoundError(f"Fichier introuvable. Place l'archive ici : {FICHIER_MAPPING}")

# AJOUT DE LA LECTURE NATIVE GZIP
mapping = pd.read_csv(FICHIER_MAPPING, sep="\t", compression="gzip", low_memory=False)

# =========================
# 4. EXTRACTION ENTREZ -> PROTEIN STRING
# =========================
mapping_entrez = mapping[mapping["source"] == "Ensembl_HGNC_entrez_id"].copy()
mapping_entrez = mapping_entrez[["alias", "#string_protein_id"]].rename(columns={"alias": "entrez_id"})
mapping_entrez["entrez_id"] = mapping_entrez["entrez_id"].astype(str)

# =========================
# 5. EXTRACTION PROTEIN -> GENE SYMBOL
# =========================
mapping_symbol = mapping[mapping["source"] == "Ensembl_HGNC"].copy()
mapping_symbol = mapping_symbol[["#string_protein_id", "alias"]].rename(columns={"alias": "gene_symbol"})

# =========================
# 6. FUSION DES DEUX MAPPINGS
# =========================
mapping_final = mapping_entrez.merge(mapping_symbol, on="#string_protein_id", how="inner")
mapping_final = mapping_final[["entrez_id", "gene_symbol"]].drop_duplicates()
dict_mapping = dict(zip(mapping_final["entrez_id"], mapping_final["gene_symbol"]))

# =========================
# 7. RENOMMAGE DES COLONNES RNA
# =========================
rename_dict = {col: dict_mapping[col] for col in gene_cols if col in dict_mapping}
print("Nombre de gènes renommés :", len(rename_dict))

df_rna_renamed = df_rna.rename(columns=rename_dict)
colonnes_converties = ["patient_id"] + list(rename_dict.values())
df_rna_renamed = df_rna_renamed[colonnes_converties]

# =========================
# 8. GÉRER LES DOUBLONS
# =========================
print("Suppression / moyenne des doublons de noms de gènes...")
patient_ids = df_rna_renamed["patient_id"]
genes_only = df_rna_renamed.drop(columns=["patient_id"])
genes_only = genes_only.groupby(genes_only.columns, axis=1).mean()

df_final = pd.concat([patient_ids, genes_only], axis=1)

# =========================
# 9. SAUVEGARDE
# =========================
df_final.to_csv(FICHIER_SORTIE, index=False)
print(f"✅ Fichier converti avec succès : {FICHIER_SORTIE}")
print("Dimensions finales :", df_final.shape)
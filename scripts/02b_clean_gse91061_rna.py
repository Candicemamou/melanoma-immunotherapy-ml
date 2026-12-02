import pandas as pd
from pathlib import Path

print("--- 02b : EXTRACTION DE LA MATRICE GSE91061 (VRAIES DONNÉES) ---")

# =========================
# CHEMINS
# =========================
ROOT = Path(__file__).resolve().parents[1]
META_FILE = ROOT / "data_raw" / "2_BULK_RNA_metadata_GSE91061_brut.txt"
EXPR_FILE = ROOT / "data_raw" / "GSE91061_BMS038109Sample.hg19KnownGene.fpkm.csv.gz"
OUTPUT_FILE = ROOT / "data_processed" / "2_BULK_RNA_expression_GSE91061_nettoyee.csv"


def main():
    if not EXPR_FILE.exists():
        raise FileNotFoundError(f"\n❌ ERREUR : Le fichier d'expression est introuvable.\n"
                                f"Veuillez télécharger '{EXPR_FILE.name}' sur GEO (section Supplementary files)\n"
                                f"et le placer dans le dossier 'data_raw/'.")

    print("1. Récupération du mapping (GSM -> Patient) depuis le fichier metadata...")
    sample_titles = []
    sample_gsms = []
    with open(META_FILE, 'r', encoding='utf-8') as f:
        for line in f:
            if line.startswith("!Sample_title"):
                sample_titles = [x.strip().replace('"', '') for x in line.strip().split("\t")[1:]]
            elif line.startswith("!Sample_geo_accession"):
                sample_gsms = [x.strip().replace('"', '') for x in line.strip().split("\t")[1:]]

    # Création du dictionnaire de traduction (ex: GSM2420259 -> Pt1_Pre_AD101148-6)
    mapping = dict(zip(sample_gsms, sample_titles))

    print("2. Chargement des vraies données d'expression (FPKM)...")
    # Chargement direct du fichier compressé (les colonnes sont les GSM, les lignes les gènes)
    df_expr = pd.read_csv(EXPR_FILE)

    # La première colonne contient le nom des gènes
    gene_col = df_expr.columns[0]
    df_expr.set_index(gene_col, inplace=True)

    print("3. Transposition et renommage des patients...")
    df_t = df_expr.T

    # Traduire les IDs techniques en vrais noms de patients via le dictionnaire
    df_t.rename(index=mapping, inplace=True)

    # Transformer l'index en une vraie colonne 'patient_id'
    df_t.reset_index(inplace=True)
    df_t.rename(columns={"index": "patient_id"}, inplace=True)

    # Sauvegarde
    OUTPUT_FILE.parent.mkdir(exist_ok=True)
    df_t.to_csv(OUTPUT_FILE, index=False)

    print(f"✅ Vrai fichier d'expression généré avec succès : {OUTPUT_FILE}")
    print(f"Dimensions : {df_t.shape}")  # Là, tu devrais voir des milliers de colonnes !


if __name__ == "__main__":
    main()
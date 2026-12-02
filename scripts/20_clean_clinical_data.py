import pandas as pd
import numpy as np

# -----------------------------
# CONFIG
# -----------------------------
INPUT_FILE = "data_processed/1_CLINIQUE_MULTICOHORTE_nettoyee.csv"
OUTPUT_FILE = "data_processed/1_CLINIQUE_MULTICOHORTE_NETTOYEE_FINAL.csv"

# Dictionnaires de nettoyage
TREATMENT_MAPPING = {
    'MK3475': 'Pembrolizumab',
    'MK 3475': 'Pembrolizumab',
    'Pembro': 'Pembrolizumab',
    'pembrolizumab': 'Pembrolizumab',
    'Nivo': 'Nivolumab',
    'nivolumab': 'Nivolumab'
}

HEADER_CORRECTIONS = {
    'POAR_COMBINED_CTLA_PD1': 'POST_COMBINED_CTLA_PD1'
}

HISTOLOGY_MAPPING = {
    'not classified': 'Unknown',
    'NOS': 'Unknown',
    'NA': 'Unknown'
}

BIOPSY_MAPPING = {
    'stomach': 'liver/visceral'
}

# -----------------------------
# SCRIPT DE NETTOYAGE
# -----------------------------
def main():
    # Chargement
    df = pd.read_csv(INPUT_FILE)

    # 1. Correction des en-têtes
    df.rename(columns=HEADER_CORRECTIONS, inplace=True)

    # 2. Standardisation des traitements (utilise replace pour les dictionnaires)
    if 'IO_THERAPY' in df.columns:
        # On enlève les espaces inutiles avant le remplacement
        df['IO_THERAPY'] = df['IO_THERAPY'].astype(str).str.strip().replace(TREATMENT_MAPPING)

    # 3. Correction histologie AVANT l'harmonisation globale des NA
    if 'HISTOLOGY' in df.columns:
        df['HISTOLOGY'] = df['HISTOLOGY'].astype(str).str.strip().replace(HISTOLOGY_MAPPING)

    # 4. Correction biopsies
    if 'BIOPSY_SITE_CATEG' in df.columns:
        df['BIOPSY_SITE_CATEG'] = df['BIOPSY_SITE_CATEG'].astype(str).str.strip().replace(BIOPSY_MAPPING)

    # 5. Standardisation stéroïdes
    if 'STEROIDS_GT_10MG_DAILY' in df.columns:
        df['STEROIDS_GT_10MG_DAILY'] = df['STEROIDS_GT_10MG_DAILY'].astype(str).str.strip().replace({'no': 'No'})
        df['STEROIDS_GT_10MG_DAILY'] = df['STEROIDS_GT_10MG_DAILY'].str.split(',').str[0]

    # 6. Harmonisation des valeurs manquantes (En tout dernier)
    # On remplace les chaînes vides, les 'nan' textuels et les 'Unknown' par un vrai NaN numpy/pandas
    df = df.replace(['NA', 'Unknown', '', 'nan', 'None'], np.nan)

    # 7. Sauvegarde
    df.to_csv(OUTPUT_FILE, index=False)
    print(f"✅ Nettoyage terminé. Fichier propre : {OUTPUT_FILE}")

if __name__ == "__main__":
    main()
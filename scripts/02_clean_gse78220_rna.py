import pandas as pd
from pathlib import Path

print("--- 02 : NETTOYAGE RNA GSE78220 ---")

# =========================
# CHEMINS ABSOLUS (CORRIGÉS)
# =========================
ROOT = Path(__file__).resolve().parents[1]
INPUT_FILE = ROOT / "data_raw" / "2_BULK_RNA_expression_GSE78220_brut.xlsx"
OUTPUT_FILE = ROOT / "data_processed" / "2_BULK_RNA_expression_GSE78220_nettoyee.csv"

def main():
    if not INPUT_FILE.exists():
        raise FileNotFoundError(f"❌ ERREUR : Le fichier brut est introuvable ici : {INPUT_FILE}")

    print("1. Lecture du fichier Excel (FPKM)...")
    # Lire la feuille "FPKM"
    df = pd.read_excel(INPUT_FILE, sheet_name="FPKM")
    print("Dimensions brutes :", df.shape)

    print("2. Formatage de la matrice...")
    # Mettre les gènes en index
    if "Gene" in df.columns:
        df = df.set_index("Gene")
    elif df.columns[0] == "Unnamed: 0":
        df = df.rename(columns={"Unnamed: 0": "Gene"}).set_index("Gene")

    # Transposer : patients en lignes, gènes en colonnes
    df = df.T

    # Remettre patient_id comme colonne
    df.reset_index(inplace=True)
    df.rename(columns={"index": "patient_id"}, inplace=True)

    print("3. Nettoyage des noms...")
    # Nettoyer les IDs patients : Pt1.baseline -> Pt1
    df["patient_id"] = (
        df["patient_id"]
        .astype(str)
        .str.replace(".baseline", "", regex=False)
        .str.replace(".OnTx", "", regex=False)
        .str.strip()
    )

    # Nettoyer les noms de colonnes
    df.columns = df.columns.astype(str).str.strip()

    print("4. Sauvegarde dans le bon dossier...")
    # Créer le dossier data_processed s'il n'existe pas, et sauvegarder
    OUTPUT_FILE.parent.mkdir(exist_ok=True)
    df.to_csv(OUTPUT_FILE, index=False)

    print(f"✅ Fichier nettoyé et rangé avec succès : {OUTPUT_FILE}")
    print("Dimensions finales :", df.shape)

if __name__ == "__main__":
    main()
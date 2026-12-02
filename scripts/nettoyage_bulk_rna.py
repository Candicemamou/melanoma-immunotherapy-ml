import pandas as pd
from pathlib import Path

# Création du chemin absolu qui pointe vers la racine du projet
ROOT = Path(__file__).resolve().parents[1]
fichier = ROOT / "data_processed" / "3_DATASET_RNA_MULTICOHORTE_ML_READY.csv"

# Chargement
df = pd.read_csv(fichier, low_memory=False)

# Suppression de l'intrus s'il est présent
if "biopsy_time" in df.columns:
    df = df.drop(columns=["biopsy_time"])
    print("Faux gène 'biopsy_time' supprimé avec succès !")

# Sauvegarde
df.to_csv(fichier, index=False)
print(f"Dimensions vraiment finales : {df.shape}")
print("LE DATASET EST PRÊT À ÊTRE ENVOYÉ ! 🚀")
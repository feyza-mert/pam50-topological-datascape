import pandas as pd
import numpy as np

print("--- 1. Chargement de la table nettoyée existante ---")
input_file = "pam50_final_for_umap_datascape.tsv"
final_data = pd.read_csv(input_file, sep="\t")

print(f"Fichier chargé avec succès : {input_file}")
print(f"Dimensions : {final_data.shape}")

# --- 2. Dictionnaire d'annotation des 50 gènes par famille biologique ---
pam50_families = {
    # Voie des récepteurs hormonaux / Signalisation luminale
    "ESR1": "Hormone_Receptor", "PGR": "Hormone_Receptor", 
    "FOXA1": "Hormone_Receptor", "GATA3": "Hormone_Receptor", 
    "BCL2": "Hormone_Receptor", "MLPH": "Hormone_Receptor", 
    "MAPT": "Hormone_Receptor", "GPR160": "Hormone_Receptor", 
    "SFRP1": "Hormone_Receptor", "NAT1": "Hormone_Receptor", 
    "SLC39A6": "Hormone_Receptor", "TMEM45B": "Hormone_Receptor",
    
    # Prolifération cellulaire et cycle cellulaire (Mitose)
    "MKI67": "Proliferation", "CCNB1": "Proliferation", 
    "CCNE1": "Proliferation", "CDC20": "Proliferation", 
    "CDC6": "Proliferation", "CENPF": "Proliferation", 
    "CEP55": "Proliferation", "KIF2C": "Proliferation", 
    "MELK": "Proliferation", "NDC80": "Proliferation", 
    "NUF2": "Proliferation", "ORC6": "Proliferation", 
    "PTTG1": "Proliferation", "RRM2": "Proliferation", 
    "TYMS": "Proliferation", "UBE2C": "Proliferation", 
    "UBE2T": "Proliferation", "BIRC5": "Proliferation", 
    "EXO1": "Proliferation", "ANLN": "Proliferation",
    "BAG1": "Proliferation", "BLVRA": "Proliferation",
    "CXXC5": "Proliferation", "MIA": "Proliferation",
    "MMP11": "Proliferation", "MYBL2": "Proliferation",
    "MYC": "Proliferation", "PHGDH": "Proliferation",
    "ACTR3B": "Proliferation",
    
    # Voie HER2 et récepteurs tyrosine kinases (RTK)
    "ERBB2": "HER2_RTK", "GRB7": "HER2_RTK", 
    "FGFR4": "HER2_RTK", "EGFR": "HER2_RTK",
    
    # Kératines basales et marqueurs myoépithéliaux
    "KRT5": "Basal_Keratin", "KRT14": "Basal_Keratin", 
    "KRT17": "Basal_Keratin", "CDH3": "Basal_Keratin", 
    "FOXC1": "Basal_Keratin"
}

print("\n--- 3. Calcul des scores moyens par famille biologique ---")
for family_name in set(pam50_families.values()):
    genes_in_family = [g for g, fam in pam50_families.items() if fam == family_name and g in final_data.columns]
    if genes_in_family:
        final_data[f"Score_{family_name}"] = final_data[genes_in_family].mean(axis=1)
        print(f" -> Score calculé pour la famille : {family_name} ({len(genes_in_family)} gènes trouvés)")

# --- 4. Sauvegarde du fichier enrichi ---
output_enriched = "pam50_with_functional_scores.tsv"
final_data.to_csv(output_enriched, sep="\t", index=False)

print(f"\nSuccès ! Fichier enrichi généré : '{output_enriched}'")
print(f"Nouvelles colonnes de scores ajoutées : {[c for c in final_data.columns if c.startswith('Score_')]}")
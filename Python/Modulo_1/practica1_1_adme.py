import os
import csv
import numpy as np
from rdkit import Chem
from rdkit.Chem import Descriptors, rdFingerprintGenerator, DataStructs

# Ruta absoluta de la carpeta donde está guardado este archivo .py
CARPETA_ACTUAL = os.path.dirname(os.path.abspath(__file__))

# 1. Biblioteca de fármacos (Nombre, Diana, SMILES)
farmacos = [
    ("Aspirina", "COX-1/2", "CC(=O)OC1=CC=CC=C1C(=O)O"),
    ("Donepezilo", "AChE (Enzima)", "COC1=C(C=C2C(=C1)CC(C2=O)CC3CCN(CC3)CC4=CC=CC=C4)OC"),
    ("Imatinib", "BCR-ABL1 (Quinasa)", "CC1=C(C=C(C=C1)NC(=O)C2=CC=C(C=C2)CN3CCN(CC3)C)NC4=NC=CC(=N4)C5=CN=CC=C5"),
    ("Nirmatrelvir", "Mpro SARS-CoV-2", "CC1(C2C1C(N(C2)C(=O)C(C(C)(C)C)NC(=O)C(F)(F)F)C(=O)NC(CC3CCNC3=O)C#N)C"),
    ("Oseltamivir", "Neuraminidasa", "CCOC(=O)C1=CC(OC(CC)CC)C(NC(=O)C)C(N)C1"),
    ("Atorvastatina", "HMG-CoA Reductasa", "CC(C)C1=C(C(=C(N1CCC(CC(CC(=O)O)O)O)C2=CC=C(C=C2)F)C3=CC=CC=C3)C(=O)NC4=CC=CC=C4")
]

# Generador moderno de Morgan Fingerprints (ECFP4: radio=2, 2048 bits)
mfpgen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)

fps = []
resultados_adme = []

print(f"{'Fármaco':<15} | {'MW (Da)':<8} | {'LogP':<6} | {'HBD':<4} | {'HBA':<4} | {'TPSA':<6} | {'Violaciones Lipinski'}")
print("-" * 78)

for nombre, diana, smi in farmacos:
    mol = Chem.MolFromSmiles(smi)
    
    # Descriptores fisicoquímicos
    mw = Descriptors.MolWt(mol)
    logp = Descriptors.MolLogP(mol)
    hbd = Descriptors.NumHDonors(mol)
    hba = Descriptors.NumHAcceptors(mol)
    tpsa = Descriptors.TPSA(mol)
    rot_bonds = Descriptors.NumRotatableBonds(mol)
    
    # Evaluación Regla de los 5 de Lipinski
    violaciones = 0
    if mw > 500: violaciones += 1
    if logp > 5: violaciones += 1
    if hbd > 5: violaciones += 1
    if hba > 10: violaciones += 1
    
    resultados_adme.append([nombre, diana, round(mw, 2), round(logp, 2), hbd, hba, round(tpsa, 2), rot_bonds, violaciones])
    print(f"{nombre:<15} | {mw:<8.2f} | {logp:<6.2f} | {hbd:<4d} | {hba:<4d} | {tpsa:<6.2f} | {violaciones}")
    
    # Calcular huella dactilar de Morgan
    fps.append(mfpgen.GetFingerprint(mol))

# 2. Calcular Matriz Simétrica de Similitud de Tanimoto
n = len(fps)
matriz_tanimoto = np.zeros((n, n))
for i in range(n):
    for j in range(n):
        matriz_tanimoto[i, j] = DataStructs.TanimotoSimilarity(fps[i], fps[j])

# 3. Exportar resultados a CSV para análisis en MATLAB

with open(os.path.join(CARPETA_ACTUAL, "auditoria_adme.csv"), "w", newline="", encoding="utf-8") as f:
    writer = csv.writer(f)
    writer.writerow(["Farmaco", "Diana", "MW", "LogP", "HBD", "HBA", "TPSA", "RotBonds", "Violaciones_Lipinski"])
    writer.writerows(resultados_adme)

np.savetxt(os.path.join(CARPETA_ACTUAL, "matriz_tanimoto.csv"), matriz_tanimoto, delimiter=",", fmt="%.4f")
print("\nArchivos 'auditoria_adme.csv' y 'matriz_tanimoto.csv' exportados con éxito.")
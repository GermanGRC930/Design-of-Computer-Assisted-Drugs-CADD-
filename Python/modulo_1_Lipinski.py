## Auditar propiedades farmacocinéticas (Lipinski y Veber)

# Bloque 1: Carga de (importar herramientas y traducir el fármaco de texto a molécula).

import os 
from rdkit import Chem # Importación del módulo principal de RDKit para química computacional y quimioinformática
from rdkit.Chem import Descriptors # Submódulo para cuantificar características moleculares

# Definir el nombre y el código SMILES del Donepezilo (Fármaco para el Alzheimer)
nombre_farmaco = "Donepezilo"
smiles_farmaco = "COC1=C(C=C2C(=C1)CC(C2=O)CC3CCN(CC3)CC4=CC=CC=C4)OC"

# Traducción del texto SMILES a un objeto químico en memoria
molecula = Chem.MolFromSmiles (smiles_farmaco)

# Verificación de que la molécula se haya cargado correctamente
print ("Fármaco cargado:",nombre_farmaco)
print ("¿Objeto valido?:",molecula is not None)

# Bloque 2: Cálculo de descriptores
mw = Descriptors.MolWt(molecula)
logp = Descriptors.MolLogP(molecula)
hbd = Descriptors.NumHDonors(molecula)
hba = Descriptors.NumHAcceptors(molecula)
tpsa = Descriptors.TPSA(molecula)
rot_bons = Descriptors.NumRotatableBonds(molecula)

print ("\n--- Resultados fisicoquimicos ---")
print (f"Peso molecular (MW): {mw:.2f} Da")
print (f"LogP: {logp:.2f}")
print(f"Donadores de H (HBD): {hbd}")
print (f"Aceptores de H (HBA): {hba}")
print (f"TPSA: {tpsa:.2f} Å²")
print (f"Enlaces rotables: {rot_bons}")
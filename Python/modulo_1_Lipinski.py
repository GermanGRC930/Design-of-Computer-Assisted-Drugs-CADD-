## Auditar propiedades farmacocinéticas (Lipinski y Veber)

# Bloque 1: Carga de (importar herramientas y traducir el fármaco de texto a molécula).

import os 
from rdkit import Chem # Importación del módulo principal de RDKit para química computacional y quimioinformática, interpreta las cadenas de texto SMILES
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
mw = Descriptors.MolWt(molecula) # Suma las masas atómicas de todos los átomos de la molécula
logp = Descriptors.MolLogP(molecula) # Calcula el Log P teórico 
hbd = Descriptors.NumHDonors(molecula) # Cuenta cuantos grupos pueden donar un puente de hidrógeno
hba = Descriptors.NumHAcceptors(molecula) # Cuenta cuantos grupos pueden aceptar
tpsa = Descriptors.TPSA(molecula) # Calcula el área superficial total topológica
rot_bonds = Descriptors.NumRotatableBonds(molecula) # Cuenta los enlaces simples que pueden girar libremente fuera de los anillos

print ("\n--- Resultados fisicoquimicos ---")
print (f"Peso molecular (MW): {mw:.2f} Da")
print (f"LogP: {logp:.2f}")
print(f"Donadores de H (HBD): {hbd}")
print (f"Aceptores de H (HBA): {hba}")
print (f"TPSA: {tpsa:.2f} Å²")
print (f"Enlaces rotables: {rot_bonds}")

# Bloque 3: Evaluación lógica (Filtro automatizado de Lipinski y Veber)
violaciones_lipinski = 0 # Se crea una variable acumuladora iniciada en 0, es un controlador de faltas
# Se crean if independientes para que el programa revise TODAS las condiciones una por una
if mw > 500:
    violaciones_lipinski += 1
if logp > 5:
    violaciones_lipinski += 1
if hbd > 5:
    violaciones_lipinski += 1
if hba > 10:
    violaciones_lipinski += 1
# Evaluación de las reglas complementarias de Veber
cumple_veber = (tpsa <= 140) and (rot_bonds <= 10)

print ("\n--- Veredicto farmacocinético ---")
print (f"Violaciones a la regla de Lipinski: {violaciones_lipinski} de 4")

if violaciones_lipinski <= 1:
    print ("Estado Lipinski: APROBADO (Buen perfil de biodisponibilidad oral)")
else:
    print ("Estado Lipinski: REPROBADO (Riesgo de mala absorción oral)")
print (f"¿Cumple reglas de Veber?: {cumple_veber}")
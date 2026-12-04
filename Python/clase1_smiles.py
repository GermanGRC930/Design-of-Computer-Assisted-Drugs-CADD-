# RDKit Librería de código abierto de química computacional para el manejo de moléculas, cálculos químicos
# y parsing de SMILES (Simplified Molecular Input Line Entry System)
# que es un formato de texto para representar moléculas químicas
from rdkit import Chem 
# Creación de un objeto molécula a partir de un SMILES
# (Simplified Molecular Input Line Entry System) que representa la molécula de agua (H2O)
molecula = Chem.MolFromSmiles('O')  
# Impresión del número de átomos en la molécula
print (molecula.GetNumAtoms()) 
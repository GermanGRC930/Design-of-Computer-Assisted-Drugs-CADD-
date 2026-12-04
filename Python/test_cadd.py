import rdkit
from rdkit import Chem
from rdkit.Chem import Descriptors, AllChem
import meeko
import prolif

print(f"RDKit versión: {rdkit.__version__}")
print(f"Meeko versión: {meeko.__version__}")
print(f"ProLIF versión: {prolif.__version__}")

smiles_imatinib = "CC1=C(C=C(C=C1)NC(=O)C2=CC=C(C=C2)CN3CCN(CC3)C)NC4=NC=CC(=N4)C5=CN=CC=C5"
mol = Chem.MolFromSmiles(smiles_imatinib)
mol_h = Chem.AddHs(mol)
AllChem.EmbedMolecule(mol_h, randomSeed=42)
AllChem.MMFFOptimizeMolecule(mol_h)

mw = Descriptors.MolWt(mol)
logp = Descriptors.MolLogP(mol)

print(f"\nImatinib 3D generado con éxito ({mol_h.GetNumAtoms()} átomos con hidrógenos).")
print(f"Peso Molecular: {mw:.2f} Da | LogP: {logp:.2f}")
## Continuación del programa Modulo_1_Lipinski

# Bloque 4: Automatización para múltiples fármacos y exportacion a CSV
import os # Acceso módulo os-interfaz Python-interactuar SO
import pandas as pd # Librería para manipular y analizar datos tabulares
from rdkit import Chem # Importación del módulo principal de RDKit para química computacional y quimioinformática, interpreta las cadenas de texto SMILES
from rdkit.Chem import Descriptors # Submódulo para cuantificar características moleculares
from rdkit.Chem import Draw # Importación del módulo Draw para generación de imágenes 2D de moléculas

# 0. Definir las carpetas relativas, garantizan que el código funcione en cualquier PC
CARPETA_SCRIPT = os.path.dirname(os.path.abspath(__file__)) # Archivo .py 
CARPETA_DATA = os.path.join(CARPETA_SCRIPT,"..","Data","CSV") # Archivos .csv -- Listado de truplas
CARPETA_IMG = os.path.join (CARPETA_SCRIPT,"..","Img_Resultados") # Archivo de imagen

# 1. Cargar datos: Lista de tuplas (Nombre, SMILES)
biblioteca = [
    ("Aspirina", "CC(=O)OC1=CC=CC=C1C(=O)O"),
    ("Donepezilo", "COC1=C(C=C2C(=C1)CC(C2=O)CC3CCN(CC3)CC4=CC=CC=C4)OC"),
    ("Imatinib", "CC1=C(C=C(C=C1)NC(=O)C2=CC=C(C=C2)CN3CCN(CC3)C)NC4=NC=CC(=N4)C5=CN=CC=C5"),
    ("Acido_Graso_Prueba", "CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC(=O)O")
]

# Lista vacía en donde se guardará cada fila de resultados
tabla_resultados = []
# Listas vacias en donde se guardaran los datos de Smiles (mol) y nombre del fármaco (legends) para generar la imagen
mols = []
legends = []

# 2 y 3. Procesamiento y evaluación: El ciclo FOR recorre cada fármaco uno por uno 
for nombre, smiles in biblioteca:
    # Traducción del texto SMILES a un objeto químico en memoria
    mol = Chem.MolFromSmiles(smiles)
    # Verificador de SMILE valido
    if mol is None:
       print(f"⚠ SMILES inválido para {nombre}, omitiendo.")
       continue

    # Se guarda el objeto quimico y su etiqueta para el bloque 6 (dibujo 2D)
    mols.append(mol)
    legends.append(nombre)

    # Cálculo de descriptores
    mw = Descriptors.MolWt(mol) # Suma las masas atómicas de todos los átomos de la molécula
    logp = Descriptors.MolLogP(mol) # Calcula el Log P teórico
    hbd = Descriptors.NumHDonors(mol) # Cuenta cuantos grupos pueden donar un puente de hidrógeno
    hba = Descriptors.NumHAcceptors(mol) # Cuenta cuantos grupos pueden aceptar
    tpsa = Descriptors.TPSA(mol) # Calcula el área superficial total topológica
    rot_bonds = Descriptors.NumRotatableBonds(mol) # Cuenta los enlaces simples que pueden girar libremente fuera de los anillos

    # Evaluación lógica (Filtrado automatizado de Lipinski y Veber)
    violaciones = 0
    if mw > 500:
        violaciones += 1
    if logp > 5:
        violaciones += 1
    if hbd > 5:
        violaciones += 1
    if hba > 10:
        violaciones += 1
    estado = "APROBADO" if violaciones <= 1 else "REPROBADO"
    
    # Guardado de datos de los fármacos en "tabla_resultados"
    tabla_resultados.append([nombre, round(mw, 2), round(logp,2), hbd, hba, round(tpsa,2), rot_bonds, violaciones, estado])
    print (f"{nombre:<20} | MW: {mw:>6.2f} | LogP: {logp:>5.2f} | Violaciones:{violaciones} -> {estado}")

# 4. Exportación: Guardado de la tabla en un archivo CSV para MATLAB
os.makedirs(CARPETA_DATA, exist_ok= True)
archivo_CSV = os.path.join(CARPETA_DATA, "Modulo_1_Datos_Para_MATLAB_Generales.csv") # El archivo se guarda directamente en la carpeta Data/CSV
columnas = ["Farmaco", "MW", "LogP", "HDB", "HBA", "TPSA", "RotBonds", "Violaciones", "Estado"]
df = pd.DataFrame(tabla_resultados, columns= columnas)
df.to_csv(archivo_CSV, index= False, encoding= "utf-8") 

# 5. Análisis estadístico y filtrado con Pandas
print ("\n --- Resumen estadístico ---")
print (df[["MW", "LogP", "TPSA", "RotBonds"]].describe())

# Cumpliento de la regla de Lipinski
print ("\n --- Cumplimiento regla de Lipinski ---")
print (df["Estado"].value_counts())

# Calcula la correlación de Pearson readondeando a 2 decimales para legibiidad
print ("\n --- Correlaciones --- ")
print (df[["MW", "LogP", "TPSA", "RotBonds"]].corr().round(2)) 

 # Identifica los outliers pesados de la biblioteca, si uno supera los 500 Da, ya viola Lipinski
print ("\n --- Top 5 por MW ---")
print (df.nlargest(5, "MW")[["Farmaco", "MW"]])

# Comparar propiedad entre aprobados y reprobados
print (df.groupby ("Estado")[["MW", "LogP", "TPSA"]].mean().round(2)) 

# Filtrar: aprobados pero con LogP alto (candidatos a optimizar)
print(df[(df["Estado"] == "APROBADO") & (df["LogP"] > 3)][["Farmaco", "LogP"]])

# Rango percentil de cada molécula respecto a la biblioteca
df["MW_percentil"] = df["MW"].rank(pct=True).round(2)
print(df[["Farmaco", "MW", "MW_percentil"]])

# ¿Cuántas violaciones por molécula? (distribución)
print(df["Violaciones"].value_counts().sort_index())

# Filtro combinado: MW < 500 Y TPSA < 140 (Regla de Veber)
veber = df[(df["RotBonds"] <= 10) & (df["TPSA"] < 140)]
print(f"Cumplen Veber: {len(veber)}/{len(df)}")

# Exportar solo aprobados a otro CSV (input para MATLAB)
df[df["Estado"] == "APROBADO"].to_csv(
    os.path.join(CARPETA_DATA, "Modulo_1_Datos_Para_Matlab_Aprobados.csv"),
    index=False, encoding="utf-8" # Filtro de datos
)

# 6. Dibujar estructuras 2D directamente desde las listas ya almacenadas
os.makedirs(CARPETA_IMG, exist_ok= True)
img = Draw.MolsToGridImage(
    mols,
    molsPerRow =2,
    subImgSize = (250,250),
    legends = legends
)
img.save(os.path.join(CARPETA_IMG, "Estructuras_Resaltadas.png"))
print ("\n Imagen 'Estructuras_resaltadas.png' generada con éxito")
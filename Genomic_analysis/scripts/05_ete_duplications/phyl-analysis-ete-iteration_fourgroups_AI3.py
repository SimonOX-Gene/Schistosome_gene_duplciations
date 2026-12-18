# Author: Andrés Iriarte / Laboratorio de Biología Computacional
import sys, types
sys.modules['cgi'] = types.SimpleNamespace()

import warnings
warnings.filterwarnings("ignore", category=SyntaxWarning)

####### THIS SCRIPT IS FOR PYTHON 3

# --------------------------
# INPUT ARGUMENTS
# --------------------------
# GeneTree: árbol génico (Newick)
# SpeciesTree: árbol de especies (Newick)
GeneTree = sys.argv[1]
SpeciesTree = sys.argv[2]

import ete3
from ete3 import PhyloTree

print("Read file")

# --------------------------
# GENE TREE
# --------------------------
# Se carga el árbol génico y se define cómo extraer el nombre de especie
# (todo lo que está antes del punto en cada hoja)
t = PhyloTree(open(GeneTree).read(),
              sp_naming_function=lambda name: name.split(".")[0])

# Imprime especies presentes en el árbol
print(sorted(set(leaf.species for leaf in t)))

print("\nUnrooted original tree:\n")
print(t)

# --------------------------
# OUTGROUP SELECTION
# --------------------------
# Se define una lista de especies prioritarias para rootear el árbol
# (orden importa: se usa la primera disponible)
priority_species = ['smed', 'hmic', 'egra', 'emul', 'fhep', 'csin', 'hame',
                    'treg', 'sjap', 'stur', 'sint', 'smar', 'smat', 'sbov', 'shae','sspi']

outgroup_leaf = None

# Busca una hoja para usar como outgroup
for sp in priority_species:
    candidate_leaves = [leaf for leaf in t if leaf.species == sp]
    if candidate_leaves:
        if len(candidate_leaves) == 1:
            outgroup_leaf = candidate_leaves[0]
        else:
            # Si hay varias, elige la más distante (heurística)
            max_dist = -1
            for leaf in candidate_leaves:
                dist_sum = sum(t.get_distance(leaf, other)
                               for other in t if other != leaf)
                if dist_sum > max_dist:
                    max_dist = dist_sum
                    outgroup_leaf = leaf
        break

# Aplica el root al árbol
if outgroup_leaf:
    t.set_outgroup(outgroup_leaf)
    print(f"Selected outgroup: {outgroup_leaf.name} ({outgroup_leaf.species})")
else:
    print("No leaf found for the outgroup priority list.")

print("\nOutgroup:", outgroup_leaf.name, "(", outgroup_leaf.species, ")\n")

# --------------------------
# SPECIES TREE
# --------------------------
# Se carga el árbol de especies (base para reconciliación)
with open(SpeciesTree, 'r') as file:
    spdata = file.read().replace('\n', '')

spt = PhyloTree(spdata)

# --------------------------
# DEFINE CLADES OF INTEREST
# --------------------------
# Se definen conjuntos de especies que representan niveles evolutivos

# Género Schistosoma
allowed_set_2 = {'sman', 'srod', 'smar', 'smat', 'sbov', 'shae', 'sint', 'sspi','sjap', 'stur'}

# Familia Schistosomatidae
allowed_set_3 = {'hame', 'treg', 'sjap', 'stur', 'sint', 'smar', 'smat', 'sbov', 'shae', 'sspi', 'sman', 'srod'}

# Se obtienen los nodos ancestrales (MRCA) de cada clado en el species tree
sman_srod_mrca = spt.get_common_ancestor(['sman', 'srod'])
schisto_genus_mrca = spt.get_common_ancestor(list(allowed_set_2))
schisto_family_mrca = spt.get_common_ancestor(list(allowed_set_3))

# Se asignan nombres (para que aparezcan en output)
sman_srod_mrca.name = "sman_srod"
schisto_genus_mrca.name = "Schistosoma_genus"
schisto_family_mrca.name = "Schistosomatidae_family"

# --------------------------
# RECONCILIATION
# --------------------------
# Se reconcilia el gene tree con el species tree
# Esto permite identificar duplicaciones (D) y especiaciones (S)
recon_tree, events = t.reconcile(spt)

print("\nMapping duplications involving sman:\n")

# --------------------------
# DUPLICATION ANALYSIS
# --------------------------
# Se recorren todos los eventos evolutivos
for ev in events:

    # Solo nos interesan duplicaciones
    if ev.etype != "D":
        continue

    # Genes involucrados en el evento
    all_genes = ev.inparalogs + ev.outparalogs

    # Solo analizamos duplicaciones donde participa sman
    if not any(gene.startswith('sman.') for gene in all_genes):
        continue

    # Se obtiene el conjunto de especies involucradas
    species_involved = set(gene.split('.')[0] for gene in all_genes)

    # Se calcula el MRCA en el species tree
    try:
        mrca = spt.get_common_ancestor(species_involved)
    except:
        continue

    # --------------------------
    # EVOLUTIONARY CLASSIFICATION
    # --------------------------
    # Clasificación jerárquica desde lo más específico a lo más general

    # 1. Duplicación específica de sman
    if species_involved == {'sman'}:
        out_file = "dup_sman_only.txt"

    # 2. Duplicación en el ancestro sman+srod
    elif mrca == sman_srod_mrca:
        out_file = "dup_sman_srod.txt"

    # 3. Duplicación dentro del género Schistosoma
    # (incluye nodos descendientes → permite pérdidas)
    elif (mrca == schisto_genus_mrca or
          schisto_genus_mrca in mrca.get_ancestors()):
        out_file = "dup_SchistosomaGenus_set.txt"

    # 4. Duplicación dentro de la familia Schistosomatidae
    elif (mrca == schisto_family_mrca or
          schisto_family_mrca in mrca.get_ancestors()):
        out_file = "dup_SchistosomatidaeFamily_set.txt"

    else:
        continue

    # --------------------------
    # OUTPUT
    # --------------------------
    # Nombre del nodo (si no tiene, se etiqueta como interno)
    mrca_name = mrca.name if mrca.name else "internal_node"

    # Se guarda:
    # - árbol
    # - nodo evolutivo
    # - especies involucradas
    # - genes
    with open(out_file, "a") as f:
        f.write(
            f"{GeneTree}: MRCA={mrca_name} | species={','.join(species_involved)} | genes="
            + ",".join(all_genes) + "\n"
        )

# --------------------------
# SUMMARY
# --------------------------
print("\nDuplication results appended to files:")
print(" - sman-only duplications -> dup_sman_only.txt")
print(" - sman+srod duplications -> dup_sman_srod.txt")
print(" - Schistosoma genus duplications -> dup_SchistosomaGenus_set.txt")
print(" - Schistosomatidae family duplications -> dup_SchistosomatidaeFamily_set.txt")

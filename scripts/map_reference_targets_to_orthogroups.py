from pathlib import Path
from collections import defaultdict
import pandas as pd
from Bio import SeqIO

ORTHOGROUPS = Path(
    "results/orthofinder/Results_Aug09/Orthogroups/Orthogroups.tsv"
)

QUERY_DIR = Path("results/ateles/reference_queries")

OUT_DIR = Path("results/orthofinder/curated_targets")
OUT_DIR.mkdir(parents=True, exist_ok=True)

OUTFILE = OUT_DIR / "reference_protein_to_orthogroup.tsv"


# ------------------------------------------------------------
# 1. Leer Orthogroups.tsv
# ------------------------------------------------------------

print("Leyendo Orthogroups...")

og = pd.read_csv(ORTHOGROUPS, sep="\t", dtype=str).fillna("")

print(f"Orthogroups: {len(og):,}")
print(f"Especies: {len(og.columns) - 1}")


# ------------------------------------------------------------
# 2. Construir índice proteína -> orthogroup
# ------------------------------------------------------------

protein_to_og = {}

species_columns = [c for c in og.columns if c != "Orthogroup"]

for _, row in og.iterrows():
    orthogroup = row["Orthogroup"]

    for species in species_columns:
        proteins = row[species]

        if not proteins:
            continue

        for protein in proteins.split(", "):
            protein = protein.strip()

            if not protein:
                continue

            if protein in protein_to_og:
                print(
                    f"[WARNING] Proteína presente en múltiples OG: "
                    f"{protein} -> "
                    f"{protein_to_og[protein]} / {orthogroup}"
                )

            protein_to_og[protein] = orthogroup


print(f"Proteínas indexadas: {len(protein_to_og):,}")


# ------------------------------------------------------------
# 3. Leer las queries de genes diana
# ------------------------------------------------------------

records = []

for fasta in sorted(QUERY_DIR.glob("*.faa")):

    parts = fasta.stem.split(".")

    if len(parts) != 2:
        print(f"[WARNING] Archivo ignorado: {fasta.name}")
        continue

    species, target = parts

    for record in SeqIO.parse(fasta, "fasta"):

        protein = record.id
        orthogroup = protein_to_og.get(protein, "")

        records.append({
            "reference_species": species,
            "target": target,
            "protein_id": protein,
            "protein_length": len(record.seq),
            "orthogroup": orthogroup,
            "found_in_orthofinder": bool(orthogroup),
            "description": record.description,
        })


# ------------------------------------------------------------
# 4. Crear tabla final
# ------------------------------------------------------------

results = pd.DataFrame(records)

if results.empty:
    raise RuntimeError("No se encontraron proteínas en las queries.")


results = results.sort_values(
    [
        "target",
        "reference_species",
        "orthogroup",
        "protein_id",
    ]
)

results.to_csv(
    OUTFILE,
    sep="\t",
    index=False,
)

print()
print("==============================================")
print("RESULTADO")
print("==============================================")
print(f"Proteínas de referencia: {len(results):,}")
print(
    "Proteínas encontradas en OrthoFinder: "
    f"{results['found_in_orthofinder'].sum():,}"
)
print(
    "Proteínas NO encontradas: "
    f"{(~results['found_in_orthofinder']).sum():,}"
)
print(f"Archivo: {OUTFILE}")

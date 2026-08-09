from collections import defaultdict
from Bio import SeqIO
import csv
import re

GFF = "data/genomes/organized/Ateles_fusciceps/Ateles_fusciceps.gff"
FASTA = "data/genomes/organized/Ateles_fusciceps/Ateles_fusciceps.fna"
OUT = "data/genomes/organized/Ateles_fusciceps/gff_fasta_mapping.tsv"

# ------------------------------------------------------------
# 1. Leer FASTA
# ------------------------------------------------------------

print("Leyendo FASTA...")

fasta_lengths = {}

for record in SeqIO.parse(FASTA, "fasta"):
    fasta_lengths[record.id] = len(record.seq)

print(f"Contigs FASTA: {len(fasta_lengths)}")

# ------------------------------------------------------------
# 2. Leer longitudes declaradas por los features "contig"
# ------------------------------------------------------------

print("Leyendo GFF...")

gff_lengths = {}

with open(GFF) as fh:
    for line in fh:
        if line.startswith("#"):
            continue

        fields = line.rstrip("\n").split("\t")

        if len(fields) != 9:
            continue

        seqid, source, feature, start, end, score, strand, phase, attrs = fields

        if feature == "contig":
            start = int(start)
            end = int(end)

            length = end - start + 1

            gff_lengths[seqid] = length

print(f"Contigs GFF:   {len(gff_lengths)}")

# ------------------------------------------------------------
# 3. Indexar FASTA por longitud
# ------------------------------------------------------------

length_to_fasta = defaultdict(list)

for seqid, length in fasta_lengths.items():
    length_to_fasta[length].append(seqid)

# ------------------------------------------------------------
# 4. Construir mapeo preliminar
# ------------------------------------------------------------

rows = []

unique = 0
multiple = 0
missing = 0

for gff_id, gff_length in gff_lengths.items():

    candidates = length_to_fasta.get(gff_length, [])

    if len(candidates) == 1:
        status = "unique_length"
        fasta_id = candidates[0]
        unique += 1

    elif len(candidates) > 1:
        status = "multiple_length"
        fasta_id = ""
        multiple += 1

    else:
        status = "no_length_match"
        fasta_id = ""
        missing += 1

    rows.append({
        "gff_id": gff_id,
        "gff_length": gff_length,
        "fasta_id": fasta_id,
        "n_length_candidates": len(candidates),
        "status": status,
        "candidates": ",".join(candidates),
    })

# ------------------------------------------------------------
# 5. Guardar
# ------------------------------------------------------------

with open(OUT, "w", newline="") as fh:

    writer = csv.DictWriter(
        fh,
        fieldnames=[
            "gff_id",
            "gff_length",
            "fasta_id",
            "n_length_candidates",
            "status",
            "candidates",
        ],
        delimiter="\t",
    )

    writer.writeheader()
    writer.writerows(rows)

# ------------------------------------------------------------
# 6. Resumen
# ------------------------------------------------------------

print()
print("=== MAPEO PRELIMINAR GFF → FASTA ===")
print(f"Longitud única:       {unique}")
print(f"Longitud múltiple:    {multiple}")
print(f"Sin coincidencia:     {missing}")
print()
print(f"Archivo generado:")
print(OUT)

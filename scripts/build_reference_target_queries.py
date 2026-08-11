from pathlib import Path
from Bio import SeqIO
import re

SPECIES = [
    "Cebus_imitator",
    "Saimiri_boliviensis",
    "Sapajus_apella",
    "Aotus_nancymaae",
    "Callithrix_jacchus",
]

TARGETS = {
    "TLR1": [r"toll-like receptor 1"],
    "TLR2": [r"toll-like receptor 2"],
    "TLR3": [r"toll-like receptor 3"],
    "TLR4": [r"toll-like receptor 4"],
    "TRIM5": [r"tripartite motif-containing protein 5", r"\bTRIM5\b"],
    "APOBEC3G": [r"APOBEC-3G"],
    "APOBEC3H": [r"APOBEC-3H"],
    "MX1": [r"\bMX1\b", r"interferon-induced GTP-binding protein 1"],
    "MX2": [r"\bMX2\b", r"interferon-induced GTP-binding protein 2"],
    "OAS1": [r"\boligoadenylate synthase 1\b"],
    "OAS2": [r"\boligoadenylate synthase 2\b"],
    "CD4": [r"T-cell surface glycoprotein CD4"],
}

BASE = Path("data/genomes/organized")
OUT = Path("results/ateles/reference_queries")
OUT.mkdir(parents=True, exist_ok=True)

for species in SPECIES:
    faa = BASE / species / f"{species}.faa"

    if not faa.exists():
        print(f"[WARNING] No existe: {faa}")
        continue

    records = list(SeqIO.parse(faa, "fasta"))

    for target, patterns in TARGETS.items():
        matches = []

        for record in records:
            header = record.description

            if any(re.search(pattern, header, re.I) for pattern in patterns):
                matches.append(record)

        if matches:
            outfile = OUT / f"{species}.{target}.faa"

            with open(outfile, "w") as handle:
                SeqIO.write(matches, handle, "fasta")

            print(f"{species:25s} {target:10s} {len(matches):3d}")

print("\nQueries generadas en:")
print(OUT)

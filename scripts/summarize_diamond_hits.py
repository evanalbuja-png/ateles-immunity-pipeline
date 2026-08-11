from pathlib import Path
import pandas as pd

BASE = Path("results/ateles/diamond")
OUT = Path("results/ateles")
OUT.mkdir(parents=True, exist_ok=True)

COLUMNS = [
    "qseqid",
    "sseqid",
    "pident",
    "length",
    "mismatch",
    "gapopen",
    "qstart",
    "qend",
    "sstart",
    "send",
    "evalue",
    "bitscore",
    "qlen",
    "slen",
]

records = []

for filepath in sorted(BASE.glob("*.tsv")):

    parts = filepath.stem.split(".")

    if len(parts) != 2:
        print(f"[WARNING] Ignorando archivo no estándar: {filepath.name}")
        continue

    reference_species, target = parts

    df = pd.read_csv(
        filepath,
        sep="\t",
        header=None,
        names=COLUMNS,
    )

    if df.empty:
        continue

    # Cobertura respecto al query de referencia
    df["query_coverage"] = (
        (df["qend"] - df["qstart"] + 1) / df["qlen"] * 100
    )

    df["subject_coverage"] = (
        (df["send"] - df["sstart"] + 1) / df["slen"] * 100
    )

    df["reference_species"] = reference_species
    df["target"] = target

    records.append(df)

if not records:
    raise RuntimeError("No se encontraron resultados DIAMOND.")

results = pd.concat(records, ignore_index=True)

# Orden general:
# primero cobertura del query,
# luego identidad, bitscore y finalmente E-value.
results = results.sort_values(
    by=[
        "target",
        "query_coverage",
        "pident",
        "bitscore",
        "evalue",
    ],
    ascending=[
        True,
        False,
        False,
        False,
        True,
    ],
)

# Orden final de columnas
results = results[
    [
        "reference_species",
        "target",
        "qseqid",
        "sseqid",
        "pident",
        "length",
        "query_coverage",
        "subject_coverage",
        "evalue",
        "bitscore",
        "qlen",
        "slen",
        "qstart",
        "qend",
        "sstart",
        "send",
        "mismatch",
        "gapopen",
    ]
]

outfile = OUT / "diamond_all_hits.tsv"

results.to_csv(
    outfile,
    sep="\t",
    index=False,
)

print(f"Resultados totales: {len(results):,}")
print(f"Archivo generado: {outfile}")
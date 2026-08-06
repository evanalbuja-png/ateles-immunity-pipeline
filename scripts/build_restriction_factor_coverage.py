import pandas as pd
from pathlib import Path


INPUTS = [
    Path("results/logs/tlr_extraction_report.tsv"),
    Path("results/logs/restriction_factor_extraction_report.tsv"),
    Path("results/logs/target_gene_extraction_report.tsv"),
]

OUTPUT = Path(
    "results/logs/gene_coverage.tsv"
)


GENES = [
    "TLR1",
    "TLR2",
    "TLR3",
    "TLR4",
    "TRIM5",
    "APOBEC3G",
    "APOBEC3H",
    "BST2",
    "MX1",
    "MX2",
    "OAS1",
    "OAS2",
    "ACE2",
    "CD4",
]


dfs = []

for file in INPUTS:
    dfs.append(pd.read_csv(file, sep="\t"))

df = pd.concat(dfs, ignore_index=True)

df["Species"] = df["Species"].astype(str).str.strip()
df["Gene"] = df["Gene"].astype(str).str.strip()


rows = []


for sp in sorted(df["Species"].unique()):

    row = {
        "Species": sp
    }

    sub = df[df["Species"] == sp]


    for gene in GENES:

                hit = sub[sub["Gene"] == gene]

                if len(hit) == 0:

                    if sp == "Ateles_fusciceps":
                        row[gene] = "GFF3_NOT_ANNOTATED"
                    else:
                        row[gene] = "NOT_FOUND"

                    continue


                record = hit.iloc[0]

                # Reporte simplificado de TLR
                if pd.isna(record.get("GeneID")):

                    status = str(record["Status"]).strip().lower()

                    if status == "extracted":
                        row[gene] = "EXTRACTED"

                    elif "no aparece como gene=" in status:
                        row[gene] = "GFF3_NOT_ANNOTATED"

                    else:
                        row[gene] = "NOT_FOUND"

                    continue

                if str(record["GeneID"]) == "NOT_ANNOTATED":

                    row[gene] = "GFF3_NOT_ANNOTATED"


                elif pd.isna(record["ProteinID"]) or str(record["ProteinID"]).strip() in ["", "-"]:

                    row[gene] = "GENE_FOUND_NO_PROTEIN"


                elif record["ProteinSource"] == "refseq":

                    row[gene] = "EXTRACTED_REFSEQ"


                elif str(record["LowConfidence"]) == "True":

                    row[gene] = "EXTRACTED_LOW_CONF"


                else:

                    row[gene] = "EXTRACTED"


    rows.append(row)



out = pd.DataFrame(rows)


out.to_csv(
    OUTPUT,
    sep="\t",
    index=False
)


print(out.to_string(index=False))
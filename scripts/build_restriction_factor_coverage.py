import pandas as pd
from pathlib import Path


INPUT = Path(
    "results/logs/restriction_factor_extraction_report.tsv"
)

OUTPUT = Path(
    "results/logs/restriction_factor_coverage.tsv"
)


GENES = [
    "TRIM5",
    "APOBEC3G",
    "APOBEC3H",
    "BST2"
]


df = pd.read_csv(
    INPUT,
    sep="\t"
)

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
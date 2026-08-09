#!/usr/bin/env python3
"""
filter_longest_isoform.py

Reduce un proteoma RefSeq de NCBI (todas las isoformas) a una sola
secuencia por gen: la isoforma más larga. Esto es exactamente lo que
recomienda el propio manual/tutorial de OrthoFinder para evitar que
las isoformas infrafamiliares infling el conteo de orthogroups y
multipliquen innecesariamente el tiempo del all-vs-all.

A diferencia de primary_transcript.py (que viene con OrthoFinder),
este script está adaptado a encabezados RefSeq de NCBI
(">XP_012300528.1 descripcion [Especie]") y usa el GFF3 de la especie
(vía gffutils, que ya usas en extract_tlr_genes_v2.py) para mapear
protein_id -> gene_id, en vez de asumir un formato tipo Ensembl
"gene:ENSG..." que NO está presente en encabezados NCBI.

Requiere: gffutils, biopython (ya en tu entorno inabio_tools)

Uso:
    python filter_longest_isoform.py \
        --faa data/genomes/organized/Homo_sapiens/Homo_sapiens.faa \
        --gff data/genomes/organized/Homo_sapiens/Homo_sapiens.gff3 \
        --out data/genomes/orthofinder_input_longest/Homo_sapiens.faa \
        --report reports/isoform_filter_Homo_sapiens.tsv
"""

import argparse
import sys
from pathlib import Path

import gffutils
from Bio import SeqIO


def build_protein_to_gene_map(gff_path: str) -> dict:
    """
    Recorre el GFF3 y construye protein_id -> gene_id usando la
    jerarquía gene -> mRNA -> CDS estándar de RefSeq (la misma que
    ya manejas en extract_tlr_genes_v2.py). El protein_id normalmente
    vive como atributo en las features tipo CDS o en el mRNA.
    """
    db = gffutils.create_db(
        gff_path,
        dbfn=":memory:",
        force=True,
        keep_order=True,
        merge_strategy="create_unique",
        sort_attribute_values=True,
    )

    protein_to_gene = {}
    for mrna in db.features_of_type(("mRNA", "transcript")):
        gene_id = None
        for parent in db.parents(mrna, featuretype="gene"):
            gene_id = parent.id
            break
        if gene_id is None:
            continue

        # protein_id puede estar en el propio mRNA o heredarse de sus CDS hijas
        protein_id = mrna.attributes.get("protein_id", [None])[0]
        if protein_id is None:
            for cds in db.children(mrna, featuretype="CDS"):
                protein_id = cds.attributes.get("protein_id", [None])[0]
                if protein_id:
                    break
        if protein_id:
            protein_to_gene[protein_id] = gene_id

    return protein_to_gene


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--faa", required=True, help="Proteoma completo (.faa)")
    ap.add_argument("--gff", required=True, help="GFF3 de la misma especie/ensamblaje")
    ap.add_argument("--out", required=True, help="FAA de salida (una secuencia por gen)")
    ap.add_argument("--report", required=True, help="TSV de reporte gen->isoforma elegida")
    args = ap.parse_args()

    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    Path(args.report).parent.mkdir(parents=True, exist_ok=True)

    print(f"[1/3] Mapeando protein_id -> gene_id desde {args.gff}", file=sys.stderr)
    protein_to_gene = build_protein_to_gene_map(args.gff)
    print(f"      {len(protein_to_gene)} proteínas mapeadas a genes", file=sys.stderr)

    print(f"[2/3] Leyendo proteoma {args.faa}", file=sys.stderr)
    best_per_gene = {}   # gene_id -> SeqRecord
    unmapped = []         # proteínas sin gene_id encontrado (se conservan tal cual)

    n_total = 0
    for record in SeqIO.parse(args.faa, "fasta"):
        n_total += 1
        # el ID de NCBI suele venir como XP_012300528.1
        acc = record.id.split(".")[0] + "." + record.id.split(".")[1] \
            if "." in record.id else record.id
        gene_id = protein_to_gene.get(record.id) or protein_to_gene.get(acc)

        if gene_id is None:
            unmapped.append(record)
            continue

        current = best_per_gene.get(gene_id)
        if current is None or len(record.seq) > len(current.seq):
            best_per_gene[gene_id] = record

    print(f"      {n_total} secuencias totales", file=sys.stderr)
    print(f"      {len(best_per_gene)} genes con isoforma seleccionada", file=sys.stderr)
    print(f"      {len(unmapped)} secuencias sin gene_id (se conservan todas, sin filtrar)",
          file=sys.stderr)

    print(f"[3/3] Escribiendo {args.out}", file=sys.stderr)
    with open(args.out, "w") as out_fasta, open(args.report, "w") as out_report:
        out_report.write("gene_id\tselected_protein_id\tlength_aa\tstatus\n")
        for gene_id, record in best_per_gene.items():
            SeqIO.write(record, out_fasta, "fasta")
            out_report.write(f"{gene_id}\t{record.id}\t{len(record.seq)}\tselected\n")
        for record in unmapped:
            SeqIO.write(record, out_fasta, "fasta")
            out_report.write(f"NA\t{record.id}\t{len(record.seq)}\tunmapped_kept_as_is\n")

    print("Listo.", file=sys.stderr)


if __name__ == "__main__":
    main()

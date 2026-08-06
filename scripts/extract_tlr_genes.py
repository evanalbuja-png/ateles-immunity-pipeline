#!/usr/bin/env python3
"""
Extractor robusto de CDS/proteinas para TLR1-TLR4 desde GFF3 + FASTA de NCBI.
Usa gffutils (en vez de BCBio.GFF) para resolver correctamente la jerarquia
gene -> mRNA -> CDS, concatena exones en el orden genomico correcto,
y aplica reverse-complement una sola vez sobre la secuencia concatenada
para genes de cadena negativa.
"""

import os
import sys
from pathlib import Path

import gffutils
from pyfaidx import Fasta
from Bio.Seq import Seq

GENES_TARGET = ["TLR1", "TLR2", "TLR3", "TLR4"]
BASE_DIR = Path("data/genomes/organized")
OUT_CDS = Path("results/tlr_extraction/cds")
OUT_PROT = Path("results/tlr_extraction/proteins")
DB_DIR = Path("results/tlr_extraction/gffutils_db")
LOG_PATH = Path("results/logs/tlr_extraction_report.tsv")

for d in (OUT_CDS, OUT_PROT, DB_DIR, LOG_PATH.parent):
    d.mkdir(parents=True, exist_ok=True)
for gene in GENES_TARGET:
    (OUT_CDS / gene).mkdir(parents=True, exist_ok=True)
    (OUT_PROT / gene).mkdir(parents=True, exist_ok=True)


def get_gene_symbol(feature):
    """NCBI RefSeq gff3 gene features carry the symbol in 'gene' and usually 'Name' too."""
    for key in ("gene", "Name"):
        if key in feature.attributes and feature.attributes[key]:
            return feature.attributes[key][0]
    return None


def build_db(gff_path, species):
    db_path = DB_DIR / f"{species}.db"
    if db_path.exists():
        return gffutils.FeatureDB(str(db_path), keep_order=True)
    return gffutils.create_db(
        str(gff_path),
        dbfn=str(db_path),
        force=True,
        keep_order=True,
        merge_strategy="create_unique",
        sort_attribute_values=True,
    )


def extract_cds_seq(db, genome, mrna):
    """Concatenate all CDS children of an mRNA in genomic (ascending-start) order,
    then reverse-complement the whole thing once if the transcript is on '-' strand."""
    cds_children = list(db.children(mrna, featuretype="CDS", order_by="start"))
    if not cds_children:
        return None, 0

    chrom = mrna.seqid
    if chrom not in genome:
        return None, 0

    pieces = []
    for cds in cds_children:
        # gffutils/GFF3 coords are 1-based inclusive; pyfaidx slicing is 0-based half-open
        piece = genome[chrom][cds.start - 1 : cds.end].seq
        pieces.append(piece)

    seq = "".join(pieces)

    if mrna.strand == "-":
        seq = str(Seq(seq).reverse_complement())

    return seq, len(cds_children)


def process_species(species):
    logs = []
    species_dir = BASE_DIR / species
    gff_path = species_dir / f"{species}.gff3"
    fasta_path = species_dir / f"{species}.fna"

    rows = []

    if not gff_path.exists() or not fasta_path.exists():
        rows.append([species, "-", "NO_FILES", "-", "-", "gff3/fna no encontrado"])
        return rows, logs

    logs.append(f"Processing: {species}")

    try:
        db = build_db(gff_path, species)
    except Exception as e:
        rows.append([species, "-", "DB_ERROR", "-", "-", str(e)])
        return rows, logs

    genome = Fasta(str(fasta_path))

    found_any = {g: False for g in GENES_TARGET}

    for gene in db.features_of_type("gene"):
        symbol = get_gene_symbol(gene)
        if symbol is None or symbol.upper() not in GENES_TARGET:
            continue
        gene_symbol = symbol.upper()
        found_any[gene_symbol] = True

        mrnas = list(db.children(gene, featuretype="mRNA"))
        if not mrnas:
            # some annotations attach CDS directly under gene (rare, but handle it)
            mrnas = [gene]

        transcripts = []  # (mrna_id, seq, n_exons)
        for mrna in mrnas:
            seq, n_exons = extract_cds_seq(db, genome, mrna)
            if seq:
                mrna_id = mrna.id
                transcripts.append((mrna_id, seq, n_exons))

        if not transcripts:
            rows.append([species, gene_symbol, "GENE_FOUND", "NO_CDS", "-", "gen anotado pero sin CDS resoluble"])
            continue

        # write all isoforms
        cds_records = []
        prot_records = []
        for mrna_id, seq, n_exons in transcripts:
            rec_id = f"{species}_{gene_symbol}_{mrna_id}"
            cds_records.append((rec_id, seq))

            protein = str(Seq(seq).translate(to_stop=True))
            prot_records.append((rec_id, protein))

        cds_file = OUT_CDS / gene_symbol / f"{species}_{gene_symbol}_cds.fna"
        prot_file = OUT_PROT / gene_symbol / f"{species}_{gene_symbol}_protein.faa"

        with open(cds_file, "w") as f:
            for rec_id, seq in cds_records:
                f.write(f">{rec_id}\n{seq}\n")

        with open(prot_file, "w") as f:
            for rec_id, prot in prot_records:
                f.write(f">{rec_id}\n{prot}\n")

        # pick the longest CDS isoform as the representative sequence for
        # downstream ortholog analysis (OrthoFinder / alignment)
        longest_id, longest_seq = max(cds_records, key=lambda x: len(x[1]))
        longest_prot = str(Seq(longest_seq).translate(to_stop=True))

        rep_cds_file = OUT_CDS / gene_symbol / f"{species}_{gene_symbol}_longest_cds.fna"
        rep_prot_file = OUT_PROT / gene_symbol / f"{species}_{gene_symbol}_longest_protein.faa"
        with open(rep_cds_file, "w") as f:
            f.write(f">{species}_{gene_symbol}\n{longest_seq}\n")
        with open(rep_prot_file, "w") as f:
            f.write(f">{species}_{gene_symbol}\n{longest_prot}\n")

        rows.append([species, gene_symbol, "YES", len(transcripts), len(longest_seq), "EXTRACTED"])
        logs.append(f"  OK {gene_symbol}: {len(transcripts)} isoforma(s), CDS mas largo = {len(longest_seq)} nt")

    for gene in GENES_TARGET:
        if not found_any[gene]:
            rows.append([species, gene, "NOT_ANNOTATED", "-", "-", "no aparece como gene= en el gff3"])

    return rows, logs


def main():
    species_list = sorted(
        p.name for p in BASE_DIR.iterdir() if p.is_dir()
    )

    all_rows = []
    all_logs = []

    for sp in species_list:
        rows, logs = process_species(sp)
        all_rows.extend(rows)
        all_logs.extend(logs)
        for l in logs:
            print(l)

    with open(LOG_PATH, "w") as f:
        f.write("Species\tGene\tFound\tIsoforms\tLongestCDS_nt\tStatus\n")
        for row in all_rows:
            f.write("\t".join(map(str, row)) + "\n")

    print("\nExtraccion finalizada.")
    print("Reporte:", LOG_PATH)


if __name__ == "__main__":
    main()
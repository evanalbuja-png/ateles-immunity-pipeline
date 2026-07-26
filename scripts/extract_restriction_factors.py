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
import re
from Bio import SeqIO


GENES_TARGET = [
    "TRIM5",
    "APOBEC3G",
    "APOBEC3H",
    "BST2",
]
BASE_DIR = Path("data/genomes/organized")
OUT_CDS = Path("results/restriction_factors/cds")
OUT_PROT = Path("results/restriction_factors/proteins")
OUT_PROT_REFSEQ = Path("results/restriction_factors/refseq_proteins")
DB_DIR = Path("results/restriction_factors/gffutils_db")
LOG_PATH = Path("results/logs/restriction_factor_extraction_report.tsv")

for d in (OUT_CDS, OUT_PROT, DB_DIR, LOG_PATH.parent):
    d.mkdir(parents=True, exist_ok=True)
for gene in GENES_TARGET:
    (OUT_CDS / gene).mkdir(parents=True, exist_ok=True)
    (OUT_PROT / gene).mkdir(parents=True, exist_ok=True)
    (OUT_PROT_REFSEQ / gene).mkdir(parents=True, exist_ok=True)

def get_quality_flags(mrna, cds_children):
    """
    Recupera atributos de calidad presentes en el mRNA y los CDS.
    """

    flags = []

    if "exception" in mrna.attributes:
        flags.append("mRNA_exception=" + ",".join(mrna.attributes["exception"]))

    if "partial" in mrna.attributes:
        flags.append("mRNA_partial=" + ",".join(mrna.attributes["partial"]))

    for cds in cds_children:

        if "exception" in cds.attributes:
            flags.append("CDS_exception=" + ",".join(cds.attributes["exception"]))

        if "partial" in cds.attributes:
            flags.append("CDS_partial=" + ",".join(cds.attributes["partial"]))

    return sorted(set(flags))

def gene_is_pseudogene(gene):
    """
    Detecta pseudogenes anotados por NCBI.
    """

    if gene.attributes.get("pseudo", ["false"])[0].lower() == "true":
        return True

    biotype = gene.attributes.get("gene_biotype", [""])[0].lower()

    return "pseudogene" in biotype

def parse_transl_except(cds_children):
    """
    Recupera los transl_except presentes en los CDS.

    Devuelve una lista de diccionarios con:
        start
        end
        aa
    """

    exceptions = []

    for cds in cds_children:

        if "transl_except" not in cds.attributes:
            continue

        for value in cds.attributes["transl_except"]:

            m = re.search(
                r"pos:(\d+)\.\.(\d+),aa:([A-Za-z]+)",
                value
            )

            if m:

                exceptions.append({

                    "start": int(m.group(1)),
                    "end": int(m.group(2)),
                    "aa": m.group(3)

                })

    return exceptions

def get_gene_symbol(feature):
    """NCBI RefSeq gff3 gene features carry the symbol in 'gene' and usually 'Name' too."""
    for key in ("gene", "Name"):
        if key in feature.attributes and feature.attributes[key]:
            return feature.attributes[key][0]
    return None

def get_gene_id(feature):
    """
    Extrae el GeneID desde el atributo Dbxref de un feature GFF3.
    """
    if "Dbxref" not in feature.attributes:
        return None

    for value in feature.attributes["Dbxref"]:
        if value.startswith("GeneID:"):
            return value.split(":", 1)[1]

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
    """
    Extrae la secuencia CDS completa de un transcripto y recupera metadatos
    asociados a la proteína.
    """
    cds_children = list(db.children(mrna, featuretype="CDS", order_by="start"))

    if not cds_children:
        return None, 0, None

    chrom = mrna.seqid

    if chrom not in genome:
        return None, 0, None

    pieces = []

    protein_id = None

    for cds in cds_children:

        if (
            protein_id is None
            and "protein_id" in cds.attributes
            and cds.attributes["protein_id"]
        ):
            protein_id = cds.attributes["protein_id"][0]

        piece = genome[chrom][cds.start - 1 : cds.end].seq
        pieces.append(piece)

    seq = "".join(pieces)

    if mrna.strand == "-":
        seq = str(Seq(seq).reverse_complement())

    if protein_id == "NP_001254671.1":
        print("\nCDS concatenado:")
        print(seq)
        print("Longitud:", len(seq))

    return seq, len(cds_children), protein_id

def load_refseq_proteins(faa_path):
    proteins = {}

    if not faa_path.exists():
        return proteins

    for rec in SeqIO.parse(str(faa_path), "fasta"):
        proteins[rec.id] = str(rec.seq)

    return proteins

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
    faa_path = species_dir / f"{species}.faa"
    refseq_proteins = load_refseq_proteins(faa_path)

    found_any = {g: False for g in GENES_TARGET}

    for gene in db.features_of_type("gene"):
        symbol = get_gene_symbol(gene)

        if symbol is None or symbol.upper() not in GENES_TARGET:
            continue

        gene_symbol = symbol.upper()

        gene_id = get_gene_id(gene)

        if gene_is_pseudogene(gene):
            rows.append([
                species,
                gene_symbol,
                gene_id,
                "-",
                "-",
                "PSEUDOGENE",
                0,
                0,
                0,
                False,
                "gene_biotype=pseudogene",
                "Pseudogene_detectado"
            ])
            continue
        if symbol is None or symbol.upper() not in GENES_TARGET:
            continue
        gene_symbol = symbol.upper()
        found_any[gene_symbol] = True
        gene_id = get_gene_id(gene)

        mrnas = list(db.children(gene, featuretype="mRNA"))
        if not mrnas:
            # some annotations attach CDS directly under gene (rare, but handle it)
            mrnas = [gene]

        transcripts = []

        for mrna in mrnas:

            cds_children = list(db.children(
                mrna,
                featuretype="CDS",
                order_by="start"
            ))

            if species == "Callithrix_jacchus" and gene_symbol == "APOBEC3G":
                print("\n=== APOBEC3G DEBUG ===")

                for i, cds in enumerate(cds_children, 1):
                    print(
                        i,
                        cds.seqid,
                        cds.start,
                        cds.end,
                        "phase=",
                        cds.frame
                    )
            
            transl_exceptions = parse_transl_except(cds_children)

            quality_flags = get_quality_flags(mrna, cds_children)
            low_confidence = (
                "partial=true" in quality_flags
                or any("exception" in x for x in quality_flags)
            )

            seq, n_exons, protein_id = extract_cds_seq(
                db,
                genome,
                mrna
            )

            if seq:
                transcripts.append({
                    "mrna_id": mrna.id,
                    "transcript_id": mrna.attributes.get("transcript_id", [mrna.id])[0],
                    "protein_id": protein_id,
                    "seq": seq,
                    "n_exons": n_exons,
                    "gene_id": gene_id,
                    "low_confidence": low_confidence,
                    "quality_flags": quality_flags,
                    "transl_exceptions": transl_exceptions,
                })

        if not transcripts:
            rows.append([species, gene_symbol, "GENE_FOUND", "NO_CDS", "-", "gen anotado pero sin CDS resoluble"])
            continue

        # write all isoforms
        cds_records = []
        prot_records = []
        for transcript in transcripts:

            rec_id = f"{species}_{gene_symbol}_{transcript['mrna_id']}"

            cds_seq = transcript["seq"]

            # Siempre guardamos el CDS original
            cds_records.append((rec_id, cds_seq))

            remainder = len(cds_seq) % 3

            if remainder == 0:
                cds_for_translation = cds_seq
                transcript["complete_cds"] = True
                warning = ""
            else:
                cds_for_translation = cds_seq[:-remainder]
                transcript["complete_cds"] = False
                warning = (
                    f"Partial CDS ({remainder} nt recortado(s) para traducción)"
                )

            protein = str(
                Seq(cds_for_translation).translate()
            )

            # Contar STOP internos (no contar el STOP terminal)
            if protein.endswith("*"):
                internal_stops = protein[:-1].count("*")
            else:
                internal_stops = protein.count("*")

            if internal_stops > 0 and transcript["low_confidence"]:
                transcript["status"] = "LOW_CONFIDENCE"
            elif internal_stops > 0:
                transcript["status"] = "INTERNAL_STOP"
            else:
                transcript["status"] = "OK"

            prefer_refseq = (
                transcript["low_confidence"]
                and internal_stops > 0
                and any(
                    "annotated by transcript or proteomic data" in x
                    for x in transcript["quality_flags"]
                )
            )

            warning_parts = []

            if warning:
                warning_parts.append(warning)

            if internal_stops > 0:
                warning_parts.append(f"STOP_INTERNO x{internal_stops}")

            if transcript["quality_flags"]:
                warning_parts.extend(transcript["quality_flags"])

            transcript["warning"] = " | ".join(warning_parts)

            transcript["protein_length"] = len(protein)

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
        longest_transcript = max(
            transcripts,
            key=lambda x: len(x["seq"])
        )

        longest_id = f"{species}_{gene_symbol}_{longest_transcript['mrna_id']}"
        longest_seq = longest_transcript["seq"]
        longest_seq_for_translation = longest_seq

        if len(longest_seq) % 3 != 0:
            longest_seq_for_translation = longest_seq[:-(len(longest_seq) % 3)]

        protein_source = "genomic_translation"

        if (
            longest_transcript["protein_id"] in refseq_proteins
            and longest_transcript["low_confidence"]
            and "STOP_INTERNO" in longest_transcript["warning"]
        ):
            longest_prot = refseq_proteins[
                longest_transcript["protein_id"]
            ]
            protein_source = "refseq"

        else:
            longest_prot = str(
                Seq(longest_seq_for_translation).translate()
            )

        rep_cds_file = OUT_CDS / gene_symbol / f"{species}_{gene_symbol}_longest_cds.fna"
        rep_prot_file = OUT_PROT / gene_symbol / f"{species}_{gene_symbol}_longest_protein.faa"
        with open(rep_cds_file, "w") as f:
            f.write(f">{species}_{gene_symbol}\n{longest_seq}\n")
        with open(rep_prot_file, "w") as f:
            f.write(f">{species}_{gene_symbol}\n{longest_prot}\n")

        rows.append([
            species,
            gene_symbol,
            longest_transcript["gene_id"],
            longest_transcript["transcript_id"],
            longest_transcript["protein_id"],
            "YES",
            len(transcripts),
            len(longest_seq),
            longest_transcript["protein_length"],
            longest_transcript["complete_cds"],
            longest_transcript["warning"],
            longest_transcript["low_confidence"],
            protein_source,
            longest_transcript["status"],
        ])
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
        f.write(
            "Species\tGene\tGeneID\tTranscriptID\tProteinID\tFound\tIsoforms\tLongestCDS_nt\tProteinAA\tCompleteCDS\tWarning\tLowConfidence\tStatus\tProteinSource\n"
        )
        for row in all_rows:
            f.write("\t".join(map(str, row)) + "\n")

    print("\nExtraccion finalizada.")
    print("Reporte:", LOG_PATH)


if __name__ == "__main__":
    main()
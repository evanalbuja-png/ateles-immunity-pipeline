#!/usr/bin/env python3
"""
extract_ateles_full_proteome_v2.py

Versión final de extracción del proteoma completo de Ateles, corrigiendo la causa
más probable del "Killed" (OOM):

1. dbfn=":memory:" -> dbfn=<archivo en disco>. gffutils/SQLite en disco
   usa memoria virtual paginada por el SO en vez de tener que caber
   entero en RAM.
2. disable_infer_genes=True, disable_infer_transcripts=True: si el
   GFF de Maker ya trae features 'gene' y 'mRNA' explícitas (que sí
   trae), gffutils NO necesita inferirlas escaneando relaciones --
   ese paso de inferencia es notoriamente pesado en RAM para genomas
   grandes y es innecesario aquí.
3. Si ya filtraste el gff con filter_gff_to_genemodels.sh, este script
   asume que solo quedan gene/mRNA/exon/CDS/UTR (menos objetos = menos RAM).
4. Checkpoint: si el .db ya existe de un intento anterior, lo reutiliza
   en vez de reconstruirlo (usa --rebuild-db para forzar).

Uso:
    python extract_ateles_full_proteome_v2.py \
        --fasta ~/inabio_work/ateles/Ateles_fusciceps.fasta \
        --gff   ~/inabio_work/ateles/Ateles_fusciceps.genemodels.gff3 \
        --out-faa    results/ateles/Ateles_fusciceps_full_proteome.faa \
        --out-report results/ateles/ateles_translation_report.tsv
"""

import argparse
import sys
from pathlib import Path

import gffutils
from pyfaidx import Fasta
from Bio.Seq import Seq


def reverse_complement(seq: str) -> str:
    return str(Seq(seq).reverse_complement())


def stitch_and_translate(genome: Fasta, cds_features: list):
    strand = cds_features[0].strand
    ordered = sorted(cds_features, key=lambda f: f.start)

    nt_chunks = []
    for f in ordered:
        chunk = genome[f.seqid][f.start - 1:f.end].seq
        nt_chunks.append(chunk)

    nt_seq = "".join(nt_chunks)
    if strand == "-":
        nt_seq = reverse_complement(nt_seq)

    trim = len(nt_seq) % 3
    incomplete_codon = trim != 0
    nt_seq_for_translation = nt_seq[: -trim] if trim else nt_seq

    aa_seq = str(Seq(nt_seq_for_translation).translate(to_stop=False))
    return nt_seq, aa_seq, incomplete_codon


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--gff", required=True)
    ap.add_argument("--out-faa", required=True)
    ap.add_argument("--out-report", required=True)
    ap.add_argument("--db-path", default=None,
                     help="Ruta del .db de gffutils en disco (default: junto al gff)")
    ap.add_argument("--rebuild-db", action="store_true",
                     help="Forzar reconstrucción del .db aunque ya exista")
    args = ap.parse_args()

    Path(args.out_faa).parent.mkdir(parents=True, exist_ok=True)
    Path(args.out_report).parent.mkdir(parents=True, exist_ok=True)

    db_path = args.db_path or (str(Path(args.gff).with_suffix("")) + ".gffutils.db")

    print(f"[1/3] Cargando genoma {args.fasta}", file=sys.stderr)
    genome = Fasta(args.fasta)

    if Path(db_path).exists() and not args.rebuild_db:
        print(f"[2/3] Reutilizando base gffutils existente: {db_path}", file=sys.stderr)
        db = gffutils.FeatureDB(db_path, keep_order=False)
    else:
        print(f"[2/3] Construyendo base gffutils EN DISCO: {db_path}", file=sys.stderr)
        print("      (esto puede tardar varios minutos con un genoma de 2.6 Gb, es normal)",
              file=sys.stderr)
        db = gffutils.create_db(
            args.gff,
            dbfn=db_path,
            force=True,
            keep_order=False,
            merge_strategy="create_unique",
            disable_infer_genes=True,
            disable_infer_transcripts=True,
            sort_attribute_values=False,
        )
        print(f"      Base construida y guardada en disco: {db_path}", file=sys.stderr)
        print("      (si el script vuelve a fallar más adelante, puedes re-correrlo",
              file=sys.stderr)
        print("       SIN --rebuild-db para saltarte este paso, ya quedó guardado)",
              file=sys.stderr)

    n_genes = 0
    n_translated = 0
    n_internal_stop = 0
    n_incomplete = 0
    n_no_cds = 0

    print(f"[3/3] Traduciendo genes y escribiendo {args.out_faa}", file=sys.stderr)
    with open(args.out_faa, "w") as out_fasta, open(args.out_report, "w") as out_report:
        out_report.write(
            "gene_id\tmrna_id\tcontig\tstrand\tn_exons\tlen_aa\t"
            "has_internal_stop\tincomplete_final_codon\tstatus\n"
        )

        for gene in db.features_of_type("gene"):
            n_genes += 1
            if n_genes % 2000 == 0:
                print(f"      ...{n_genes} genes procesados", file=sys.stderr)

            mrnas = list(db.children(gene, featuretype=("mRNA", "transcript")))
            if not mrnas:
                out_report.write(f"{gene.id}\tNA\t{gene.seqid}\t{gene.strand}\t0\t0\tNA\tNA\tno_mrna\n")
                continue

            best = None
            for mrna in mrnas:
                cds_list = list(db.children(mrna, featuretype="CDS"))
                if not cds_list:
                    continue
                total_len = sum(f.end - f.start + 1 for f in cds_list)
                if best is None or total_len > best[1]:
                    best = (mrna, total_len, cds_list)

            if best is None:
                n_no_cds += 1
                out_report.write(f"{gene.id}\tNA\t{gene.seqid}\t{gene.strand}\t0\t0\tNA\tNA\tno_cds\n")
                continue

            mrna, total_len, cds_list = best
            try:
                nt_seq, aa_seq, incomplete = stitch_and_translate(genome, cds_list)
            except Exception as e:
                out_report.write(
                    f"{gene.id}\t{mrna.id}\t{gene.seqid}\t{gene.strand}\t"
                    f"{len(cds_list)}\t0\tNA\tNA\ttranslation_error:{e}\n"
                )
                continue

            has_internal_stop = "*" in aa_seq[:-1]
            if has_internal_stop:
                n_internal_stop += 1
            if incomplete:
                n_incomplete += 1

            aa_clean = aa_seq.rstrip("*")
            out_fasta.write(f">{gene.id} gene_model=maker mrna={mrna.id} contig={gene.seqid}\n")
            out_fasta.write(aa_clean + "\n")

            n_translated += 1
            out_report.write(
                f"{gene.id}\t{mrna.id}\t{gene.seqid}\t{gene.strand}\t"
                f"{len(cds_list)}\t{len(aa_clean)}\t{has_internal_stop}\t{incomplete}\ttranslated\n"
            )

    print(f"\nGenes totales en gff:      {n_genes}", file=sys.stderr)
    print(f"Traducidos exitosamente:   {n_translated}", file=sys.stderr)
    print(f"Sin mRNA/CDS:              {n_no_cds}", file=sys.stderr)
    print(f"Con codón de paro interno: {n_internal_stop}  <- NO se descartaron, quedan marcados", file=sys.stderr)
    print(f"Con codón final incompleto:{n_incomplete}", file=sys.stderr)
    print(f"\nComparar {n_genes} contra los 31,417 genes reportados en Pozo et al. 2024", file=sys.stderr)


if __name__ == "__main__":
    main()

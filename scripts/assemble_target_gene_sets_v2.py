#!/usr/bin/env python3
"""
assemble_target_gene_sets_v2.py

Versión curada del ensamblaje de conjuntos de genes diana, con corrección de
comportamiento importante: si --species-dir no contiene los .faa
esperados para alguna especie, el script se DETIENE con un error
claro en vez de continuar y escribir FASTA incompletos en silencio
(que es exactamente lo que pasó al usar
--species-dir results/orthofinder/curated_targets por error --
esa carpeta no tiene los .faa organizados, solo TSVs de mapeo/QC).

Uso (nota --species-dir correcto):
    python assemble_target_gene_sets_v2.py \
        --orthogroups results/orthofinder/Results_Aug09/Orthogroups/Orthogroups.tsv \
        --qc results/orthofinder/curated_targets/orthogroup_candidate_qc.tsv \
        --species-dir data/genomes/organized \
        --ateles-hits results/ateles/target_gene_hits/ateles_target_gene_hits.tsv \
        --ateles-proteome results/ateles/Ateles_fusciceps_full_proteome.faa \
        --out-dir results/target_gene_sets
"""

import argparse
import csv
import sys
from pathlib import Path

from Bio import SeqIO

SPECIES_LIST = ["Aotus_nancymaae", "Callithrix_jacchus", "Cebus_imitator",
                 "Homo_sapiens", "Macaca_mulatta", "Pan_troglodytes",
                 "Saimiri_boliviensis", "Sapajus_apella"]


def load_orthogroups(path: str) -> dict:
    og_to_species_proteins = {}
    with open(path) as fh:
        reader = csv.reader(fh, delimiter="\t")
        header = next(reader)
        species_cols = header[1:]
        for row in reader:
            og_id = row[0]
            species_proteins = {}
            for sp, cell in zip(species_cols, row[1:]):
                if cell.strip():
                    ids = [x.strip() for x in cell.split(",")]
                    species_proteins[sp] = ids
            og_to_species_proteins[og_id] = species_proteins
    return og_to_species_proteins


def load_species_faa_index(species_dir: str, species_list: list) -> dict:
    """Carga id -> SeqRecord por especie. VALIDA que cada especie cargó
    al menos una secuencia; si no, aborta con error claro (a diferencia
    de la v1, que solo avisaba y seguía)."""
    index = {}
    missing = []
    empty = []
    for sp in species_list:
        faa_path = Path(species_dir) / sp / f"{sp}.faa"
        if not faa_path.exists():
            missing.append(str(faa_path))
            continue
        sp_index = {}
        for record in SeqIO.parse(str(faa_path), "fasta"):
            sp_index[record.id] = record
        if len(sp_index) == 0:
            empty.append(str(faa_path))
        index[sp] = sp_index
        print(f"  {sp}: {len(sp_index)} secuencias cargadas desde {faa_path}", file=sys.stderr)

    if missing or empty:
        print("\nERROR FATAL: no se pudieron cargar todas las especies de referencia.", file=sys.stderr)
        if missing:
            print(f"  Archivos no encontrados ({len(missing)}):", file=sys.stderr)
            for m in missing:
                print(f"    {m}", file=sys.stderr)
        if empty:
            print(f"  Archivos encontrados pero vacíos ({len(empty)}):", file=sys.stderr)
            for e in empty:
                print(f"    {e}", file=sys.stderr)
        print("\nVerifica que --species-dir apunte al directorio con subcarpetas por especie", file=sys.stderr)
        print("(ej: data/genomes/organized), NO al directorio de resultados curados de OrthoFinder.", file=sys.stderr)
        sys.exit(1)

    return index


def load_ateles_hits(path: str) -> dict:
    hits = {}
    with open(path) as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            hits[row["target_gene"]] = row
    return hits


def load_ateles_proteome_index(path: str) -> dict:
    idx = {}
    for record in SeqIO.parse(path, "fasta"):
        idx[record.id] = record
    return idx


def load_qc_table(path: str) -> list:
    rows = []
    with open(path) as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            rows.append(row)
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--orthogroups", required=True)
    ap.add_argument("--qc", required=True)
    ap.add_argument("--species-dir", required=True)
    ap.add_argument("--ateles-hits", required=True)
    ap.add_argument("--ateles-proteome", required=True)
    ap.add_argument("--out-dir", required=True)
    args = ap.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    print("[1/5] Cargando Orthogroups.tsv", file=sys.stderr)
    og_table = load_orthogroups(args.orthogroups)

    print("[2/5] Cargando QC de orthogroups candidatos", file=sys.stderr)
    qc_rows = load_qc_table(args.qc)

    print("[3/5] Indexando .faa de las 8 especies de referencia (con validación)", file=sys.stderr)
    species_index = load_species_faa_index(args.species_dir, SPECIES_LIST)

    print("[4/5] Cargando hits de Ateles y su proteoma completo", file=sys.stderr)
    ateles_hits = load_ateles_hits(args.ateles_hits)
    ateles_index = load_ateles_proteome_index(args.ateles_proteome)

    print("[5/5] Ensamblando un fasta por orthogroup candidato + resumen", file=sys.stderr)
    summary_path = out_dir / "assembly_summary.tsv"
    n_incomplete_og = 0

    with open(summary_path, "w") as summary:
        summary.write(
            "target_gene\torthogroup\tsingle_copy_all_8\tn_ref_species_expected\t"
            "n_ref_written\tn_ateles_written\ttotal_written\tateles_included\t"
            "ateles_gene_id\tateles_pident\tateles_evalue\tout_fasta\tstatus\n"
        )

        for row in qc_rows:
            og_id = row["orthogroup"]
            gene = row["target"]
            single_copy = row.get("single_copy_all_8", "NA")

            species_proteins = og_table.get(og_id, {})
            if not species_proteins:
                print(f"AVISO: {og_id} no encontrado en Orthogroups.tsv, se omite", file=sys.stderr)
                continue

            expected_ref_count = sum(len(ids) for ids in species_proteins.values())

            out_fasta_path = out_dir / f"{gene}__{og_id}.faa"
            n_ref_written = 0
            with open(out_fasta_path, "w") as out_fasta:
                for sp, ids in species_proteins.items():
                    sp_index = species_index.get(sp, {})
                    for pid in ids:
                        record = sp_index.get(pid)
                        if record is None:
                            print(f"AVISO: {pid} ({sp}) no encontrado en el .faa de {sp} "
                                  f"para {og_id}", file=sys.stderr)
                            continue
                        SeqIO.write(record, out_fasta, "fasta")
                        n_ref_written += 1

                ateles_included = "NO"
                ateles_gene_id = "NA"
                ateles_pident = "NA"
                ateles_evalue = "NA"
                n_ateles_written = 0
                hit = ateles_hits.get(gene)
                if hit:
                    ateles_gene_id = hit["ateles_gene_id"]
                    ateles_record = ateles_index.get(ateles_gene_id)
                    if ateles_record:
                        ateles_record.id = f"Ateles_fusciceps|{ateles_gene_id}"
                        ateles_record.description = (
                            f"identified_by_homology pident={hit['pident']} evalue={hit['evalue']}"
                        )
                        SeqIO.write(ateles_record, out_fasta, "fasta")
                        n_ateles_written = 1
                        ateles_included = "YES"
                        ateles_pident = hit["pident"]
                        ateles_evalue = hit["evalue"]
                    else:
                        print(f"AVISO: {ateles_gene_id} no encontrado en el proteoma de Ateles", file=sys.stderr)

            total_written = n_ref_written + n_ateles_written
            status = "OK"
            if n_ref_written < expected_ref_count:
                status = f"INCOMPLETE_REF({n_ref_written}/{expected_ref_count})"
                n_incomplete_og += 1
            if n_ref_written == 0:
                status = "FATAL_NO_REF_SEQUENCES"
                n_incomplete_og += 1

            summary.write(
                f"{gene}\t{og_id}\t{single_copy}\t{expected_ref_count}\t"
                f"{n_ref_written}\t{n_ateles_written}\t{total_written}\t{ateles_included}\t"
                f"{ateles_gene_id}\t{ateles_pident}\t{ateles_evalue}\t{out_fasta_path.name}\t{status}\n"
            )

    print(f"\nListo. Fastas por gen en: {out_dir}", file=sys.stderr)
    print(f"Resumen: {summary_path}", file=sys.stderr)
    if n_incomplete_og:
        print(f"\nADVERTENCIA: {n_incomplete_og} orthogroup(s) quedaron con secuencias de "
              f"referencia incompletas o ausentes. Revisa la columna 'status' en "
              f"{summary_path} antes de pasar a MAFFT.", file=sys.stderr)
    else:
        print("\nTodos los orthogroups quedaron con el número esperado de secuencias de referencia.",
              file=sys.stderr)


if __name__ == "__main__":
    main()

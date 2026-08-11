#!/usr/bin/env bash
# identify_ateles_target_genes_v2.sh
#
# Reemplaza a identify_ateles_target_genes.sh: en vez de re-derivar
# queries por grep de nombre sobre los .faa organizados (que ya
# fallaba en semanas anteriores para varios genes), usa DIRECTAMENTE
# tus 248 proteínas de referencia ya curadas en
# results/ateles/reference_queries, las mismas que usaste para
# mapear contra Orthogroups.tsv (reference_protein_to_orthogroup.tsv).
#
# Esto además permite, en el paso final, saber automáticamente a qué
# gen objetivo Y a qué orthogroup pertenece cada query, sin tener que
# adivinarlo del texto del header.
#
# Uso:
#   bash identify_ateles_target_genes_v2.sh \
#       --ateles-proteome results/ateles/Ateles_fusciceps_full_proteome.faa \
#       --ref-queries-dir results/ateles/reference_queries \
#       --ref-map results/orthofinder/curated_targets/reference_protein_to_orthogroup.tsv \
#       --out-dir results/ateles/target_gene_hits

set -euo pipefail

ATELES_PROTEOME=""
REF_QUERIES_DIR="results/ateles/reference_queries"
REF_MAP="results/orthofinder/curated_targets/reference_protein_to_orthogroup.tsv"
OUT_DIR="results/ateles/target_gene_hits"

while [[ $# -gt 0 ]]; do
    case "$1" in
        --ateles-proteome) ATELES_PROTEOME="$2"; shift 2;;
        --ref-queries-dir) REF_QUERIES_DIR="$2"; shift 2;;
        --ref-map) REF_MAP="$2"; shift 2;;
        --out-dir) OUT_DIR="$2"; shift 2;;
        *) echo "Argumento desconocido: $1"; exit 1;;
    esac
done

[ -z "$ATELES_PROTEOME" ] && { echo "Falta --ateles-proteome"; exit 1; }
[ -f "$REF_MAP" ] || { echo "No existe $REF_MAP"; exit 1; }
[ -d "$REF_QUERIES_DIR" ] || { echo "No existe $REF_QUERIES_DIR"; exit 1; }

mkdir -p "$OUT_DIR"

echo "=== 1. Consolidando las 248 proteínas de referencia en un solo fasta query ==="
QUERY_ALL="$OUT_DIR/all_reference_queries.faa"
find "$REF_QUERIES_DIR" -iname "*.fa" -o -iname "*.faa" -o -iname "*.fasta" | sort | xargs cat > "$QUERY_ALL"
N_Q=$(grep -c "^>" "$QUERY_ALL")
echo "Queries consolidadas: $N_Q (esperado: 248 según reference_protein_to_orthogroup.tsv)"
if [ "$N_Q" -ne 248 ]; then
    echo "AVISO: el conteo no coincide con 248. Revisa la estructura real de $REF_QUERIES_DIR"
    echo "(puede que sea un solo archivo combinado en vez de varios; ajusta el find de arriba)."
fi

echo
echo "=== 2. Base DIAMOND del proteoma completo de Ateles (31,417 genes) ==="
diamond makedb --in "$ATELES_PROTEOME" --db "$OUT_DIR/ateles_full_proteome"

echo
echo "=== 3. DIAMOND blastp: 248 referencias -> proteoma de Ateles ==="
diamond blastp \
    --query "$QUERY_ALL" \
    --db "$OUT_DIR/ateles_full_proteome" \
    --outfmt 6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore \
    --max-target-seqs 3 \
    --evalue 1e-10 \
    --out "$OUT_DIR/blastp_hits_raw.tsv"

N_HITS=$(wc -l < "$OUT_DIR/blastp_hits_raw.tsv")
echo "Hits totales (antes de filtrar mejor hit): $N_HITS"

echo
echo "=== 4. Cruzando hits con reference_protein_to_orthogroup.tsv para saber gen+orthogroup ==="
python3 - "$REF_MAP" "$OUT_DIR/blastp_hits_raw.tsv" "$OUT_DIR/ateles_target_gene_hits.tsv" <<'PYEOF'
import sys
import csv
from collections import defaultdict

ref_map_path, hits_path, out_path = sys.argv[1], sys.argv[2], sys.argv[3]

# reference_protein_to_orthogroup.tsv: se asume que trae al menos las
# columnas protein_id, target_gene, orthogroup (nombres exactos pueden
# variar -- se detectan por encabezado)
with open(ref_map_path) as fh:
    reader = csv.DictReader(fh, delimiter="\t")
    fieldnames = reader.fieldnames
    protein_col = next((c for c in fieldnames if "protein" in c.lower()), fieldnames[0])
    gene_col = next((c for c in fieldnames if "target" in c.lower() or "gene" in c.lower()), None)
    og_col = next((c for c in fieldnames if "orthogroup" in c.lower() or c.lower() == "og"), None)

    ref_info = {}
    for row in reader:
        ref_info[row[protein_col]] = {
            "gene": row.get(gene_col, "NA") if gene_col else "NA",
            "orthogroup": row.get(og_col, "NA") if og_col else "NA",
        }

# mejor hit por proteina query (mayor bitscore)
best = {}
with open(hits_path) as fh:
    for line in fh:
        cols = line.rstrip("\n").split("\t")
        qseqid, sseqid, pident, length = cols[0], cols[1], cols[2], cols[3]
        evalue, bitscore = cols[10], float(cols[11])
        if qseqid not in best or bitscore > best[qseqid][0]:
            best[qseqid] = (bitscore, sseqid, pident, length, evalue)

# agregamos a nivel de gen objetivo: nos quedamos con el mejor hit
# entre TODAS las queries que pertenecen a ese gen
by_gene_best = {}
for qseqid, (bitscore, sseqid, pident, length, evalue) in best.items():
    # el id de la query puede traer version/accession con o sin espacio
    base_id = qseqid.split()[0]
    info = ref_info.get(base_id) or ref_info.get(qseqid)
    if info is None:
        continue
    gene = info["gene"]
    if gene not in by_gene_best or bitscore > by_gene_best[gene][0]:
        by_gene_best[gene] = (bitscore, qseqid, sseqid, pident, length, evalue, info["orthogroup"])

with open(out_path, "w") as out:
    out.write("target_gene\tbest_reference_query\tateles_gene_id\tpident\tlength\tevalue\tbitscore\torthogroup\n")
    for gene, (bitscore, qseqid, sseqid, pident, length, evalue, og) in sorted(by_gene_best.items()):
        out.write(f"{gene}\t{qseqid}\t{sseqid}\t{pident}\t{length}\t{evalue}\t{bitscore}\t{og}\n")

print(f"Genes objetivo con hit en Ateles: {len(by_gene_best)}", file=sys.stderr)
print(f"Escrito: {out_path}", file=sys.stderr)
PYEOF

echo
echo "=== RESULTADO ==="
column -t "$OUT_DIR/ateles_target_gene_hits.tsv"
echo
echo "Genes objetivo (de los 12 esperados) SIN fila en esta tabla = sin hit"
echo "en el proteoma de Ateles. Regístralos como candidatos a pseudogenización"
echo "o pérdida en el ensamblaje, no los descartes silenciosamente."

#!/usr/bin/env bash
# rerun_identify_clean_queries.sh
#
# Vuelve a correr la identificación de genes objetivo en Ateles, pero
# excluyendo explícitamente results/ateles/reference_queries/legacy/,
# y compara contra el resultado anterior -- en particular para ver si
# esto resuelve los casos APOBEC3H/CD4/OAS1 (que salieron sin
# orthogroup asignado en la corrida anterior, posiblemente porque el
# "mejor hit" para esos genes venía del archivo legacy).

set -euo pipefail

ATELES_PROTEOME="${1:?Pasa la ruta del proteoma de Ateles}"
REF_QUERIES_DIR="${2:-results/ateles/reference_queries}"
REF_MAP="${3:-results/orthofinder/curated_targets/reference_protein_to_orthogroup.tsv}"
OUT_DIR="${4:-results/ateles/target_gene_hits_clean}"
OLD_HITS="${5:-results/ateles/target_gene_hits/ateles_target_gene_hits.tsv}"

mkdir -p "$OUT_DIR"

echo "=== 1. Consolidando queries EXCLUYENDO legacy/ ==="
QUERY_ALL="$OUT_DIR/all_reference_queries_clean.faa"
find "$REF_QUERIES_DIR" \( -iname "*.fa" -o -iname "*.faa" -o -iname "*.fasta" \) \
    -not -path "*/legacy/*" | sort | xargs cat > "$QUERY_ALL"
N_Q=$(grep -c "^>" "$QUERY_ALL")
echo "Queries limpias: $N_Q (esperado: 248)"
if [ "$N_Q" -ne 248 ]; then
    echo "AVISO: sigue sin dar 248. Revisa si hay más archivos legacy/duplicados en otras subcarpetas."
fi

echo
echo "=== 2. Base DIAMOND del proteoma de Ateles ==="
diamond makedb --in "$ATELES_PROTEOME" --db "$OUT_DIR/ateles_full_proteome"

echo
echo "=== 3. DIAMOND blastp: queries limpias -> proteoma de Ateles ==="
diamond blastp \
    --query "$QUERY_ALL" \
    --db "$OUT_DIR/ateles_full_proteome" \
    --outfmt 6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore \
    --max-target-seqs 3 \
    --evalue 1e-10 \
    --out "$OUT_DIR/blastp_hits_raw.tsv"

echo
echo "=== 4. Cruzando con reference_protein_to_orthogroup.tsv (igual que antes) ==="
python3 - "$REF_MAP" "$OUT_DIR/blastp_hits_raw.tsv" "$OUT_DIR/ateles_target_gene_hits.tsv" <<'PYEOF'
import sys, csv

ref_map_path, hits_path, out_path = sys.argv[1], sys.argv[2], sys.argv[3]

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

best = {}
with open(hits_path) as fh:
    for line in fh:
        cols = line.rstrip("\n").split("\t")
        qseqid, sseqid = cols[0], cols[1]
        bitscore = float(cols[11])
        if qseqid not in best or bitscore > best[qseqid][0]:
            best[qseqid] = (bitscore, sseqid, cols[2], cols[3], cols[10])

by_gene_best = {}
for qseqid, (bitscore, sseqid, pident, length, evalue) in best.items():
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
PYEOF

echo
echo "=== 5. Comparando contra el resultado anterior (con legacy incluido) ==="
if [ -f "$OLD_HITS" ]; then
    echo "--- Genes donde el ateles_gene_id CAMBIÓ ---"
    join -t $'\t' -1 1 -2 1 \
        <(tail -n +2 "$OLD_HITS" | sort -k1,1) \
        <(tail -n +2 "$OUT_DIR/ateles_target_gene_hits.tsv" | sort -k1,1) \
        -o 1.1,1.3,2.3,1.8,2.8 2>/dev/null | \
        awk -F'\t' '$2 != $3 || $4 != $5 {print}' || echo "(sin cambios detectados, o formato distinto -- revisa manualmente)"
    echo
    echo "--- Estado específico de APOBEC3H, CD4, OAS1 (los que quedaron sin orthogroup antes) ---"
    grep -E "^(APOBEC3H|CD4|OAS1)\b" "$OUT_DIR/ateles_target_gene_hits.tsv"
else
    echo "No se encontró el resultado anterior en $OLD_HITS para comparar"
fi

echo
echo "Si APOBEC3H/CD4/OAS1 ahora SÍ muestran un orthogroup: confirmado que el legacy"
echo "file era la causa, y results/target_gene_sets/ debe regenerarse una vez más"
echo "con assemble_target_gene_sets_v2.py usando este ateles_target_gene_hits.tsv limpio."
echo "Si SIGUEN sin orthogroup: el problema es otro (esas proteínas de referencia"
echo "realmente no tienen orthogroup en Orthogroups.tsv, no relacionado al legacy file)."

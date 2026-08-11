#!/usr/bin/env bash
# disambiguate_tlr1_paralogs.sh
#
# TLR1 y TLR6 tienen 68% de identidad (fuente: R&D Systems Toll-like
# Receptor Family review) -- suficiente para que una búsqueda por
# homología confunda ambos, especialmente contra Ateles (divergente).
# En vez de re-correr BLAST a ciegas, primero miramos el nombre de
# producto que YA trae la proteína humana dentro de cada orthogroup
# candidato: los headers RefSeq son informativos y esto resuelve el
# caso de inmediato en la mayoría de casos.
#
# Uso:
#   bash disambiguate_tlr1_paralogs.sh results/target_gene_sets

set -euo pipefail
TARGET_SETS_DIR="${1:-results/target_gene_sets}"

for og in OG0013202 OG0013207; do
    f="$TARGET_SETS_DIR/TLR1__${og}.faa"
    if [ ! -f "$f" ]; then
        echo "$og: archivo no encontrado ($f)"
        continue
    fi
    echo "=== $og ==="
    echo "--- Header de Homo_sapiens en este orthogroup ---"
    grep "^>" "$f" | grep -i "sapiens\|homo" || echo "  (no se encontró header de Homo_sapiens, revisa manualmente)"
    echo
    echo "--- Todos los headers de este orthogroup (para contexto) ---"
    grep "^>" "$f"
    echo
done

echo "=============================================="
echo "INTERPRETACIÓN"
echo "=============================================="
echo "Si un header dice explícitamente 'toll-like receptor 1' y el otro"
echo "'toll-like receptor 6' (o 10) -- caso resuelto: uno de los dos"
echo "'candidatos a TLR1' en realidad es un parálogo distinto y debe"
echo "sacarse de la lista de candidatos de TLR1 (puede quedarse como su"
echo "propio gen si te interesa, pero no compite por el mismo alineamiento)."
echo
echo "Si AMBOS headers dicen 'toll-like receptor 1' (ej. por isoformas"
echo "o anotaciones duplicadas en RefSeq), entonces sí hace falta un BLAST"
echo "cruzado real: alinea la secuencia humana de cada orthogroup contra"
echo "NP_003254.2 (TLR1 humano) y NP_006059.2 (TLR6 humano) y compara"
echo "cuál da mayor identidad -- ese es el orthogroup correcto para TLR1."

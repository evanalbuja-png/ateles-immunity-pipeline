#!/usr/bin/env bash
set -euo pipefail

FASTA="${1:?Uso: bash check_apobec3g_paralog_purity.sh <fasta>}"

echo "=== APOBEC3 PARALOG PURITY CHECK ==="
echo "FASTA: $FASTA"
echo

echo "=== TOTAL DE SECUENCIAS ==="
grep -c '^>' "$FASTA"

echo
echo "=== DESGLOSE POR PRODUCTO APOBEC3 ==="

grep '^>' "$FASTA" \
    | grep -ioE 'APOBEC[- ]?3[A-H]' \
    | sort \
    | uniq -c \
    | sort -rn

echo
echo "=== HEADERS SIN ANOTACIÓN APOBEC3[A-H] ==="

grep '^>' "$FASTA" \
    | grep -iEv 'APOBEC[- ]?3[A-H]' \
    || echo "(ninguno)"

echo
echo "=== SECUENCIAS POR ESPECIE ==="

grep '^>' "$FASTA" \
    | sed -E 's/.*\[([^]]+)\].*/\1/' \
    | sort \
    | uniq -c

echo
echo "=== INTERPRETACIÓN ==="

echo "Un orthogroup con múltiples miembros APOBEC3A-H"
echo "se considera mixto y NO debe utilizarse directamente"
echo "como conjunto de ortólogos de APOBEC3G."

echo
echo "Para APOBEC3G se debe conservar únicamente:"
echo "1) secuencias explícitamente anotadas como APOBEC-3G,"
echo "2) una representación apropiada por especie,"
echo "3) el candidato de Ateles respaldado por homología."


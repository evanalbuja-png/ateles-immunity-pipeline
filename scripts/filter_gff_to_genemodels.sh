#!/usr/bin/env bash
# filter_gff_to_genemodels.sh
#
# Reduce el GFF de Maker a solo las features necesarias para traducir
# genes (gene, mRNA, exon, CDS, five_prime_UTR, three_prime_UTR),
# descartando pistas de evidencia cruda (match, match_part,
# protein_match, EST_match, repeat, etc.) que Maker suele incluir en
# su GFF3 "completo" y que no necesitas para traducir proteínas.
#
# También copia fasta+gff filtrado al filesystem nativo (~/inabio_work)
# para evitar el overhead de I/O de /mnt/d/ que sigue activo en tu
# corrida actual (ver Log de que corriste esto desde /mnt/d/... otra vez).
#
# Uso:
#   bash filter_gff_to_genemodels.sh \
#       data/genomes/organized/Ateles_fusciceps/Ateles_fusciceps.gff \
#       data/genomes/organized/Ateles_fusciceps/Ateles_fusciceps.fasta

set -euo pipefail

GFF_IN="${1:?Pasa la ruta del gff original}"
FASTA_IN="${2:?Pasa la ruta del fasta}"

NATIVE_DIR="$HOME/inabio_work/ateles"
mkdir -p "$NATIVE_DIR"

GFF_OUT="$NATIVE_DIR/Ateles_fusciceps.genemodels.gff3"
FASTA_OUT="$NATIVE_DIR/Ateles_fusciceps.fasta"

echo "=== 1. Conteo de features ANTES de filtrar ==="
N_BEFORE=$(grep -vc "^#" "$GFF_IN")
echo "Total de líneas de feature: $N_BEFORE"

echo
echo "=== 2. Filtrando a solo gene/mRNA/exon/CDS/UTR ==="
{
    grep "^#" "$GFF_IN" || true
    awk -F'\t' '$3 ~ /^(gene|mRNA|transcript|exon|CDS|five_prime_UTR|three_prime_UTR)$/' "$GFF_IN"
} > "$GFF_OUT"

N_AFTER=$(grep -vc "^#" "$GFF_OUT")
echo "Features tras filtrar: $N_AFTER"
echo "Reducción: $(( 100 - (N_AFTER * 100 / N_BEFORE) ))%"

if [ "$N_AFTER" -eq 0 ]; then
    echo "ERROR: el filtro dejó el gff vacío. Revisa los nombres de feature reales con:"
    echo "  awk -F'\t' '\$0 !~ /^#/ {print \$3}' \"$GFF_IN\" | sort -u"
    echo "y ajusta el patrón del awk arriba a los nombres exactos que use tu anotación."
    exit 1
fi

echo
echo "=== 3. Copiando fasta al filesystem nativo (evita I/O de /mnt/d) ==="
rsync -aL --info=progress2 "$FASTA_IN" "$FASTA_OUT"

echo
echo "=== 4. Verificación rápida ==="
ORIG_SEQS=$(grep -c "^>" "$FASTA_IN")
NEW_SEQS=$(grep -c "^>" "$FASTA_OUT")
echo "Secuencias en fasta original: $ORIG_SEQS | copiado: $NEW_SEQS"
[ "$ORIG_SEQS" = "$NEW_SEQS" ] && echo "OK, coinciden." || echo "MISMATCH -- revisa la copia."

echo
echo "Listo. Usa estas rutas nativas para el script de traducción:"
echo "  --fasta $FASTA_OUT"
echo "  --gff   $GFF_OUT"

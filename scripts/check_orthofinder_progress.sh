#!/usr/bin/env bash
# check_orthofinder_progress.sh
# Diagnóstico NO destructivo del run de OrthoFinder en curso.
# No mata el proceso, solo inspecciona.

set -euo pipefail

RESULTS_DIR="${1:-results/orthofinder}"

echo "=== 1. ¿El proceso de orthofinder/diamond sigue vivo? ==="
ps aux | grep -E "orthofinder|diamond" | grep -v grep || echo "(no se encontró proceso activo)"

echo
echo "=== 2. ¿Dónde está corriendo (filesystem)? ==="
df -T "$RESULTS_DIR" 2>/dev/null || echo "No se pudo determinar el filesystem de $RESULTS_DIR"
echo "Si el tipo de filesystem es '9p' o la ruta empieza con /mnt/, ESE es tu cuello de botella."

echo
echo "=== 3. Uso de CPU vs I/O en este momento (10 segundos) ==="
if command -v iostat >/dev/null 2>&1; then
    iostat -x 1 3
else
    echo "iostat no instalado. Instala con: sudo apt install sysstat"
fi
echo "--- top (una pasada) ---"
top -b -n1 | head -20

echo
echo "=== 4. Progreso real del all-vs-all de DIAMOND ==="
WD=$(find "$RESULTS_DIR" -maxdepth 3 -type d -name "WorkingDirectory" | head -1)
if [ -z "$WD" ]; then
    echo "No se encontró WorkingDirectory dentro de $RESULTS_DIR"
    exit 0
fi
echo "WorkingDirectory: $WD"

echo
echo "--- Archivos de resultados de búsqueda (Blastn/Diamond) completados ---"
find "$WD" -maxdepth 1 -iname "*.txt.gz" -o -iname "Blast*" 2>/dev/null | sort

N_DONE=$(find "$WD" -maxdepth 1 -iname "Blast*_*.txt.gz" 2>/dev/null | wc -l)
echo
echo "Comparaciones completadas hasta ahora: $N_DONE de 64 esperadas"

echo
echo "--- Última modificación de archivos (para ver si avanza) ---"
find "$WD" -maxdepth 1 -type f -newermt "-5 minutes" 2>/dev/null | sort

echo
echo "=== 5. Log detallado de OrthoFinder (si existe) ==="
LOG=$(find "$RESULTS_DIR" -maxdepth 3 -iname "Log.txt" | head -1)
if [ -n "$LOG" ]; then
    echo "Últimas 20 líneas de $LOG:"
    tail -20 "$LOG"
else
    echo "No se encontró Log.txt todavía"
fi

echo
echo "=== INTERPRETACIÓN ==="
echo "- Si 'top' muestra diamond usando >80% de un core y df dice 9p/mnt -> cuello de botella de I/O confirmado."
echo "- Si N_DONE avanza en minutos sucesivos -> está progresando, solo es lento, puedes dejarlo o migrar."
echo "- Si N_DONE lleva igual >15-20 min y CPU está casi en 0% -> probablemente colgado, revisa RAM (free -h)."

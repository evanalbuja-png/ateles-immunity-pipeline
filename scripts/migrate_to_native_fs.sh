#!/usr/bin/env bash
# migrate_to_native_fs.sh
# Copia SOLO lo necesario para OrthoFinder al filesystem nativo ext4 (~/inabio_work),
# dejando el repo git completo en /mnt/d/ como está (con su historial y demás).
#
# Uso:
#   bash migrate_to_native_fs.sh /mnt/d/Documentos/Proyectos/INABIO/ateles-immunity-pipeline

set -euo pipefail

REPO_DIR="${1:?Debes pasar la ruta del repo, ej: /mnt/d/Documentos/Proyectos/INABIO/ateles-immunity-pipeline}"
NATIVE_WORK="$HOME/inabio_work/orthofinder_run"

echo "Repo origen: $REPO_DIR"
echo "Destino nativo: $NATIVE_WORK"

mkdir -p "$NATIVE_WORK/proteomes"

echo
echo "=== Copiando proteomas (resolviendo symlinks, sin isoformas todavía) ==="
# -L resuelve symlinks (tus .faa en orthofinder_input son links a organized/*/*.faa)
rsync -aL --info=progress2 \
    "$REPO_DIR/data/genomes/orthofinder_input/" \
    "$NATIVE_WORK/proteomes/"

echo
echo "=== Verificación de integridad (conteo de secuencias antes/después) ==="
for f in "$REPO_DIR"/data/genomes/orthofinder_input/*.faa; do
    name=$(basename "$f")
    orig=$(grep -c "^>" "$f")
    new=$(grep -c "^>" "$NATIVE_WORK/proteomes/$name")
    status="OK"
    [ "$orig" != "$new" ] && status="MISMATCH!!"
    printf "%-30s origen=%-8s destino=%-8s %s\n" "$name" "$orig" "$new" "$status"
done

echo
echo "Listo. Corre OrthoFinder usando $NATIVE_WORK/proteomes como -f"
echo "Al terminar, copia results/ de vuelta al repo con:"
echo "  rsync -a $NATIVE_WORK/proteomes/OrthoFinder/ $REPO_DIR/results/orthofinder/"

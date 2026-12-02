#!/usr/bin/env bash
#
# PICRUSt2 sobre los conteos 16S SIN rarefaccion (40 submuestras, 107.094 ASVs)
# y sus secuencias representativas.
#
# Sin filtro previo de abundancia: las unicas exclusiones son las propias del
# metodo (alineamiento < 0.8 al HMM de referencia, NSTI > 2.0), y quedan
# registradas en los archivos de salida para reportarlas.
#
# Salidas clave:
#   marker_predicted_and_nsti.tsv.gz   copias de 16S y NSTI por ASV
#   KO_metagenome_out/                 familias genicas KO (corregidas por copias)
#   EC_metagenome_out/                 familias genicas EC
#   pathways_out/                      rutas MetaCyc (desde EC)
#   */weighted_nsti.tsv                NSTI ponderado por submuestra
#
set -uo pipefail
P="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
BASE="$(cd "$P/.." && pwd)"
OUT="$P/bacterias_picrust2/picrust2_out"
TOPIC="$(cat "$BASE/.ntfy_topic" 2>/dev/null)"
LOG="$P/bacterias_picrust2/picrust2.log"
INI=$(date +%s)

avisar() { [ -n "$TOPIC" ] && curl -s -4 -m 20 -H "Title: $1" -H "Tags: $2" -H "Priority: ${4:-default}" -d "$3" "https://ntfy.sh/$TOPIC" >/dev/null 2>&1; }

cd "$P/bacterias_picrust2"
rm -rf "$OUT"

# Registro de version y referencia para trazabilidad
{
  echo "fecha: $(date '+%Y-%m-%d %H:%M')"
  echo "picrust2: $(conda run --no-capture-output -n picrust2 picrust2_pipeline.py --version 2>/dev/null | tail -1)"
  echo "referencia: prokaryotic (pro_ref, default_files de picrust2 2.5.2, abr-2023)"
  echo "entrada tabla: $BASE/Datos/02_16S/ASV_table_tesis.tsv"
  echo "entrada fasta: $BASE/Datos/02_16S/ASV_seqs_tesis.fasta"
  echo "ASVs entrada: $(grep -c '>' "$BASE/Datos/02_16S/ASV_seqs_tesis.fasta")"
  echo "parametros: --max_nsti 2.0 --min_align 0.8 -m mp (max parsimony HSP) --in_traits EC,KO"
  echo "correccion copias 16S: si (marker 16S, automatica en metagenome_pipeline)"
  echo "rarefaccion: NO"
  echo "filtro abundancia previo: NO"
} > version_y_parametros.txt

conda run --no-capture-output -n picrust2 picrust2_pipeline.py \
  -s "$BASE/Datos/02_16S/ASV_seqs_tesis.fasta" \
  -i "$BASE/Datos/02_16S/ASV_table_tesis.tsv" \
  -o "$OUT" \
  -p 32 \
  --max_nsti 2.0 \
  --min_align 0.8 \
  --in_traits EC,KO \
  --verbose \
  > "$LOG" 2>&1
RC=$?
MIN=$(( ($(date +%s)-INI)/60 ))

if [ $RC -eq 0 ] && [ -s "$OUT/pathways_out/path_abun_unstrat.tsv.gz" ]; then
  # descripciones legibles
  conda run -n picrust2 add_descriptions.py -i "$OUT/pathways_out/path_abun_unstrat.tsv.gz" -m METACYC \
      -o "$OUT/pathways_out/path_abun_unstrat_descrip.tsv.gz" >> "$LOG" 2>&1
  conda run -n picrust2 add_descriptions.py -i "$OUT/KO_metagenome_out/pred_metagenome_unstrat.tsv.gz" -m KO \
      -o "$OUT/KO_metagenome_out/pred_metagenome_unstrat_descrip.tsv.gz" >> "$LOG" 2>&1
  NR=$(zcat "$OUT/pathways_out/path_abun_unstrat.tsv.gz" | tail -n +2 | wc -l)
  avisar "PICRUSt2 TERMINADO" "white_check_mark" "${MIN} min · ${NR} rutas MetaCyc · listo para QC" "high"
  echo "OK ${MIN} min" >> version_y_parametros.txt
else
  avisar "PICRUSt2 FALLO" "x" "rc=$RC tras ${MIN} min · $(grep -iE 'error' "$LOG" | tail -1 | cut -c1-120)" "urgent"
  echo "FALLO rc=$RC" >> version_y_parametros.txt
fi

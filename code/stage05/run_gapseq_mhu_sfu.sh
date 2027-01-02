#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
DB_DIR="$ROOT/databases/gapseq_seq"
IN_DIR="$ROOT/stages/02_capability/output/step01_annotations/pgap"
OUT_DIR="$ROOT/stages/05_gems/output/step03_gapseq"
IMG="quay.io/biocontainers/gapseq:2.1.0--hdfd78af_0"

run_one() {
  local item="$1"
  IFS=: read -r code tax bflag <<< "$item"
  local sdir="$OUT_DIR/$code"
  mkdir -p "$sdir"
  if [[ -s "$sdir/${code}.xml" ]]; then
    echo "[SKIP] gapseq $code ($tax/$bflag) already exists"
    return 0
  fi
  echo "[START] gapseq $code ($tax/$bflag) at $(date -u +%H:%M:%SZ)"
  local t0=$(date +%s)
  if docker run --rm \
    -v "$DB_DIR/Archaea:/usr/local/share/gapseq/dat/seq/Archaea:ro" \
    -v "$DB_DIR/Bacteria:/usr/local/share/gapseq/dat/seq/Bacteria:ro" \
    -v "$IN_DIR:/in:ro" \
    -v "$sdir:/out" \
    -w /out \
    "$IMG" \
    bash -c "
      set -euo pipefail
      if [[ ! -s /out/${code}-all-Reactions.tbl || ! -s /out/${code}-all-Pathways.tbl ]]; then
        echo '[STEP] find $code ($tax)'
        gapseq find -p all -t $tax -A diamond -O -K 2 -f /out /in/${code}.faa
      fi
      if [[ ! -s /out/${code}-Transporter.tbl ]]; then
        echo '[STEP] find-transport $code'
        gapseq find-transport -A diamond -K 2 -f /out /in/${code}.faa
      fi
      if [[ ! -s /out/${code}-draft.RDS ]]; then
        echo '[STEP] draft $code (-b $bflag)'
        gapseq draft -r /out/${code}-all-Reactions.tbl -t /out/${code}-Transporter.tbl -p /out/${code}-all-Pathways.tbl -n $code -b $bflag -f /out
      fi
      if [[ ! -s /out/${code}-medium.csv ]]; then
        echo '[STEP] medium $code'
        gapseq medium -m /out/${code}-draft.RDS -p /out/${code}-all-Pathways.tbl -o ${code}-medium.csv -f /out
      fi
      if [[ ! -s /out/${code}.xml ]]; then
        echo '[STEP] fill $code'
        gapseq fill -m /out/${code}-draft.RDS -n /out/${code}-medium.csv -f /out
      fi
    " > "$sdir/gapseq.log" 2>&1; then
    local dt=$(( $(date +%s) - t0 ))
    local sz=$(ls -lh "$sdir/${code}.xml" 2>/dev/null | awk '{print $5}' || echo "MISSING_XML")
    echo "[DONE]  gapseq $code ($tax/$bflag) in ${dt}s -> $sz"
  else
    local dt=$(( $(date +%s) - t0 ))
    echo "[FAIL]  gapseq $code ($tax/$bflag) after ${dt}s (see $sdir/gapseq.log)"
    return 1
  fi
}

export -f run_one
export DB_DIR IN_DIR OUT_DIR IMG

printf "%s\n" "mhu:Archaea:archaea" "sfu:Bacteria:neg" | xargs -P 2 -I {} bash -c 'run_one "$@"' _ {}
echo "=== mhu + sfu gapseq COMPLETE at $(date -u +%Y-%m-%dT%H:%M:%SZ) ==="

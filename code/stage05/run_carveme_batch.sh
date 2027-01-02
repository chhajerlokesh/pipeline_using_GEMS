#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
ENV="/Users/lokeshchhajer/.local/share/mamba/envs/gem_carveme"
CARVE="$ENV/bin/carve"
IN_DIR="$ROOT/stages/05_gems/input/faa"
OUT_DIR="$ROOT/stages/05_gems/output/step02_carveme"
LOG_DIR="$OUT_DIR/logs"
mkdir -p "$OUT_DIR" "$LOG_DIR"

# Format: code:universe
JOBS=(
  "dpr:gramneg"
  "sat:gramneg"
  "gsu:gramneg"
  "swo:grampos"
  "pth:grampos"
  "mbg:archaea"
  "mcj:archaea"
  "metz:archaea"
  "mfi:archaea"
  "mma:archaea"
  "mthr:archaea"
  "mvc:archaea"
)

run_one() {
  local item="$1"
  local code="${item%%:*}"
  local univ="${item##*:}"
  local faa="$IN_DIR/${code}.faa"
  local out="$OUT_DIR/${code}_carveme_${univ}.xml"
  local log="$LOG_DIR/${code}.log"
  if [[ -s "$out" ]]; then
    echo "[SKIP] $code ($univ) already exists"
    return 0
  fi
  echo "[START] $code ($univ) at $(date -u +%H:%M:%SZ)"
  local t0=$(date +%s)
  if "$CARVE" "$faa" -u "$univ" --fbc2 --solver scip -v -o "$out" > "$log" 2>&1; then
    local dt=$(( $(date +%s) - t0 ))
    local sz=$(ls -lh "$out" | awk '{print $5}')
    echo "[DONE]  $code ($univ) in ${dt}s -> $sz"
  else
    local dt=$(( $(date +%s) - t0 ))
    echo "[FAIL]  $code ($univ) after ${dt}s (see $log)"
    return 1
  fi
}

export -f run_one
export CARVE IN_DIR OUT_DIR LOG_DIR

echo "=== Running 12 CarveMe reconstructions (4 parallel workers, official SCIP solver) ==="
printf "%s\n" "${JOBS[@]}" | xargs -P 4 -I {} bash -c 'run_one "$@"' _ {}
echo "=== CarveMe batch COMPLETE at $(date -u +%Y-%m-%dT%H:%M:%SZ) ==="
ls -lh "$OUT_DIR"/*.xml

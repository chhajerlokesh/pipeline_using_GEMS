#!/usr/bin/env bash
# Stage 1 — Step 1.3: CheckM2 Completeness & Contamination (Docker Biocontainer)
# Downloads the official CheckM2 DIAMOND database (~3 GB) into gitignored databases/checkm2/
# once, then runs `checkm2 predict` on all 27 FASTAs (Bacteria + Archaea supported).

set -euo pipefail

ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
GENOME_DIR="$ROOT/stages/01_genomes/raw-data/genome_data"
DB_DIR="$ROOT/databases/checkm2"
OUT_DIR="$ROOT/stages/01_genomes/output/step03_checkm2"
IMAGE="quay.io/biocontainers/checkm2:1.1.0--pyhdfd78af_3"

mkdir -p "$DB_DIR" "$OUT_DIR"

if ! find "$DB_DIR" -name "*.dmnd" | grep -q .; then
  echo "Downloading CheckM2 database into $DB_DIR (~3 GB)..."
  docker run --rm --platform linux/amd64 \
    -v "$DB_DIR:/db" \
    "$IMAGE" \
    checkm2 database --download --path /db
fi

DMND_PATH="$(find "$DB_DIR" -name "*.dmnd" | head -n 1)"
DMND_REL="${DMND_PATH#$DB_DIR/}"
echo "Using CheckM2 database: $DMND_PATH"

echo "Running CheckM2 predict ($IMAGE) on 27 FASTA files..."
docker run --rm --platform linux/amd64 \
  -v "$GENOME_DIR:/genomes:ro" \
  -v "$DB_DIR:/db:ro" \
  -v "$OUT_DIR:/out" \
  "$IMAGE" \
  checkm2 predict \
    --threads 2 \
    --lowmem \
    --input /genomes \
    --extension fna \
    --output-directory /out \
    --database_path "/db/$DMND_REL" \
    --force

echo "CheckM2 complete -> $OUT_DIR/quality_report.tsv"

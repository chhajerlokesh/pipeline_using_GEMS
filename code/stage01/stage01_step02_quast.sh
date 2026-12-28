#!/usr/bin/env bash
# Stage 1 — Step 1.2: Official QUAST Assembly Quality Report (Docker Biocontainer)
# Image pinned for reproducibility.

set -euo pipefail

ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
GENOME_DIR="$ROOT/stages/01_genomes/raw-data/genome_data"
OUT_DIR="$ROOT/stages/01_genomes/output/step02_quast"
IMAGE="quay.io/biocontainers/quast:5.3.0--py313pl5321h5ca1c30_2"

mkdir -p "$OUT_DIR"

echo "Running QUAST ($IMAGE) on 27 FASTA files..."
docker run --rm --platform linux/amd64 \
  -v "$GENOME_DIR:/genomes:ro" \
  -v "$OUT_DIR:/out" \
  "$IMAGE" \
  bash -c 'quast.py --threads 4 --no-plots --no-icarus --no-krona -o /out /genomes/*.fna'

echo "QUAST complete -> $OUT_DIR/transposed_report.tsv"

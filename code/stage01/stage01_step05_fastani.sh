#!/usr/bin/env bash
# Stage 1 — Step 1.5: FastANI Verification against GTDB Species Representatives
# Pinned Biocontainer: quay.io/biocontainers/fastani:1.34--hb66fcc3_7
# Compares the 5 genomes with separate GTDB species representatives (mfi, mth,
# pae, ppu, smar) plus tests unnamed species cluster `metz` vs `mth` type strain.
# The other 21 genomes are already the GTDB species representative itself (self=100%).

set -euo pipefail

ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
GENOME_DIR="$ROOT/stages/01_genomes/raw-data/genome_data"
REF_DIR="$ROOT/stages/01_genomes/raw-data/fastani_refs"
OUT_DIR="$ROOT/stages/01_genomes/output/step05_fastani"
IMAGE="quay.io/biocontainers/fastani:1.34--hb66fcc3_7"

mkdir -p "$OUT_DIR"

{
  echo "mfi_genome.fna	mfi_ref_GCF_029848115.1.fna"
  echo "mth_genome.fna	mth_ref_GCF_000008645.1.fna"
  echo "pae_genome.fna	pae_ref_GCF_001457615.1.fna"
  echo "ppu_genome.fna	ppu_ref_GCF_021283545.2.fna"
  echo "smar_genome.fna	smar_ref_GCF_029962605.1.fna"
  echo "metz_genome.fna	mth_ref_GCF_000008645.1.fna"
} > "$OUT_DIR/pairs.tsv"

: > "$OUT_DIR/fastani_results.tsv"

while IFS=$'\t' read -r q r; do
  echo "FastANI: $q vs $r"
  docker run --rm --platform linux/amd64 \
    -v "$GENOME_DIR:/q:ro" \
    -v "$REF_DIR:/r:ro" \
    -v "$OUT_DIR:/out" \
    "$IMAGE" \
    fastANI -q "/q/$q" -r "/r/$r" -o /out/_single.tsv --threads 4
  if [ -s "$OUT_DIR/_single.tsv" ]; then
    cat "$OUT_DIR/_single.tsv" >> "$OUT_DIR/fastani_results.tsv"
  else
    printf "/q/%s\t/r/%s\tNA_BELOW_80\t0\t0\n" "$q" "$r" >> "$OUT_DIR/fastani_results.tsv"
  fi
done < "$OUT_DIR/pairs.tsv"

rm -f "$OUT_DIR/_single.tsv"
echo "=== FastANI results ==="
cat "$OUT_DIR/fastani_results.tsv"

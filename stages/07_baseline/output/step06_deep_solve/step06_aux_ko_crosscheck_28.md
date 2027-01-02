# Stage 7 — Step 7.6B: Auxotrophy (`28` `AUX` + `mbg` Pair + `B12/B7/B1`) vs. Stage 2 PGAP/KEGG KOs

- **Generated (UTC):** `2026-12-31T19:39:15Z`
- **Summary of `28` `AUX` + `2` `mbg` paired calls (`30` total):** **`9` `LIKELY_TRUE_GENOMIC_AUX` (`≤50%` KOs)** | **`21` `LIKELY_MODEL_ANNOTATION_GAP` (`>50%` KOs)**
- **Vitamin `PROTOTROPH_CHECK` (`B12/B7/B1` across `sfu/swo/sat/pth/mba/mac`):** **`4` flagged `MASKED_OR_ALT_PATHWAY_CHECK`** (potential `gapseq`/alternative-pathway masking).

| Code | Metabolite | Step `7.4` Call | KOs Found | Interpretation |
|---|---|---|---|---|
| `dpr` | L-Histidine | `AUXOTROPH` | `4/4 (K00765,K01814,K01693,K00013)` | **`LIKELY_MODEL_ANNOTATION_GAP`** |
| `dpr` | L-Methionine | `AUXOTROPH` | `1/4 (K00548)` | **`LIKELY_TRUE_GENOMIC_AUX`** |
| `dpr` | L-Tyrosine | `AUXOTROPH` | `0/3 (none)` | **`LIKELY_TRUE_GENOMIC_AUX`** |
| `dpr` | Riboflavin (B2) | `AUXOTROPH` | `4/4 (K02858,K00794,K00793,K11752)` | **`LIKELY_MODEL_ANNOTATION_GAP`** |
| `gsu` | Riboflavin (B2) | `AUXOTROPH` | `3/4 (K00794,K00793,K11752)` | **`LIKELY_MODEL_ANNOTATION_GAP`** |
| `mba` | pABA (4-ABZ) | `AUXOTROPH` | `0/3 (none)` | **`LIKELY_TRUE_GENOMIC_AUX`** |
| `mcj` | L-Histidine | `AUXOTROPH` | `4/4 (K00765,K01814,K01693,K00013)` | **`LIKELY_MODEL_ANNOTATION_GAP`** |
| `mcj` | L-Threonine | `AUXOTROPH` | `2/3 (K01733,K00003)` | **`LIKELY_MODEL_ANNOTATION_GAP`** |
| `metz` | L-Histidine | `AUXOTROPH` | `4/4 (K00765,K01814,K01693,K00013)` | **`LIKELY_MODEL_ANNOTATION_GAP`** |
| `metz` | L-Threonine | `AUXOTROPH` | `2/3 (K01733,K00003)` | **`LIKELY_MODEL_ANNOTATION_GAP`** |
| `mfi` | L-Histidine | `AUXOTROPH` | `4/4 (K00765,K01814,K01693,K00013)` | **`LIKELY_MODEL_ANNOTATION_GAP`** |
| `mfi` | L-Threonine | `AUXOTROPH` | `2/3 (K01733,K00003)` | **`LIKELY_MODEL_ANNOTATION_GAP`** |
| `mhu` | L-Histidine | `AUXOTROPH` | `4/4 (K00765,K01814,K01693,K00013)` | **`LIKELY_MODEL_ANNOTATION_GAP`** |
| `mhu` | L-Serine | `AUXOTROPH` | `1/3 (K00058)` | **`LIKELY_TRUE_GENOMIC_AUX`** |
| `mma` | L-Lysine | `AUXOTROPH` | `2/3 (K01586,K00215)` | **`LIKELY_MODEL_ANNOTATION_GAP`** |
| `mma` | L-Proline | `AUXOTROPH` | `3/3 (K00931,K00147,K00286)` | **`LIKELY_MODEL_ANNOTATION_GAP`** |
| `mthr` | L-Lysine | `AUXOTROPH` | `2/3 (K01586,K00215)` | **`LIKELY_MODEL_ANNOTATION_GAP`** |
| `mthr` | L-Proline | `AUXOTROPH` | `3/3 (K00931,K00147,K00286)` | **`LIKELY_MODEL_ANNOTATION_GAP`** |
| `mvc` | L-Lysine | `AUXOTROPH` | `2/3 (K01586,K00215)` | **`LIKELY_MODEL_ANNOTATION_GAP`** |
| `mvc` | L-Proline | `AUXOTROPH` | `3/3 (K00931,K00147,K00286)` | **`LIKELY_MODEL_ANNOTATION_GAP`** |
| `pth` | L-Methionine | `AUXOTROPH` | `0/4 (none)` | **`LIKELY_TRUE_GENOMIC_AUX`** |
| `sat` | L-Histidine | `AUXOTROPH` | `4/4 (K00765,K01814,K01693,K00013)` | **`LIKELY_MODEL_ANNOTATION_GAP`** |
| `sat` | Riboflavin (B2) | `AUXOTROPH` | `3/4 (K00794,K00793,K11752)` | **`LIKELY_MODEL_ANNOTATION_GAP`** |
| `sfu` | L-Methionine | `AUXOTROPH` | `0/4 (none)` | **`LIKELY_TRUE_GENOMIC_AUX`** |
| `sfu` | L-Tyrosine | `AUXOTROPH` | `0/3 (none)` | **`LIKELY_TRUE_GENOMIC_AUX`** |
| `sfu` | Riboflavin (B2) | `AUXOTROPH` | `3/4 (K00794,K00793,K11752)` | **`LIKELY_MODEL_ANNOTATION_GAP`** |
| `swo` | L-Methionine | `AUXOTROPH` | `2/4 (K00548,K00549)` | **`LIKELY_TRUE_GENOMIC_AUX`** |
| `swo` | L-Proline | `AUXOTROPH` | `3/3 (K00931,K00147,K00286)` | **`LIKELY_MODEL_ANNOTATION_GAP`** |
| `mbg` | Glycine | `SYNTHETIC_LETHAL_PAIR(Gly+Ser)` | `2/2 (K00600,K00058)` | **`LIKELY_MODEL_ANNOTATION_GAP`** |
| `mbg` | L-Serine | `SYNTHETIC_LETHAL_PAIR(Gly+Ser)` | `1/3 (K00058)` | **`LIKELY_TRUE_GENOMIC_AUX`** |
| `swo` | Biotin (B7) | `PROTOTROPH_CHECK` | `1/3 (K01012)` | **`MASKED_OR_ALT_PATHWAY_CHECK`** |
| `swo` | Thiamine (B1) | `PROTOTROPH_CHECK` | `2/3 (K03147,K00788)` | **`GENOME_SUPPORTED_PROTO`** |
| `pth` | Biotin (B7) | `PROTOTROPH_CHECK` | `1/3 (K01012)` | **`MASKED_OR_ALT_PATHWAY_CHECK`** |
| `mba` | Cobalamin (B12) | `PROTOTROPH_CHECK` | `2/3 (K02224,K02232)` | **`GENOME_SUPPORTED_PROTO`** |
| `mba` | Biotin (B7) | `PROTOTROPH_CHECK` | `0/3 (none)` | **`MASKED_OR_ALT_PATHWAY_CHECK`** |
| `mba` | Thiamine (B1) | `PROTOTROPH_CHECK` | `2/3 (K03147,K00788)` | **`GENOME_SUPPORTED_PROTO`** |
| `mac` | Cobalamin (B12) | `PROTOTROPH_CHECK` | `2/3 (K02224,K02232)` | **`GENOME_SUPPORTED_PROTO`** |
| `mac` | Biotin (B7) | `PROTOTROPH_CHECK` | `0/3 (none)` | **`MASKED_OR_ALT_PATHWAY_CHECK`** |
| `mac` | Thiamine (B1) | `PROTOTROPH_CHECK` | `2/3 (K03147,K00788)` | **`GENOME_SUPPORTED_PROTO`** |

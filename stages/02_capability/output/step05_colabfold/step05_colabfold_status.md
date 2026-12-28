# Stage 2 — Step 2.5: Hypothetical ET Candidates for ColabFold

**Status:** `PENDING_GPU_COLABFOLD` *(no local GPU or ColabFold DB on this Mac; no PDB structures or pLDDT scores fabricated)*.

## Selection Counts (exact GFF3 +-2 gene neighborhood + `CxxCH >= 2`)

- **Tier 1 (`CxxCH >= 2` + adjacent ET gene):** `13`
- **Tier 1 (`CxxCH >= 2` only):** `17`
- **Tier 2 (adjacent to ET gene only, `+-2` CDS):** `405`
- **Total candidates logged:** **`435`** (`step05_colabfold_candidates.tsv`)
- **Priority FASTA exported:** `30` sequences → `output/step05_colabfold/colabfold_priority_cxxch.faa` (gitignored)

## Ready-to-Run ColabFold Command (Google Colab GPU)

```bash
colabfold_batch colabfold_priority_cxxch.faa colabfold_out/ --num-recycle 3 --amber
```

> **Caveat (PDF p. 19):** Do **not** interpret local geometry where `pLDDT < 70`. Structure prediction is optional here — **Stage 10** runs the same tool specifically for top shortlisted DIET consortia after Stage 9.

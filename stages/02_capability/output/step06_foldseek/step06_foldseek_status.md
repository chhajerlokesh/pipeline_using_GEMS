# Stage 2 — Step 2.6: Foldseek Structural Search Queue

**Status:** `PENDING_STEP25_PDB` *(depends on Step 2.5 ColabFold PDB outputs; zero `.m8` hits fabricated)*.

- **Queued Tier-1 proteins:** **`30`** (`13` carry `CxxCH >= 2` **and** sit next to ET operons; `17` carry `CxxCH >= 2` elsewhere)
- **Top web option (zero local DB):** upload ranked PDBs (`pLDDT >= 70` regions only) to [search.foldseek.com](https://search.foldseek.com/search).
- **Local CLI command (once PDBs & DB are available):**

```bash
foldseek easy-search colabfold_out/ pdb100 step06_foldseek_hits.m8 tmp/ \
  --format-output query,target,fident,alnlen,evalue,bits,alntmscore,lddt
```

> **Caveat:** Do **not** submit or interpret low-confidence regions (`pLDDT < 70`). Structure homology confirms fold family only — not conductivity.

# Stage 0 — Step 0.5 Marker Sets Addendum (`v1.1`, Versioned Extension)

- **Generated (UTC):** `2026-12-28T12:03:24Z`
- **Rule:** Original `step05_marker_sets.tsv` (`v1.0`) is **preserved untouched** for full provenance. This addendum records two **KEGG-verified biochemical `OR` alternatives** for module `M1` (propionate oxidation, `|R_M1| = 5` unchanged) that were omitted from the raw reaction workbook:

| Marker ID | Original `v1.0` Rule | Added `v1.1` `OR` Alternative | KEGG Evidence (live API `2026-12-28`) | Strains Gaining Hit |
|---|---|---|---|---|
| **`M1_01`** | `6.4.1.3 OR 2.1.3.1` | **`OR 7.2.4.3` (`K01604`)** | `ec:7.2.4.3`: `(S)-methylmalonyl-CoA + Na+[side 1] + H+[side 2] = propanoyl-CoA + CO2 + Na+[side 2]` (`ko:K01604`, methylmalonyl-CoA decarboxylase subunit alpha) | `sfu` (`Sfum_1223`), `pth` (`PTH_1364`), `dpr` (`Despr_2362`), `sat` (`SYN_01398`) |
| **`M1_04`** | `7.2.4.2 OR (1.1.1.37 AND 1.1.1.38)` | **`OR (1.1.1.37 AND 1.1.1.40)` (`K00029`)** | `ec:1.1.1.40`: `(S)-malate + NADP+ = pyruvate + CO2 + NADPH [RN:R00216]` — exact NADP⁺ counterpart to `1.1.1.38` (`R00214`, NAD⁺) | `sfu` (`Sfum_0460` + `Sfum_2777`), `dpr` (`Despr_2759` + `Despr_1999`), `rfr` (verify `1.1.1.37`) |

> **MetaCyc verification note (honest):** Live MetaCyc `websvc.biocyc.org` returned an automated browser proof-of-work check (`Checking your browser...`) on `2026-12-28`, so MetaCyc was **not** bypassed or queried further. Verification above uses **KEGG REST API (`rest.kegg.jp`) + UniProt (`rest.uniprot.org`)** only.

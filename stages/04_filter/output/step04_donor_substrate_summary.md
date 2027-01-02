# Stage 4 — Step 4.4: Donor-Substrate Capability Summary

> **Note:** Actual reactor-condition `ΔG′ < 0` check for every donor–partner pair is scheduled for **Stage 8.4 (`equilibrator-api`)** — recorded explicitly as `PENDING_STAGE_8_4_EQUILIBRATOR`.

- **Pool A (`35 °C`) oxidisers (8):** `ckl, dpr, dsy, gme, gsu, sat, sfu, swo`
- **Pool A (`35 °C`) methanogens (9):** `mac, mba, mbg, mcj, mfi, mhu, mma, mmp, mvc` *(true `M5` acetoclasts separated from biosynthetic-`acs` hydrogenotrophs!)*
- **Pool B (`55 °C`) oxidisers (1):** `pth`
- **Pool B (`55 °C`) methanogens (3):** `metz, mth, mthr`

## Genome vs. Literature Discrepancies Caught in Step 4.4

| Code | Pool | `C_m` (full) | `M6b_EET` | Discrepancy / Action for Stage 4.7–8 |
|---|---|---|---|---|
| `dsy` | `Pool_A` | `M2;M3;M6a` | `3/4` | G:M2/M3_full_vs_Lit:requires_external_EA |
| `gsu` | `Pool_A` | `M6a` | `3/4` | G:M1_4/5_vs_Lit:NO_propionate |
| `mbg` | `Pool_A` | `M4;M5;M6a` | `0/4` | M5_raw_4/4_is_biosynthetic_acs_ONLY |
| `metz` | `Pool_B` | `M4;M6a` | `0/4` | M5_raw_4/4_is_biosynthetic_acs_ONLY |
| `mfi` | `Pool_A` | `M4;M5;M6a` | `0/4` | M5_raw_4/4_is_biosynthetic_acs_ONLY |
| `mhu` | `Pool_A` | `M4;M5;M6a` | `1/4` | M5_raw_4/4_is_biosynthetic_acs_ONLY |
| `mmp` | `Pool_A` | `M4;M5;M6a` | `0/4` | M5_raw_4/4_is_biosynthetic_acs_ONLY |
| `mth` | `Pool_B` | `M4;M5;M6a` | `1/4` | M5_raw_4/4_is_biosynthetic_acs_ONLY |
| `sat` | `Pool_A` | `M6a` | `4/4` | Lit:YES_butyrate_vs_G:M2_2/5_annotation_gap |
| `son` | `Pool_A` | `M6a` | `3/4` | Lit:prefers_lactate_formate_not_VFA/EtOH |

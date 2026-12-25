# Stage 0 — Step 0.3: EC Number & KO ID Verification (KEGG Live Check)

- **Run timestamp (UTC):** `2026-12-25T17:37:15.767464+00:00`
- **KEGG release:** `enzyme       6,972  2026/11/30` · `ko          28,675  2026/12/25`
- **Cached raw API responses:** `stages/00_modules/raw-data/kegg_cache/` (re-runs work fully offline)
- **MetaCyc note:** No unauthenticated bulk REST API is available; `metacyc_check` is marked `pending_manual_web_check` so spot-checks remain transparent.

## 1. Corrections, Transfers & Non-Active EC Numbers

| Raw EC | Status | Current EC | Verified KEGG Name | KO IDs | Note |
|---|---|---|---|---|---|
| `1.10.2.2` | TRANSFERRED_UPDATED | `7.1.1.8` | 7.1.1.8: quinol---cytochrome-c reductase; ubiquinol---cytochrome-c reductase; coenzyme Q-cytochrome c reductase; dihydrocoenzyme Q-cytochrome c reductase; reduced ubiquinone-cytochrome c reductase; complex III (mitochondrial electron transport); ubiquinone-cytochrome c reductase; ubiquinol-cytochrome c oxidoreductase; reduced coenzyme Q-cytochrome c reductase; ubiquinone-cytochrome c oxidoreductase; reduced ubiquinone-cytochrome c oxidoreductase; mitochondrial electron transport complex III; ubiquinol-cytochrome c-2 oxidoreductase; ubiquinone-cytochrome b-c1 oxidoreductase; ubiquinol-cytochrome c2 reductase; ubiquinol-cytochrome c1 oxidoreductase; CoQH2-cytochrome c oxidoreductase; ubihydroquinol:cytochrome c oxidoreductase; coenzyme QH2-cytochrome c reductase; QH2:cytochrome c oxidoreductase; ubiquinol:ferricytochrome-c oxidoreductase | `K00411;K03886;K03887;K03888;K03889;K03890;K03891` | 1.10.2.2 transferred to 7.1.1.8 |
| `1.17.19` | TYPO_CORRECTED | `1.17.1.9` | 1.17.1.9: formate dehydrogenase; formate-NAD+ oxidoreductase; FDH I; FDH II; N-FDH; formic hydrogen-lyase; formate hydrogenlyase; hydrogenlyase; NAD+-linked formate dehydrogenase; NAD+-dependent formate dehydrogenase; formate dehydrogenase (NAD+); NAD+-formate dehydrogenase; formate benzyl-viologen oxidoreductase; formic acid dehydrogenase | `K00122;K00123;K00126;K22515` | Typo fix 1.17.19 -> 1.17.1.9 |
| `1.2.1.2` | TRANSFERRED_UPDATED | `1.17.1.9` | 1.17.1.9: formate dehydrogenase; formate-NAD+ oxidoreductase; FDH I; FDH II; N-FDH; formic hydrogen-lyase; formate hydrogenlyase; hydrogenlyase; NAD+-linked formate dehydrogenase; NAD+-dependent formate dehydrogenase; formate dehydrogenase (NAD+); NAD+-formate dehydrogenase; formate benzyl-viologen oxidoreductase; formic acid dehydrogenase | `K00122;K00123;K00126;K22515` | 1.2.1.2 transferred to 1.17.1.9 |
| `1.2.99.2` | TRANSFERRED_UPDATED | `1.2.7.4` | 1.2.7.4: anaerobic carbon monoxide dehydrogenase; Ni-CODH; carbon-monoxide dehydrogenase (ferredoxin) | `K00192;K00198` | 1.2.99.2 transferred to 1.2.7.4 |
| `1.2.99.5` | TRANSFERRED_UPDATED | `1.2.7.12` | 1.2.7.12: formylmethanofuran dehydrogenase; formylmethanofuran:acceptor oxidoreductase | `K00200;K00201;K00202;K00203;K11261` | 1.2.99.5 transferred to 1.2.7.12 |

## 2. Full EC Verification Table (46 input ECs + transfer targets)

| Raw EC | Origin | Status | Current EC | KO IDs | Pathways |
|---|---|---|---|---|---|
| `1.1.1.1` | step01_raw | VERIFIED_ACTIVE_WITH_KO | `1.1.1.1` | `K00001;K00121;K04072;K11440;K13951;K13952;K13953;K13954;K13980;K18857;K28615` | 15 |
| `1.1.1.37` | step01_raw | VERIFIED_ACTIVE_WITH_KO | `1.1.1.37` | `K00024;K00025;K00026` | 11 |
| `1.1.1.38` | step01_raw | VERIFIED_ACTIVE_WITH_KO | `1.1.1.38` | `K00027` | 1 |
| `1.10.2.2` | step01_raw | TRANSFERRED_UPDATED | `7.1.1.8` | `K00411;K03886;K03887;K03888;K03889;K03890;K03891` | 2 |
| `1.12.1.3` | step01_raw | VERIFIED_ACTIVE_WITH_KO | `1.12.1.3` | `K17992;K17993;K17994;K18330;K18331;K18332` | 0 |
| `1.12.7.2` | step01_raw | VERIFIED_ACTIVE_WITH_KO | `1.12.7.2` | `K00532;K00533;K00534;K06441;K18016;K18017;K18023` | 0 |
| `1.12.98.1` | step01_raw | VERIFIED_ACTIVE_WITH_KO | `1.12.98.1` | `K00440;K00441;K00443` | 3 |
| `1.17.1.10` | step01_raw | VERIFIED_ACTIVE_WITH_KO | `1.17.1.10` | `K05299;K15022` | 4 |
| `1.17.1.9` | step01_raw | VERIFIED_ACTIVE_WITH_KO | `1.17.1.9` | `K00122;K00123;K00126;K22515` | 4 |
| `1.17.19` | step01_raw | TYPO_CORRECTED | `1.17.1.9` | `K00122;K00123;K00126;K22515` | 4 |
| `1.18.1.3` | step01_raw | VERIFIED_ACTIVE_WITH_KO | `1.18.1.3` | `K00529;K15758;K15765;K18088;K18090;K18227;K18254;K18293;K20809;K22362` | 1 |
| `1.2.1.10` | step01_raw | VERIFIED_ACTIVE_WITH_KO | `1.2.1.10` | `K00132;K04072;K04073;K18366` | 8 |
| `1.2.1.2` | step01_raw | TRANSFERRED_UPDATED | `1.17.1.9` | `K00122;K00123;K00126;K22515` | 4 |
| `1.2.1.3` | step01_raw | VERIFIED_ACTIVE_WITH_KO | `1.2.1.3` | `K00128;K00149;K14085;K28615` | 18 |
| `1.2.7.5` | step01_raw | VERIFIED_ACTIVE_WITH_KO | `1.2.7.5` | `K03738` | 3 |
| `1.2.99.2` | step01_raw | TRANSFERRED_UPDATED | `1.2.7.4` | `K00192;K00198` | 5 |
| `1.2.99.5` | step01_raw | TRANSFERRED_UPDATED | `1.2.7.12` | `K00200;K00201;K00202;K00203;K11261` | 3 |
| `1.2.99.6` | step01_raw | VERIFIED_ACTIVE_NO_KO | `1.2.99.6` | `none` | 1 |
| `1.3.1.109` | step01_raw | VERIFIED_ACTIVE_NO_KO | `1.3.1.109` | `none` | 0 |
| `1.3.5.1` | step01_raw | VERIFIED_ACTIVE_WITH_KO | `1.3.5.1` | `K00233;K00234;K00235;K00239;K00240;K00244;K00245;K25995` | 8 |
| `1.3.8.1` | step01_raw | VERIFIED_ACTIVE_WITH_KO | `1.3.8.1` | `K00248` | 8 |
| `1.5.5.1` | step01_raw | VERIFIED_ACTIVE_WITH_KO | `1.5.5.1` | `K00311` | 0 |
| `1.5.98.1` | step01_raw | VERIFIED_ACTIVE_WITH_KO | `1.5.98.1` | `K00319` | 3 |
| `1.5.98.2` | step01_raw | VERIFIED_ACTIVE_WITH_KO | `1.5.98.2` | `K00320` | 3 |
| `1.8.98.1` | pdf_stage0_addition | VERIFIED_ACTIVE_WITH_KO | `1.8.98.1` | `K08264;K08265` | 3 |
| `2.1.3.1` | step01_raw | VERIFIED_ACTIVE_WITH_KO | `2.1.3.1` | `K03416;K17489;K17490` | 2 |
| `2.3.1.101` | step01_raw | VERIFIED_ACTIVE_WITH_KO | `2.3.1.101` | `K00672` | 3 |
| `2.3.1.169` | step01_raw | VERIFIED_ACTIVE_WITH_KO | `2.3.1.169` | `K00193;K14138` | 3 |
| `2.3.1.184` | step01_raw | VERIFIED_ACTIVE_WITH_KO | `2.3.1.184` | `K13060;K13061;K13062;K20248;K20249;K20250;K22954;K22955;K22956;K22957;K22968` | 2 |
| `2.3.1.8` | step01_raw | VERIFIED_ACTIVE_WITH_KO | `2.3.1.8` | `K00625;K13788;K15024` | 7 |
| `2.3.1.9` | step01_raw | VERIFIED_ACTIVE_WITH_KO | `2.3.1.9` | `K00626` | 13 |
| `2.5.1.9` | step01_raw | VERIFIED_ACTIVE_WITH_KO | `2.5.1.9` | `K00793` | 3 |
| `2.7.2.1` | step01_raw | VERIFIED_ACTIVE_WITH_KO | `2.7.2.1` | `K00925` | 7 |
| `2.8.3.8` | step01_raw | VERIFIED_ACTIVE_WITH_KO | `2.8.3.8` | `K01034;K01035;K19709` | 4 |
| `2.8.4.1` | step01_raw | VERIFIED_ACTIVE_WITH_KO | `2.8.4.1` | `K00399;K00401;K00402` | 3 |
| `3.5.4.25` | step01_raw | VERIFIED_ACTIVE_WITH_KO | `3.5.4.25` | `K01497;K14652` | 4 |
| `3.5.4.27` | step01_raw | VERIFIED_ACTIVE_WITH_KO | `3.5.4.27` | `K01499` | 3 |
| `4.2.1.1` | step01_raw | VERIFIED_ACTIVE_WITH_KO | `4.2.1.1` | `K01672;K01673;K01674;K01743;K18245;K18246;K28955;K28956` | 2 |
| `5.4.99.2` | step01_raw | VERIFIED_ACTIVE_WITH_KO | `5.4.99.2` | `K01847;K01848;K01849` | 6 |
| `6.2.1.1` | pdf_stage0_addition | VERIFIED_ACTIVE_WITH_KO | `6.2.1.1` | `K01895;K01913;K24907` | 9 |
| `6.2.1.5` | step01_raw | VERIFIED_ACTIVE_WITH_KO | `6.2.1.5` | `K01899;K01900;K01902;K01903` | 7 |
| `6.4.1.3` | step01_raw | VERIFIED_ACTIVE_WITH_KO | `6.4.1.3` | `K01964;K01965;K01966;K11263;K15036;K15052;K18472;K18603;K18604;K19312;K22568;K27094` | 7 |
| `7.1.1.2` | step01_raw | VERIFIED_ACTIVE_WITH_KO | `7.1.1.2` | `K00330;K00331;K00332;K00333;K00334;K00335;K00336;K00337;K00338;K00339;K00340;K00341;K00342;K00343;K03878;K03879;K03880;K03881;K03882;K03883;K03884;K03934;K03935;K03936;K03940;K03941;K03942;K03943;K05572;K05573;K05574;K05575;K05576;K05577;K05578;K05579;K05580;K05581;K05582;K05583;K05584;K05585;K05586;K05587;K05588;K13378;K13380;K15863` | 2 |
| `7.2.1.2` | step01_raw | VERIFIED_ACTIVE_WITH_KO | `7.2.1.2` | `K03614;K03615;K03616` | 0 |
| `7.2.1.4` | pdf_stage0_addition | VERIFIED_ACTIVE_WITH_KO | `7.2.1.4` | `K00577;K00578;K00579;K00580;K00581;K00582;K00583;K00584` | 3 |
| `7.2.4.2` | step01_raw | VERIFIED_ACTIVE_WITH_KO | `7.2.4.2` | `K01571` | 2 |
| `1.2.7.12` | transfer_target_fetched | VERIFIED_ACTIVE_WITH_KO | `1.2.7.12` | `K00200;K00201;K00202;K00203;K11261` | 3 |
| `1.2.7.4` | transfer_target_fetched | VERIFIED_ACTIVE_WITH_KO | `1.2.7.4` | `K00192;K00198` | 5 |
| `7.1.1.8` | transfer_target_fetched | VERIFIED_ACTIVE_WITH_KO | `7.1.1.8` | `K00411;K03886;K03887;K03888;K03889;K03890;K03891` | 2 |

## 3. Summary Counts

- **Input ECs verified:** 46 (43 from Step 0.1 + 3 PDF `†` additions: `6.2.1.1`, `7.2.1.4`, `1.8.98.1`)
- **Extra transfer targets auto-fetched:** 3
- **ECs with 0 KO IDs:** 2
- **De-duplicated enzyme mapping rows:** 59 (written to `step03_enzyme_ec_ko_mapping.tsv`)

*(Workbook duplicates `2.5.1.9` and `2.3.1.184` are merged into single entries in `step03_enzyme_ec_ko_mapping.tsv`; no-EC entries are preserved explicitly for KO confirmation in Stage 2.3 and HMM/motif scans in Stage 2.4.)*

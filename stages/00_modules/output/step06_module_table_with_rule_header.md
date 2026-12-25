# Stage 0 Module Table (M1–M7) — With Verbatim Membership Rule Header

## Membership Rule (Verbatim — DIET-SynCom pipeline v3, p. 1)

> - Each module m (M1–M7) has a required marker set Rm fixed in Stage 0. Where the reaction data lists an alternative enzyme, either one satisfies the marker.
> - The capability score s(i,m) of genome i is the fraction of Rm found, with a locus tag for each hit.
> - The carrier set Cm holds every strain with s = 1 (full carrier). Strains with 0.67 ≤ s < 1 are partial carriers: kept, flagged, never rounded up†. This threshold is a choice to record.
> - One strain can sit in several carrier sets (for example M1 and M6a), and one carrier set can hold many strains.
> - A consortium K of 2–5 strains covers module m if at least one member is in Cm. Its redundancy rm(K) is the number of members in Cm.
> - Membership test (replaces the v2 uniqueness rule): a member stays if its leave-one-out contribution Δi = CCI(K) − CCI(K∖{i}) is positive. A second carrier of the same module passes when its removal lowers growth, stability or robustness, for example by adding a different substrate range, temperature tolerance or H2 affinity. A second carrier that adds only cost is dropped.

## Module Table (Step 0.2 + Step 0.3 + Step 0.4 + Step 0.5)

| Module | Name | Type | Balanced equation(s) | Current ECs | Optional | `|R_m|` | Marker set `R_m` (`AND`/`OR`) |
|---|---|---|---|---|---|---:|---|
| **`M1`** | Propionate oxidation | catabolic_flux | `CH3CH2COO- + 3 H2O -> CH3COO- + HCO3- + H+ + 3 H2` | `6.4.1.3;2.1.3.1;5.4.99.2;6.2.1.5;7.2.4.2;1.1.1.37;1.1.1.38;1.3.5.1` | `none` | 5 | M1_01: EC 6.4.1.3 OR EC 2.1.3.1 ; M1_02: EC 5.4.99.2 ; M1_03: EC 6.2.1.5 ; M1_04: EC 7.2.4.2 OR (EC 1.1.1.37 AND EC 1.1.1.38) ; M1_05: EC 1.3.5.1 OR cytoplasmic_fumarate_reductase |
| **`M2`** | Butyrate oxidation | catabolic_flux | `CH3CH2CH2COO- + 2 H2O -> 2 CH3COO- + H+ + 2 H2` | `2.8.3.8;2.3.1.8;2.7.2.1;2.3.1.9;1.3.8.1;1.3.1.109;1.5.5.1` | `none` | 5 | M2_01: EC 2.8.3.8 OR (EC 2.3.1.8 AND EC 2.7.2.1) ; M2_02: EC 2.3.1.9 ; M2_03: EC 1.3.8.1 OR EC 1.3.1.109 (subunit KOs: K00248 AND K03521 AND K03522) ; M2_04: EC 1.5.5.1 OR EC 1.3.1.109 (subunit KOs: K00248 AND K03521 AND K03522) ; M2_05: etfA AND etfB (K03522 AND K03521) |
| **`M3`** | Ethanol and acetate oxidation | catabolic_flux | `CH3CH2OH + H2O -> CH3COO- + H+ + 2 H2 | CH3COO- + 4 H2O -> 2 HCO3- + H+ + 4 H2` | `1.1.1.1;1.2.7.5;1.2.1.3;1.2.1.10;1.2.7.4;2.3.1.169;4.2.1.1;2.3.1.8;2.7.2.1` | `3.5.4.25;2.5.1.9` | 5 | M3_01: EC 1.1.1.1 ; M3_02: EC 1.2.7.5 OR EC 1.2.1.3 OR EC 1.2.1.10 ; M3_03: EC 1.2.7.4 AND EC 2.3.1.169 ; M3_04: EC 4.2.1.1 ; M3_05: EC 2.3.1.8 AND EC 2.7.2.1 |
| **`M4`** | Hydrogenotrophic methanogenesis | catabolic_flux | `4 H2 + HCO3- + H+ -> CH4 + 3 H2O` | `1.2.7.12;2.3.1.101;3.5.4.27;1.5.98.1;1.5.98.2;2.8.4.1;7.2.1.4;1.8.98.1` | `none` | 8 | M4_01: EC 1.2.7.12 ; M4_02: EC 2.3.1.101 ; M4_03: EC 3.5.4.27 ; M4_04: EC 1.5.98.1 ; M4_05: EC 1.5.98.2 ; M4_06: EC 2.8.4.1 ; M4_07: EC 7.2.1.4 ; M4_08: EC 1.8.98.1 (OR soluble hdrABC K03388-K03390 — confirm in Stage 2.3) |
| **`M5`** | Acetoclastic methanogenesis | catabolic_flux | `CH3COO- + H2O -> CH4 + HCO3-` | `2.7.2.1;2.3.1.8;6.2.1.1;1.2.7.4;2.3.1.169;2.8.4.1;7.2.1.4` | `none` | 4 | M5_01: (EC 2.7.2.1 AND EC 2.3.1.8) OR EC 6.2.1.1 ; M5_02: EC 1.2.7.4 AND EC 2.3.1.169 ; M5_03: EC 2.8.4.1 ; M5_04: EC 7.2.1.4 |
| **`M6a`** | Mediated electron transfer (MIET, formate <-> H2) | electron_transfer | `HCOO- + H2O -> HCO3- + H2` | `1.12.7.2;1.12.1.3;1.12.98.1;1.17.1.10;1.17.1.9` | `none` | 3 | M6a_01: EC 1.12.7.2 OR EC 1.12.1.3 OR EC 1.12.98.1 OR Hox/Ech/Ehb ; M6a_02: EC 1.17.1.10 OR EC 1.17.1.9 OR FDH_subfamily ; M6a_03: (EC 1.17.1.9 OR EC 1.17.1.10) AND (EC 1.12.7.2 OR EC 1.12.1.3 OR EC 1.12.98.1) |
| **`M6b`** | Direct electron transfer (DIET) | electron_transfer | `CH3CH2OH + H2O -> CH3COO- + 5 H+ + 4 e- | HCO3- + 9 H+ + 8 e- -> CH4 + 3 H2O | 2 CH3CH2OH + HCO3- -> 2 CH3COO- + H+ + CH4 + H2O` | `7.2.1.2;7.1.1.8;7.1.1.2;1.18.1.3` | `none` | 4 | M6b_01: EC 7.2.1.2 ; M6b_02: EC 7.1.1.8 OR EC 7.1.1.2 OR cytochrome_b_quinone_oxidoreductase ; M6b_03: EC 1.18.1.3 ; M6b_04: multiheme_c_type_cytochromes OR PilA_e_pili OR outer_surface_cytochromes OR FeS_oxidoreductase |
| **`M7`** | Quorum-sensing signalling | regulatory_non_flux | `n/a (regulatory, not a stoichiometric flux reaction)` | `2.3.1.184` | `none` | 1 | M7_01: EC 2.3.1.184 |

# Stage 0 — Step 0.2: Balanced Reaction Equations

All stoichiometric reactions from Step 0.1 written as balanced equations (mol per mol; dimensionless coefficients), verified for **C, H, O, and charge** conservation on both sides.

> **Scope note:** This is Step 0.2 only. EC/KO verification (Step 0.3), final module locking (Step 0.4), marker sets `R_m` (Step 0.5), and the verbatim membership rule header (Step 0.6) follow in subsequent steps. `ΔG°′` values are textbook standard values from the Stage 0 table and will be recomputed at reactor conditions in Stage 8 (eQuilibrator).

## Balanced Equations Table

| ID | Mod. | Process | Balanced equation | C (L/R) | H (L/R) | O (L/R) | Charge (L/R) | Status | Textbook ΔG°′ (kJ/mol) |
|---|---|---|---|---|---|---|---|---|---|
| `R01_M1_propionate_ox` | M1 | Propionate oxidation | `CH3CH2COO- + 3 H2O -> CH3COO- + HCO3- + H+ + 3 H2` | 3/3 | 11/11 | 5/5 | -1/-1 | BALANCED | +76.1 |
| `R02_M2_butyrate_ox` | M2 | Butyrate oxidation | `CH3CH2CH2COO- + 2 H2O -> 2 CH3COO- + H+ + 2 H2` | 4/4 | 11/11 | 4/4 | -1/-1 | BALANCED | +48.3 |
| `R03_M3_ethanol_ox` | M3 | Ethanol oxidation | `CH3CH2OH + H2O -> CH3COO- + H+ + 2 H2` | 2/2 | 8/8 | 2/2 | 0/0 | BALANCED | +9.6 |
| `R04_M3_acetate_ox` | M3 | Syntrophic acetate oxidation (SAO) | `CH3COO- + 4 H2O -> 2 HCO3- + H+ + 4 H2` | 2/2 | 11/11 | 6/6 | -1/-1 | BALANCED | +104.6 |
| `R05_M4_hydrogenotrophic_methanogenesis` | M4 | Hydrogenotrophic methanogenesis | `4 H2 + HCO3- + H+ -> CH4 + 3 H2O` | 1/1 | 10/10 | 3/3 | 0/0 | BALANCED | -135.6 |
| `R06_M5_acetoclastic_methanogenesis` | M5 | Acetoclastic methanogenesis | `CH3COO- + H2O -> CH4 + HCO3-` | 2/2 | 5/5 | 3/3 | -1/-1 | BALANCED | -31.0 |
| `R07_M6a_formate_h2_transfer` | M6a | Mediated transfer (formate <-> H2) | `HCOO- + H2O -> HCO3- + H2` | 1/1 | 3/3 | 3/3 | -1/-1 | BALANCED | +1.3 |
| `R08_M6b_DIET_donor_half` | M6b | DIET donor half-reaction (ethanol -> acetate + e-) | `CH3CH2OH + H2O -> CH3COO- + 5 H+ + 4 e-` | 2/2 | 8/8 | 2/2 | 0/0 | BALANCED | n/a (half-reaction; Stage 8) |
| `R09_M6b_DIET_acceptor_half` | M6b | DIET acceptor half-reaction (HCO3- + e- -> CH4) | `HCO3- + 9 H+ + 8 e- -> CH4 + 3 H2O` | 1/1 | 10/10 | 3/3 | 0/0 | BALANCED | n/a (half-reaction; Stage 8) |
| `R10_M6b_DIET_net` | M6b | DIET net reaction (2 x donor + 1 x acceptor) | `2 CH3CH2OH + HCO3- -> 2 CH3COO- + H+ + CH4 + H2O` | 5/5 | 13/13 | 5/5 | -1/-1 | BALANCED | n/a (Stage 8 eQuilibrator) |
| `R11_M7_quorum_sensing` | M7 | Quorum-sensing signalling (AHL synthesis) | `n/a (regulatory, not a stoichiometric flux reaction)` | n/a | n/a | n/a | n/a | NON_FLUX_NA | n/a |

## DIET Half-Reaction & Coupling Checks

- **2 × Donor (`R08`) + 1 × Acceptor (`R09`) == Net (`R10`):** `PASS` (electrons cancel: `+8 e-` from donor + `-8 e-` to acceptor = `0`).
- **MIET equivalence (`2 × R03 + 1 × R05 == R10`):** `PASS` (same net conversion of ethanol + HCO₃⁻ to acetate + CH₄).

## Coupled Buswell CH4 Yield Cross-Checks (vs. PDF p. 22)

| Pathway | Calculated CH4 (mol/mol substrate) | Expected Buswell yield | Status |
|---|---|---|---|
| Propionate (R01 + 0.75*R05 + 1*R06) | 1.75 | 1.75 | PASS |
| Butyrate (R02 + 0.5*R05 + 2*R06) | 2.50 | 2.50 | PASS |
| Ethanol (R03 + 0.5*R05 + 1*R06) | 1.50 | 1.50 | PASS |
| Acetate via M5 (R06) | 1.00 | 1.00 | PASS |
| Acetate via SAO+M4 (R04 + 1*R05) | 1.00 | 1.00 | PASS |

**Overall Step 0.2 check:** `PASS`

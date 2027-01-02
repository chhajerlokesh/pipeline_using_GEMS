# Stage 8 — Step 8.4: Balanced `DIET` Half-Reactions & Reduction Potentials (`E′` vs. SHE)

- **Generated (UTC):** `2026-12-31T20:12:28Z` — closes Stage 0 limitations `0.2-1` / `0.7-2` by adding `propionate`, `butyrate`, `ethanol`, and `acetate` DIET donor half-reactions alongside `CO₂/CH₄` acceptor.
- Note: `ΔG′_at_-0.30V` assumes an extracellular electron conduit (e.g., conductive pilin/cyt *c*/GAC) poised at `E′ = -0.30 V` vs SHE (`< 0` means thermodynamically favorable electron flow into/from the conduit!).

| Pool | Half-Rxn ID | Role | `n_e` | Equation | `E′` (V vs SHE) | `ΔG′` @ `-0.30 V` (kJ/mol) |
|---|---|---|---:|---|---:|---:|
| `Pool_A_35C` | `DIET_DON_Prop` | `donor` | 6 | Propionate + 2 H2O -> Acetate + CO2 + 6 H+ + 6 e- | **`-0.3030`** | `-1.73` |
| `Pool_A_35C` | `DIET_DON_But` | `donor` | 4 | Butyrate + 2 H2O -> 2 Acetate + 5 H+ + 4 e- | **`-0.3292`** | `-11.26` |
| `Pool_A_35C` | `DIET_DON_EtOH` | `donor` | 4 | Ethanol + H2O -> Acetate + 5 H+ + 4 e- | **`-0.4059`** | `-40.89` |
| `Pool_A_35C` | `DIET_DON_Ac` | `donor` | 8 | Acetate + 2 H2O -> 2 CO2 + 7 H+ + 8 e- | **`-0.2959`** | `+3.15` |
| `Pool_A_35C` | `DIET_ACC_CO2` | `acceptor` | 8 | CO2 + 8 H+ + 8 e- -> CH4 + 2 H2O | **`-0.2626`** | `-28.86` |
| `Pool_B_55C` | `DIET_DON_Prop` | `donor` | 6 | Propionate + 2 H2O -> Acetate + CO2 + 6 H+ + 6 e- | **`-0.3392`** | `-22.71` |
| `Pool_B_55C` | `DIET_DON_But` | `donor` | 4 | Butyrate + 2 H2O -> 2 Acetate + 5 H+ + 4 e- | **`-0.3735`** | `-28.37` |
| `Pool_B_55C` | `DIET_DON_EtOH` | `donor` | 4 | Ethanol + H2O -> Acetate + 5 H+ + 4 e- | **`-0.4480`** | `-57.11` |
| `Pool_B_55C` | `DIET_DON_Ac` | `donor` | 8 | Acetate + 2 H2O -> 2 CO2 + 7 H+ + 8 e- | **`-0.3285`** | `-21.99` |
| `Pool_B_55C` | `DIET_ACC_CO2` | `acceptor` | 8 | CO2 + 8 H+ + 8 e- -> CH4 + 2 H2O | **`-0.2975`** | `-1.97` |

# Stage 0 — Step 0.7: Active Electron-Transfer Scenarios (MIET & DIET)

Both electron-transfer scenarios remain **active** and are carried forward into **Stages 2, 5.7, 8, and 9** (neither mode is pre-selected or discarded in Stage 0).

| Scenario | Module | Status | Mechanism | Balanced equation(s) | Stage 8.2 GEM coupling | Key caveat |
|---|---|---|---|---|---|---|
| **`MIET`** | `M6a` | `ACTIVE_CARRY_TO_STAGE_8` | Mediated electron transfer via soluble H2 and formate | `HCOO- + H2O -> HCO3- + H2` | Shared H2 and formate exchange reactions OPEN; extracellular electron pseudo-metabolite CLOSED | M6a |R_m|=3 -> 2/3=0.6667 edge case vs strict 0.67 cutoff (log policy before Stage 2.8) |
| **`DIET`** | `M6b` | `ACTIVE_CARRY_TO_STAGE_8` | Direct electron transfer via conductive pili and/or multiheme outer-surface cytochromes | `CH3CH2OH + H2O -> CH3COO- + 5 H+ + 4 e- | HCO3- + 9 H+ + 8 e- -> CH4 + 3 H2O | 2 CH3CH2OH + HCO3- -> 2 CH3COO- + H+ + CH4 + H2O` | Extracellular electron pseudo-metabolite (Stage 5.7) OPEN (donor export, methanogen uptake); H2 and formate exchanges CLOSED | FBA cannot model conductivity physically; report DIET capacity threshold where DIET overtakes MIET. Add propionate/butyrate/acetate donor half-reactions before Stage 8 if testing non-ethanol DIET. |

## Pair-level outcomes evaluated in Stage 8

Every same-pool oxidiser–methanogen pair is run in **both** modes (`MIET` and `DIET`), yielding one verdict per pair: `MIET-only`, `DIET-only`, `both`, or `neither`.

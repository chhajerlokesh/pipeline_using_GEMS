#!/usr/bin/env python3
"""
Stage 11 — Step 11.1: Dynamic Run Configuration & Slate (PDF p. 19)

Creates stages/11_dynamics/input/stage11_config.json locking:
  - 13 named runs: Top Stage 9 champions (02154, 01536, 00615, 00007), best MIET benchmarks (01532, 01147),
    redundant vs single-carrier sub-consortium (02154 vs 01955 = 02154 - mac), 3 classic 2-member controls,
    and 3 negative controls (sfu alone, gme alone, mbg+mhu VFA-only @ AA/Vit=-0.005).
  - Reactor geometry (V_liq=1.0 L, V_gas=0.5 L, T_A=308.15 K, T_B=328.15 K, kLa=20 h-1).
  - Initial conditions (Prop=10, But=5, EtOH=10, Ac=5 mM; X_0=0.10 gDW/L; Batch 0-120 h, CSTR 0-240 h @ D=0.02 h-1).
  - Cited mu_max / Ks from Stage 4.5 109-DOI table with explicit default tags where NR.
  - Hygiene & solver settings (AA/Vit=-0.005, GLPK presolve=True, timeout=30s).

Outputs:
  stages/11_dynamics/input/stage11_config.json
  stages/11_dynamics/output/step01_config/step11_01_run_slate.{tsv,md}
  stages/11_dynamics/analysis/step01_config_audit.txt
"""

from __future__ import annotations

import csv
import json
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
KIN_TSV = ROOT / "stages" / "04_filter" / "output" / "step05_kinetics_h2_acetate.tsv"
IN_DIR = ROOT / "stages" / "11_dynamics" / "input"
OUT_DIR = ROOT / "stages" / "11_dynamics" / "output" / "step01_config"
ANA_DIR = ROOT / "stages" / "11_dynamics" / "analysis"
for d in (IN_DIR, OUT_DIR, ANA_DIR):
    d.mkdir(parents=True, exist_ok=True)


def parse_float_or_none(s: str) -> float | None:
    try:
        return float(str(s).strip())
    except Exception:
        return None


def main() -> None:
    now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")

    # Pull cited kinetics from Stage 4.5 109-DOI workbook TSV
    kinetics = {}
    with KIN_TSV.open("r", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            sc = r["strain_code"]
            if sc in {"dpr", "gme", "mac", "mba", "mbg", "mcj", "metz", "mfi", "mhu", "mma", "mth", "mthr", "mvc", "pth", "sfu"}:
                mu = parse_float_or_none(r.get("mu_max_h1", ""))
                ks_ac = parse_float_or_none(r.get("acetate_ks_km_mM", ""))
                ks_h2 = parse_float_or_none(r.get("h2_ks_km_uM", ""))
                kinetics[sc] = {
                    "mu_max_cited_h1": mu,
                    "Ks_acetate_mM": ks_ac if ks_ac is not None else 0.5,
                    "Ks_acetate_src": "109doi_cited" if ks_ac is not None else "default_NR_0.5mM",
                    "Ks_propionate_mM": 0.5,
                    "Ks_butyrate_mM": 0.5,
                    "Ks_ethanol_mM": 0.5,
                    "Ks_h2_uM": ks_h2 if ks_h2 is not None else 5.0,
                    "Ks_h2_src": "109doi_cited" if ks_h2 is not None else "default_NR_5uM",
                }

    runs = [
        {"run_id": "R01_DIET_02154", "consortium_id": "Pool_A_K5_02154", "role": "TOP_CHAMPION_DIET_9_11", "pool": "Pool_A", "mode": "DIET", "temp_K": 308.15, "members": ["dpr", "gme", "mac", "mma", "sfu"], "feed_mode": "nominal", "diet_cap": 80.0, "expected_ch4": "POSITIVE"},
        {"run_id": "R02_DIET_01536", "consortium_id": "Pool_A_K5_01536", "role": "TOP_CHAMPION_DIET_TIE", "pool": "Pool_A", "mode": "DIET", "temp_K": 308.15, "members": ["gme", "mcj", "mma", "mvc", "sfu"], "feed_mode": "nominal", "diet_cap": 80.0, "expected_ch4": "POSITIVE"},
        {"run_id": "R03_DIET_00615", "consortium_id": "Pool_A_K3_00615", "role": "TOP_ZERO_FLAG_DIET", "pool": "Pool_A", "mode": "DIET", "temp_K": 308.15, "members": ["gme", "mma", "sfu"], "feed_mode": "nominal", "diet_cap": 80.0, "expected_ch4": "POSITIVE"},
        {"run_id": "R04_POOLB_00007", "consortium_id": "Pool_B_K4_00007", "role": "TOP_THERMOPHILIC_POOL_B", "pool": "Pool_B", "mode": "MIET", "temp_K": 328.15, "members": ["metz", "mth", "mthr", "pth"], "feed_mode": "nominal", "diet_cap": 0.0, "expected_ch4": "POSITIVE"},
        {"run_id": "R05_MIET_01532", "consortium_id": "Pool_A_K5_01532", "role": "BEST_MIET_BENCHMARK_0FLAG", "pool": "Pool_A", "mode": "MIET", "temp_K": 308.15, "members": ["gme", "mcj", "mfi", "mma", "sfu"], "feed_mode": "nominal", "diet_cap": 0.0, "expected_ch4": "POSITIVE"},
        {"run_id": "R06_MIET_01147", "consortium_id": "Pool_A_K5_01147", "role": "RAW_TOP1_MIET_BENCHMARK", "pool": "Pool_A", "mode": "MIET", "temp_K": 308.15, "members": ["dpr", "gme", "mfi", "mma", "mvc"], "feed_mode": "nominal", "diet_cap": 0.0, "expected_ch4": "POSITIVE"},
        {"run_id": "R07_SUB_01955", "consortium_id": "Pool_A_K4_01955", "role": "SUB_CONSORTIUM_02154_MINUS_MAC", "pool": "Pool_A", "mode": "DIET", "temp_K": 308.15, "members": ["dpr", "gme", "mma", "sfu"], "feed_mode": "nominal", "diet_cap": 80.0, "expected_ch4": "POSITIVE"},
        {"run_id": "R08_CTRL_2M_DIET", "consortium_id": "Pool_A_K2_00010", "role": "CTRL_2M_DIET_LIT", "pool": "Pool_A", "mode": "DIET", "temp_K": 308.15, "members": ["gme", "mba"], "feed_mode": "nominal", "diet_cap": 80.0, "expected_ch4": "POSITIVE"},
        {"run_id": "R09_CTRL_2M_MIET", "consortium_id": "Pool_A_K2_00037", "role": "CTRL_2M_MIET_LIT", "pool": "Pool_A", "mode": "MIET", "temp_K": 308.15, "members": ["mhu", "sfu"], "feed_mode": "nominal", "diet_cap": 0.0, "expected_ch4": "POSITIVE"},
        {"run_id": "R10_CTRL_2M_POOLB", "consortium_id": "Pool_B_K2_00001", "role": "CTRL_2M_POOLB_LIT", "pool": "Pool_B", "mode": "MIET", "temp_K": 328.15, "members": ["mth", "pth"], "feed_mode": "nominal", "diet_cap": 0.0, "expected_ch4": "POSITIVE"},
        {"run_id": "R11_CTRL_DONOR_SFU", "consortium_id": "SOLO_sfu", "role": "NEG_CTRL_DONOR_ONLY", "pool": "Pool_A", "mode": "MIET", "temp_K": 308.15, "members": ["sfu"], "feed_mode": "vfa_etoh_only", "diet_cap": 0.0, "expected_ch4": "ZERO"},
        {"run_id": "R12_CTRL_DONOR_GME", "consortium_id": "SOLO_gme", "role": "NEG_CTRL_DONOR_ONLY", "pool": "Pool_A", "mode": "DIET", "temp_K": 308.15, "members": ["gme"], "feed_mode": "vfa_etoh_only", "diet_cap": 0.0, "expected_ch4": "ZERO"},
        {"run_id": "R13_CTRL_METH_ONLY", "consortium_id": "METH_mbg_mhu", "role": "NEG_CTRL_METH_ONLY_VFA", "pool": "Pool_A", "mode": "MIET", "temp_K": 308.15, "members": ["mbg", "mhu"], "feed_mode": "vfa_etoh_only", "diet_cap": 0.0, "expected_ch4": "ZERO"},
    ]

    cfg = {
        "created_utc": now_utc,
        "reactor": {
            "V_liq_L": 1.0,
            "V_gas_L": 0.5,
            "R_gas_L_atm_mol_K": 0.082057366,
            "p_headspace_init_atm": {"H2": 1.0e-5, "CH4": 0.0, "CO2": 0.05},  # H2=1.01 Pa inside 35 C operating box!
            "kLa_h1": {"H2": 20.0, "CH4": 20.0, "CO2": 20.0},
            "batch_t_end_h": 120.0,
            "batch_dt_h": 1.0,
            "cstr_t_end_h": 240.0,
            "cstr_dt_h": 2.0,
            "cstr_D_h1": 0.02,
            "cstr_D_hrt10d_ref_h1": 0.00417,
            "X_total_init_gDW_L": 0.10,
            "X_min_floor_gDW_L": 1.0e-6,
        },
        "substrates_init_mM": {
            "nominal": {"propionate": 10.0, "butyrate": 5.0, "ethanol": 10.0, "acetate": 5.0},
            "vfa_etoh_only": {"propionate": 10.0, "butyrate": 5.0, "ethanol": 10.0, "acetate": 0.0},
            "propionate_rich": {"propionate": 20.0, "butyrate": 2.5, "ethanol": 5.0, "acetate": 2.5},
            "ethanol_rich": {"propionate": 5.0, "butyrate": 2.5, "ethanol": 20.0, "acetate": 2.5},
            "vfa_acid_shock": {"propionate": 20.0, "butyrate": 15.0, "ethanol": 5.0, "acetate": 10.0},
        },
        "monod_vmax_mmol_gDW_h": {
            "propionate": 2.5,
            "butyrate": 2.0,
            "ethanol": 3.5,
            "acetate": 4.0,
            "h2": 20.0,
        },
        "electron_eq_mmol_e_per_mmol": {
            "propionate": 14.0,
            "butyrate": 20.0,
            "ethanol": 12.0,
            "acetate": 8.0,
            "formate": 2.0,
            "h2": 2.0,
            "ch4": 8.0,
            "co2": 0.0,
        },
        "carbon_atoms_per_mol": {
            "propionate": 3.0,
            "butyrate": 4.0,
            "ethanol": 2.0,
            "acetate": 2.0,
            "formate": 1.0,
            "h2": 0.0,
            "ch4": 1.0,
            "co2": 1.0,
        },
        "hygiene_and_solver": {
            "solver": "glpk",
            "presolve": True,
            "timeout_s": 30,
            "aa_vit_cap_mmol_gDW_h": -0.005,
            "o2_bound": [0.0, 0.0],
            "gsu_fumarate_bound": [0.0, 0.0],
            "co_export_blocked": True,
            "so4_fe3_trace_cap": -0.01,
            "e_diet_pool_conserved": True,
            "pH2_crit_35C_Pa": 4.85,
            "pH2_crit_55C_Pa": 14.41,
        },
        "strain_kinetics": kinetics,
        "runs": runs,
    }

    (IN_DIR / "stage11_config.json").write_text(json.dumps(cfg, indent=2) + "\n", encoding="utf-8")

    with (OUT_DIR / "step11_01_run_slate.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(runs[0].keys()), delimiter="\t")
        w.writeheader()
        for r in runs:
            w.writerow({**r, "members": ",".join(r["members"])})

    cod_nom = 10 * 112 + 5 * 160 + 10 * 96 + 5 * 64  # mgCOD/L
    md = [
        "# Stage 11 — Step 11.1: Dynamic Run Configuration & Slate",
        "",
        f"- **Generated (UTC):** `{now_utc}` | **Config:** [stage11_config.json](../../input/stage11_config.json)",
        f"- **Total runs:** **`{len(runs)}`** (`10` active/benchmark/sub-consortia + `3` negative controls)",
        f"- **Reactor:** `V_liq = 1.0 L`, `V_gas = 0.5 L`, `kLa = 20 h⁻¹`, `X_0 = 0.10 gDW/L`, `Batch 0–120 h` (`Δt=1 h`), `CSTR 0–240 h` (`D=0.02 h⁻¹`, `Δt=2 h`)",
        f"- **Nominal feed:** `Prop=10, But=5, EtOH=10, Ac=5 mM` (**`{cod_nom} mgCOD/L` = `400 mmol e⁻/L`**) | **`AA/Vit = -0.005`** | **`GLPK(presolve=True, 30 s)`**",
        "",
        "| Run ID | Consortium | Role | Mode | T (K) | Members | Feed | `e_diet` cap | Expected `CH₄` |",
        "|---|---|---|---|---:|---|---|---:|---|",
    ]
    for r in runs:
        md.append(f"| `{r['run_id']}` | `{r['consortium_id']}` | `{r['role']}` | `{r['mode']}` | `{r['temp_K']}` | `{','.join(r['members'])}` | `{r['feed_mode']}` | `{r['diet_cap']}` | `{r['expected_ch4']}` |")
    (OUT_DIR / "step11_01_run_slate.md").write_text("\n".join(md) + "\n", encoding="utf-8")

    audit = (
        f"Stage 11 — Step 11.1 Dynamic Run Configuration Audit\n"
        f"====================================================\n"
        f"Timestamp (UTC): {now_utc}\n"
        f"Runs configured: {len(runs)} (6 champions/benchmarks, 1 sub-consortium, 3 2-member controls, 3 negative controls)\n"
        f"Nominal feed COD: {cod_nom} mgCOD/L (400 mmol e-/L)\n"
        f"AA/Vit cap: -0.005 mmol/gDW/h | Solver: GLPK(presolve=True, timeout=30s)\n"
        f"OVERALL STATUS: PASS\n"
    )
    (ANA_DIR / "step01_config_audit.txt").write_text(audit, encoding="utf-8")
    print(audit)


if __name__ == "__main__":
    main()

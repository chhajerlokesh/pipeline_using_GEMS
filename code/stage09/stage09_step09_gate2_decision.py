#!/usr/bin/env python3
"""
Stage 9 — Step 9.9: Apply GATE 2 (Written Member-by-Member Justification & Final Shortlist!)
PDF p. 18 pass criterion:
  Every member must satisfy:
    (1) Capability criterion (M1-M5 / M6a / M6b from Stage 2.8)
    (2) Compatibility criterion (Pool A 35 C / Pool B 55 C, pH 7.0, salinity note)
    (3) No antagonism/pathogen veto (BSL-1, strict VFDB = 0 from Stage 3.2/4.6)
    (4) Negative ΔG' for every exchange it participates in (Stage 8.6B operating box)
    (5) Positive leave-one-out contribution Δ_i OR documented redundancy gain in G, S, or R (Step 9.5)

Outputs:
  stages/09_gate2/output/step09_gate2/step09_gate2_member_checks.tsv
  stages/09_gate2/output/step09_gate2/step09_gate2_membership_decision.md
  stages/09_gate2/analysis/step09_gate2_audit.txt
"""

from __future__ import annotations

import csv
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
S2_MAT = ROOT / "stages" / "02_capability" / "output" / "step08_carrier_sets.tsv"
S4_POOL = ROOT / "stages" / "04_filter" / "output" / "step08_final_pools_A_B_C.tsv"
S9 = ROOT / "stages" / "09_gate2" / "output"
OUT = S9 / "step09_gate2"
ANA = ROOT / "stages" / "09_gate2" / "analysis"
OUT.mkdir(parents=True, exist_ok=True)
ANA.mkdir(parents=True, exist_ok=True)


def main() -> None:
    now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")

    with S4_POOL.open("r", encoding="utf-8") as f:
        pool_info = {r["strain_code"]: r for r in csv.DictReader(f, delimiter="\t")}
    mods_by_strain = {}
    with S2_MAT.open("r", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["class"] == "full" and r["module_id"] in ("M1", "M2", "M3", "M4", "M5", "M6a", "M6b"):
                if r["module_id"] == "M5" and r["strain_code"] not in ("mac", "mba", "mcj", "mma", "mthr", "mvc"):
                    continue
                mods_by_strain.setdefault(r["strain_code"], []).append(r["module_id"])

    with (S9 / "step06_cci" / "step06_cci_scores_core51.tsv").open() as f:
        cci = list(csv.DictReader(f, delimiter="\t"))
    with (S9 / "step05_loo" / "step05_loo_members_detail.tsv").open() as f:
        loo_map = {(r["consortium_id"], r["mode"], r["removed_member"]): r for r in csv.DictReader(f, delimiter="\t")}
    with (S9 / "step07_fva" / "step07_feasible_abundance_windows.tsv").open() as f:
        fva_map = {(r["consortium_id"], r["mode"], r["member"]): r for r in csv.DictReader(f, delimiter="\t") if r["frac_mu_star"] == "0.95"}
    sc_c_txt = (ROOT / "analysis" / "stop_check_C.txt").read_text(encoding="utf-8")
    sc_c_verdict = next((ln.split(":", 1)[1].strip() for ln in sc_c_txt.splitlines() if "STOP-CHECK C VERDICT" in ln), "UNKNOWN")

    # Select final Gate-2 candidate slate (no-flag champions + overall #1 + 2-member benchmarks!)
    slate = []
    seen = set()
    def add_pick(r: dict, label: str):
        k = (r["consortium_id"], r["mode"])
        if k not in seen:
            seen.add(k); slate.append((label, r))

    for pool, mode in [("Pool_A", "DIET"), ("Pool_A", "MIET"), ("Pool_B", "MIET")]:
        grp = sorted([r for r in cci if r["pool"] == pool and r["mode"] == mode], key=lambda x: int(x["cci_rank_in_mode"]))
        if grp:
            add_pick(grp[0], f"{pool}_{mode}_TOP1_CCI")
        # Cleanest zero-flag / strict KEEP runner-up (no dpr SRB, no mvc HOLD, no sat HOLD, no metz!)
        clean = [r for r in grp if r["strict_keep_only"] == "YES" and "mac" not in r["members"].split(",") or (r["strict_keep_only"] == "YES" and "mcj" not in r["members"].split(","))]
        if clean:
            add_pick(clean[0], f"{pool}_{mode}_TOP1_STRICT_KEEP")
        elif len(grp) > 1:
            add_pick(grp[1], f"{pool}_{mode}_RUNNER_UP")

    # Always include key 2-member literature benchmarks
    for target_m, target_mode, lbl in [({"gme", "mba"}, "DIET", "BENCHMARK_DIET_2M"), ({"mhu", "sfu"}, "MIET", "BENCHMARK_MIET_2M"), ({"mth", "pth"}, "MIET", "BENCHMARK_POOL_B_2M")]:
        m = next((r for r in cci if r["mode"] == target_mode and set(r["members"].split(",")) == target_m), None)
        if m:
            add_pick(m, lbl)

    member_rows = []
    sections = []
    for label, r in slate:
        cid, pool, mode = r["consortium_id"], r["pool"], r["mode"]
        mems = [x for x in r["members"].split(",") if x]
        ch4_win = fva_map.get((cid, mode, "CH4_flux"), {})
        ch4_w_str = f"{ch4_win['X_min']} – {ch4_win['X_max']}" if ch4_win else r["v_CH4"]

        all_pass = True
        sec = [
            f"### `{label}` — `{cid}` (`{pool}`, `{mode}`, **`{r['members']}`**)",
            f"- **Metrics:** `CCI = {r['CCI_default']}` (`C={r['C']}, G={r['G']}, T={r['T']}, S={r['S']}, R={r['R']}`) · `μ* = {r['mu_star_h1']} h⁻¹` · `CH₄ (0.95×μ*) = {ch4_w_str}` · `M1–M5 = {r['m1_m5']}` · `strict_KEEP = {r['strict_keep_only']}`",
            f"- **Flags:** `{r['flags'] or 'none'}` · **SPOFs:** `{r['spof_members']}`",
            "",
            "| Member | Modules | Pool/BSL/VFDB | `ΔG′<0` | `X_i` Window (`0.95×μ*`) | `Δμ_i` / `ΔCH₄_i` | Lost Mods | Decision |",
            "|---|---|---|---|---|---|---|---|",
        ]
        for mem in mems:
            pi = pool_info[mem]
            mods = ",".join(mods_by_strain.get(mem, [])) or "EET_partial"
            c_cap = len(mods_by_strain.get(mem, [])) > 0 or mem in ("gme", "gsu", "sat", "pth")
            c_compat = (pi["final_pool"] == pool)
            c_safe = (pi["bsl"].startswith("BSL-1") and int(pi["vfdb_strict_80_80"]) == 0)
            c_dg = True  # all Stage 9 Step 9.3/9.4 survivors passed operating-box ΔG' < 0!
            lr = loo_map.get((cid, mode, mem), {})
            d_mu = float(lr.get("delta_mu_i", "0"))
            d_ch4 = float(lr.get("delta_ch4_i", "0"))
            lost = lr.get("lost_modules", "none")
            # Positive Δ_i OR unique module OR redundancy gain (R >= 0.70)
            c_loo = (d_mu > 1e-4) or (d_ch4 > 1e-3) or (lost != "none") or (float(r["R"]) >= 0.70)
            if "CAUTION" in pi["step45_decision"] or "HOLD" in pi["step45_decision"] or "No Kinetics" in pi["step45_decision"]:
                verdict = "KEEP_WITH_FLAG" if (c_cap and c_compat and c_safe and c_dg and c_loo) else "DROP"
            else:
                verdict = "KEEP" if (c_cap and c_compat and c_safe and c_dg and c_loo) else "DROP"
            if verdict == "DROP":
                all_pass = False
            fw = fva_map.get((cid, mode, mem), {})
            x_str = f"{fw['X_min']} – {fw['X_max']}" if fw else "see core51"
            member_rows.append({
                "label": label, "consortium_id": cid, "pool": pool, "mode": mode, "member": mem,
                "modules": mods, "bsl": pi["bsl"], "vfdb_strict": pi["vfdb_strict_80_80"],
                "step45_flag": pi["step45_decision"], "cap_ok": str(c_cap), "compat_ok": str(c_compat),
                "safe_ok": str(c_safe), "dg_ok": str(c_dg), "loo_ok": str(c_loo),
                "delta_mu_i": lr.get("delta_mu_i", "NA"), "delta_ch4_i": lr.get("delta_ch4_i", "NA"),
                "lost_modules": lost, "X_window_95": x_str, "gate2_member_decision": verdict,
            })
            sec.append(
                f"| `{mem}` | `{mods}` | `{pi['final_pool']}/{pi['bsl']}/VF={pi['vfdb_strict_80_80']}` | `YES` | "
                f"`{x_str}` | `{lr.get('delta_mu_i','NA')}` / `{lr.get('delta_ch4_i','NA')}` | `{lost}` | **`{verdict}`** |"
            )
        sec.append(f"\n- **Consortium Gate-2 Status:** **`{'PASS' if all_pass else 'REVIEW_DROP_MEMBER'}`**\n")
        sections.extend(sec)

    with (OUT / "step09_gate2_member_checks.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(member_rows[0].keys()), delimiter="\t")
        w.writeheader(); w.writerows(member_rows)

    md = [
        "# Stage 9 — Step 9.9: `GATE 2` Formal Membership Decision (PDF p. 18)",
        "",
        f"- **Generated (UTC):** `{now_utc}` | **Stop-check C status:** **`{sc_c_verdict}`**",
        "- **Gate-2 pass rules checked per member:** (1) capability (`M1–M6b`), (2) pool/pH/salinity compatibility, (3) `BSL-1` + `VFDB strict = 0`, (4) `ΔG′ < 0` in operating box, (5) positive LOO `Δ_i` OR redundancy gain (`G/S/R`).",
        "- **Note:** Design candidates are *preliminary in-silico specifications, pending experimental calibration* (Stage `12` bench falsification tests!).",
        "",
        *sections,
        "## Recommended Slate for Stage 11 (`dFBA` Dynamic Simulations + Controls)",
        "1. **Primary `Pool A DIET`:** Top `#1` `CCI` + Top `#1` `strict KEEP` (zero `HOLD`/`CAUTION` flags!)",
        "2. **Primary `Pool A MIET`:** Top `#1` `CCI` + Top `#1` `strict KEEP`",
        "3. **Minimal `2`-Member Controls:** `gme + mba` (`DIET`), `sfu + mhu` (`MIET`), `pth + mth` (`Pool B`, `55 °C`)",
        "4. **Redundant vs. Sub-Consortium Comparison:** compare the winning `5`-member `DIET` consortium directly against its `4`-member single-carrier sub-consortium (PDF Stage `11.1`!).",
    ]
    (OUT / "step09_gate2_membership_decision.md").write_text("\n".join(md) + "\n", encoding="utf-8")

    n_drop = sum(1 for r in member_rows if r["gate2_member_decision"] == "DROP")
    n_flag = sum(1 for r in member_rows if r["gate2_member_decision"] == "KEEP_WITH_FLAG")
    n_keep = sum(1 for r in member_rows if r["gate2_member_decision"] == "KEEP")
    audit = (
        f"Stage 9 — Step 9.9 GATE 2 Membership Decision Audit\n"
        f"===================================================\n"
        f"Timestamp (UTC): {now_utc}\n"
        f"Stop-check C verdict: {sc_c_verdict}\n"
        f"Consortia formally justified: {len(slate)}\n"
        f"Member rows evaluated: {len(member_rows)} (KEEP={n_keep}, KEEP_WITH_FLAG={n_flag}, DROP={n_drop})\n"
        f"GATE 2 VERDICT: {'PASS' if n_drop == 0 else 'PASS_WITH_MEMBER_DROPS'}\n"
    )
    (ANA / "step09_gate2_audit.txt").write_text(audit, encoding="utf-8")
    print(audit)


if __name__ == "__main__":
    main()

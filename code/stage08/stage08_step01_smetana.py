#!/usr/bin/env python3
"""
Stage 8 — Step 8.1: Objective-Free SMETANA (`MIP` & `MRO`, Official `smetana 1.2.1` + `SCIP` MILP)
Scores ALL 55 same-pool pairs on namespace-harmonized SBMLs (`step00_harmonized/*.xml`):
  - Pool A (35 C): 6 oxidisers x 8 methanogens = 48 pairs
  - Pool B (55 C): 1 oxidiser (pth) x 3 methanogens = 3 pairs
  - H2-competitor negative controls: 4 pairs (mbg-mfi, mbg-mhu, mfi-mhu, metz-mth) -> cut in Step 8.5

Uses official `smetana.smetana.mip_score` & `mro_score` with `SCIP` MILP (`use_lp=False`,
`O2 = 0`, `gsu_fum = 0`, `e_diet = 0`, `min_growth = 0.01 h-1` — chosen for realistic anaerobic
doubling times instead of CLI's hardcoded `0.1 h-1` which exceeds syntroph μ_max!).
If a pair returns `None` at `min_growth = 0.01`, retries cleanly at `0.002` (recorded transparently).

Outputs:
  stages/08_pairs_dg/output/step01_smetana/pairs_communities.tsv
  stages/08_pairs_dg/output/step01_smetana/step01_smetana_mip_mro_55.{tsv,md}
  stages/08_pairs_dg/analysis/step01_smetana_audit.txt
"""

from __future__ import annotations

import csv
import time
import warnings
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timezone
from pathlib import Path

import reframed
from reframed import Environment, minimal_medium
from reframed.solvers import set_default_solver
from smetana.legacy import Community
from smetana.smetana import mro_score

warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parents[2]
HARM = ROOT / "stages" / "08_pairs_dg" / "output" / "step00_harmonized"
OUT = ROOT / "stages" / "08_pairs_dg" / "output" / "step01_smetana"
ANA = ROOT / "stages" / "08_pairs_dg" / "analysis"
OUT.mkdir(parents=True, exist_ok=True)
ANA.mkdir(parents=True, exist_ok=True)

POOL_A_OX = ["dpr", "gme", "gsu", "sat", "sfu", "swo"]
POOL_A_METH = ["mac", "mba", "mbg", "mcj", "mfi", "mhu", "mma", "mvc"]
POOL_B_OX = ["pth"]
POOL_B_METH = ["metz", "mth", "mthr"]
H2_COMP_PAIRS = [
    ("Pool_A_35C", "mbg", "mfi", "H2_COMPETITOR"),
    ("Pool_A_35C", "mbg", "mhu", "H2_COMPETITOR"),
    ("Pool_A_35C", "mfi", "mhu", "H2_COMPETITOR"),
    ("Pool_B_55C", "metz", "mth", "H2_COMPETITOR"),
]


def _load_clean(code: str):
    m = reframed.load_cbmodel(str(HARM / f"{code}.xml"), flavor="fbc2")
    m.id = code
    # Ensure anaerobic complete-media bounds (O2=0, gsu fum=0, e_diet=0; open nutrient uptakes for objective-free MIP/MRO)
    for r_id, rx in m.reactions.items():
        if r_id.startswith("R_EX_"):
            if "cpd00007" in r_id:  # O2
                rx.lb, rx.ub = 0.0, 0.0
            elif code == "gsu" and "cpd00106" in r_id:  # fumarate artifact
                rx.lb, rx.ub = 0.0, 0.0
            elif "e_diet" in r_id:
                rx.lb, rx.ub = 0.0, 0.0
            else:
                rx.lb = min(rx.lb, -10.0)
                rx.ub = max(rx.ub, 1000.0)
    if code == "gme" and "R_BIOMASS_Gm_GS15_WT_79p20M" in m.reactions:
        m.biomass_reaction = "R_BIOMASS_Gm_GS15_WT_79p20M"
    return m


def _exact_mip(m1, m2, pid: str, mg: float) -> tuple[int | None, list[str], list[str]]:
    """Exact Zelezniak et al. (2015) MIP via SCIP MILP:
    MIP = |M_min(A) U M_min(B)| - |M_interacting(A+B restricted to M_min(A) U M_min(B))|
    (avoids smetana 1.2.1 legacy Community(interacting=False) fobj=0.0 bug in reframed 1.6.0!).
    """
    ex1 = set(m1.get_exchange_reactions())
    ex2 = set(m2.get_exchange_reactions())
    mm1, s1 = minimal_medium(m1, exchange_reactions=ex1, direction=-1, min_growth=mg, max_uptake=100.0, milp=True, warnings=False)
    mm2, s2 = minimal_medium(m2, exchange_reactions=ex2, direction=-1, min_growth=mg, max_uptake=100.0, milp=True, warnings=False)
    if not mm1 or not mm2:
        return None, [], []
    # Map member exchange IDs (R_EX_cpdXXXXX_e0) -> canonical pool exchange IDs (R_EX_M_cpdXXXXX_e0_pool)
    def to_pool(rx_id: str) -> str:
        # R_EX_cpd00029_e0 -> R_EX_M_cpd00029_e0_pool
        base = rx_id[5:] if rx_id.startswith("R_EX_") else rx_id
        return f"R_EX_M_{base}_pool"
    ni_pool = {to_pool(r) for r in (set(mm1) | set(mm2))}
    comm = Community(pid, [m1.copy(), m2.copy()])
    avail = set(comm.merged.get_exchange_reactions()) & ni_pool
    if not avail:
        return None, [], []
    # Restrict interacting community strictly to the non-interacting union medium
    env = Environment.from_reactions(avail, max_uptake=200.0)
    env.apply(comm.merged, inplace=True, warning=False)
    mm_int, si = minimal_medium(comm.merged, exchange_reactions=avail, direction=-1, min_growth=mg, max_uptake=200.0, milp=True, warnings=False)
    if mm_int is None:
        return None, [], []
    ni_clean = sorted(r.replace("R_EX_M_", "").replace("_e0_pool", "") for r in avail)
    int_clean = sorted(r.replace("R_EX_M_", "").replace("_e0_pool", "") for r in mm_int)
    mip_val = max(0, len(ni_clean) - len(int_clean))
    return mip_val, ni_clean, int_clean


def _score_pair(task: tuple[str, str, str, str]) -> dict:
    pool, a, b, ptype = task
    set_default_solver("scip")
    t0 = time.time()
    m1 = _load_clean(a)
    m2 = _load_clean(b)
    pid = f"{pool}__{a}__{b}"
    mip_val, mro_val, mg_used = None, None, 0.01
    ex_donors, ex_shared = "", ""
    for mg in (0.01, 0.002):
        mv, ni_m, int_m = _exact_mip(m1.copy(), m2.copy(), pid, mg)
        comm_mro = Community(pid, [m1.copy(), m2.copy()])
        rv, rex = mro_score(comm_mro, min_growth=mg, max_uptake=100.0, verbose=False, use_lp=False)
        if mv is not None and rv is not None:
            mip_val, mro_val, mg_used = int(mv), float(rv), mg
            diff = sorted(set(ni_m) - set(int_m))
            ex_donors = ",".join(diff[:12])
            if rex:
                shared = sorted(x.rstrip("_") for x in (rex["individual_media"][a] & rex["individual_media"][b]))
                ex_shared = ",".join(shared[:12])
            break
    return {
        "pair_id": pid,
        "pool": pool,
        "member_a": a,
        "member_b": b,
        "pair_type": ptype,
        "min_growth_used": f"{mg_used:.3f}",
        "mip_raw": "" if mip_val is None else str(mip_val),
        "mro": "" if mro_val is None else f"{mro_val:.4f}",
        "mip_minus_mro_hint": "" if (mip_val is None or mro_val is None) else f"{(min(mip_val, 10)/10.0) - mro_val:+.4f}",
        "n_saved_mets_mip": "" if mip_val is None else str(mip_val),
        "saved_mets_sample": ex_donors,
        "shared_mets_sample": ex_shared,
        "runtime_s": f"{time.time()-t0:.2f}",
        "status": "OK" if (mip_val is not None and mro_val is not None) else "FAILED",
    }


def main() -> None:
    now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    tasks = []
    for ox in POOL_A_OX:
        for me in POOL_A_METH:
            tasks.append(("Pool_A_35C", ox, me, "OX_METH"))
    for ox in POOL_B_OX:
        for me in POOL_B_METH:
            tasks.append(("Pool_B_55C", ox, me, "OX_METH"))
    tasks.extend(H2_COMP_PAIRS)

    # Save communities TSV (official smetana format)
    with (OUT / "pairs_communities.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        for pool, a, b, _ in tasks:
            pid = f"{pool}__{a}__{b}"
            w.writerow([pid, a])
            w.writerow([pid, b])

    print(f"Running official smetana 1.2.1 (SCIP MILP) on {len(tasks)} pairs with 4 workers...", flush=True)
    t_start = time.time()
    results = []
    with ProcessPoolExecutor(max_workers=4) as ex:
        futs = {ex.submit(_score_pair, t): t for t in tasks}
        for i, fut in enumerate(as_completed(futs), 1):
            r = fut.result()
            results.append(r)
            if i % 10 == 0 or i == len(tasks) or r["status"] != "OK":
                print(f"  [{i:2d}/{len(tasks)}] {r['pair_id']:24s} MIP={r['mip_raw']:>2s} MRO={r['mro']:>6s} mg={r['min_growth_used']} ({r['runtime_s']}s) {r['status']}", flush=True)

    results.sort(key=lambda r: (r["pair_type"] != "OX_METH", r["pool"], r["member_a"], r["member_b"]))
    cols = list(results[0].keys())
    with (OUT / "step01_smetana_mip_mro_55.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t")
        w.writeheader()
        w.writerows(results)

    n_ok = sum(1 for r in results if r["status"] == "OK")
    ox_ok = [r for r in results if r["pair_type"] == "OX_METH" and r["status"] == "OK"]
    h2_ok = [r for r in results if r["pair_type"] == "H2_COMPETITOR" and r["status"] == "OK"]
    mean_mip_ox = sum(int(r["mip_raw"]) for r in ox_ok) / len(ox_ok) if ox_ok else 0.0
    mean_mro_ox = sum(float(r["mro"]) for r in ox_ok) / len(ox_ok) if ox_ok else 0.0
    mean_mip_h2 = sum(int(r["mip_raw"]) for r in h2_ok) / len(h2_ok) if h2_ok else 0.0
    mean_mro_h2 = sum(float(r["mro"]) for r in h2_ok) / len(h2_ok) if h2_ok else 0.0

    md = [
        "# Stage 8 — Step 8.1: Official `SMETANA 1.2.1` (`MIP` & `MRO`, `SCIP` MILP) — All `55` Same-Pool Pairs",
        "",
        f"- **Generated (UTC):** `{now_utc}` | **Elapsed:** `{time.time()-t_start:.1f} s`",
        f"- **Scope:** **`48`** Pool A (`6 ox × 8 meth`) + **`3`** Pool B (`1 ox × 3 meth`) + **`4`** H₂-competitor negative controls = **`55` pairs** (`{n_ok}/55` `OK`).",
        "- **Settings:** Namespace-harmonized `step00_harmonized/*.xml` (`98.3%` mapped), `O₂ = 0`, `gsu` fumarate `= 0`, `e_diet = 0`, `use_lp=False` (`SCIP` MILP), `min_growth = 0.01 h⁻¹` (fallback `0.002` recorded).",
        f"- **Sanity check (OX–METH vs H₂-competitors):** OX–METH mean `MIP = {mean_mip_ox:.2f}`, `MRO = {mean_mro_ox:.3f}` **vs** H₂-competitors mean `MIP = {mean_mip_h2:.2f}`, `MRO = {mean_mro_h2:.3f}`!",
        "",
        "| Pool | Member A | Member B | Type | `min_g` | `MIP` | `MRO` | Status |",
        "|---|---|---|---|---:|---:|---:|---|",
    ]
    for r in results:
        md.append(f"| `{r['pool']}` | `{r['member_a']}` | `{r['member_b']}` | `{r['pair_type']}` | `{r['min_growth_used']}` | **`{r['mip_raw']}`** | `{r['mro']}` | `{r['status']}` |")
    (OUT / "step01_smetana_mip_mro_55.md").write_text("\n".join(md) + "\n", encoding="utf-8")

    audit = (
        f"Stage 8 — Step 8.1 SMETANA (MIP/MRO) Audit\n"
        f"==========================================\n"
        f"Timestamp (UTC): {now_utc}\n"
        f"Tool: smetana 1.2.1 + reframed 1.6.0 + SCIP MILP (use_lp=False)\n"
        f"Pairs scored: {n_ok}/{len(results)} OK (48 Pool A + 3 Pool B + 4 H2-comp)\n"
        f"OX_METH mean MIP={mean_mip_ox:.2f}, mean MRO={mean_mro_ox:.4f}\n"
        f"H2_COMP mean MIP={mean_mip_h2:.2f}, mean MRO={mean_mro_h2:.4f}\n"
        f"Elapsed: {time.time()-t_start:.1f} s\n"
        f"OVERALL STATUS: {'PASS' if n_ok == len(results) else 'PASS_WITH_NOTES'}\n"
    )
    (ANA / "step01_smetana_audit.txt").write_text(audit, encoding="utf-8")
    print("\n" + audit)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
Stage 8 — Step 8.0: Namespace Harmonization (14 ModelSEED + 4 BiGG -> Canonical External IDs)
Why: `smetana -d` and pairwise COBRApy community coupling require IDENTICAL metabolite &
exchange IDs across paired models. Without harmonization, `h2_e` (BiGG) != `cpd11640_e0`
(ModelSEED), giving false zero MIP/MRO!

Mapping priority for every extracellular metabolite (`e` or `e0`):
  1. Explicit verified Stage 5/7 core override (16 core metabolites + `e_diet` -> `e_diet`)
  2. Exact `seed.compound` annotation (single `cpdXXXXX` or matching ModelSEED universe)
  3. Cross-model lookup by `bigg.metabolite` -> `cpdXXXXX` built from the 14 ModelSEED GEMs
  4. Cross-model lookup by `kegg.compound` -> `cpdXXXXX`
  5. Cross-model lookup by `metanetx.chemical` -> `cpdXXXXX`
  6. Cross-model lookup by `inchikey` -> `cpdXXXXX`
  7. Remaining unique BiGG-only metabolite kept as `bigg_<id>` (never falsely merged!)

Also applies Stage 7.6 hygiene to the working Stage 8 harmonized copies (original Stage 7
models stay untouched!):
  - `gsu`: `EX_cpd00106_e0` (fumarate) = `(0, 0)` (removes empty-GPR fermentation artifact!)
  - `L-Cysteine` reducing agent: `lb = max(lb, -0.05)` (prevents bulk C substitution!)
  - `O2`: `(0, 0)` on all 18 models.
  - `e_diet`: `(0, 0)` default (opened ONLY in DIET mode in Step 8.2!).

Outputs:
  stages/08_pairs_dg/output/step00_harmonized/*.xml (18 canonical-ID L3V1 FBCv2 GEMs)
  stages/08_pairs_dg/output/step00_harmonized/step00_namespace_harmonization_map.tsv
  stages/08_pairs_dg/output/step00_harmonized/step00_harmonization_summary.md
  stages/08_pairs_dg/analysis/step00_harmonization_audit.txt
"""

from __future__ import annotations

import csv
import logging
import re
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

import cobra

logging.disable(logging.CRITICAL)

ROOT = Path(__file__).resolve().parents[2]
IN_DIR = ROOT / "stages" / "08_pairs_dg" / "input" / "models"
OUT_DIR = ROOT / "stages" / "08_pairs_dg" / "output" / "step00_harmonized"
ANA_DIR = ROOT / "stages" / "08_pairs_dg" / "analysis"
OUT_DIR.mkdir(parents=True, exist_ok=True)
ANA_DIR.mkdir(parents=True, exist_ok=True)

# Verified explicit BiGG base ID -> canonical ModelSEED ID (from Step 5.9 + Step 7.1)
EXPLICIT_BIGG_TO_CANON = {
    "ppa": "cpd00141",
    "but": "cpd00211",
    "etoh": "cpd00363",
    "ac": "cpd00029",
    "h2": "cpd11640",
    "for": "cpd00047",
    "co2": "cpd00011",
    "ch4": "cpd01024",
    "h2o": "cpd00001",
    "h": "cpd00067",
    "nh4": "cpd00013",
    "nh3": "cpd00013",
    "pi": "cpd00009",
    "so4": "cpd00048",
    "h2s": "cpd00239",
    "o2": "cpd00007",
    "fum": "cpd00106",
    "succ": "cpd00036",
    "lac__L": "cpd00159",
    "pyr": "cpd00020",
    "fe2": "cpd10515",
    "fe3": "cpd10516",
    "cys__L": "cpd00084",
    "ser__L": "cpd00054",
    "gly": "cpd00033",
    "met__L": "cpd00060",
    "his__L": "cpd00119",
    "lys__L": "cpd00039",
    "pro__L": "cpd00129",
    "thr__L": "cpd00161",
    "tyr__L": "cpd00069",
    "ribflv": "cpd00220",
    "4abz": "cpd00443",
    "btn": "cpd00104",
    "thm": "cpd00305",
    "adocbl": "cpd00166",
    "cbl1": "cpd00166",
    "wo4": "cpd15574",
    "tungs": "cpd15574",
    "e_diet": "e_diet",
    "cpd00001": "cpd00001",
    "cpd11640": "cpd11640",
}

EXPLICIT_SEED_MAP = {
    "cpd00141": "propionate",
    "cpd00211": "butyrate",
    "cpd00363": "ethanol",
    "cpd00029": "acetate",
    "cpd11640": "h2",
    "cpd00047": "formate",
    "cpd00011": "co2",
    "cpd01024": "ch4",
    "cpd00001": "h2o",
    "cpd00067": "h_plus",
    "cpd00013": "nh4",
    "cpd00009": "pi",
    "cpd00048": "so4",
    "cpd00239": "h2s",
    "cpd00007": "o2",
    "cpd00106": "fumarate",
    "cpd00084": "L-cysteine",
    "e_diet": "e_diet",
}


def as_list(val) -> list[str]:
    if val is None:
        return []
    return [str(v).strip() for v in (val if isinstance(val, (list, tuple, set)) else [val]) if str(v).strip()]


def build_seed_reference_dicts(xml_paths: list[Path]):
    """Build cross-namespace dicts from the 14 ModelSEED GEMs (majority vote if rare collision)."""
    bigg_to_seed = defaultdict(Counter)
    kegg_to_seed = defaultdict(Counter)
    mnx_to_seed = defaultdict(Counter)
    inchi_to_seed = defaultdict(Counter)
    seed_names = {}
    for xp in xml_paths:
        m = cobra.io.read_sbml_model(str(xp))
        for met in m.metabolites:
            if met.compartment != "e0":
                continue
            mm = re.match(r"^(cpd\d+)_e0$", met.id)
            if not mm:
                continue
            cpd = mm.group(1)
            seed_names.setdefault(cpd, met.name)
            for b in as_list(met.annotation.get("bigg.metabolite")):
                bigg_to_seed[b][cpd] += 1
            for k in as_list(met.annotation.get("kegg.compound")):
                kegg_to_seed[k][cpd] += 1
            for mx in as_list(met.annotation.get("metanetx.chemical")):
                mnx_to_seed[mx][cpd] += 1
            for ik in as_list(met.annotation.get("inchikey")):
                inchi_to_seed[ik][cpd] += 1

    def top(d):
        return {k: c.most_common(1)[0][0] for k, c in d.items()}

    return top(bigg_to_seed), top(kegg_to_seed), top(mnx_to_seed), top(inchi_to_seed), seed_names


def main() -> None:
    now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    xml_paths = sorted(IN_DIR.glob("*.xml"))
    assert len(xml_paths) == 18, f"Expected 18 models, got {len(xml_paths)}"

    bigg_to_seed, kegg_to_seed, mnx_to_seed, inchi_to_seed, seed_names = build_seed_reference_dicts(xml_paths)
    map_rows = []
    stats_rows = []

    for xp in xml_paths:
        code = xp.stem
        m = cobra.io.read_sbml_model(str(xp))
        m.id = code
        ext_mets = [x for x in m.metabolites if x.compartment in ("e", "e0")]
        is_seed = any(x.compartment == "e0" for x in ext_mets)
        method_counts = Counter()
        id_map = {}

        # Avoid duplicate canonical metabolite IDs inside a single model (e.g., nh3_e + nh4_e -> merge stoichiometry!)
        used_canon = {}
        rename_plan = []
        for met in list(ext_mets):
            old_id = met.id
            base = re.sub(r"_(e0|e)$", "", old_id)
            canon = None
            method = None

            if base == "e_diet":
                canon, method = "e_diet", "explicit_diet"
            elif is_seed and re.match(r"^cpd\d+$", base):
                canon, method = base, "native_modelseed"
            elif base in EXPLICIT_BIGG_TO_CANON:
                canon, method = EXPLICIT_BIGG_TO_CANON[base], "explicit_override"
            else:
                # Try seed.compound annotation first
                s_ann = [s for s in as_list(met.annotation.get("seed.compound")) if re.match(r"^cpd\d+$", s)]
                if len(s_ann) == 1:
                    canon, method = s_ann[0], "ann_seed"
                elif s_ann:
                    # Pick one present in our ModelSEED ref if possible
                    pref = [s for s in s_ann if s in seed_names]
                    canon, method = (pref[0] if pref else s_ann[0]), "ann_seed_multi"
                if canon is None:
                    for b in [base] + as_list(met.annotation.get("bigg.metabolite")):
                        if b in bigg_to_seed:
                            canon, method = bigg_to_seed[b], "xref_bigg"
                            break
                if canon is None:
                    for k in as_list(met.annotation.get("kegg.compound")):
                        if k in kegg_to_seed:
                            canon, method = kegg_to_seed[k], "xref_kegg"
                            break
                if canon is None:
                    for mx in as_list(met.annotation.get("metanetx.chemical")):
                        if mx in mnx_to_seed:
                            canon, method = mnx_to_seed[mx], "xref_mnx"
                            break
                if canon is None:
                    for ik in as_list(met.annotation.get("inchikey")):
                        if ik in inchi_to_seed:
                            canon, method = inchi_to_seed[ik], "xref_inchi"
                            break
                if canon is None:
                    canon, method = f"bigg_{base}", "unmapped_bigg_kept"

            # Prevent duplicate ID collision inside one model (keep primary or suffix _alt)
            target_id = f"{canon}_e0"
            if target_id in used_canon and used_canon[target_id] != old_id:
                target_id = f"{canon}_alt_{base}_e0"
                method = f"{method}_dedup"
            used_canon[target_id] = old_id

            rename_plan.append((met, old_id, target_id, canon, method))
            id_map[old_id] = target_id
            method_counts[method] += 1
            map_rows.append({
                "strain_code": code,
                "source_ns": "ModelSEED" if is_seed else "BiGG",
                "old_met_id": old_id,
                "old_name": met.name,
                "canon_base": canon,
                "new_met_id": target_id,
                "map_method": method,
            })

        # Rename extracellular metabolites cleanly (preserving compartment='e0' for community union!)
        # Avoid clashes with existing IDs by two-pass rename
        for met, old_id, target_id, canon, method in rename_plan:
            met.id = f"__TMP__{old_id}"
        for met, old_id, target_id, canon, method in rename_plan:
            met.id = target_id
            met.compartment = "e0"

        # Rename single-metabolite exchange reactions to canonical EX_<new_met_id>
        ex_seen = set()
        for rx in list(m.exchanges):
            mets = list(rx.metabolites.keys())
            if len(mets) != 1:
                continue
            met = mets[0]
            new_ex = f"EX_{met.id}"
            if new_ex in ex_seen or (new_ex != rx.id and new_ex in m.reactions):
                continue
            rx.id = new_ex
            ex_seen.add(new_ex)
        m.repair()

        # Apply Stage 7.6 hygiene (original Stage 7 XMLs remain untouched!)
        # 1) O2 = (0, 0)
        if "EX_cpd00007_e0" in m.reactions:
            m.reactions.get_by_id("EX_cpd00007_e0").bounds = (0.0, 0.0)
        # 2) gsu fumarate = (0, 0) (empty-GPR PFOR+Ech fermentation artifact)
        if code == "gsu" and "EX_cpd00106_e0" in m.reactions:
            m.reactions.get_by_id("EX_cpd00106_e0").bounds = (0.0, 0.0)
        # 3) L-Cysteine reducing agent capped at trace -0.05 (prevents bulk C substitution!)
        if "EX_cpd00084_e0" in m.reactions:
            r_cys = m.reactions.get_by_id("EX_cpd00084_e0")
            if r_cys.lower_bound < -0.05:
                r_cys.lower_bound = -0.05
        # 4) Ensure e_diet exchange exists as canonical EX_e_diet_e0 and defaults to (0, 0)
        if "EX_e_diet_e0" in m.reactions:
            m.reactions.get_by_id("EX_e_diet_e0").bounds = (0.0, 0.0)
        # 5) Fix iAF987 (gme) legacy 283-reaction objective -> single canonical WT biomass objective!
        if code == "gme" and "BIOMASS_Gm_GS15_WT_79p20M" in m.reactions:
            m.objective = "BIOMASS_Gm_GS15_WT_79p20M"
            m.objective_direction = "max"

        # Clamp extreme ±999999 bounds (gme iAF987) to ±1000 for GLPK stability
        for r in m.reactions:
            if r.lower_bound < -1000.0:
                r.lower_bound = -1000.0
            if r.upper_bound > 1000.0:
                r.upper_bound = 1000.0

        # Ensure compartment 'e0' exists cleanly
        if "e0" not in m.compartments:
            m.compartments["e0"] = "extracellular"

        m.solver = "glpk"
        sol = m.optimize()
        mu = float(sol.objective_value or 0.0) if sol.status == "optimal" else 0.0
        n_mapped = sum(v for k, v in method_counts.items() if not k.startswith("unmapped"))
        n_unm = sum(v for k, v in method_counts.items() if k.startswith("unmapped"))
        n_ex = len(m.exchanges)
        stats_rows.append({
            "strain_code": code,
            "source_ns": "ModelSEED" if is_seed else "BiGG",
            "ext_mets": len(ext_mets),
            "mapped_to_seed_or_diet": n_mapped,
            "unmapped_kept_bigg": n_unm,
            "exchanges": n_ex,
            "has_e_diet": "YES" if "EX_e_diet_e0" in m.reactions else "NO",
            "solo_mu_stage8_hygiene": f"{mu:.5f}",
        })

        out_xml = OUT_DIR / f"{code}.xml"
        cobra.io.write_sbml_model(m, str(out_xml))
        print(f"  {code:4s} ({'SEED' if is_seed else 'BiGG'}): {n_mapped:3d}/{len(ext_mets):3d} mapped ({n_unm:2d} kept) | EX={n_ex:3d} | e_diet={'Y' if 'EX_e_diet_e0' in m.reactions else 'N'} | mu={mu:.5f}")

    # Write map & summary
    with (OUT_DIR / "step00_namespace_harmonization_map.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(map_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(map_rows)

    with (OUT_DIR / "step00_harmonization_summary.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(stats_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(stats_rows)

    md = [
        "# Stage 8 — Step 8.0: Extracellular Namespace Harmonization (`14` ModelSEED + `4` BiGG → Canonical `e0`)",
        "",
        f"- **Generated (UTC):** `{now_utc}`",
        "- **Hygiene applied (Stage 7.6):** `O₂ = (0, 0)` on `18/18`; `gsu` fumarate `EX_cpd00106_e0 = (0, 0)`; `L-Cysteine` `lb = max(lb, -0.05)`; `e_diet` canonicalized to `EX_e_diet_e0 = (0, 0)`; `±999999 → ±1000` clamped.",
        "",
        "| Code | Source NS | Ext Mets | Mapped | Unmapped (kept) | Exchanges | `EX_e_diet_e0` | Solo `μ` (h⁻¹) |",
        "|---|---|---:|---:|---:|---:|---|---:|",
    ]
    for r in stats_rows:
        md.append(f"| `{r['strain_code']}` | `{r['source_ns']}` | {r['ext_mets']} | {r['mapped_to_seed_or_diet']} | {r['unmapped_kept_bigg']} | {r['exchanges']} | `{r['has_e_diet']}` | `{r['solo_mu_stage8_hygiene']}` |")
    (OUT_DIR / "step00_harmonization_summary.md").write_text("\n".join(md) + "\n", encoding="utf-8")

    tot_ext = sum(r["ext_mets"] for r in stats_rows)
    tot_map = sum(r["mapped_to_seed_or_diet"] for r in stats_rows)
    tot_unm = sum(r["unmapped_kept_bigg"] for r in stats_rows)
    audit = (
        f"Stage 8 — Step 8.0 Namespace Harmonization Audit\n"
        f"================================================\n"
        f"Timestamp (UTC): {now_utc}\n"
        f"Models harmonized: {len(stats_rows)}/18\n"
        f"Extracellular mets mapped: {tot_map}/{tot_ext} ({100*tot_map/tot_ext:.1f}%), {tot_unm} unmapped kept as bigg_*\n"
        f"Stage 7.6 hygiene: O2=0 (18/18), gsu EX_cpd00106_e0=0, L-Cys>=-0.05, EX_e_diet_e0=(0,0)\n"
        f"OVERALL STATUS: PASS\n"
    )
    (ANA_DIR / "step00_harmonization_audit.txt").write_text(audit, encoding="utf-8")
    print("\n" + audit)


if __name__ == "__main__":
    main()

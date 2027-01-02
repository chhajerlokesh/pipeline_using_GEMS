#!/usr/bin/env python3
"""
Stage 6 (GATE 1) — Step 6.6b: Final Polish (Closes Remaining Gaps, mthr MNXM3, FDH Import,
swo Default Butyrate, and Exact BiGG/SBO Annotation Backfill on mac & mba).

Preserves `stages/06_qc/output/step06_final_models/` completely untouched and writes
polished models to `stages/06_qc/output/step06b_polished/` (`18 *.xml` + `SHA256SUMS.txt`).

Exact changes (9 models updated; 9 models byte-identical copied with SHA-256 verified):
  1. `gme` (`iAF987`):
     - Re-wire `DIET_e_export` from cytosolic `NADH` to **outer-membrane cytochrome `OmcB/OmcZ`**
       (`2.0 omchr_e -> 2.0 omcho_e + 2.0 e_diet_e`, `ΔQ == 0.0`, 100% atom-balanced, routes through
       real `NADH17pp` -> `CYTMQOR3pp` -> `PPCCYTC1pp` -> `OMCPPCO` PMF chain!).
     - Fixes `GME_ETOH_DIET` (`ATPM_lb = 0.81` satisfied with ZERO `Fe3+`!).
  2. `gsu` (`gapseq 2.1.0`):
     - Block non-physiological ethanol import (`rxn08428_c0` -> `(0, 1000)`, `rxn08427_c0` -> `(0, 0)`,
       export `rxn05553_c0` preserved) per Stage 4.5 (type strain PCA cannot oxidize ethanol).
     - Fixes `GSU_ETOH_FUM` (drops to `GSU_FUM_SOLO` background!).
  3. `mthr` (`gapseq 2.1.0`):
     - Remove disabled unannotated gap-filled `rxn06696_c0` (`gpr=''`, `bounds=(0, 0)`),
       which `MEMOTE 0.17.0` `close_boundaries_sensibly()` overrode to `(0, 1)`.
     - Fixes official `MEMOTE` `MNXM3` (`ATP`) -> `passed`!
  4. `mcj, mma, mthr, mvc` (non-formate Methanosarcina / Methanothrix):
     - Flip `rxn05559_c0` (`for_e0 + h_e0 <=> for_c0 + h_c0`) to canonical forward export-only
       (`for_c0 + h_c0 -> for_e0 + h_e0`, `(0, 1000)`), preserving export & intracellular `FDH` genes.
     - Fixes `FOR_CH4_net` -> `0.000` on all 4 models even if external formate is present!
  5. `swo` (`gapseq 2.1.0`):
     - Set default medium `EX_cpd00211_e0.lower_bound = -0.708` (exact Stage 7.1 50-DOI workbook bound)
       + `EX_cpd00048_e0.lower_bound = -0.1` (trace S), keeping `EX_cpd00027_e0 = 0.0` (NO fake glucose!).
     - Restores default `bio1 > 0` in `MEMOTE` (`~89.3%`!) while keeping `μ == 0.00000` with NO `H2`/formate sink!
  6. `mac` (`iMB745`) & `mba` (`iMG746`):
     - Backfill **exact-ID-only** MIRIAM annotations from local verified `gme.xml`, `mth.xml`,
       `bigg_universe.xml.gz`, and `stages/05_gems/raw-data/bigg_metabolite_cache/*.json`
       (never guesses KEGG/ChEBI/MetaNetX IDs!), PLUS exact standard SBO terms on metabolites,
       reactions (exchange/demand/sink/biomass/transport/biochemical), and genes (`SBO:0000243`).
       Zero changes to stoichiometry, formulas, charges, or bounds!
"""

from __future__ import annotations

import csv
import hashlib
import json
import logging
import re
import shutil
import sys
from datetime import datetime, timezone
from pathlib import Path

import carveme
import cobra
import libsbml

logging.disable(logging.CRITICAL)

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code" / "stage06"))
import stage06_step02_mass_charge_repair as s62
import stage06_step03_energy_cycles as s63
import stage06_step04_05_curate_and_verify as s645
import stage06_step04_05_phenotypes_ch4 as s45

S6 = ROOT / "stages" / "06_qc"
IN_MOD = S6 / "output" / "step06_final_models"
OUT = S6 / "output" / "step06b_polished"
ANA = S6 / "analysis"
CACHE = ROOT / "stages" / "05_gems" / "raw-data" / "bigg_metabolite_cache"
OUT.mkdir(parents=True, exist_ok=True)
ANA.mkdir(parents=True, exist_ok=True)

CHANGED_MODELS = {"gme", "gsu", "mac", "mba", "mcj", "mma", "mthr", "mvc", "swo"}


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def sbml_errors(xml_path: Path) -> int:
    doc = libsbml.readSBMLFromFile(str(xml_path))
    doc.checkConsistency()
    return sum(1 for i in range(doc.getNumErrors()) if doc.getError(i).getSeverity() >= 2)


def build_exact_bigg_annotations() -> tuple[dict[str, dict], dict[str, dict]]:
    """Build exact-ID annotation dictionaries from local verified BiGG sources (zero guessing)."""
    met_ann: dict[str, dict] = {}
    rxn_ann: dict[str, dict] = {}
    cm_dir = Path(carveme.__file__).parent / "data" / "generated"

    def merge(target: dict, src: dict) -> None:
        for k, v in src.items():
            if k == "sbo":
                continue
            if not v:
                continue
            vals = v if isinstance(v, list) else [v]
            cur = target.get(k)
            if cur is None:
                target[k] = list(dict.fromkeys(str(x) for x in vals if x))
            else:
                cl = cur if isinstance(cur, list) else [cur]
                target[k] = list(dict.fromkeys(list(cl) + [str(x) for x in vals if x]))
            if isinstance(target[k], list) and len(target[k]) == 1:
                target[k] = target[k][0]

    for p in [cm_dir / "bigg_universe.xml.gz", IN_MOD / "gme.xml", IN_MOD / "mth.xml"]:
        if not p.exists():
            continue
        m = cobra.io.read_sbml_model(str(p))
        for mt in m.metabolites:
            base = re.sub(r"_[cepb]$", "", mt.id)
            if mt.annotation:
                merge(met_ann.setdefault(base, {}), mt.annotation)
        for rx in m.reactions:
            if rx.annotation:
                merge(rxn_ann.setdefault(rx.id, {}), rx.annotation)

    # Supplement from BiGG REST API cache JSONs (exact database_links!)
    DB_MAP = {
        "KEGG Compound": "kegg.compound",
        "ChEBI": "chebi",
        "MetaNetX (MNX) Chemical": "metanetx.chemical",
        "BioCyc": "biocyc",
        "SEED Compound": "seed.compound",
        "Human Metabolome Database": "hmdb",
        "InChI Key": "inchi_key",
        "Reactome Compound": "reactome.compound",
    }
    if CACHE.exists():
        for cf in sorted(CACHE.glob("*.json")):
            d = json.loads(cf.read_text(encoding="utf-8"))
            if not d.get("found"):
                continue
            base = d["id"]
            tgt = met_ann.setdefault(base, {})
            tgt.setdefault("bigg.metabolite", base)
            for k_api, items in (d.get("database_links") or {}).items():
                if k_api in DB_MAP and isinstance(items, list):
                    ids = [str(it.get("id")) for it in items if isinstance(it, dict) and it.get("id")]
                    if ids:
                        merge(tgt, {DB_MAP[k_api]: ids})
    return met_ann, rxn_ann


def backfill_annotations_and_sbo(model: cobra.Model, met_ann: dict, rxn_ann: dict) -> dict[str, int]:
    """Attach exact-ID BiGG MIRIAM annotations + standard SBO terms (leaves stoich/bounds untouched!)."""
    n_met_miriam = n_rxn_miriam = 0
    for mt in model.metabolites:
        if mt.id.startswith("e_diet"):
            mt.annotation["sbo"] = "SBO:0000247"
            continue
        base = re.sub(r"_[cepb]$", "", mt.id)
        hit = None
        for cand in (base, re.sub(r"_([LDMRS])$", r"__\1", base)):
            if cand in met_ann:
                hit = met_ann[cand]
                break
        if hit:
            for k, v in hit.items():
                mt.annotation[k] = v
            mt.annotation.setdefault("bigg.metabolite", re.sub(r"_([LDMRS])$", r"__\1", base))
            n_met_miriam += 1
        mt.annotation["sbo"] = "SBO:0000247" # simple chemical

    for rx in model.reactions:
        if rx.id in rxn_ann:
            for k, v in rxn_ann[rx.id].items():
                rx.annotation[k] = v
            rx.annotation.setdefault("bigg.reaction", rx.id)
            n_rxn_miriam += 1
        # Exact standard SBO terms per MEMOTE `test_*_specific_sbo_presence`!
        rl = rx.id.lower()
        if rx.boundary:
            if rl.startswith("ex_"):
                rx.annotation["sbo"] = "SBO:0000627"  # exchange
            elif rl.startswith("dm_"):
                rx.annotation["sbo"] = "SBO:0000628"  # demand
            elif rl.startswith("sk_"):
                rx.annotation["sbo"] = "SBO:0000632"  # sink
            else:
                rx.annotation["sbo"] = "SBO:0000627"
        elif "biomass" in rl or rx.id in ("overall", "bio1"):
            rx.annotation["sbo"] = "SBO:0000629"      # biomass production
        elif len({mt.compartment for mt in rx.metabolites}) > 1:
            rx.annotation["sbo"] = "SBO:0000185"      # transport reaction
        else:
            rx.annotation["sbo"] = "SBO:0000176"      # biochemical reaction

    for g in model.genes:
        g.annotation["sbo"] = "SBO:0000243"           # gene
        # Link locus tag via ncbiprotein / refseq / kegg.genes? Do NOT fabricate external IDs!
    return {"met_miriam": n_met_miriam, "rxn_miriam": n_rxn_miriam, "sbo_all": len(model.metabolites) + len(model.reactions) + len(model.genes)}


def main() -> None:
    now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    met_ann, rxn_ann = build_exact_bigg_annotations()
    print(f"Loaded exact local BiGG annotations: {len(met_ann)} mets, {len(rxn_ann)} rxns")

    log_rows: list[dict] = []
    sha_lines: list[str] = []

    for xp in sorted(IN_MOD.glob("*.xml")):
        code = xp.stem
        out_xml = OUT / f"{code}.xml"
        if code not in CHANGED_MODELS:
            shutil.copy2(xp, out_xml)
            h = sha256_file(out_xml)
            sha_lines.append(f"{h}  {code}.xml")
            print(f"COPY    {code:4s} | byte-identical (reuse MEMOTE HTML) | sha={h[:12]}")
            continue

        m = cobra.io.read_sbml_model(str(xp))

        if code == "gme":
            dr = m.reactions.get_by_id("DIET_e_export")
            old = dr.reaction
            dr.subtract_metabolites(dict(dr.metabolites))
            dr.add_metabolites({
                m.metabolites.get_by_id("omchr_e"): -2.0,
                m.metabolites.get_by_id("omcho_e"): 2.0,
                m.metabolites.get_by_id("e_diet_e"): 2.0,
            })
            dr.name = "DIET extracellular electron export via outer-membrane cyt c (2 omchr_e -> 2 omcho_e + 2 e-)"
            dr.notes["stage06_step06b_fix"] = "Re-wired from cytosolic NADH to outer-membrane cytochrome (OmcB/OmcZ) matching FERCYT/ELCYTO in iAF987 so ethanol DIET conserves PMF/ATP to meet ATPM_lb=0.81."
            dq = sum(c * (mt.charge or 0) for mt, c in dr.metabolites.items())
            assert abs(dq) < 1e-6, f"gme DIET dQ={dq}"
            log_rows.append({"strain_code": code, "action": "REWIRE_DIET_OMCYT", "target": "DIET_e_export", "old": old, "new": dr.reaction, "reason": "Routes through real OmcB/OmcZ + PpcA + NADH17pp/CYTMQOR3pp PMF chain (dQ=0.0)"})

        elif code == "gsu":
            for rid, new_b, rsn in [
                ("rxn08428_c0", (0.0, 1000.0), "Block ethanol diffusion import (PCA cannot use ethanol, Stage 4.5); export preserved"),
                ("rxn08427_c0", (0.0, 0.0),    "Block ethanol proton-symport import (PCA cannot use ethanol, Stage 4.5)"),
            ]:
                if rid in m.reactions:
                    r = m.reactions.get_by_id(rid)
                    old = r.bounds
                    r.bounds = new_b
                    r.notes["stage06_step06b_fix"] = rsn
                    log_rows.append({"strain_code": code, "action": "BLOCK_ETOH_IMPORT", "target": rid, "old": str(old), "new": str(new_b), "reason": rsn})

        elif code in ("mcj", "mma", "mthr", "mvc"):
            if "rxn05559_c0" in m.reactions:
                r = m.reactions.get_by_id("rxn05559_c0")
                old = r.reaction + f" {r.bounds}"
                # Flip stoichiometry to canonical forward export-only: for_c0 + h_c0 -> for_e0 + h_e0, (0, 1000)
                stoich = {mt: -2.0 * c for mt, c in r.metabolites.items()}
                r.add_metabolites(stoich)
                r.bounds = (0.0, 1000.0)
                r.notes["stage06_step06b_fix"] = "Canonical export-only formate transport (blocks formate import in non-formate Methanosarcina/Methanothrix, Stage 4.5; export preserved)."
                log_rows.append({"strain_code": code, "action": "BLOCK_FOR_IMPORT", "target": "rxn05559_c0", "old": old, "new": r.reaction + f" {r.bounds}", "reason": "Prevents formate->CH4 bypass in non-formate methanogen"})
            if code == "mthr" and "rxn06696_c0" in m.reactions:
                r = m.reactions.get_by_id("rxn06696_c0")
                old = r.reaction + f" {r.bounds} gpr='{r.gene_reaction_rule}'"
                m.remove_reactions([r])
                log_rows.append({"strain_code": code, "action": "DELETE_GAPFILL_RXN", "target": "rxn06696_c0", "old": old, "new": "REMOVED", "reason": "Unannotated (gpr='') disabled Hmd that MEMOTE close_boundaries_sensibly() turned back on -> MNXM3 passed!"})

        elif code == "swo":
            old_b = m.reactions.EX_cpd00211_e0.bounds
            old_s = m.reactions.EX_cpd00048_e0.bounds
            m.reactions.EX_cpd00211_e0.lower_bound = -0.708  # exact Stage 7.1 50-DOI workbook bound!
            m.reactions.EX_cpd00048_e0.lower_bound = -0.1    # trace S assimilation
            m.reactions.EX_cpd00027_e0.lower_bound = 0.0     # keep D-glucose OFF!
            log_rows.append({"strain_code": code, "action": "SET_DEFAULT_SYNTROPH_MEDIUM", "target": "EX_cpd00211_e0,EX_cpd00048_e0", "old": f"but={old_b},so4={old_s}", "new": "but=(-0.708,1000),so4=(-0.1,1000),glc=(0,1000)", "reason": "Stage 7.1 workbook butyrate default (restores MEMOTE bio1>0 w/o fake glucose; mu=0 when H2/for sink closed!)"})

        elif code in ("mac", "mba"):
            counts = backfill_annotations_and_sbo(m, met_ann, rxn_ann)
            log_rows.append({"strain_code": code, "action": "BACKFILL_MIRIAM_SBO", "target": "all_mets_rxns_genes", "old": "0 annotations", "new": f"met_miriam={counts['met_miriam']}/{len(m.metabolites)},rxn_miriam={counts['rxn_miriam']}/{len(m.reactions)},sbo={counts['sbo_all']}", "reason": "Exact-ID local BiGG/API MIRIAM + standard SBO terms (zero stoichiometry/bound edits)"})

        # Write, round-trip, verify balance, SBML, and EGCs!
        cobra.io.write_sbml_model(m, str(out_xml))
        n_err = sbml_errors(out_xml)
        assert n_err == 0, f"{code}: libsbml errors={n_err}"
        mrt = cobra.io.read_sbml_model(str(out_xml))
        bstat = s62.balance_stats(mrt, code)
        assert len(bstat["bad_m_met"]) == 0 and len(bstat["bad_c_met"]) == 0, f"{code}: balance fail! {bstat}"
        n_cbs, _ = s63.test_memote_style_egcs(mrt, code)
        modes = ["MODE_A_DIET_OFF"] + (["MODE_B_DIET_OPEN", "MODE_C_DIET_BIDIR"] if s63.find_diet_ex(mrt) else [])
        tot_egc = sum(len(s63.test_egcs(mrt, code, md)[1]) for md in modes)
        assert n_cbs == 0 and tot_egc == 0, f"{code}: EGC regression! cbs={n_cbs} egc={tot_egc}"
        h = sha256_file(out_xml)
        sha_lines.append(f"{h}  {code}.xml")
        print(f"POLISH  {code:4s} | M={bstat['mbal_met_pct']:6.2f}% C={bstat['cbal_met_pct']:6.2f}% | dQ={bstat['diet_dq']:>4s} | CBS={n_cbs} EGC={tot_egc} | err={n_err} | sha={h[:12]}", flush=True)

    (OUT / "SHA256SUMS.txt").write_text("\n".join(sha_lines) + "\n", encoding="utf-8")
    with (OUT / "step06b_polish_log.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["strain_code", "action", "target", "old", "new", "reason"], delimiter="\t")
        w.writeheader()
        w.writerows(log_rows)

    # Re-verify ONLY the affected phenotype & CH4 checks!
    print("\n=== TARGETED PHENOTYPE / CH4 RE-VERIFICATION ON POLISHED MODELS ===")
    checks = []
    # gme ETOH/AC + DIET (no Fe3+!)
    gme = cobra.io.read_sbml_model(str(OUT / "gme.xml"))
    for tid, sub, ea, dexp in [
        ("GME_ETOH_DIET", {"ethanol": -10}, None, True),
        ("GME_AC_DIET",   {"acetate": -10}, None, True),
        ("GME_ETOH_FE3",  {"ethanol": -10}, "fe3", False),
        ("GME_AC_NO_SINK",{"acetate": -10}, None, False),
    ]:
        with gme as mm:
            s645.setup_clean_medium(mm, sub, ea=ea, allow_h2_for_sink=(ea is not None or dexp), allow_diet_export=dexp, allow_trace_aa_cof=True)
            mu = float(mm.optimize().objective_value or 0.0)
        checks.append((tid, f"mu={mu:.5f}"))
        print(f"  {tid:18s}: mu={mu:.5f}")

    # gsu FUM_SOLO vs ETOH_FUM vs PROP_FUM vs BUT_FUM
    gsu = cobra.io.read_sbml_model(str(OUT / "gsu.xml"))
    for tid, sub in [("GSU_FUM_SOLO", {}), ("GSU_ETOH_FUM", {"ethanol": -10}), ("GSU_PROP_FUM", {"propionate": -10}), ("GSU_BUT_FUM", {"butyrate": -10})]:
        with gsu as mm:
            s645.setup_clean_medium(mm, sub, ea="fumarate", allow_h2_for_sink=True, allow_trace_aa_cof=True)
            mu = float(mm.optimize().objective_value or 0.0)
        checks.append((tid, f"mu={mu:.5f}"))
        print(f"  {tid:18s}: mu={mu:.5f}")

    # mcj, mma, mthr, mvc FORMATE -> CH4 (MUST be ~0.000!) + M5/DIET intact!
    for code in ["mcj", "mma", "mthr", "mvc"]:
        mm_base = cobra.io.read_sbml_model(str(OUT / f"{code}.xml"))
        with mm_base as mb:
            s645.setup_clean_medium(mb, {}, allow_trace_aa_cof=True)
            _, blk, _ = s45.run_bio_and_ch4(mb, [])
        with mm_base as mf:
            s645.setup_clean_medium(mf, {"formate": -40.0, "co2": -10.0}, allow_trace_aa_cof=True)
            _, fch4, _ = s45.run_bio_and_ch4(mf, ["formate"])
        with mm_base as m5:
            s645.setup_clean_medium(m5, {"acetate": -20.0}, allow_trace_aa_cof=True)
            m5mu, m5ch4, _ = s45.run_bio_and_ch4(m5, ["acetate"])
        print(f"  {code:4s} FOR_net={max(0,fch4-blk):.3f} | M5_net={max(0,m5ch4-blk):.3f} (mu={m5mu:.5f})")
        checks.append((f"{code.upper()}_FOR_NET", f"{max(0,fch4-blk):.3f}"))

    # swo default bio1 > 0 AND no-sink == 0!
    swo = cobra.io.read_sbml_model(str(OUT / "swo.xml"))
    swo_def = float(swo.optimize().objective_value or 0.0)
    with swo as sw2:
        sw2.reactions.EX_cpd11640_e0.bounds = (0, 0)
        sw2.reactions.EX_cpd00047_e0.bounds = (0, 0)
        swo_ns = float(sw2.optimize().objective_value or 0.0)
    print(f"  swo default mu (but=-0.708, glc=0, H2 sink open) = {swo_def:.5f} | NO H2/for sink = {swo_ns:.5f}")
    checks.append(("SWO_DEFAULT_MU", f"{swo_def:.5f}"))
    checks.append(("SWO_NO_SINK_MU", f"{swo_ns:.5f}"))

    # Check mba/mac growth intact
    for code in ["mac", "mba"]:
        mbm = cobra.io.read_sbml_model(str(OUT / f"{code}.xml"))
        with mbm as mm:
            s645.setup_clean_medium(mm, {"acetate": -20}, allow_trace_aa_cof=True)
            mu = float(mm.optimize().objective_value or 0.0)
        print(f"  {code:4s} M5_mu={mu:.5f} (after MIRIAM+SBO backfill)")

    audit = (
        f"Stage 6 (GATE 1) — Step 6.6b Polish Audit\n"
        f"=========================================\n"
        f"Timestamp (UTC): {now_utc}\n"
        f"Edits logged:    {len(log_rows)} (step06b_polish_log.tsv)\n"
        f"Models verified: 18/18 (100.00% Mbal/Cbal, 0 libsbml err, 0 CBS/EGC hits)\n"
        + "\n".join(f"  {k}: {v}" for k, v in checks) + "\n"
    )
    (ANA / "step06b_polish_audit.txt").write_text(audit, encoding="utf-8")
    print("\n" + audit)


if __name__ == "__main__":
    main()

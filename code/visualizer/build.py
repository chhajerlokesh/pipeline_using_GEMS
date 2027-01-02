"""Refresh the offline project map with python3 code/visualizer/build.py."""
from pathlib import Path
import csv,json
root=Path(__file__).resolve().parents[2]
rows=[]
def stage(title,unit,inputs,action,outputs,sources,note=''):
    paths=[]
    for pattern in sources.split():
        matches=list(root.glob(pattern))
        if len(matches)!=1: raise ValueError((pattern,matches))
        p=matches[0]
        entry=dict(path=p.relative_to(root).as_posix())
        if p.suffix=='.tsv':
            with p.open(encoding='utf-8-sig') as f:
                table=list(csv.reader(f,delimiter='\t'))
            entry.update(count=len(table)-1,sample=table[:5])
        paths.append(entry)
    first=paths[0] if paths else {}
    metric=(f"{first['count']:,} " if 'count' in first else '')+unit
    rows.append(dict(title=title,metric=metric,inputs=inputs,action=action,outputs=outputs,files=paths,note=note))
stage('Source data',f"{len(list((root/'raw-data/genome_data').glob('*.fna')))} assemblies",'Genome FASTAs|Enzyme list & organism codes|Heat map & kinetics workbooks','Match source files to the provenance record and verify their checksums. The reaction and genome branches start separately.','Reaction evidence → 00|Genome assemblies → 01|Kinetics workbook → 04','raw-data/SOURCE_PROVENANCE.txt raw-data/SHA256SUMS.txt raw-data/Enzyme*.txt config/pipeline_config.json')
stage('Reaction map','modules','Enzyme list|Reaction workbook|Reference annotations','Check reaction balance, group reactions into functional modules and define the markers used to score each module.','Marker requirements → 02|MIET & DIET definitions → 09','stages/00*/output/step05*summary.tsv stages/00*/output/step02*tsv stages/00*/output/step07*tsv')
stage('Genome QC','genomes','Genome FASTAs|Organism identifiers','Measure assembly quality, estimate completeness and contamination, and reconcile strain names with taxonomy records.','Genome inventory → 02, 03|QC and taxonomy flags','stages/01*/output/step07*tsv stages/01*/output/step03_qc*tsv stages/01*/output/step06*tsv','This branch starts from the raw genomes independently of Stage 00.')
stage('Capabilities','strain × module rows','00 · Marker definitions|01 · Genome inventory','Compare genome annotations with each module’s marker set. Record support for each strain and module combination.','Carrier table → 04|Evidence flags → 04','stages/02*/output/step08_carrier*tsv stages/02*/output/step08_m5*tsv stages/02*/output/step08_m6b*tsv','Marker matches are predictions. They do not establish measured activity.')
stage('Screening','screen records','01 · Genome identifiers|Protein annotations|VFDB reference data','Summarize the recorded virulence database matches and flag records for review.','Screening flags → 04','stages/03*/output/step02*/vfdb_strain*tsv stages/03*/analysis/step02_vfdb_audit.txt','Only Step 3.2 is documented as complete. The remaining screens were skipped.')
stage('Pool filtering','consortia','02 · Carrier table|03 · Screening flags|Kinetics workbook','Apply the recorded compatibility and exclusion rules, then enumerate combinations in each temperature pool.','Candidate IDs → 09|Active strains → 05|Exclusion ledger','stages/04*/output/step07*tsv stages/04*/output/step08_final*tsv stages/04*/output/step08_excl*tsv','The candidate table includes flagged combinations. Inclusion does not mean approval.')
stage('GEM assembly','models','04 · Active strains|Genome annotations|Published models','Combine existing and reconstructed genome-scale metabolic models (GEMs). Record the model source, identifiers and revisions.','SBML models → 06|Model manifest & hashes','stages/05*/output/step09*/step09_final*tsv stages/05*/output/step09*/*summary.md')
stage('Model QC','model checks','05 · SBML models|Model manifest','Compare model consistency, annotations and energy-cycle checks before and after revision.','Reviewed models → 07|Gate 1 audit','stages/06_qc/output/step06b_mem*/*.tsv analysis/stop_check_B.txt','The summary explains how residual MEMOTE flags were interpreted.')
stage('Baseline','model baselines','06 · Reviewed models|Medium definitions','Run single-model flux analysis and summarize growth, exchange rates and nutrient dependencies.','Model baselines → 08|Medium-specific models → 08','stages/07*/output/step02*/*summary*tsv stages/07*/output/step01*/*bounds*tsv')
stage('Pair analysis','pair decisions','07 · Model baselines|Harmonized exchange IDs','Compare pairwise exchange and thermodynamic results for mediated (MIET) and direct (DIET) interspecies electron transfer.','Pair decisions → 09|Harmonized models → 09, 11','stages/08*/output/step06*/step06_pair*tsv stages/08*/output/step06*/*operating_box.tsv')
stage('Community ranking','mode evaluations','04 · Candidate IDs|08 · Pair decisions|00 · Transfer modes','Evaluate candidates by transfer mode. Score a subset for robustness and compare control results. Step 9.11 revisits solver status and abundances.','Ranked subset → 11|Structure shortlist → 10|Gate 2 records','stages/09*/output/step11*/*3075*tsv stages/09*/output/step06*/*scores*tsv stages/09*/output/step11*/*cci*tsv stages/09*/output/step11*/*report.md analysis/stop_check_C.txt','The original scores and later corrections are separate files. Evaluations count candidate–mode pairs, not unique consortia.')
stage('Structure review','structure calls','09 · Shortlist|Protein structures','Compare predicted structures and confidence metrics to grade support for direct electron transfer.','Supporting evidence → 12','stages/10*/output/step05*/*calls.tsv stages/10*/output/step05*/*calls.md','Eight shortlisted strains and three references. Stage 11 uses the Stage 9 selection. Structural support remains partial or unsupported.')
stage('Dynamics','simulations','09 · Selected cases|08 · Harmonized models|Reactor settings','Simulate batch and continuous reactors over time. Summarize methane, biomass, sensitivity and balance diagnostics.','Time courses → 12|Scenario and balance tables → 12','stages/11*/output/step07*/step07_all*tsv stages/11*/output/step08*/*validation.tsv stages/11*/output/step08*/*report.md stages/11*/output/step08*/*fva.tsv stages/11*/output/step01*/*slate.tsv','Steps 11.7–11.8 supersede the original capped yields. The validation checks numerical consistency. Experimental performance remains unknown.')
stage('Consortium specification','evidence entries','09 · Ranking evidence|10 · Structure review|11 · Dynamic results','Collect the model results, identify open questions and label the evidence behind each specification entry.','11 consortium profiles|16 registered risks|7 proposed measurements','stages/12*/output/step05*/*tsv stages/12*/output/step05*/*md stages/12*/output/step01*/*roles.tsv stages/12*/output/step01*/*overview.tsv stages/12*/output/step02*/*pairwise*tsv stages/12*/output/step03*/*tsv stages/12*/output/step04*/*abundance*tsv stages/12*/output/step04*/*performance*tsv stages/12*/output/step06*/*md stages/12*/output/step07*/*inventory.tsv stages/12*/analysis/stage12_completion_audit.txt')
final = rows[-1]
audit = (root / final['files'][-1]['path']).read_text()
final['complete'] = 'DYNAMIC STAGE 12 VERDICT: COMPLETE_PRELIMINARY_DESIGN_PENDING_CALIBRATION' in audit
final['status'] = 'Complete · 7/7' if final['complete'] else 'Review'
# Interpretations describe the reviewed snapshot. Revisit when source analyses change.
insights = [
('The 27 assemblies define the starting population.', 'Reaction evidence and genome data enter through separate branches.', 'The reactor feeds include ethanol. The measured simulation output is methane (CH₄), with no methanol (CH₃OH) yield reported.'),
('Ten flux reactions balance. One non-flux record is outside that test.', 'Required marker counts range from one for M7 to eight for M4.', 'The two transfer modes define scenarios to compare. Reaction balance alone cannot predict methane yield.'),
('All 27 genomes met the recorded quality thresholds.', 'Completeness ranges from 99.02% to 100%.', 'At 4.99% contamination, sfu is close to the 5% cutoff. QC scores describe input quality, not methane output.'),
('The 27 genomes × 8 modules form a complete 216-cell matrix.', '66 assignments have full marker support and 26 have partial support.', '124 are classified absent. These classifications indicate genetic evidence, not measured methane production.'),
('Each of the 27 strains has a screening record.', 'The 18 strains carried into modeling had zero strict VFDB hits.', 'Seven planned screens were skipped. A strong yield prediction cannot resolve that evidence gap.'),
('Pool A contains 2,652 combinations and Pool B contains seven.', '742 combinations contain only strict KEEP strains.', 'The unequal pool sizes matter when interpreting the later shortlist. Most possible combinations never received dynamic yield estimates.'),
('The 18 models comprise 14 gapseq reconstructions and four published models.', 'The manifest records zero SBML errors and positive modeled biomass for all 18.', 'The guild table reports methane checks for 11 archaeal models. Community yield still requires a separate simulation.'),
('All 18 models passed the recorded stoichiometric check.', 'Final MEMOTE scores span 84.98–89.51%, averaging 88.56%.', 'Gate 1 treats two residual flags as numerical noise. Its scores assess model quality, not methane efficiency.'),
('All 18 models show positive growth in their recorded baseline conditions.', 'Growth spans 0.0139–0.10649 per hour.', 'The methane column reports a single-model flux. Comparing it directly with cumulative reactor methane would mix units.'),
('36 pair decisions support mediated transfer only.', '12 support both transfer modes, three support neither and four are flagged for competition.', 'The pair table includes methane flux by mode. Stage 11 accounts for changing concentrations over time.'),
('The 3,075 rows count candidate–mode evaluations. A consortium can appear twice.', 'Step 9.11 recovered 125 of 132 previously infeasible rows. Seven timed out.', 'The 51-row score table combines several criteria. A high composite score does not guarantee the highest methane yield.'),
('Eight shortlisted strains were compared with three references.', 'Six shortlist calls are partial and two are unsupported.', 'Structure scores cannot establish conductivity or methane yield. They qualify the evidence for direct transfer.'),
('The comparison below uses 14 non-control runs from the 26 core runs. The full table also includes additional tests.', 'Independent checks recorded 55 passes and two trace-nutrient notes across 57 simulations.', 'Only six of 21 checked continuous-reactor member fractions were inside the Stage 9 windows. End-state composition remains uncertain.'),
('The specification covers 11 consortia. Seven non-control candidates have paired baseline simulations.', 'The highest percentage yield and the largest methane total belong to different consortia.', 'The preliminary document separates predictions from hypotheses. It does not establish a single highest-yielding organism.')
]
assert len(insights)==len(rows)==14
for item,points in zip(rows,insights):
    item['insights']=points
# Each numbered step links to the saved audit(s), including shared and revised checks.
index = -1
for line in Path(__file__).with_name('steps.txt').read_text().splitlines():
    if line.startswith('#'):
        index += 1
        code, best, limit = line[1:].split('|')
        assert code == ('start' if index == 0 else f'{index-1:02}')
        item = rows[index]
        item.update(best=best, limit=limit, steps=[])
        continue
    number, title, finding, caution = line.split('|')
    skipped = finding == 'Skipped'
    if index == 0:
        paths = [[item['files'][n]['path']] for n in (0,1,3)][len(item['steps'])]
    elif skipped:
        paths = ['README.md']
    else:
        prefix = number.zfill(2) if number.isdigit() else '0'+number
        if (code,number)==('05','3'):
            prefix='02'
        pattern = f'stages/{code}_*/analysis/step{prefix}_*audit.txt'
        if (code,number)==('12','7'):
            pattern='stages/12_spec/analysis/stage12_completion_audit.txt'
        paths = sorted(str(a.relative_to(root)) for a in root.glob(pattern))
        if (code,number)==('08','6'):
            paths.append('stages/09_gate2/analysis/step11_solver_status_audit.txt')
        if (code,number)==('11','7'):
            paths.append('stages/11_dynamics/output/step07_remediated/step07_convergence_study.md')
    assert paths and all((root/path).is_file() for path in paths), (code,number)
    item['steps'].append(dict(id=number if not index else f'{index-1}.{number}',
                              title=title, finding=finding, caution=caution, sources=paths, skipped=skipped))
assert [len(item['steps']) for item in rows] == [3,7,7,8,8,8,9,7,7,7,11,5,8,7]

def read(index,file=0):
    with (root/rows[index]['files'][file]['path']).open() as f:
        return list(csv.DictReader(f,delimiter='\t'))
names={r['strain_code']:r['canonical_organism_name'] for r in read(2)}
slate={r['run_id']:r for r in read(12,4)}
roles = {(r['consortium_id'],r['mode'],r['strain_code']): r.get('functional_guild_lit') or r['functional_guild'] for r in read(13,2)}
overview = {(r['consortium_id'],r['mode']):r['CCI_raw_post911'] for r in read(13,3)}
runs=[]
for r in read(12):
    key=r['run_id'].rsplit('_',1)[0]
    if r['group']!='CORE_26' or key[:3] not in {f'R{i:02}' for i in range(1,8)}:
        continue
    spec=slate[key]
    assert spec['consortium_id']==r['consortium_id'] and spec['members']==r['members']
    run={k:r[k] for k in ('consortium_id','mode','reactor_mode','t_end_h','n_steps_atpm_relaxed','n_members_ge_5pct','buswell_pct_uncapped','CH4_total_mmol','avg_CH4_rate_mmol_L_h','ch4_pct_total_e_uncapped')}
    run.update(id=key[:3],temp=round(float(spec['temp_K'])-273.15),species=[names[c] for c in r['members'].split(',')])
    cid, mode = r['consortium_id'], r['mode']
    run['methanogens'] = [names[c] for c in r['members'].split(',')
                          if 'methanogen' in roles[cid, mode, c].lower()]
    run['cci'] = overview[cid,mode]
    run['substrate'] = r['sub_e_cons_mmol_e']
    runs.append(run)
assert len(runs)==len({(r['id'],r['reactor_mode']) for r in runs})==14
# The conclusion groups both reactor winners on one card per metric.
for field in ('buswell_pct_uncapped','CH4_total_mmol'):
    leaders = [max((r for r in runs if r['reactor_mode']==mode),key=lambda r:float(r[field]))
               for mode in ('batch','cstr')]
    if leaders[0]['id'] != leaders[1]['id'] or not leaders[0]['methanogens']:
        raise ValueError('Update the conclusion for different reactor leaders or missing roles')
def js(obj):
    return json.dumps(obj,ensure_ascii=False).replace('<','\\u003c')
dest=root/'output/pipeline.html'
dest.write_text(Path(__file__).with_name('template.html').read_text().replace('/*DATA*/',js(rows)).replace('/*RUNS*/',js(runs)))
print(dest)

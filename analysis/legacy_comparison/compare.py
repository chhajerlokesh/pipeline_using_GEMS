"""Pass the pinned GitHub ZIP as argv[1]. Requires NumPy and SciPy. No upstream code is run."""
import csv,io,hashlib,sys,zipfile,collections
from pathlib import Path
import numpy as np
out=Path(__file__).parent
root=out.parents[1]
sha='9b41e350cbec6ba14a590a9127be1bee44288461'
z=zipfile.ZipFile(sys.argv[1])
prefix='KEGG_to_DIET_Consortium-'+sha+'/Code_Projectwork/'
source='data/PCA_DATA 12.12.25/'
def get(name):return z.read(prefix+name)
def table(name):return list(csv.DictReader(io.StringIO(get(name).decode('utf-8-sig'))))
def local(glob):
    path,=root.glob('stages/'+glob)
    with path.open() as f:return {r['strain_code']:r for r in csv.DictReader(f,delimiter='\t')}
def save(name,rows):
    with (out/name).open('w',newline='') as f:
        w=csv.DictWriter(f,list(rows[0]),delimiter='\t')
        w.writeheader();w.writerows(rows)
paths=[n[len(prefix+source):] for n in z.namelist() if n.startswith(prefix+source) and (n.endswith('.fna') or n.endswith(('Enzyme list.txt','heat map 12.12.25.xlsx','Micro - organisms with KEGG Code.txt')))]
digest=[]
for name in paths:
    old=hashlib.sha256(get(source+name)).hexdigest()
    new=hashlib.sha256((root/'raw-data'/name).read_bytes()).hexdigest()
    digest.append(dict(path=name,github_sha256=old,local_sha256=new,identical=old==new))
save('input_hashes.tsv',digest)
print('Identical inputs',sum(x['identical'] for x in digest),len(paths))
genes={}
for file in ['Quorum sensing','acetate - ethanol oxidiser','acetoclastic','butyrate oxidiser','hydrogenotrophic','mixotrophic','propionate oxidiser']:
    data={}
    for line in get(source+'genes/'+file+'.txt').decode().splitlines():
        line=line.strip()
        if line.startswith('# Organism'):
            org=line.replace('# Organism ','').strip()
            data[org]=set()
        elif len(line.split())>=2 and line.split()[-1].startswith('K'):
            data[org].add(line.split()[-1])
    for org,entries in data.items():genes.setdefault(org,entries)
pcoa=table('PCoA_output/pcoa_resultmatrix.csv')
matrix='kegg_outputs/Kegg Pathway Enrichment_ALLmicrobe/Bubbleplot_matrixeach/'
summary=table(matrix+'kegg_enrichment_per_organism_summary.csv')
codes='ppu pae smar cgt son gsu rfr mcj mma mthr mvc swo sat ckl dsy mfi mhu mmp mbg mba mac metz mth sfu pth dpr gme'.split()
ko=local('02*/output/step02_ko_summary.tsv')
cap=local('02*/output/step07_capability_matrix.tsv')
assert len(genes)==len(summary)==len(ko)==len(codes)==len(pcoa)==27
assert [r['organism'] for r in summary]==[r['organism'] for r in pcoa]==list(genes)
published_rows={}
enrich={}
for key in z.namelist():
    if key.startswith(prefix+matrix+'kegg_enrichment_full_'):
        rows=table(key[len(prefix):])
        assert len(rows)==353
        published_rows[rows[0]["organism"]]={r["pathway_id"]:r for r in rows}
        enrich[rows[0]['organism']]=next(r for r in rows if r['pathway_id']=='map00680')
oldsets=[];newsets=[];results=[]
for code,orig,pos in zip(codes,summary,pcoa):
    name=orig['organism'];a=genes[name];meta=ko[code]
    assert int(orig['foreground_kos'])==len(a)==int(pos['num_genes'])
    b={line.split('\t')[-1] for line in (root/'stages/02_capability/output'/meta['mapper_tsv']).read_text().splitlines() if line.strip()}
    assert int(meta['unique_kos'])==len(b),(code,len(b),meta['unique_kos'])
    oldsets.append(a);newsets.append(b)
    hit=enrich[name]
    results.append(dict(code=code,old_label=name,current_label=meta['canonical_organism_name'],old_category=pos['category'],old_KOs=len(a),current_KOs=len(b),shared=len(a&b),old_only=len(a-b),current_only=len(b-a),Jaccard=round(len(a&b)/len(a|b),5),old_significant_pathways=orig['significant_pathways'],old_map00680_FDR=hit['FDR'],current_M4=cap[code]['M4_score'],current_M5_raw=cap[code]['M5_score'],match=meta['strain_match_status']))
save('organism_crosswalk.tsv',results)
print('KO counts old, current, shared, old only, current only',*[sum(r[k] for r in results) for k in ('old_KOs','current_KOs','shared','old_only','current_only')])
print('exact sets',sum(a==b for a,b in zip(oldsets,newsets)),'Jaccard min, median, max',np.percentile([r['Jaccard'] for r in results],[0,50,100]))
for r in sorted(results,key=lambda x:x['Jaccard'])[:5]:print(r['code'],r['old_KOs'],r['current_KOs'],r['Jaccard'],r['match'])
def dist(sets):return np.array([[1-len(a&b)/len(a|b) for a in sets] for b in sets])
def upper(d):return d[np.triu_indices(len(d),1)]
def eigen(d):
    h=np.eye(len(d))-np.ones_like(d)/len(d)
    vals,vecs=np.linalg.eigh(-.5*h@(d*d)@h)
    vals=vals[::-1]
    print('First two eigenvalues',vals[:2],'positive inertia percentages',100*vals[:2]/vals[vals>1e-12].sum(),'negative axes',sum(vals< -1e-12))
    return vecs[:,::-1][:,:2]*np.sqrt(vals[:2])
def distances(x):return np.linalg.norm(x[:,None,:]-x[None,:,:],axis=2)
d=dist(oldsets);d2=dist(newsets)
print('Old PCoA');xy=eigen(d)
published=np.array([[float(r['PCo1']),float(r['PCo2'])] for r in pcoa])
print('Max absolute pair distance difference to archived projection',abs(distances(xy)-distances(published)).max())
print('Old distance to projection correlation',np.corrcoef(upper(d),upper(distances(xy)))[0,1])
print('Current KO reanalysis with identical PCoA method');eigen(d2)
print('Paired 351 Jaccard distances Pearson r',np.corrcoef(upper(d),upper(d2))[0,1])
sig={r['code'] for r in results if float(r['old_map00680_FDR'])<=.05}
full={r['code'] for r in results if r['current_M4'].endswith('(1.00)')}
print('Old map00680 FDR<=.05, current full M4, shared, symmetric difference',len(sig),len(full),len(sig&full),sorted(sig^full))
print('Legacy categories',collections.Counter(r['category'] for r in pcoa))
print('Old distance vs projection whole-matrix correlation',np.corrcoef(d.ravel(),distances(xy).ravel())[0,1])
from scipy.stats import hypergeom
mapping=collections.defaultdict(set)
for r in table('TRIAL/ko_pathway_mapping.csv'):mapping[r['pathway_id']].add(r['KO_ID'])
universe=set.union(*oldsets)
keys=sorted(k for k,v in mapping.items() if v&universe)
print('Legacy union, tested pathways',len(universe),len(keys))
def test(s):
    s=s & universe
    counts=[len(s&mapping[k]) for k in keys]
    bg=[len(universe&mapping[k]) for k in keys]
    prob=hypergeom.sf(np.array(counts)-1,len(universe),bg,len(s))
    idx=np.argsort(prob)
    adj=np.empty(len(idx))
    adj[idx]=np.minimum.accumulate((prob[idx]*len(idx)/np.arange(1,len(idx)+1))[::-1]).clip(0,1)[::-1]
    return counts,adj
diff=[]
changes=matches=old_hits=new_hits=shared_hits=0
for r,a,b in zip(results,oldsets,newsets):
    ref=published_rows[r['old_label']]
    num,aj=test(a)
    num2,aj2=test(b)
    for i,k in enumerate(keys):
        if int(ref[k]['Gene_number'])==num[i] and np.isclose(float(ref[k]['FDR']),aj[i],rtol=1e-7,atol=1e-60): matches+=1
        old_hits+=int(aj[i]<=.05);new_hits+=int(aj2[i]<=.05)
        shared_hits+=int(aj[i]<=.05 and aj2[i]<=.05)
        if (aj[i]<=.05)!=(aj2[i]<=.05):
            diff.append(dict(code=r['code'],pathway=k,legacy_q=aj[i],current_fixed_background_q=aj2[i]))
        changes+=int((aj[i]<=.05)!=(aj2[i]<=.05))
    r['current_KOs_outside_old_background']=len(b-universe)
    r['current_map00680_fixed_background_FDR']=aj2[keys.index('map00680')]
print('Old pathway count and BH q concordant',matches,'of',len(keys)*27)
print('All BH <=0.05 before whitelist old, current, shared, changed',old_hits,new_hits,shared_hits,changes)
print('Current outside old universe (organism-KO pairs)',sum(r['current_KOs_outside_old_background'] for r in results))
curr={r['code'] for r in results if r['current_map00680_fixed_background_FDR']<=.05}
print('Methane map positives, discordant vs legacy',len(curr),sorted(curr^sig))
save('organism_crosswalk.tsv',results)

save('changed_pathways.tsv',diff)

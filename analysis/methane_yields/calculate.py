"""Net removal = input minus residual minus integrated effluent. 1 L nominal Stage 11.7."""
from pathlib import Path
import csv
out=Path(__file__).resolve().parent
src=out.parents[1]/'stages/11_dynamics/output/step07_remediated'
rows=[]
with (src/'step07_all_simulations_summary.tsv').open() as f:
    for r in csv.DictReader(f,delimiter='\t'):
        if r['group']!='CORE_26' or int(r['run_id'][1:3])>10: continue
        with (src/'timecourses_v2'/(r['run_id']+'.csv')).open() as h:
            ts=list(csv.DictReader(h))
        D=.02 if r['reactor_mode']=='cstr' else 0
        inputs=[];net=[]
        for k in ['S_prop_mM','S_but_mM','S_etoh_mM','S_ac_mM']:
            fed=float(ts[0][k])*(1+D*float(ts[-1]['time_h']))
            eff=D*sum((float(b['time_h'])-float(a['time_h']))*(float(a[k])+float(b[k]))/2 for a,b in zip(ts,ts[1:]))
            inputs.append(fed)
            net.append(fed-eff-float(ts[-1][k]))
        def dot(v,w):return sum(a*b for a,b in zip(v,w))
        assert abs(dot(net,[14,20,12,8])-float(r['sub_e_cons_mmol_e']))<.001
        ch4=float(r['CH4_total_mmol'])*.016043
        row={'run':r['run_id'],'CH4_g':ch4,'ATPM_relaxed_steps':r['n_steps_atpm_relaxed']}
        for name,mw in [('acid_equivalent',[74.079,88.106,46.069,60.052]),('anion',[73.071,87.098,46.069,59.044])]:
            for label,v in [('supplied',inputs),('net_removed',net)]:
                mass=dot(v,mw)/1000
                row[name+'_'+label+'_g']=mass
                row['g_CH4_per_g_'+name+'_'+label]=ch4/mass
        rows.append({k:round(v,7) if isinstance(v,float) else v for k,v in row.items()})
assert len(rows)==20
with (out/'yields.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

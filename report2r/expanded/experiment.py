from pathlib import Path
import sys, json
from decimal import Decimal

root=Path(__file__).resolve().parents[2]
sys.path[:0]=[str(root/"robot2d"),str(root/"report2r/evidence")]
import low_torque as lt
from low_torque import epigraph_interval
from certify import iv, jerk_bounds, lower, make_path, rounded_durations, upper
from check_samples import sample
import numpy as np

base=json.loads((root/"robot2d/low_torque_result.json").read_text())
hlo,hhi=base["duration_lower"],base["duration_upper"]
# Recompute the continuous input coefficient bounds used by both strategies.
Clo,Chi,_=zip(*(jerk_bounds(seg,7) for seg in make_path()))
safe=[h+.00002 for h in hhi]

def solve_at(T_string):
    T=iv.mpf(T_string)
    total=float(T_string)
    lo,hi=0.,max(c/h**3 for c,h in zip(Clo,hlo))*2
    for _ in range(55):
        mid=(lo+hi)/2
        required=epigraph_interval(Clo,hlo,mid)
        if required.a>T.b:
            lo=mid
        elif required.b<=T.a:
            hi=mid
        else:
            break
    z_lower=lo
    # This search proposes an allocation. Certification uses interval checks below.
    lo,hi=0.,max(c/h**3 for c,h in zip(Chi,safe))*2
    for _ in range(55):
        mid=(lo+hi)/2
        if sum(max(h,(c/mid)**(1/3)) for h,c in zip(safe,Chi))>total:
            lo=mid
        else:
            hi=mid
    raw=[max(h,(c/hi)**(1/3)) for c,h in zip(Chi,safe)]
    hs,integers=rounded_durations(raw,total)
    assert Decimal(sum(integers))==Decimal(T_string)*1000000
    assert all(t.a>=iv.mpf(b).b for t,b in zip(hs,hhi))
    z_upper=max(upper(iv.mpf(c)/t**3) for c,t in zip(Chi,hs))
    equal=T/5
    equal_feasible=equal.a>=iv.mpf(max(hhi)).b
    equal_infeasible=equal.b<iv.mpf(max(hlo)).a
    equal_bounds=[max(lower(iv.mpf(c)/equal**3) for c in Clo),
                  max(upper(iv.mpf(c)/equal**3) for c in Chi)]
    status='feasible' if equal_feasible else 'infeasible' if equal_infeasible else 'undecided'
    ans={'T':total,'z':[z_lower,z_upper],'equal':equal_bounds,'equal_status':status,
         'active':[i+1 for i,(x,h) in enumerate(zip(raw,safe)) if abs(x-h)<1e-8],
         'allocation':[k/1000000 for k in integers]}
    if equal_feasible:
        zlo,zhi=ans['z']; elo,ehi=equal_bounds
        pct=100*(1-iv.mpf([zlo,zhi])/iv.mpf([elo,ehi]))
        ans['improve']=[lower(pct),upper(pct)]
    return ans

rows=[solve_at(t) for t in ('13.91','14.00','14.20','14.50','15.00','15.50','15.65','16.00','18.00','20.00')]
matrix={}
for key,hs in [('equal',[3.2]*5),('optimized',next(r for r in rows if r['T']==16.)['allocation'])]:
    d=[sample(i,h,2001) for i,h in enumerate(hs)]
    matrix[key]={n:max(float(np.abs(x[n]).max()) for x in d) for n in ('velocity','accel','jerk','fk_error')}
    matrix[key]['tau']=np.max([x['tau'].max(axis=(0,1)) for x in d],axis=0).tolist()
    assert all(np.array(matrix[key]['tau'])<[.65,.35])
checks=[]
for z in [2.,2.3,2.35,2.36,2.5]:
    checks.append([z,lower(epigraph_interval(Clo,hlo,z)),upper(epigraph_interval(Chi,hhi,z))])
out={'rows':rows,'Clo':Clo,'Chi':Chi,'matrix16':matrix,'checks':checks}
assert all(r['z'][0]<=r['z'][1] for r in rows)
assert all(r['z'][1]<r['equal'][0] for r in rows if r['equal_status']=='feasible')
(Path(__file__).parent/'results.json').write_text(json.dumps(out,indent=2))
for r in rows:
 print(r)
print('coefficients',Clo,Chi)
print('matrix16',matrix)
print('threshold tests',checks)

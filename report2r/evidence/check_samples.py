from pathlib import Path
import json
import numpy as np

home=Path(__file__).resolve().parents[2]
r=json.loads((home/'robot2d/low_torque_result.json').read_text())
angles=np.pi/2+np.arange(5)*2*np.pi/5
vertices=np.c_[.9+.3*np.cos(angles),.2+.3*np.sin(angles)]
path=vertices[[0,2,4,1,3,0]]
lengths=(1.,.8)
models=[(1,.8,0,.04,.03),(1.2,.92,.15,.08,.06)]
dmax=np.array([.03,.02])
torque_cap=np.array([.65,.35])

def sample(segment,h,n):
    u=np.linspace(0,1,n)
    step=1/(n-1)
    s=u**4*(35+u*(-84+u*(70-20*u)))
    ds=140*u**3*(1-u)**3
    dds=420*u**2*(1-u)**2*(1-2*u)
    jds=840*u*(1-u)*(1-5*u*(1-u))
    p0,p1=path[segment:segment+2]
    p=p0+s[:,None]*(p1-p0)
    delta=p1-p0
    x,y=p.T
    L1,L2=lengths
    w=L1*L2
    r2=x*x+y*y
    D=(r2-L1**2-L2**2)/(2*w)
    W=np.sqrt(1-D**2)
    q2=np.arccos(D)
    q1=np.arctan2(y,x)-np.arctan2(L2*W,L1+L2*D)
    fk=np.c_[L1*np.cos(q1)+L2*np.cos(q1+q2),L1*np.sin(q1)+L2*np.sin(q1+q2)]
    rdot=p@delta
    l2=delta@delta
    cross=p0[0]*delta[1]-p0[1]*delta[0]
    R1=2*rdot*ds
    R2=2*(l2*ds**2+rdot*dds)
    R3=2*(3*l2*ds*dds+rdot*jds)
    D1,D2,D3=R1/(2*w),R2/(2*w),R3/(2*w)
    v2=-D1/W
    a2=-D2/W-D*D1**2/W**3
    j2=-D3/W-3*D*D1*D2/W**3-(1+2*D**2)*D1**3/W**5
    k=(L2**2+w*D)/r2
    kD=w*(L1**2-L2**2)/r2**2
    kDD=-4*w*w*(L1**2-L2**2)/r2**3
    v1=cross*ds/r2-k*v2
    a1=cross*(dds/r2-ds*R1/r2**2)-k*a2-kD*D1*v2
    j1=cross*(jds/r2-(2*dds*R1+ds*R2)/r2**2+2*ds*R1**2/r2**3)-k*j2-2*kD*D1*a2-(kDD*D1**2+kD*D2)*v2
    qd=np.c_[v1,v2]/h
    qdd=np.c_[a1,a2]/h**2
    jerk=np.c_[j1,j2]/h**3
    diff=(qdd[:-4]-8*qdd[1:-3]+8*qdd[3:-1]-qdd[4:])/(12*h*step)
    # Dynamics based on nominal and perturbed 2R parameters.
    A=[];B=[]
    for m1,m2,mp,b1,b2 in models:
        d=m2*L2**2/3+mp*L2**2
        a=m1*L1**2/3+(m2+mp)*L1**2+d
        b=w*(m2/2+mp)
        link=d+b*D
        A.append(np.c_[(a+2*b*D)*a1+link*a2-b*W*(2*v1*v2+v2*v2),
                        link*a1+d*a2+b*W*v1*v1])
        B.append(np.c_[b1*v1,b2*v2])
    A=np.array(A)
    B=np.array(B)
    tau=np.abs(A/h**2+B/h)+dmax
    return dict(u=u,velocity=qd,accel=qdd,jerk=jerk,diff_error=float(np.max(np.abs(diff-jerk[2:-2]))),
                fk_error=np.linalg.norm(p-fk,axis=1),A=A,B=B,tau=tau)

if __name__=='__main__':
    cases={'equal':[2.84]*5,'optim':r['allocation']}
    results={}
    for name,hs in cases.items():
        rows={}
        for n in (1001,2001):
            data=[sample(i,h,n) for i,h in enumerate(hs)]
            row={k:max(float(np.max(np.abs(d[k]))) for d in data) for k in ('velocity','accel','jerk','diff_error','fk_error')}
            row['tau']=np.max([np.max(d['tau'],axis=(0,1)) for d in data],axis=0).tolist()
            rows[n]=row
        results[name]=rows
    witness=sample(0,2.84,2001)
    m,k=np.unravel_index(np.argmax(witness['tau'][:,:,0]),witness['tau'][:,:,0].shape)
    u=float(witness['u'][k])
    A=float(witness['A'][m,k,0])
    B=float(witness['B'][m,k,0])
    results['witness']={'u':u,'model':int(m),'A':A,'B':B,
                       'torque_equal':abs(A/2.84**2+B/2.84)+.03,
                       'torque_optim':abs(A/r['allocation'][0]**2+B/r['allocation'][0])+.03}
    results['peak_witness']={'segment':3,'duration':r['allocation'][2],
                            'C_upper':38.11193919049434,
                            'upper':38.11193919049434/r['allocation'][2]**3}
    for n in (1001,2001):
        assert results['optim'][n]['jerk']<=r['jerk_optimum'][1]
        assert all(np.array(results['optim'][n]['tau'])<torque_cap)
        assert results['equal'][n]['tau'][0]>.65
    (Path(__file__).parent/'results.json').write_text(json.dumps(results,indent=2))
    print(json.dumps(results,indent=2))

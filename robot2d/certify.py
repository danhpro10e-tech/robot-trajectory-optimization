from heapq import heappop, heappush
from itertools import count
import math
from mpmath import iv

iv.dps = 30

def upper(value):
    return math.nextafter(float(value.b), math.inf)

def lower(value):
    return math.nextafter(float(value.a), -math.inf)

def make_path():
    points = []
    for k in range(5):
        angle = iv.pi/2 + 2*k*iv.pi/5
        points.append((iv.mpf('.9')+iv.mpf('.3')*iv.cos(angle),
                       iv.mpf('.2')+iv.mpf('.3')*iv.sin(angle)))
    path = [points[i] for i in (0,2,4,1,3,0)]
    return list(zip(path,path[1:]))

L1=iv.mpf(1)
L2=iv.mpf('.8')
L12=L1*L2
Lsq=L1**2+L2**2

def phase(u, degree):
    if degree == 7:
        return u**4*(35+u*(-84+u*(70-20*u)))
    return u**3*(10+u*(-15+6*u))

def kinematics(segment, lo, hi, degree):
    (x,y),(xe,ye)=segment
    dx,dy=xe-x,ye-y
    norm=dx**2+dy**2
    projection=x*dx+y*dy
    cross=x*dy-y*dx
    u=iv.mpf([lo,hi])
    # The phase is monotone on [0,1], so evaluate its interval via endpoints.
    s=iv.mpf([phase(iv.mpf(lo),degree).a,phase(iv.mpf(hi),degree).b])
    if degree==7:
        sd=140*u**3*(1-u)**3
        sdd=420*u**2*(1-u)**2*(1-2*u)
        sj=840*u*(1-u)*(1-5*u*(1-u))
    else:
        sd=30*u**2*(1-u)**2
        sdd=60*u*(1-u)*(1-2*u)
        sj=60*(1-6*u*(1-u))
    # Squared radius from the perpendicular distance to the segment line.
    radius2=cross**2/norm+norm*(s+projection/norm)**2
    D=(radius2-Lsq)/(2*L12)
    if lower(D)<=-1 or upper(D)>=1:
        raise ArithmeticError("Subdivide before evaluating the IK enclosure.")
    w=iv.sqrt(1-D**2)
    radial=projection+norm*s
    R1=2*radial*sd
    R2=2*(norm*sd**2+radial*sdd)
    R3=2*(3*norm*sd*sdd+radial*sj)
    D1,D2,D3=(R1/(2*L12),R2/(2*L12),R3/(2*L12))
    v2=-D1/w
    a2=-D2/w-D*D1**2/w**3
    j2=-D3/w-3*D*D1*D2/w**3-(1+2*D**2)*D1**3/w**5
    k=(L2**2+L12*D)/radius2
    k1=L12*(L1**2-L2**2)/radius2**2
    k2=-4*L12**2*(L1**2-L2**2)/radius2**3
    v1=cross*sd/radius2-k*v2
    a1=cross*(sdd/radius2-sd*R1/radius2**2)-k*a2-k1*D1*v2
    angle3=cross*(sj/radius2-(2*sdd*R1+sd*R2)/radius2**2+2*sd*R1**2/radius2**3)
    j1=angle3-k*j2-2*k1*D1*a2-(k2*D1**2+k1*D2)*v2
    return (v1,v2),(a1,a2),(j1,j2),D,w

def dynamics_parameters(m1,m2,mp,b1,b2):
    m1,m2,mp,b1,b2=map(iv.mpf,(m1,m2,mp,b1,b2))
    distal=m2*L2**2/3+mp*L2**2
    diagonal=m1*L1**2/3+(m2+mp)*L1**2+distal
    coupling=L12*(m2/2+mp)
    return diagonal,coupling,distal,(b1,b2)

MODELS=(dynamics_parameters('1','.8','0','.04','.03'),
        dynamics_parameters('1.2','.92','.15','.08','.06'))
DISTURBANCE=tuple(map(iv.mpf,('.03','.02')))

def torque_profile(v,a,D,w,model):
    diagonal,coupling,distal,friction=model
    v1,v2=v
    a1,a2=a
    link=distal+coupling*D
    return ((diagonal+2*coupling*D)*a1+link*a2-coupling*w*(2*v1*v2+v2**2),
            link*a1+distal*a2+coupling*w*v1**2),tuple(b*x for b,x in zip(friction,v))

def jerk_bounds(segment,degree,tolerance=0.01):
    """Branch and bound. Midpoints provide witnesses, intervals bound all u."""
    stack=[]
    serial=count()
    best=0.0

    def add(left,right):
        nonlocal best
        middle=(left+right)/2
        _,_,j,_,_=kinematics(segment,middle,middle,degree)
        best=max(best,*(lower(abs(val)) for val in j))
        try:
            _,_,range_j,_,_=kinematics(segment,left,right,degree)
        except ArithmeticError:
            cap=math.inf
        else:
            cap=max(upper(abs(val)) for val in range_j)
        heappush(stack,(-cap,next(serial),left,right))

    for k in range(17):
        u=k/16
        _,_,j,_,_=kinematics(segment,u,u,degree)
        best=max(best,*(lower(abs(val)) for val in j))
    for k in range(16):
        add(k/16,(k+1)/16)

    boxes=16
    while -stack[0][0]-best>tolerance:
        _,_,left,right=heappop(stack)
        middle=(left+right)/2
        add(left,middle)
        add(middle,right)
        boxes+=2
        if boxes>60000:
            raise RuntimeError("Increase the box budget or relax the jerk tolerance.")
    return best,-stack[0][0],boxes

def certify_constraints(segment,degree,h,torque_cap):
    """Cover [0,1] with boxes where all limits are proved."""
    boxes=[(k/16,(k+1)/16) for k in range(16)]
    covered=0
    maxima=[0.0,0.0,0.0,0.0]
    while boxes:
        left,right=boxes.pop()
        try:
            v,a,_,D,w=kinematics(segment,left,right,degree)
            torques=[torque_profile(v,a,D,w,model) for model in MODELS]
            applied=[tuple(abs(A/h**2+B/h)+d for A,B,d in zip(As,Bs,DISTURBANCE))
                     for As,Bs in torques]
            peaks=[max(upper(abs(x/h)) for x in v),
                   max(upper(abs(x/h**2)) for x in a),
                   max(upper(x[0]) for x in applied),
                   max(upper(x[1]) for x in applied)]
            if all(p<=cap for p,cap in zip(peaks,(1.5,4,*torque_cap))):
                maxima=list(map(max,zip(maxima,peaks)))
                covered+=1
                continue
        except ArithmeticError:
            pass
        if right-left<2**-18:
            return None
        middle=(left+right)/2
        boxes.extend(((left,middle),(middle,right)))
    return maxima,covered

def rounded_durations(raw,T):
    scale=10**6
    times=[round(t*scale) for t in raw]
    times[-1]+=round(T*scale)-sum(times)
    return [iv.mpf(t)/scale for t in times],times

def unconstrained_bound(coeff,T):
    roots=[iv.mpf(c)**(iv.mpf(1)/3) for c in coeff]
    return lower((sum(roots)/T)**3)

def solve(degree,T=10,torque_cap=(3.,1.5),tolerance=.01,progress=False):
    segments=make_path()
    bounds=[]
    for segment in segments:
        bounds.append(jerk_bounds(segment,degree,tolerance))
        if progress:
            print(degree, bounds[-1], flush=True)
    lo,hi,counts=zip(*bounds)
    roots=[c**(1/3) for c in hi]
    h,microseconds=rounded_durations([T*x/sum(roots) for x in roots],T)
    feas=[certify_constraints(seg,degree,time,torque_cap) for seg,time in zip(segments,h)]
    jl=unconstrained_bound(lo,T)
    ju=max(upper(iv.mpf(c)/time**3) for c,time in zip(hi,h))
    return dict(degree=degree,lo=lo,hi=hi,counts=counts,times=[x/1e6 for x in microseconds],
                lower=jl, candidate_upper=ju,constraints=feas)


def minimum_duration_witnesses(degree, limits):
    result=[]
    for segment in make_path():
        witness=0.
        for k in range(129):
            u=k/128
            v,a,_,D,w=kinematics(segment,u,u,degree)
            for model in MODELS:
                A,B=torque_profile(v,a,D,w,model)
                for ai,bi,limit,dist in zip(A,B,limits,DISTURBANCE):
                    cap=iv.mpf(limit)-dist
                    for sign in (-1,1):
                        av=lower(sign*ai)
                        bv=lower(sign*bi)
                        if av>0:
                            a1=iv.mpf(av)
                            b1=iv.mpf(bv)
                            d=iv.sqrt(b1**2+4*cap*a1)
                            root=(b1+d)/(2*cap)
                            witness=max(witness,lower(root))
        result.append(witness)
    return result,lower(sum(iv.mpf(x) for x in result))

def knot_jumps(degree, times):
    path=make_path()
    # Compare exact microsecond durations used by the certificate.
    hs=[iv.mpf(round(duration*10**6))/10**6 for duration in times]
    endpoints=[tuple(tuple(j/h**3 for j in kinematics(seg,u,u,degree)[2])
                     for u in (0,1)) for seg,h in zip(path,hs)]
    jumps=[abs(a-b) for previous,nxt in zip(endpoints,endpoints[1:])
           for a,b in zip(previous[1],nxt[0])]
    if degree==7:
        assert all(val.a==0 and val.b==0 for pair in endpoints
                   for side in pair for val in side)
    return max(float(j.b) for j in jumps)

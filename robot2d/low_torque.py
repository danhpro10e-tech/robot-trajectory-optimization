from certify import (DISTURBANCE, MODELS, count, heappop, heappush, iv,
                     jerk_bounds, kinematics, knot_jumps, lower, make_path,
                     math, rounded_durations, torque_profile, upper)

CAPS=tuple(map(iv.mpf,(".65",".35")))
BUDGET=tuple(cap-d for cap,d in zip(CAPS,DISTURBANCE))
T=iv.mpf("14.2")
T_FLOAT=14.2

def torque_root(a,b,cap):
    """Positive root in h of cap*h²-b*h-a=0, with a>0."""
    return (b+iv.sqrt(b**2+4*cap*a))/(2*cap)

def duration_box(segment,left,right):
    v,a,_,D,w=kinematics(segment,left,right,7)
    at_point=left==right
    bound=lower if at_point else upper
    required=max(*(bound(abs(x)/iv.mpf("1.5")) for x in v),
                 *(bound(iv.sqrt(abs(x)/4)) for x in a))
    for model in MODELS:
        As,Bs=torque_profile(v,a,D,w,model)
        for A,B,cap in zip(As,Bs,BUDGET):
            for sign in (-1,1):
                a_bound=bound(sign*A)
                b_bound=bound(sign*B)
                if a_bound>0:
                    root=torque_root(iv.mpf(a_bound),iv.mpf(b_bound),cap)
                    required=max(required,bound(root))
                elif not at_point:
                    # Dropping a nonpositive quadratic torque term is sufficient.
                    required=max(required,upper(iv.mpf(max(0,b_bound))/cap))
    return required

def duration_bounds(segment,tolerance=.0004):
    """Lower bound by witnesses. Upper bound gives a sufficient duration."""
    queue=[]
    serial=count()
    best=0.
    def insert(left,right):
        nonlocal best
        middle=(left+right)/2
        best=max(best,duration_box(segment,middle,middle))
        try:
            cap=duration_box(segment,left,right)
        except ArithmeticError:
            cap=math.inf
        heappush(queue,(-cap,next(serial),left,right))
    for k in range(16):
        insert(k/16,(k+1)/16)
    boxes=16
    while -queue[0][0]-best>tolerance:
        _,_,left,right=heappop(queue)
        middle=(left+right)/2
        insert(left,middle)
        insert(middle,right)
        boxes+=2
        if boxes>60000:
            raise RuntimeError("Duration box budget exceeded.")
    return best,-queue[0][0],boxes

def epigraph_interval(coeff,floors,z):
    terms=[]
    for c,h in zip(coeff,floors):
        root=(iv.mpf(c)/iv.mpf(z))**(iv.mpf(1)/3)
        floor=iv.mpf(h)
        terms.append(iv.mpf([max(floor.a,root.a),max(floor.b,root.b)]))
    return sum(terms)

def relaxed_objective_lower(coeff,floors):
    lo=0.
    hi=max(c/h**3 for c,h in zip(coeff,floors))*2
    for _ in range(55):
        mid=(lo+hi)/2
        required=epigraph_interval(coeff,floors,mid)
        if required.a>T.b:
            lo=mid
        elif required.b<=T.a:
            hi=mid
        else:
            break
    return lo

def certified_candidate(coeff,floors):
    safe=[h+.00001 for h in floors]
    lo=0.
    hi=max(c/h**3 for c,h in zip(coeff,safe))*2
    for _ in range(55):
        mid=(lo+hi)/2
        if sum(max(h,(c/mid)**(1/3)) for c,h in zip(coeff,safe))>T_FLOAT:
            lo=mid
        else:
            hi=mid
    raw=[max(h,(c/hi)**(1/3)) for c,h in zip(coeff,safe)]
    active=[abs(a-b)<1e-8 for a,b in zip(raw,safe)]
    exact,ticks=rounded_durations(raw,T_FLOAT)
    assert sum(ticks)==14200000
    assert all(h.a>=iv.mpf(b).b for h,b in zip(exact,floors))
    peak=max(upper(iv.mpf(c)/h**3) for c,h in zip(coeff,exact))
    return ticks,peak,active

def study():
    segments=make_path()
    print("Chặn thời lượng từng đoạn",flush=True)
    times=[]
    for seg in segments:
        times.append(duration_bounds(seg))
        print(times[-1],flush=True)
    print("Chặn jerk từng đoạn",flush=True)
    jerks=[]
    for seg in segments:
        jerks.append(jerk_bounds(seg,7))
        print(jerks[-1],flush=True)
    hlo,hhi,_=zip(*times)
    clo,chi,_=zip(*jerks)
    minimum=(lower(sum(iv.mpf(x) for x in hlo)),upper(sum(iv.mpf(x) for x in hhi)))
    equal_min=(lower(5*iv.mpf(max(hlo))),upper(5*iv.mpf(max(hhi))))
    minimum_jerk=relaxed_objective_lower(clo,hlo)
    ticks,maximum_jerk,active=certified_candidate(chi,hhi)
    allocation=[i/1e6 for i in ticks]
    assert knot_jumps(7,allocation)==0
    equal=(max(lower(iv.mpf(x)/(T/5)**3) for x in clo),
           max(upper(iv.mpf(x)/(T/5)**3) for x in chi))
    assert T.b<iv.mpf(equal_min[0]).a
    return dict(duration_lower=hlo,duration_upper=hhi,minimum_time=minimum,
                equal_minimum_time=equal_min,active=active,allocation=allocation,
                jerk_optimum=(minimum_jerk,maximum_jerk),jerk_equal=equal)

if __name__=="__main__":
    print(study(),flush=True)

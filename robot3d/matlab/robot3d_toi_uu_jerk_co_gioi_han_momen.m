%% ROBOT 3R | Minimax jerk with limits on reference torque
% Base MATLAB. Fixed 16-segment cube, 32 s. Reuses the Step 4 robot model.
clear;clc;
robot.L1=.60;robot.L2=.50;robot.z0=.15;
V=[.60 0 .20]+.20*[0 0 0;1 0 0;1 1 0;0 1 0;0 0 1;1 0 1;1 1 1;0 1 1];
route=[1 2 3 4 1 5 6 2 6 7 3 7 8 4 8 5 1];P=V(route,:);
T=32;N=8001;Ncheck=16001;hmin=.25;
vMax=[1.5 1.5 1.5];aMax=[4 4 4];

nom=makeParameters(robot,1,.8,.05,[.04;.04;.03]);
plant=makeParameters(robot,1.1,.88,.07,[.08;.08;.06]);
models=[nom plant];
torqueLimit=[.15 9 2.6];
distBound=[.01 .03 .02];
cap=torqueLimit-distBound;
segments=size(P,1)-1;
C=zeros(segments,1);
lowerKin=C;
lowerTorque=C;
assert(all(cap>0),'Disturbance budget exceeds the actuator limits.');
for i=1:segments
    S=segment(P(i,:),P(i+1,:),N,robot);
    C(i)=max(abs(S.jerk),[],'all');
    lowerKin(i)=max([hmin,max(max(abs(S.qd),[],1)./vMax), ...
        max(sqrt(max(abs(S.qdd),[],1)./aMax))]);
    [An,Bn,Gn]=torqueCoefficients(S,nom);
    [Ap,Bp,Gp]=torqueCoefficients(S,plant);
    sUpper=invDurationLimit([An Ap],[Bn Bp],[Gn Gp],[cap cap],1/lowerKin(i));
    lowerTorque(i)=1/sUpper;
end
assert(sum(lowerTorque)<=T,'Requested total time is below the feasible minimum on the design grid.');
H=[repmat(T/segments,segments,1),allocate(C,lowerKin,T),allocate(C,lowerTorque,T)];
assert(all(abs(sum(H,1)-T)<1e-10));
assert(all(H(:,3)>=lowerTorque-1e-10));
assert(all(H(:,2)>=lowerKin-1e-10));
allocation=table((1:segments)',H(:,1),H(:,2),H(:,3),lowerKin,lowerTorque, ...
    'VariableNames',{'segment','equal_s','minimax_s','torque_constrained_s', ...
    'kinematics_lower_s','combined_lower_s'});
% Re-evaluate using a denser grid and report the worst model separately per joint.
envelope=zeros(3,3);
peakJerk=zeros(3,1);
for i=1:segments
    S=segment(P(i,:),P(i+1,:),Ncheck,robot);
    peakJerk=max(peakJerk,max(abs(S.jerk),[],'all')./(H(i,:)'.^3));
    for model=models
        [A,B,G]=torqueCoefficients(S,model);
        for m=1:3
            tau=A/H(i,m)^2+B/H(i,m)+G;
            envelope(m,:)=max(envelope(m,:),max(abs(tau),[],1)+distBound);
        end
    end
end
verificationToleranceNm=1e-6; % numerical tolerance for dense-grid re-evaluation
denseTorquePass=all(envelope<=torqueLimit+verificationToleranceNm,2);
assert(denseTorquePass(3),'Torque-constrained solution failed the dense grid check.');
method={'Equal time';'Minimax';'Torque-constrained minimax'};
results=table(method,peakJerk,envelope(:,1),envelope(:,2),envelope(:,3),denseTorquePass, ...
    'VariableNames',{'method','peak_jerk_rad_s3','torque1_bound_Nm','torque2_bound_Nm', ...
    'torque3_bound_Nm','dense_torque_pass'});
disp(allocation);
disp(results);
fprintf('Minimum feasible total duration on the design grid: %.9f s.
',sum(lowerTorque));

function [A,B,G]=torqueCoefficients(S,p)
    % With s=1/h, inverse dynamics along the reference is A*s^2+B*s+G.
    A=zeros(size(S.q));B=A;G=A;
    for k=1:size(S.q,1)
        v=S.qd(k,:)';
        [M,c,g]=dynamics(S.q(k,:)',v,p);
        A(k,:)=(M*S.qdd(k,:)'+c)';
        B(k,:)=(p.B.*v)';
        G(k,:)=g';
    end
end

function sUpper=invDurationLimit(A,B,G,cap,sUpper)
    % Both signs give inequalities a*s^2+b*s<=c, with c>0 at rest.
    a=[A(:);-A(:)];
    b=[B(:);-B(:)];
    cPos=cap-G;
    cNeg=cap+G;
    c=[cPos(:);cNeg(:)];
    assert(all(c>0),'This interval proof requires a positive static torque margin.');
    % Convex and increasing-linear constraints exclude every s above
    % their first positive root. Use formulas stable for both signs of b.
    convex=a>0;
    ac=a(convex);bc=b(convex);cc=c(convex);
    d=sqrt(bc.^2+4*ac.*cc);
    root=zeros(size(d));
    nonnegative=bc>=0;
    root(nonnegative)=2*cc(nonnegative)./(d(nonnegative)+bc(nonnegative));
    root(~nonnegative)=(d(~nonnegative)-bc(~nonnegative))./(2*ac(~nonnegative));
    linear=a==0 & b>0;
    sUpper=min([sUpper;root;c(linear)./b(linear)]);
    % Concave quadratics can exclude interior values. Verify their
    % endpoints and all interior maxima before using an interval bound.
    concave=a<0;
    av=a(concave);bv=b(concave);cv=c(concave);
    assert(all(av*sUpper^2+bv*sUpper-cv<=1e-10), ...
        'Concave torque constraints require interval intersection.');
    vertex=-bv./(2*av);
    inside=vertex>0 & vertex<sUpper;
    assert(all(av(inside).*vertex(inside).^2+bv(inside).*vertex(inside)-cv(inside)<=1e-10), ...
        'The feasible speed set cannot be represented by the computed interval.');
end

function p=makeParameters(b,m1,m2,mp,B)
    p=b;p.m1=m1;p.m2=m2;p.mp=mp;p.B=B;p.g=9.81;p.I0=.03;
    p.c1=b.L1/2;p.c2=b.L2/2;p.I1=m1*b.L1^2/12;p.I2=m2*b.L2^2/12;
end

function [M,c,g]=dynamics(q,v,p)
    % Lagrangian rigid-rod model. q2 is elevation, q3 relative elbow angle.
    a=q(2);b=q(2)+q(3);ca=cos(a);sa=sin(a);cb=cos(b);sb=sin(b);
    r=p.L1*ca+p.c2*cb;rt=p.L1*ca+p.L2*cb;
    r2=-p.L1*sa-p.c2*sb;r3=-p.c2*sb;
    rt2=-p.L1*sa-p.L2*sb;rt3=-p.L2*sb;
    A=(p.m1*p.c1^2+p.I1)*ca^2+p.m2*r^2+p.I2*cb^2+p.mp*rt^2+p.I0;
    A2=-2*(p.m1*p.c1^2+p.I1)*ca*sa+2*p.m2*r*r2-2*p.I2*cb*sb+2*p.mp*rt*rt2;
    A3=2*p.m2*r*r3-2*p.I2*cb*sb+2*p.mp*rt*rt3;
    D=p.m2*p.L1*p.c2+p.mp*p.L1*p.L2;
    M22=p.m1*p.c1^2+p.I1+p.m2*(p.L1^2+p.c2^2)+p.I2+ ...
        p.mp*(p.L1^2+p.L2^2)+2*D*cos(q(3));
    M23=p.m2*p.c2^2+p.I2+p.mp*p.L2^2+D*cos(q(3));
    M33=p.m2*p.c2^2+p.I2+p.mp*p.L2^2;
    M=[A 0 0;0 M22 M23;0 M23 M33];
    h=D*sin(q(3));
    c=[(A2*v(2)+A3*v(3))*v(1); ...
        -.5*A2*v(1)^2-h*(2*v(2)*v(3)+v(3)^2); ...
        -.5*A3*v(1)^2+h*v(2)^2];
    G1=p.m1*p.c1+(p.m2+p.mp)*p.L1;G2=p.m2*p.c2+p.mp*p.L2;
    g=[0;p.g*(G1*ca+G2*cb);p.g*G2*cb];
end

function S=segment(p0,p1,N,b)
    u=linspace(0,1,N)';d=p1-p0;
    s=10*u.^3-15*u.^4+6*u.^5;
    sd=30*u.^2-60*u.^3+30*u.^4;
    sdd=60*u-180*u.^2+120*u.^3;
    sj=60-360*u+360*u.^2;
    S.u=u;S.p=p0+s*d;S.q=zeros(N,3);S.qd=S.q;S.qdd=S.q;S.jerk=S.q;
    for n=1:N
        p=S.p(n,:)';rho=hypot(p(1),p(2));z=p(3)-b.z0;
        D=(rho^2+z^2-b.L1^2-b.L2^2)/(2*b.L1*b.L2);
        assert(rho>1e-9 && abs(D)<1-1e-9,'Unreachable point or singular IK branch.');
        q3=atan2(-sqrt(1-D^2),D);
        q2=atan2(z,rho)-atan2(b.L2*sin(q3),b.L1+b.L2*cos(q3));
        q=[atan2(p(2),p(1));q2;q3];
        [~,J]=kinematics(q,b);
        v=J\(sd(n)*d');
        acc=J\(sdd(n)*d'-hessian(q,v,v,b));
        jerk=J\(sj(n)*d'-3*hessian(q,v,acc,b)-third(q,v,b));
        S.q(n,:)=q';S.qd(n,:)=v';S.qdd(n,:)=acc';S.jerk(n,:)=jerk';
    end
end

function [p,J]=kinematics(q,b)
    er=[cos(q(1));sin(q(1));0];et=[-sin(q(1));cos(q(1));0];ez=[0;0;1];
    phi=[q(2);q(2)+q(3)];l=[b.L1;b.L2];
    r=sum(l.*cos(phi));z=sum(l.*sin(phi));
    p=r*er+(b.z0+z)*ez;
    J=[r*et, -z*er+r*ez, -b.L2*sin(phi(2))*er+b.L2*cos(phi(2))*ez];
end

function out=hessian(q,v,w,b)
    er=[cos(q(1));sin(q(1));0];et=[-sin(q(1));cos(q(1));0];
    phi=[q(2);q(2)+q(3)];l=[b.L1;b.L2];
    bv=[v(2);v(2)+v(3)];bw=[w(2);w(2)+w(3)];
    r=sum(l.*cos(phi));rv=-sum(l.*sin(phi).*bv);rw=-sum(l.*sin(phi).*bw);
    rvw=-sum(l.*cos(phi).*bv.*bw);zvw=-sum(l.*sin(phi).*bv.*bw);
    out=(rvw-r*v(1)*w(1))*er+(rv*w(1)+rw*v(1))*et+[0;0;zvw];
end

function out=third(q,v,b)
    er=[cos(q(1));sin(q(1));0];et=[-sin(q(1));cos(q(1));0];
    phi=[q(2);q(2)+q(3)];l=[b.L1;b.L2];beta=[v(2);v(2)+v(3)];
    r=sum(l.*cos(phi));r1=-sum(l.*sin(phi).*beta);
    r2=-sum(l.*cos(phi).*beta.^2);r3=sum(l.*sin(phi).*beta.^3);
    z3=-sum(l.*cos(phi).*beta.^3);alpha=v(1);
    out=(r3-3*r1*alpha^2)*er+(3*r2*alpha-r*alpha^3)*et+[0;0;z3];
end

function h=allocate(C,ell,T)
    % Epigraph feasibility: sum(max(ell,(C/z)^(1/3))) <= T.
    lo=0;hi=max(C./ell.^3);
    for k=1:100
        z=(lo+hi)/2;
        if sum(max(ell,(C/z).^(1/3)))>T,lo=z;else,hi=z;end
    end
    h=max(ell,(C/hi).^(1/3));
    % Only compensate floating-point sum error; preserve lower bounds.
    [~,i]=max(h-ell);h(i)=h(i)+T-sum(h);
end

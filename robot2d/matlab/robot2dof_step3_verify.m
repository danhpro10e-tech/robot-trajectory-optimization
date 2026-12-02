%% STEP 3: rebuild retimed Cartesian trajectory and check implementation
% MATLAB basic functions only. Run this entire script, select step2_data.mat.
% Rebuilds position and analytical IK from P, L1, L2 and hNew.
% Joint derivatives are recomputed using J, Jdot, Jddot, not scaled from D.
% Finite differences provide an additional interior numerical cross-check.
% Kinematic verification only; no motor dynamics or feedback controller.
clear; clc; close all;
[name,folder]=uigetfile('*.mat','Select step2_data.mat');
if isequal(name,0), return; end
S=load(fullfile(folder,name));
assert(all(isfield(S,{'D','hNew','timeNew','qdNew','qddNew','jerkNew'})), ...
    'Please select step2_data.mat from Step 2.');
D=S.D; h=S.hNew(:); m=size(D.P,1)-1; N=D.samplesPerSegment;
assert(numel(h)==m && all(h>0) && N>=21,'Invalid input parameters.');
assert(abs(sum(h)-D.T)<1e-9,'Total segment duration differs from T.');
elbow=sign(sin(D.q(1,2)));
assert(elbow~=0,'Initial configuration is singular.');
edges=[0;cumsum(h)]; rows=m*N;
time=zeros(rows,1); segment=zeros(rows,1); pos=zeros(rows,2);
q=zeros(rows,2); qd=q; qdd=q; jerk=q; sigmaMin=zeros(rows,1);
fdAbs=zeros(m,3); fdRel=zeros(m,3); geomErr=zeros(rows,1);
for i=1:m
    ind=(i-1)*N+(1:N); u=linspace(0,1,N)'; dt=h(i)/(N-1);
    % Evaluate quintic using Horner form, separately from Step 1/2 arrays.
    s=u.^3.*(10+u.*(-15+6*u));
    ds=30*u.^2.*(1-u).^2/h(i);
    dds=60*u.*(1-u).*(1-2*u)/h(i)^2;
    ddds=60*(1-6*u+6*u.^2)/h(i)^3;
    delta=D.P(i+1,:)-D.P(i,:);
    p=D.P(i,:)+s*delta;
    pv=ds*delta; pa=dds*delta; pj=ddds*delta;
    c2=(sum(p.^2,2)-D.L1^2-D.L2^2)/(2*D.L1*D.L2);
    assert(all(abs(c2)<=1+1e-12),'Unreachable Cartesian sample.');
    c2=max(-1,min(1,c2));
    theta2=atan2(elbow*sqrt(1-c2.^2),c2);
    theta1=atan2(p(:,2),p(:,1))-atan2(D.L2*sin(theta2), ...
        D.L1+D.L2*cos(theta2));
    qi=unwrap([theta1 theta2],[],1);
    if i==1
        qi=qi+2*pi*round((D.q(1,:)-qi(1,:))/(2*pi));
    else
        qi=qi+2*pi*round((q(ind(1)-1,:)-qi(1,:))/(2*pi));
    end
    wi=zeros(N,2); ai=wi; ji=wi;
    for k=1:N
        theta=qi(k,1); theta12=sum(qi(k,:));
        r1=D.L1*[cos(theta);sin(theta)];
        r2=D.L2*[cos(theta12);sin(theta12)];
        n1=[-r1(2);r1(1)]; n2=[-r2(2);r2(1)];
        J=[n1+n2,n2]; sv=svd(J); sigmaMin(ind(k))=sv(end);
        assert(sv(end)>1e-6,'Near singularity.');
        w=J\pv(k,:)';
        Jdot=[-r1*w(1)-r2*sum(w),-r2*sum(w)];
        a=J\(pa(k,:)'-Jdot*w);
        Jddot=[-n1*w(1)^2-r1*a(1)-n2*sum(w)^2-r2*sum(a), ...
            -n2*sum(w)^2-r2*sum(a)];
        j=J\(pj(k,:)'-2*Jdot*a-Jddot*w);
        wi(k,:)=w'; ai(k,:)=a'; ji(k,:)=j';
    end
    time(ind)=edges(i)+u*h(i); segment(ind)=i;
    pos(ind,:)=p; q(ind,:)=qi; qd(ind,:)=wi; qdd(ind,:)=ai; jerk(ind,:)=ji;
    % Differentiate inside each segment only; never across duplicate times.
    interior=6:N-5;
    sources={qi,wi,ai}; targets={wi,ai,ji};
    for order=1:3
        approx=zeros(N,2);
        for joint=1:2
            approx(:,joint)=gradient(sources{order}(:,joint),dt);
        end
        residual=approx(interior,:)-targets{order}(interior,:);
        tmp=abs(targets{order}(interior,:));
        fdAbs(i,order)=max(abs(residual(:)));
        fdRel(i,order)=fdAbs(i,order)/max(max(tmp(:)),1e-12);
    end
end
fk=[D.L1*cos(q(:,1))+D.L2*cos(sum(q,2)), ...
    D.L1*sin(q(:,1))+D.L2*sin(sum(q,2))];
ikfk=sqrt(sum((fk-pos).^2,2));
for i=1:m
    mask=segment==i; delta=D.P(i+1,:)-D.P(i,:);
    if dot(delta,delta)==0
        projection=repmat(D.P(i,:),sum(mask),1);
    else
        z=max(0,min(1,((fk(mask,:)-D.P(i,:))*delta')/dot(delta,delta)));
        projection=D.P(i,:)+z*delta;
    end
    geomErr(mask)=sqrt(sum((fk(mask,:)-projection).^2,2));
end
assert(isequal(size(qd),size(S.qdNew)),'Reference sample size mismatch.');
deltaQ=q-D.q; deltaV=qd-S.qdNew; deltaA=qdd-S.qddNew; deltaJ=jerk-S.jerkNew;
match=[max(abs(deltaQ(:))),max(abs(deltaV(:))), ...
    max(abs(deltaA(:))),max(abs(deltaJ(:)))];
vPeak=max(abs(qd),[],1); aPeak=max(abs(qdd),[],1); jPeak=max(abs(jerk),[],1);
endIndex=unique([1:N:rows,N:N:rows]);
endpointV=max(max(abs(qd(endIndex,:))));
endpointA=max(max(abs(qdd(endIndex,:))));
limitsOK=all(vPeak<=D.vLimit+1e-10) && all(aPeak<=D.aLimit+1e-10) ...
    && all(all(q>=D.qMin-1e-10 & q<=D.qMax+1e-10));
% Explicit engineering tolerances for this example; not formal proof.
rebuildOK=all(match<[1e-10 1e-9 1e-8 1e-7]);
geometryOK=max(geomErr)<1e-10 && max(ikfk)<1e-10;
endpointOK=endpointV<1e-10 && endpointA<1e-9;
fdOK=all(max(fdRel,[],1)<1e-3);
overall=limitsOK && rebuildOK && geometryOK && endpointOK && fdOK;
outDir=fullfile(folder,'step3_verify_results');
if ~exist(outDir,'dir'), mkdir(outDir); end
fid=fopen(fullfile(outDir,'summary_step3.txt'),'w');
assert(fid>=0,'Cannot write summary.');
for stream=[1 fid]
    fprintf(stream,'STEP 3: REBUILT KINEMATIC TRAJECTORY\n');
    fprintf(stream,'Samples per segment: %d; total duration: %.12g s\n',N,sum(h));
    fprintf(stream,'Peak velocity [rad/s]: %.12g %.12g\n',vPeak);
    fprintf(stream,'Peak acceleration [rad/s^2]: %.12g %.12g\n',aPeak);
    fprintf(stream,'Peak one-sided jerk [rad/s^3]: %.12g %.12g\n',jPeak);
    fprintf(stream,'Max IK-FK residual [m]: %.12g\n',max(ikfk));
    fprintf(stream,'Max geometric residual [m]: %.12g\n',max(geomErr));
    fprintf(stream,'Max differences vs Step 2 [q,qd,qdd,jerk]: %.12g %.12g %.12g %.12g\n',match);
    fprintf(stream,'Max time difference vs Step 2 [s]: %.12g\n',max(abs(time-S.timeNew)));
    fprintf(stream,'Endpoint velocity/acceleration [rad/s,rad/s^2]: %.12g %.12g\n',endpointV,endpointA);
    fprintf(stream,'Interior finite-difference relative discrepancies [qd,qdd,jerk]: %.12g %.12g %.12g\n',max(fdRel,[],1));
    fprintf(stream,'Limits/rebuild/geometry/endpoints/finite-difference checks: %d %d %d %d %d\n', ...
        limitsOK,rebuildOK,geometryOK,endpointOK,fdOK);
    fprintf(stream,'Overall implementation verification PASS (1=yes): %d\n',overall);
    fprintf(stream,'Sampled kinematic verification only; not physical tracking or continuous certification.\n');
end
fclose(fid);
save(fullfile(outDir,'step3_data.mat'),'time','segment','pos','q','qd','qdd', ...
    'jerk','fk','ikfk','geomErr','sigmaMin','h','match','fdAbs','fdRel','overall');
figure('Color','w','Name','Step 3 verification');
subplot(2,2,1); plot(D.P(:,1),D.P(:,2),'k--o'); hold on;
plot(fk(:,1),fk(:,2),'r-'); axis equal; grid on;
xlabel('x [m]'); ylabel('y [m]'); title('Rebuilt Cartesian path');
subplot(2,2,2); plot(time,jerk); grid on;
xlabel('t [s]'); ylabel('Jerk [rad/s^3]'); title('Recomputed joint jerk');
legend('Joint 1','Joint 2');
subplot(2,2,3); plot(time,deltaJ); grid on;
xlabel('t [s]'); ylabel('Jerk difference [rad/s^3]'); title('Rebuild minus Step 2');
subplot(2,2,4); semilogy(1:m,max(fdRel,eps),'-o'); grid on;
xlabel('Segment'); ylabel('Relative discrepancy'); title('Interior finite differences');
legend('d(q)/dt vs qd','d(qd)/dt vs qdd','d(qdd)/dt vs jerk','Location','best');
saveas(gcf,fullfile(outDir,'verification_step3.png'));
fprintf('\nResults saved in: %s\n',outDir);
if ~overall, warning('Some checks failed. Send summary_step3.txt for diagnosis.'); end

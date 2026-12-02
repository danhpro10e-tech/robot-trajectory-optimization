%% STEP 7: fixed rectangle at three positions, two sample densities
% Standalone: Run this file; no baseline MAT or extra toolbox is required.
% Kinematic simulation only; limits are illustrative, not measured hardware.
% Independent implementation checks share the same mathematical robot model.
clear; clc; close all;
L1=1; L2=0.8; T=10; Ns=[1001 2001];
vLimit=[1.5 1.5]; aLimit=[4 4]; qMin=[-pi -pi]; qMax=[pi pi];
hmin=0.25; tol=1e-9;
P0=[0.60 0.05;1.20 0.05;1.20 0.35;0.60 0.35;0.60 0.05];
shifts=[0 0;0.20 0;0 0.25]; caseNames={'A_original','B_right','C_up'};
methodNames={'Equal_time','Length_proportional','Minimax_jerk'};
scriptDir=fileparts(mfilename('fullpath')); if isempty(scriptDir), scriptDir=pwd; end
outDir=fullfile(scriptDir,['step7_results_' datestr(now,'yyyymmdd_HHMMSS')]);
if exist(outDir,'dir'), outDir=tempname(scriptDir); end
mkdir(outDir);
rows=struct([]); convRows=struct([]); coeffRows=struct([]); raw=cell(3,2);
row=0; cr=0;
for c=1:3
    P=P0+shifts(c,:); m=size(P,1)-1;
    L=sqrt(sum(diff(P).^2,2));
    for n=1:numel(Ns)
        N=Ns(n); base=makeTrajectory(P,repmat(T/m,m,1),N,L1,L2,false);
        C=zeros(m,1); V=zeros(m,2); A=zeros(m,2);
        for i=1:m
            k=base.segment==i;
            C(i)=max(abs(base.qddd(k,:)),[],'all')*(T/m)^3;
            V(i,:)=max(abs(base.qd(k,:)),[],1)*(T/m);
            A(i,:)=max(abs(base.qdd(k,:)),[],1)*(T/m)^2;
        end
        ell=max([hmin*ones(m,1),max(V./vLimit,[],2),max(sqrt(A./aLimit),[],2)],[],2);
        hOpt=allocate(C,ell,T);
        H=[repmat(T/m,m,1),T*L/sum(L),hOpt];
        raw{c,n}=struct('P',P,'N',N,'C',C,'V',V,'A',A,'ell',ell,'H',H);
        for r=1:3
            % Fresh Cartesian interpolation, IK and temporal Jdot/Jddot.
            rebuilt=makeTrajectory(P,H(:,r),N,L1,L2,true);
            scaledV=base.qd; scaledA=base.qdd; scaledJ=base.qddd;
            for i=1:m
                k=base.segment==i; factor=(T/m)/H(i,r);
                scaledV(k,:)=base.qd(k,:)*factor;
                scaledA(k,:)=base.qdd(k,:)*factor^2;
                scaledJ(k,:)=base.qddd(k,:)*factor^3;
            end
            vp=max(abs(rebuilt.qd),[],1); ap=max(abs(rebuilt.qdd),[],1);
            jp=max(abs(rebuilt.qddd),[],1); J=max(jp);
            vDiff=max(abs(rebuilt.qd-scaledV),[],'all');
            aDiff=max(abs(rebuilt.qdd-scaledA),[],'all');
            jDiff=max(abs(rebuilt.qddd-scaledJ),[],'all');
            fd=checkFD(rebuilt,H(:,r),N);
            positionOK=all(rebuilt.q>=qMin-tol & rebuilt.q<=qMax+tol,'all');
            feasible=positionOK && all(H(:,r)>=ell-tol) && ...
                all(vp<=vLimit+tol) && all(ap<=aLimit+tol);
            durationError=abs(sum(H(:,r))-T);
            rebuildOK=vDiff<tol && aDiff<tol && jDiff<tol*max(1,J);
            fdOK=all(fd<5e-4); % Relative, normalized per segment; not percent.
            assert(durationError<tol && rebuildOK && fdOK,'Verification failed.');
            assert(max(rebuilt.err)<1e-10 && max(rebuilt.geomErr)<1e-10,'Geometry check failed.');
            if r==3, assert(feasible,'Minimax allocation violates sampled limits.'); end
            row=row+1;
            rows(row).case_name=caseNames{c}; rows(row).samples_per_segment=N;
            rows(row).method=methodNames{r}; rows(row).total_time_s=T;
            rows(row).limits_pass=feasible; rows(row).v1_rad_s=vp(1); rows(row).v2_rad_s=vp(2);
            rows(row).a1_rad_s2=ap(1); rows(row).a2_rad_s2=ap(2);
            rows(row).jerk1_rad_s3=jp(1); rows(row).jerk2_rad_s3=jp(2);
            rows(row).max_jerk_rad_s3=J;
            rows(row).IK_FK_max_m=max(rebuilt.err); rows(row).geometry_max_m=max(rebuilt.geomErr);
            rows(row).min_sigma_m_rad=min(rebuilt.sigma);
            rows(row).velocity_rebuild_max_rad_s=vDiff;
            rows(row).acceleration_rebuild_max_rad_s2=aDiff;
            rows(row).jerk_rebuild_max_rad_s3=jDiff;
            rows(row).fd_velocity_relative=fd(1); rows(row).fd_acceleration_relative=fd(2);
            rows(row).fd_jerk_relative=fd(3); rows(row).duration_error_s=durationError;
            rows(row).rebuild_pass=rebuildOK; rows(row).finite_difference_pass=fdOK;
            raw{c,n}.trajectories{r}=rebuilt;
            fprintf('%s N=%d %s: J=%.9g, limits=%d\n',caseNames{c},N,methodNames{r},J,feasible);
        end
        if n==numel(Ns)
            for i=1:m
                cr=cr+1; coeffRows(cr).case_name=caseNames{c}; coeffRows(cr).segment=i;
                coeffRows(cr).length_m=L(i); coeffRows(cr).normalized_jerk_rad=C(i);
                coeffRows(cr).lower_time_s=ell(i); coeffRows(cr).equal_time_s=H(i,1);
                coeffRows(cr).length_time_s=H(i,2); coeffRows(cr).minimax_time_s=H(i,3);
            end
        end
    end
end
results=struct2table(rows); allocation=struct2table(coeffRows);
ci=0;
for c=1:3
    for r=1:3
        ids=find(strcmp(results.case_name,caseNames{c}) & strcmp(results.method,methodNames{r}));
        low=results(ids(1),:); high=results(ids(2),:);
        names={'v1_rad_s','v2_rad_s','a1_rad_s2','a2_rad_s2','jerk1_rad_s3','jerk2_rad_s3'};
        delta=abs(low{1,names}-high{1,names})./max(abs(high{1,names}),1e-12);
        ci=ci+1; convRows(ci).case_name=caseNames{c}; convRows(ci).method=methodNames{r};
        convRows(ci).max_extrema_relative_change=max(delta);
        convRows(ci).max_jerk_relative_change=abs(low.max_jerk_rad_s3-high.max_jerk_rad_s3)/high.max_jerk_rad_s3;
        convRows(ci).grid_check_pass=max(delta)<1e-3; % Practical tolerance, not certification.
    end
end
convergence=struct2table(convRows);
writetable(results,fullfile(outDir,'comparison_step7.csv'));
writetable(allocation,fullfile(outDir,'allocation_step7.csv'));
writetable(convergence,fullfile(outDir,'convergence_step7.csv'));
save(fullfile(outDir,'step7_data.mat'),'results','allocation','convergence','raw', ...
    'P0','shifts','caseNames','methodNames','Ns','T','L1','L2','vLimit','aLimit','qMin','qMax','hmin');
fid=fopen(fullfile(outDir,'summary_step7.txt'),'w'); assert(fid>=0);
for stream=[1 fid]
    fprintf(stream,'STEP 7: THREE RECTANGLE POSITIONS, TWO SAMPLE DENSITIES\n');
    fprintf(stream,'MATLAB %s; platform %s; timestamp %s\n',version,computer,datestr(now,31));
    fprintf(stream,'T=%.6g s; L1=%.6g m; L2=%.6g m; N=%d,%d\n',T,L1,L2,Ns);
    fprintf(stream,'Derivative reconstruction checks: %d/%d\n',nnz(results.rebuild_pass),height(results));
    fprintf(stream,'Interior finite difference checks: %d/%d\n',nnz(results.finite_difference_pass),height(results));
    fprintf(stream,'Grid stability checks: %d/%d\n',nnz(convergence.grid_check_pass),height(convergence));
    for c=1:3
        ids=find(strcmp(results.case_name,caseNames{c}) & results.samples_per_segment==Ns(end));
        j=results.max_jerk_rad_s3(ids); ok=results.limits_pass(ids);
        fprintf(stream,'%s shift=[%.3g %.3g] m: J equal/length/minimax = %.12g %.12g %.12g\n', ...
            caseNames{c},shifts(c,:),j);
        fprintf(stream,'  Feasible equal/length/minimax: %d %d %d\n',ok);
        if ok(1)&&ok(3), fprintf(stream,'  Minimax reduction vs equal: %.9g percent\n',100*(1-j(3)/j(1))); end
        if ok(2)&&ok(3), fprintf(stream,'  Minimax reduction vs length: %.9g percent\n',100*(1-j(3)/j(2))); end
    end
    fprintf(stream,'All comparisons retain exact polygon geometry and fixed IK branch.\n');
    fprintf(stream,'Same model is shared by reconstruction and scaling checks.\n');
    fprintf(stream,'Grid checks are not certified continuous extrema; no motor or feedback model.\n');
    fprintf(stream,'Three deterministic task placements, not a statistical population sample.\n');
end
fclose(fid);
figure('Color','w','Name','Step 7 placements'); hold on; axis equal; grid on;
for c=1:3, P=P0+shifts(c,:); plot(P(:,1),P(:,2),'-o','DisplayName',caseNames{c}); end
xlabel('x [m]'); ylabel('y [m]'); legend('Location','best','Interpreter','none');
saveas(gcf,fullfile(outDir,'positions_step7.png'));
J=zeros(3,3);
for c=1:3
    ids=find(strcmp(results.case_name,caseNames{c}) & results.samples_per_segment==Ns(end));
    J(c,:)=results.max_jerk_rad_s3(ids)';
end
figure('Color','w','Name','Step 7 jerk comparison'); bar(J); grid on;
set(gca,'XTickLabel',caseNames,'TickLabelInterpreter','none'); ylabel('Peak jerk [rad/s^3]');
legend(methodNames,'Interpreter','none','Location','best');
saveas(gcf,fullfile(outDir,'comparison_step7.png'));
disp(convergence); fprintf('\nResults saved in: %s\n',outDir);

function h=allocate(C,ell,T)
    assert(all(C>0) && T>=sum(ell)-1e-10,'Infeasible allocation or zero-motion segment.');
    if abs(T-sum(ell))<1e-10, h=ell; return; end
    lo=0; hi=max(C./ell.^3);
    for k=1:120
        z=(lo+hi)/2;
        if sum(max(ell,(C/z).^(1/3)))>T, lo=z; else, hi=z; end
    end
    h=max(ell,(C/hi).^(1/3));
end

function R=makeTrajectory(P,h,N,L1,L2,temporalJacobian)
    m=numel(h); n=m*N; R.time=zeros(n,1); R.segment=zeros(n,1);
    R.q=zeros(n,2); R.qd=zeros(n,2); R.qdd=zeros(n,2); R.qddd=zeros(n,2);
    R.pos=zeros(n,2); R.sigma=zeros(n,1); R.geomErr=zeros(n,1);
    edges=[0;cumsum(h)];
    for i=1:m
        u=linspace(0,1,N)'; d=P(i+1,:)-P(i,:);
        lambda=max(0,min(1,-dot(P(i,:),d)/dot(d,d)));
        assert(norm(P(i,:)+lambda*d)>abs(L1-L2)+1e-8 && ...
            max(norm(P(i,:)),norm(P(i+1,:)))<L1+L2-1e-8,'Segment outside workspace.');
        s=10*u.^3-15*u.^4+6*u.^5;
        sd=(30*u.^2-60*u.^3+30*u.^4)/h(i);
        sdd=(60*u-180*u.^2+120*u.^3)/h(i)^2;
        sj=(60-360*u+360*u.^2)/h(i)^3;
        p=P(i,:)+s*d; pv=sd*d; pa=sdd*d; pj=sj*d;
        c2=(sum(p.^2,2)-L1^2-L2^2)/(2*L1*L2);
        assert(all(abs(c2)<=1+1e-12)); c2=max(-1,min(1,c2));
        q2=atan2(sqrt(1-c2.^2),c2);
        q1=atan2(p(:,2),p(:,1))-atan2(L2*sin(q2),L1+L2*cos(q2));
        qi=unwrap([q1 q2],[],1); ids=(i-1)*N+(1:N);
        if i>1, qi=qi+2*pi*round((R.q(ids(1)-1,:)-qi(1,:))/(2*pi)); end
        for k=1:N
            r1=L1*[cos(qi(k,1));sin(qi(k,1))]; theta=sum(qi(k,:));
            r2=L2*[cos(theta);sin(theta)]; n1=[-r1(2);r1(1)]; n2=[-r2(2);r2(1)];
            J=[n1+n2,n2]; sv=svd(J); assert(sv(end)>1e-6,'Near singularity.');
            w=J\pv(k,:)';
            if temporalJacobian
                Jdot=[-r1*w(1)-r2*sum(w),-r2*sum(w)];
                a=J\(pa(k,:)'-Jdot*w);
                Jddot=[-n1*w(1)^2-r1*a(1)-n2*sum(w)^2-r2*sum(a), ...
                    -n2*sum(w)^2-r2*sum(a)];
                j=J\(pj(k,:)'-2*Jdot*a-Jddot*w);
            else
                a=J\(pa(k,:)'+r1*w(1)^2+r2*sum(w)^2);
                j=J\(pj(k,:)'+n1*w(1)^3+n2*sum(w)^3+ ...
                    3*r1*w(1)*a(1)+3*r2*sum(w)*sum(a));
            end
            R.qd(ids(k),:)=w'; R.qdd(ids(k),:)=a'; R.qddd(ids(k),:)=j';
            R.sigma(ids(k))=sv(end);
        end
        R.time(ids)=edges(i)+h(i)*u; R.segment(ids)=i; R.q(ids,:)=qi; R.pos(ids,:)=p;
    end
    R.fk=[L1*cos(R.q(:,1))+L2*cos(sum(R.q,2)),L1*sin(R.q(:,1))+L2*sin(sum(R.q,2))];
    R.err=sqrt(sum((R.fk-R.pos).^2,2));
    for i=1:m
        k=R.segment==i; d=P(i+1,:)-P(i,:);
        a=max(0,min(1,((R.fk(k,:)-P(i,:))*d')/dot(d,d)));
        R.geomErr(k)=sqrt(sum((R.fk(k,:)-(P(i,:)+a*d)).^2,2));
    end
end

function e=checkFD(R,h,N)
    e=zeros(1,3); arrays={R.q,R.qd,R.qdd,R.qddd};
    for i=1:numel(h)
        start=(i-1)*N; k=start+(6:N-5); dt=h(i)/(N-1);
        for r=1:3
            estimate=(arrays{r}(k+1,:)-arrays{r}(k-1,:))/(2*dt);
            reference=arrays{r+1}(k,:);
            relative=max(abs(estimate-reference),[],'all')/max(max(abs(reference),[],'all'),1e-12);
            e(r)=max(e(r),relative);
        end
    end
end

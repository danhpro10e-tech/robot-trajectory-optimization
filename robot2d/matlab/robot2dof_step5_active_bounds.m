%% STEP 5: minimax jerk allocation with active timing lower bounds
% Fixed Cartesian quintic, fixed IK branch; sampled kinematics only.
% Select the N=2001 BASELINE file, not step2_data.mat.
% No Optimization Toolbox required. Bisection solves the scalar epigraph root.
clear; clc; close all;
[name,folder]=uigetfile('*.mat','Select N2001 baseline_data.mat');
if isequal(name,0), return; end
D=load(fullfile(folder,name));
required={'P','h','segment','qd','qdd','qddd','vLimit','aLimit','samplesPerSegment'};
assert(all(isfield(D,required)),'Please select the original baseline MAT file.');
assert(isscalar(D.h) && D.h>0,'Expected scalar baseline segment duration.');
m=size(D.P,1)-1; hmin=0.25;
vlim=reshape(D.vLimit,1,[]); alim=reshape(D.aLimit,1,[]);
assert(all(vlim>0) && all(alim>0),'Limits must be positive.');
C=zeros(m,1); V=zeros(m,2); A=zeros(m,2);
for i=1:m
    mask=D.segment==i;
    assert(nnz(mask)==D.samplesPerSegment,'Unexpected segment sample count.');
    V(i,:)=max(abs(D.qd(mask,:)),[],1)*D.h;
    A(i,:)=max(abs(D.qdd(mask,:)),[],1)*D.h^2;
    values=abs(D.qddd(mask,:)); C(i)=max(values(:))*D.h^3;
end
assert(all(C>0),'Zero-motion segments require separate handling.');
ell=max([hmin*ones(m,1),max(V./vlim,[],2),max(sqrt(A./alim),[],2)],[],2);
Tmin=sum(ell); Tequal=m*max(ell);
Tlist=sort(unique([10;8;6;5.5;5.2;5.1;Tmin+0.01;Tmin;Tmin-0.01]),'descend');
n=numel(Tlist); H=nan(n,m); feasible=false(n,1); equalFeasible=false(n,1);
Jopt=nan(n,1); Jequal=nan(n,1); reduction=nan(n,1);
activeCount=zeros(n,1); sumError=nan(n,1); vRatio=nan(n,1); aRatio=nan(n,1);
checkPass=false(n,1); tol=1e-9;
for r=1:n
    T=Tlist(r); equalFeasible(r)=T/m>=max(ell)-tol;
    Jequal(r)=max(C)/(T/m)^3;
    if T<Tmin-tol, continue; end
    feasible(r)=true;
    if abs(T-Tmin)<=tol
        h=ell;
    else
        zlo=0; zhi=max(C./ell.^3);
        for it=1:120
            zmid=(zlo+zhi)/2;
            needed=sum(max(ell,(C/zmid).^(1/3)));
            if needed>T, zlo=zmid; else, zhi=zmid; end
        end
        h=max(ell,(C/zhi).^(1/3));
    end
    H(r,:)=h'; Jopt(r)=max(C./h.^3);
    activeCount(r)=nnz(abs(h-ell)<=tol);
    sumError(r)=abs(sum(h)-T);
    % Independent check: rescale the original derivative arrays directly.
    vp=zeros(1,2); ap=zeros(1,2); jp=0;
    for i=1:m
        mask=D.segment==i; scale=D.h/h(i);
        vp=max(vp,max(abs(D.qd(mask,:)*scale),[],1));
        ap=max(ap,max(abs(D.qdd(mask,:)*scale^2),[],1));
        values=abs(D.qddd(mask,:)*scale^3); jp=max(jp,max(values(:)));
    end
    vRatio(r)=max(vp./vlim); aRatio(r)=max(ap./alim);
    checkPass(r)=sumError(r)<tol && all(h>=ell-tol) && ...
        vRatio(r)<=1+tol && aRatio(r)<=1+tol && abs(jp-Jopt(r))<tol*max(1,Jopt(r));
    assert(checkPass(r),'Retimed sampled derivative check failed.');
    % A percentage comparison is meaningful only if both methods are feasible.
    if equalFeasible(r), reduction(r)=100*(1-Jopt(r)/Jequal(r)); end
end
results=table(Tlist,feasible,equalFeasible,Jopt,Jequal,reduction,activeCount, ...
    sumError,vRatio,aRatio,checkPass,'VariableNames', ...
    {'T_s','allocation_feasible','equal_time_feasible','optimal_jerk_rad_s3', ...
    'equal_time_jerk_rad_s3','reduction_if_both_feasible_pct','active_bounds', ...
    'duration_residual_s','max_velocity_limit_ratio','max_acceleration_limit_ratio','check_pass'});
disp(results);
outDir=fullfile(folder,'step5_active_bounds_results');
if ~exist(outDir,'dir'), mkdir(outDir); end
writetable(results,fullfile(outDir,'comparison_step5.csv'));
allocation=array2table([Tlist,H],'VariableNames', ...
    [{'T_s'},cellstr(compose('h%d_s',1:m))]);
writetable(allocation,fullfile(outDir,'allocation_step5.csv'));
save(fullfile(outDir,'step5_data.mat'),'C','V','A','ell','Tmin','Tequal', ...
    'Tlist','H','results','hmin','vlim','alim');
fid=fopen(fullfile(outDir,'summary_step5.txt'),'w'); assert(fid>=0);
for stream=[1 fid]
    fprintf(stream,'STEP 5: ACTIVE-BOUND MINIMAX JERK ALLOCATION\n');
    fprintf(stream,'Samples per segment: %d\n',D.samplesPerSegment);
    fprintf(stream,'Sampled feasibility threshold Tmin: %.12g s\n',Tmin);
    fprintf(stream,'Equal-time feasibility threshold: %.12g s\n',Tequal);
    fprintf(stream,'Lower segment times [s]:'); fprintf(stream,' %.12g',ell); fprintf(stream,'\n');
    fprintf(stream,'Feasible cases passing checks: %d / %d\n',nnz(checkPass),nnz(feasible));
    fprintf(stream,'NaN reduction means infeasible equal-time comparison.\n');
    fprintf(stream,'Thresholds apply only to fixed-quintic segment timing on this sample grid.\n');
    fprintf(stream,'No claim of continuous-extremum certification or physical tracking.\n');
end
fclose(fid);
figure('Color','w','Name','Step 5: active bounds');
subplot(2,1,1);
plot(Tlist(feasible),Jopt(feasible),'o-','LineWidth',1.2); hold on;
plot(Tlist(equalFeasible),Jequal(equalFeasible),'s--','LineWidth',1.2);
xline(Tmin,':','Allocation feasibility'); xline(Tequal,':','Equal-time feasibility');
grid on; xlabel('Total time [s]'); ylabel('Peak one-sided jerk [rad/s^3]');
legend('Constrained allocation','Feasible equal time','Location','best');
subplot(2,1,2);
plot(Tlist(feasible),H(feasible,:),'o-'); hold on;
for i=1:m, yline(ell(i),':','HandleVisibility','off'); end
grid on; xlabel('Total time [s]'); ylabel('Segment duration [s]');
legend(cellstr(compose('Segment %d',1:m)),'Location','best');
saveas(gcf,fullfile(outDir,'comparison_step5.png'));
fprintf('\nResults saved in: %s\n',outDir);

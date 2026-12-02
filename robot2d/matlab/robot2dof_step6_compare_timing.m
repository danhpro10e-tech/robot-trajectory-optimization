%% STEP 6: compare equal, length-proportional and minimax-jerk timing
% Select rectangle baseline_data.mat, N=2001, produced by the baseline script.
% Sampled kinematic comparison. Fixed geometry, IK branch and quintic law.
clear; clc; close all;
[name,folder]=uigetfile('*.mat','Select RECTANGLE baseline_data.mat (N=2001)');
if isequal(name,0), return; end
D=load(fullfile(folder,name));
required={'P','h','T','segment','time','q','qd','qdd','qddd', ...
    'pos','L1','L2','qMin','qMax','vLimit','aLimit','samplesPerSegment'};
assert(all(isfield(D,required)),'Select the original baseline MAT file.');
assert(isscalar(D.h) && D.h>0,'Expected equal-time baseline.');
assert(D.samplesPerSegment==2001,'Use the baseline with 2001 samples per segment.');
m=size(D.P,1)-1; T=D.T; hmin=0.25; tol=1e-9;
L=sqrt(sum(diff(D.P,1,1).^2,2)); assert(all(L>0),'Zero-length segment.');
C=zeros(m,1); V=zeros(m,2); A=zeros(m,2);
for i=1:m
    mask=D.segment==i;
    assert(nnz(mask)==D.samplesPerSegment,'Unexpected segment sample count.');
    x=abs(D.qddd(mask,:)); C(i)=max(x(:))*D.h^3;
    V(i,:)=max(abs(D.qd(mask,:)),[],1)*D.h;
    A(i,:)=max(abs(D.qdd(mask,:)),[],1)*D.h^2;
end
vlim=reshape(D.vLimit,1,[]); alim=reshape(D.aLimit,1,[]);
assert(all(C>0) && all(vlim>0) && all(alim>0));
ell=max([hmin*ones(m,1),max(V./vlim,[],2),max(sqrt(A./alim),[],2)],[],2);
assert(T>=sum(ell)-tol,'No feasible fixed-quintic allocation at this total time.');
if abs(T-sum(ell))<=tol
    hopt=ell;
else
    lo=0; hi=max(C./ell.^3);
    for k=1:120
        z=(lo+hi)/2;
        if sum(max(ell,(C/z).^(1/3)))>T, lo=z; else, hi=z; end
    end
    hopt=max(ell,(C/hi).^(1/3));
end
H=[ones(m,1)*T/m,T*L/sum(L),hopt];
method={'Equal time';'Length proportional';'Minimax jerk'};
peakV=zeros(3,2); peakA=zeros(3,2); peakJ=zeros(3,2);
timeAll=zeros(numel(D.time),3); jerkAll=zeros(numel(D.time),2,3);
positionOK=all(all(D.q>=D.qMin-tol & D.q<=D.qMax+tol));
feasible=false(3,1); modelError=zeros(3,1);
for r=1:3
    edges=[0;cumsum(H(:,r))];
    for i=1:m
        mask=D.segment==i; idx=find(mask,1);
        u=(D.time(mask)-D.time(idx))/D.h; scale=D.h/H(i,r);
        timeAll(mask,r)=edges(i)+u*H(i,r);
        v=D.qd(mask,:)*scale; a=D.qdd(mask,:)*scale^2;
        j=D.qddd(mask,:)*scale^3; jerkAll(mask,:,r)=j;
        peakV(r,:)=max(peakV(r,:),max(abs(v),[],1));
        peakA(r,:)=max(peakA(r,:),max(abs(a),[],1));
        peakJ(r,:)=max(peakJ(r,:),max(abs(j),[],1));
    end
    feasible(r)=positionOK && all(H(:,r)>=ell-tol) && ...
        all(peakV(r,:)<=vlim+tol) && all(peakA(r,:)<=alim+tol);
    modelError(r)=abs(max(peakJ(r,:))-max(C./H(:,r).^3));
    assert(abs(sum(H(:,r))-T)<tol && modelError(r)<tol*max(1,max(peakJ(r,:))));
end
assert(feasible(3),'Constrained allocation failed the sampled limit checks.');
J=max(peakJ,[],2); reduction=nan(3,1);
if feasible(1), reduction(feasible)=100*(1-J(feasible)/J(1)); end
fk=[D.L1*cos(D.q(:,1))+D.L2*cos(sum(D.q,2)), ...
    D.L1*sin(D.q(:,1))+D.L2*sin(sum(D.q,2))];
residual=max(sqrt(sum((fk-D.pos).^2,2)));
results=table(method,feasible,peakV(:,1),peakV(:,2),peakA(:,1),peakA(:,2), ...
    peakJ(:,1),peakJ(:,2),J,reduction,modelError,'VariableNames', ...
    {'method','sampled_limits_pass','v1_rad_s','v2_rad_s','a1_rad_s2', ...
    'a2_rad_s2','jerk1_rad_s3','jerk2_rad_s3','max_jerk_rad_s3', ...
    'reduction_vs_feasible_equal_pct','jerk_scaling_residual_rad_s3'});
allocation=table((1:m)',L,C,ell,H(:,1),H(:,2),H(:,3),'VariableNames', ...
    {'segment','length_m','normalized_jerk_rad','lower_time_s', ...
    'equal_time_s','length_time_s','optimal_time_s'});
outDir=fullfile(folder,'step6_compare_timing_results');
if ~exist(outDir,'dir'), mkdir(outDir); end
writetable(results,fullfile(outDir,'comparison_step6.csv'));
writetable(allocation,fullfile(outDir,'allocation_step6.csv'));
save(fullfile(outDir,'step6_data.mat'),'D','H','C','L','ell','results', ...
    'allocation','timeAll','jerkAll','peakV','peakA','peakJ');
fid=fopen(fullfile(outDir,'summary_step6.txt'),'w'); assert(fid>=0);
for stream=[1 fid]
    fprintf(stream,'STEP 6: THREE TIMING METHODS; SAMPLED KINEMATICS ONLY\n');
    fprintf(stream,'Input: %s\n',fullfile(folder,name));
    fprintf(stream,'Samples per segment: %d; segments: %d; T: %.12g s\n',D.samplesPerSegment,m,T);
    fprintf(stream,'Max IK-FK residual (same geometry for all methods): %.12g m\n',residual);
    for r=1:3
        fprintf(stream,'%s: max jerk %.12g rad/s^3; sampled limits pass %d\n',method{r},J(r),feasible(r));
    end
    if feasible(1) && feasible(3)
        fprintf(stream,'Minimax reduction vs equal: %.9g percent\n',100*(1-J(3)/J(1)));
    end
    if feasible(2) && feasible(3)
        fprintf(stream,'Minimax reduction vs length: %.9g percent\n',100*(1-J(3)/J(2)));
    end
    fprintf(stream,'Fixed quintic and IK branch; no continuous-extremum certification or physical tracking.\n');
end
fclose(fid); disp(results); disp(allocation);
figure('Color','w','Name','Step 6: timing comparison');
subplot(2,1,1); bar(H); grid on; xlabel('Segment'); ylabel('Duration [s]');
legend(method,'Location','best');
subplot(2,1,2); bar(C./H.^3); grid on; xlabel('Segment'); ylabel('Peak jerk [rad/s^3]');
legend(method,'Location','best');
saveas(gcf,fullfile(outDir,'comparison_step6.png'));
figure('Color','w','Name','Step 6: one-sided joint jerk');
for r=1:3
    subplot(3,1,r); plot(timeAll(:,r),jerkAll(:,:,r)); grid on;
    title(method{r}); ylabel('Jerk [rad/s^3]');
    if r==1, legend('Joint 1','Joint 2'); end
end
xlabel('Time [s]'); saveas(gcf,fullfile(outDir,'jerk_step6.png'));
fprintf('\nResults saved in: %s\n',outDir);

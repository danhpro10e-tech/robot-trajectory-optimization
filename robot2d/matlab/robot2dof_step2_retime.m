%% STEP 2: fixed-path, fixed-quintic minimax jerk time allocation
% Kinematic retiming of saved baseline samples; not closed-loop simulation.
% Closed-form optimum of the sampled, independent-segment timing problem
% without active velocity/acceleration bounds. Those bounds are checked below.
clear; clc; close all;
[name,folder]=uigetfile('*.mat','Select N2001 baseline_data.mat');
if isequal(name,0), return; end
D=load(fullfile(folder,name));
required={'T','h','time','segment','q','qd','qdd','qddd','pos','L1','L2', ...
    'vLimit','aLimit','qMin','qMax','samplesPerSegment','P'};
assert(all(isfield(D,required)),'Selected file lacks baseline data.');
assert(isscalar(D.h),'Expected equal-time baseline with scalar h.');
m=size(D.P,1)-1; C=zeros(m,1);
for i=1:m
    mask=D.segment==i;
    assert(sum(mask)==D.samplesPerSegment,'Unexpected segment sample count.');
    tmp=abs(D.qddd(mask,:)); C(i)=max(tmp(:))*D.h^3;
end
assert(all(C>0),'Zero-motion segments need separate treatment.');
hNew=D.T*C.^(1/3)/sum(C.^(1/3));
edges=[0;cumsum(hNew)];
timeNew=zeros(size(D.time)); qdNew=D.qd; qddNew=D.qdd; jerkNew=D.qddd;
for i=1:m
    mask=D.segment==i;
    u=(D.time(mask)-D.time(find(mask,1)))/D.h;
    timeNew(mask)=edges(i)+u*hNew(i);
    factor=D.h/hNew(i);
    qdNew(mask,:)=D.qd(mask,:)*factor;
    qddNew(mask,:)=D.qdd(mask,:)*factor^2;
    jerkNew(mask,:)=D.qddd(mask,:)*factor^3;
end
vPeak=max(abs(qdNew),[],1); aPeak=max(abs(qddNew),[],1);
assert(all(vPeak<=D.vLimit+1e-10) && all(aPeak<=D.aLimit+1e-10), ...
    'Candidate violates limits; constrained allocation is required.');
assert(all(all(D.q>=D.qMin-1e-10 & D.q<=D.qMax+1e-10)), ...
    'Baseline violates joint limits.');
fk=[D.L1*cos(D.q(:,1))+D.L2*cos(sum(D.q,2)), ...
    D.L1*sin(D.q(:,1))+D.L2*sin(sum(D.q,2))];
err=sqrt(sum((fk-D.pos).^2,2));
Jold=max(abs(D.qddd(:))); Jnew=max(abs(jerkNew(:)));
reduction=100*(1-Jnew/Jold);
outDir=fullfile(folder,'step2_retime_results');
if ~exist(outDir,'dir'), mkdir(outDir); end
fid=fopen(fullfile(outDir,'summary_step2.txt'),'w');
assert(fid>=0,'Cannot write summary.');
for stream=[1 fid]
    fprintf(stream,'STEP 2: FIXED-PATH QUINTIC RETIMING\n');
    fprintf(stream,'Samples per segment: %d\n',D.samplesPerSegment);
    fprintf(stream,'Total duration: %.12g s\n',sum(hNew));
    fprintf(stream,'New segment times [s]:'); fprintf(stream,' %.12g',hNew); fprintf(stream,'\n');
    fprintf(stream,'Old max jerk: %.12g rad/s^3\n',Jold);
    fprintf(stream,'New max jerk: %.12g rad/s^3\n',Jnew);
    fprintf(stream,'Jerk reduction: %.9g percent\n',reduction);
    fprintf(stream,'New peak velocity [rad/s]: %.12g %.12g\n',vPeak);
    fprintf(stream,'New peak acceleration [rad/s^2]: %.12g %.12g\n',aPeak);
    fprintf(stream,'Max IK-FK residual: %.12g m\n',max(err));
    fprintf(stream,'Illustrative position/velocity/acceleration limits: PASS\n');
    fprintf(stream,'Geometry and IK branch reused unchanged; timing rescaled exactly.\n');
    fprintf(stream,'Optimum is for sampled segment constants, not certified continuous extrema.\n');
end
fclose(fid);
allocation=table((1:m)',repmat(D.h,m,1),hNew,C,C./hNew.^3, ...
    'VariableNames',{'segment','old_time_s','new_time_s','normalized_jerk','new_peak_jerk_rad_s3'});
disp(allocation); writetable(allocation,fullfile(outDir,'allocation.csv'));
trajectory=table(timeNew,D.segment,D.q(:,1),D.q(:,2),qdNew(:,1),qdNew(:,2), ...
    qddNew(:,1),qddNew(:,2),jerkNew(:,1),jerkNew(:,2), ...
    'VariableNames',{'t_s','segment','q1_rad','q2_rad','qd1_rad_s','qd2_rad_s', ...
    'qdd1_rad_s2','qdd2_rad_s2','jerk1_rad_s3','jerk2_rad_s3'});
writetable(trajectory,fullfile(outDir,'trajectory_step2.csv'));
save(fullfile(outDir,'step2_data.mat'),'D','hNew','timeNew','qdNew', ...
    'qddNew','jerkNew','C','Jold','Jnew','reduction');
figure('Color','w','Name','Baseline vs retimed');
subplot(3,1,1); bar([(ones(m,1)*D.h),hNew]); grid on;
xlabel('Segment'); ylabel('Duration [s]'); legend('Equal time','Retimed');
subplot(3,1,2); plot(D.time,D.qddd); grid on;
ylabel('Jerk [rad/s^3]'); title('Baseline'); legend('Joint 1','Joint 2');
subplot(3,1,3); plot(timeNew,jerkNew); grid on;
ylabel('Jerk [rad/s^3]'); xlabel('t [s]'); title('Retimed');
saveas(gcf,fullfile(outDir,'comparison_step2.png'));
fprintf('\nResults saved in: %s\n',outDir);

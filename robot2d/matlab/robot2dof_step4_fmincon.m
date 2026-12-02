%% STEP 4: analytical allocation vs fmincon on the SAME sampled problem
% Requires Optimization Toolbox. Run and select step2_data.mat.
% Both methods minimize max_i C_i/h_i^3 with sum(h)=T and identical
% lower bounds derived from sampled velocity/acceleration and hMin.
% No physical robot dynamics or continuous-extrema certification.
clear; clc; close all;
assert(exist('fmincon','file')==2 && license('test','Optimization_Toolbox'), ...
    'Step 4 requires Optimization Toolbox (fmincon). Send this message if unavailable.');
[name,folder]=uigetfile('*.mat','Select step2_data.mat (not step3_data.mat)');
if isequal(name,0), return; end
S=load(fullfile(folder,name));
assert(isfield(S,'D') && isfield(S,'hNew'),'Select step2_data.mat.');
D=S.D; T=D.T; m=size(D.P,1)-1; C=zeros(m,1); lower=zeros(m,1);
hMin=0.25; % Added numerical lower bound; checked for BOTH methods.
assert(all(D.vLimit>0) && all(D.aLimit>0),'Limits must be positive.');
assert(all(all(D.q>=D.qMin-1e-10 & D.q<=D.qMax+1e-10)), ...
    'Baseline violates position limits, independent of timing.');
prep=tic;
for i=1:m
    mask=D.segment==i;
    tmp=abs(D.qddd(mask,:)); C(i)=max(tmp(:))*D.h^3;
    V=max(abs(D.qd(mask,:)),[],1)*D.h;
    A=max(abs(D.qdd(mask,:)),[],1)*D.h^2;
    lower(i)=max([hMin,V./D.vLimit,sqrt(A./D.aLimit)]);
end
preparationTime=toc(prep);
assert(all(C>0) && sum(lower)<T,'No strictly feasible positive-time allocation.');
hExact=closedAllocation(C,T);
assert(all(hExact>=lower-1e-10), ...
    'Lower bounds are active: the simple closed form is inapplicable. Stop and send results.');
JExact=max(C./hExact.^3);
% timeit repeats the small analytical computation to avoid coarse tic/toc.
analyticSeconds=timeit(@()closedAllocation(C,T));
options=optimoptions('fmincon','Algorithm','sqp','Display','off', ...
    'SpecifyObjectiveGradient',true,'SpecifyConstraintGradient',true, ...
    'ConstraintTolerance',1e-10,'OptimalityTolerance',1e-9, ...
    'StepTolerance',1e-12,'MaxIterations',1000,'MaxFunctionEvaluations',10000);
Aeq=[ones(1,m),0]; beq=T; lb=[lower;0]; ub=[T*ones(m,1);Inf];
objective=@epigraphObjective;
constraints=@(x)epigraphConstraints(x,C);
nStarts=6; repeats=3; rng(2026,'twister');
starts=zeros(m,nStarts); residualTime=T-sum(lower);
if all(T/m>=lower)
    starts(:,1)=T/m;
else
    starts(:,1)=lower+residualTime/m;
end
for k=2:nStarts
    weights=0.2+rand(m,1);
    starts(:,k)=lower+residualTime*weights/sum(weights);
end
% Warm up solver; excluded from subsequent reported timings.
x0=[starts(:,1);1.1*max(C./starts(:,1).^3)];
fmincon(objective,x0,[],[],Aeq,beq,lb,ub,constraints,options);
H=zeros(m,nStarts); J=zeros(nStarts,1); gap=J; hError=J;
violation=J; seconds=J; exitflag=J; iterations=J; firstOrder=J;
allSeconds=zeros(nStarts,repeats); allExit=zeros(nStarts,repeats);
allJ=zeros(nStarts,repeats); allViolation=zeros(nStarts,repeats);
for k=1:nStarts
    x0=[starts(:,k);1.1*max(C./starts(:,k).^3)];
    for repeat=1:repeats
        timer=tic;
        [x,~,flag,output]=fmincon(objective,x0,[],[],Aeq,beq,lb,ub,constraints,options);
        allSeconds(k,repeat)=toc(timer); allExit(k,repeat)=flag;
        hk=x(1:m); actualJ=max(C./hk.^3);
        [c,~]=constraints(x);
        viol=max([0;abs(sum(hk)-T);lower-hk;c]);
        allJ(k,repeat)=actualJ; allViolation(k,repeat)=viol;
        if repeat==1
            H(:,k)=hk; J(k)=actualJ; exitflag(k)=flag;
            iterations(k)=output.iterations; firstOrder(k)=output.firstorderopt;
            gap(k)=abs(actualJ-JExact)/JExact;
            hError(k)=max(abs(hk-hExact)); violation(k)=viol;
        end
    end
    seconds(k)=median(allSeconds(k,:));
end
pass=allExit>0 & allViolation<1e-7 & abs(allJ-JExact)/JExact<1e-6;
results=table((1:nStarts)',J,gap,hError,violation,exitflag,iterations,firstOrder,seconds, ...
    'VariableNames',{'start','actual_jerk','relative_objective_gap','max_time_error_s', ...
    'max_constraint_violation_mixed_units','exitflag','iterations','first_order_optimality','median_solver_s'});
allocation=table((1:m)',lower,hExact,H(:,1), ...
    'VariableNames',{'segment','minimum_time_s','analytical_time_s','fmincon_start1_time_s'});
disp(results); disp(allocation);
outDir=fullfile(folder,'step4_fmincon_results');
if ~exist(outDir,'dir'), mkdir(outDir); end
writetable(results,fullfile(outDir,'comparison_step4.csv'));
writetable(allocation,fullfile(outDir,'allocation_step4.csv'));
save(fullfile(outDir,'step4_data.mat'),'C','lower','hMin','T','hExact','JExact', ...
    'starts','H','results','allSeconds','allExit','allJ','allViolation', ...
    'analyticSeconds','preparationTime','pass','options');
fid=fopen(fullfile(outDir,'summary_step4.txt'),'w'); assert(fid>=0);
for stream=[1 fid]
    fprintf(stream,'STEP 4: ANALYTICAL VS FMINCON, SAME SAMPLED PROBLEM\n');
    fprintf(stream,'MATLAB version: %s; computer: %s\n',version,computer);
    fprintf(stream,'Algorithm: SQP; analytical objective/constraint gradients\n');
    fprintf(stream,'Samples/segment: %d; starts: %d; repeats/start: %d\n',D.samplesPerSegment,nStarts,repeats);
    fprintf(stream,'Analytical max jerk [rad/s^3]: %.12g\n',JExact);
    fprintf(stream,'Analytical time allocation [s]:'); fprintf(stream,' %.12g',hExact); fprintf(stream,'\n');
    fprintf(stream,'Worst relative objective gap, all runs: %.12g\n',max(abs(allJ(:)-JExact)/JExact));
    fprintf(stream,'Worst allocation difference (first repeat/start) [s]: %.12g\n',max(hError));
    fprintf(stream,'Worst constraint violation, all runs (mixed units): %.12g\n',max(allViolation(:)));
    fprintf(stream,'Successful validated runs: %d/%d\n',sum(pass(:)),numel(pass));
    fprintf(stream,'Shared coefficient preparation [s]: %.9g\n',preparationTime);
    fprintf(stream,'Analytical allocation time via timeit [s]: %.9g\n',analyticSeconds);
    fprintf(stream,'Median fmincon solve time, all runs [s]: %.9g\n',median(allSeconds(:)));
    fprintf(stream,'Solver timing excludes coefficient preparation and warm-up.\n');
    fprintf(stream,'Analytical timing excludes coefficient preparation. Timings are machine-specific.\n');
    fprintf(stream,'Overall comparison PASS (1=yes): %d\n',all(pass(:)));
    fprintf(stream,'This epigraph problem is convex for h>0; the feasible closed form supplies the global reference.\n');
    fprintf(stream,'No new-algorithm or physical tracking claim follows from this benchmark.\n');
end
fclose(fid);
figure('Color','w','Name','Step 4 comparison');
subplot(2,1,1); plot(1:m,hExact,'ko-','LineWidth',1.5); hold on;
plot(1:m,H,'--'); grid on; xlabel('Segment'); ylabel('Time [s]');
title('Analytical reference (black) and six fmincon starts');
subplot(2,1,2); bar(1:nStarts,gap*100); grid on;
xlabel('Start'); ylabel('Objective gap [%]'); title('First repeat from each start');
saveas(gcf,fullfile(outDir,'comparison_step4.png'));
fprintf('\nResults saved in: %s\n',outDir);
if ~all(pass(:)), warning('Some solver runs failed validation; send summary and comparison CSV.'); end

function h=closedAllocation(C,T)
    weights=C.^(1/3); h=T*weights/sum(weights);
end
function [f,g]=epigraphObjective(x)
    f=x(end); g=zeros(size(x)); g(end)=1;
end
function [c,ceq,GC,GCeq]=epigraphConstraints(x,C)
    m=numel(C); h=x(1:m);
    c=C./h.^3-x(end); ceq=[];
    GC=[diag(-3*C./h.^4);-ones(1,m)]; GCeq=[];
end

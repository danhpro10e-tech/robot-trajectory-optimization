
%% STEP 7 - MULTI-START MINIMUM JERK VERIFICATION
clc;
clear;
close all;

%% 1. ROBOT AND TRAJECTORY
L1 = 0.15;
L2 = 0.12;

xc = 0.14;
yc = 0.10;
R = 0.04;

T = 10;
nSeg = 8;
hMin = 0.25;

nRuns = 30;
rng(2026);  % Reproducible random starts

phi = linspace(0,2*pi,nSeg+1);
xK = xc + R*cos(phi);
yK = yc + R*sin(phi);

Q = zeros(2,nSeg+1);

for i = 1:nSeg+1
    x = xK(i);
    y = yK(i);

    D = (x^2+y^2-L1^2-L2^2)/(2*L1*L2);

    if abs(D) > 1
        error('Unreachable waypoint.');
    end

    th2 = atan2(sqrt(max(0,1-D^2)),D);
    th1 = atan2(y,x) ...
        - atan2(L2*sin(th2),L1+L2*cos(th2));

    Q(:,i) = [th1;th2];
end

Q(:,end) = Q(:,1);

%% 2. OPTIMIZATION SETTINGS
Aeq = [ones(1,nSeg),0];
beq = T;

lb = [hMin*ones(1,nSeg),0];
ub = [(T-(nSeg-1)*hMin)*ones(1,nSeg),Inf];

objective = @(u) u(end);
nonlcon = @(u) jerkConstraints(u,Q);

opts = optimoptions('fmincon', ...
    'Algorithm','sqp', ...
    'Display','off', ...
    'MaxIterations',1000, ...
    'MaxFunctionEvaluations',30000, ...
    'ConstraintTolerance',1e-8, ...
    'OptimalityTolerance',1e-8, ...
    'StepTolerance',1e-10);

%% 3. STORAGE
allH = nan(nRuns,nSeg);
allJ = nan(nRuns,1);
allTime = nan(nRuns,1);
allExit = nan(nRuns,1);
allFeas = false(nRuns,1);

fprintf('Starting %d independent optimizations...\n',nRuns);

%% 4. MULTI-START LOOP
for run = 1:nRuns

    if run == 1
        % Equal-time initialization
        h0 = (T/nSeg)*ones(1,nSeg);
    else
        % Random feasible durations
        w = rand(1,nSeg);
        w = w/sum(w);

        h0 = hMin + (T-nSeg*hMin)*w;
    end

    z0 = maxJerk(h0,Q);
    u0 = [h0,z0];

    tic;
    [u,~,exitflag] = fmincon( ...
        objective,u0,[],[],Aeq,beq, ...
        lb,ub,nonlcon,opts);
    allTime(run) = toc;

    h = u(1:nSeg);
    z = u(end);
    J = maxJerk(h,Q);

    % Explicit feasibility verification
    eqError = abs(sum(h)-T);
    boundOK = all(h >= hMin-1e-7);
    jerkOK = J <= z+1e-7;

    feasible = eqError <= 1e-7 && ...
               boundOK && jerkOK && isfinite(J);

    allH(run,:) = h;
    allJ(run) = J;
    allExit(run) = exitflag;
    allFeas(run) = feasible;

    fprintf(['Run %2d | J = %.9f | ', ...
             'exit = %2d | feasible = %d | %.3f s\n'], ...
             run,J,exitflag,feasible,allTime(run));
end

%% 5. SELECT BEST FEASIBLE SOLUTION
valid = allFeas & isfinite(allJ);

if ~any(valid)
    error('No feasible solution was found.');
end

validIdx = find(valid);
[JBest,localIdx] = min(allJ(valid));
bestRun = validIdx(localIdx);
hBest = allH(bestRun,:);

JValid = allJ(valid);
JMean = mean(JValid);
JStd = std(JValid);
JWorst = max(JValid);

% Success means within 0.1 percent of best jerk
tol = 1e-3;
success = sum(JValid <= JBest*(1+tol));
successRate = 100*success/numel(JValid);

fprintf('\n========== VERIFICATION SUMMARY ==========\n');
fprintf('Feasible runs: %d / %d\n', ...
    nnz(valid),nRuns);
fprintf('Best run: %d\n',bestRun);
fprintf('Best jerk: %.9f rad/s^3\n',JBest);
fprintf('Mean jerk: %.9f rad/s^3\n',JMean);
fprintf('Worst jerk: %.9f rad/s^3\n',JWorst);
fprintf('Std deviation: %.9f\n',JStd);
fprintf('Success rate: %.2f %%\n',successRate);
fprintf('Mean runtime: %.4f s\n',mean(allTime));
fprintf('Best segment durations:\n');
disp(hBest);

%% 6. PLOT RESULTS
figure('Color','w','Name','Multi-start Verification');

subplot(2,2,1);
plot(1:nRuns,allJ,'bo','MarkerFaceColor','b');
hold on;
yline(JBest,'r--','Best found');
xlabel('Run');
ylabel('Maximum jerk (rad/s^3)');
title('Results from Different Initializations');
grid on;

subplot(2,2,2);
histogram(JValid,12);
xlabel('Maximum jerk (rad/s^3)');
ylabel('Number of runs');
title('Distribution of Feasible Results');
grid on;

subplot(2,2,3);
bar(allTime);
xlabel('Run');
ylabel('Runtime (s)');
title('Optimization Runtime');
grid on;

subplot(2,2,4);
bar(hBest);
xlabel('Spline segment');
ylabel('Duration (s)');
title('Best Time Allocation');
grid on;

%% 7. SAVE RESULTS
results = table((1:nRuns)',allJ,allTime, ...
    allExit,allFeas, ...
    'VariableNames', ...
    {'Run','Jerk','Runtime','Exitflag','Feasible'});

writetable(results,'step7_multistart_results.csv');

save('step7_multistart_results.mat', ...
    'allH','allJ','allTime','allExit', ...
    'allFeas','hBest','JBest','Q');

fprintf('\nResults saved to CSV and MAT files.\n');

%% LOCAL FUNCTIONS
function [c,ceq] = jerkConstraints(u,Q)
    h = u(1:end-1);
    z = u(end);

    j = splineJerk(h,Q);

    c = [j(:)-z; -j(:)-z];
    ceq = [];
end

function J = maxJerk(h,Q)
    j = splineJerk(h,Q);
    J = max(abs(j(:)));
end

function j = splineJerk(h,Q)
    n = length(h);
    nJoints = size(Q,1);

    V = zeros(nJoints,n+1);
    A = zeros(n-1);
    rhs = zeros(nJoints,n-1);

    for i = 1:n-1
        A(i,i) = 4/h(i)+4/h(i+1);

        if i > 1
            A(i,i-1) = 2/h(i);
        end

        if i < n-1
            A(i,i+1) = 2/h(i+1);
        end

        rhs(:,i) = 6*( ...
            (Q(:,i+1)-Q(:,i))/h(i)^2 + ...
            (Q(:,i+2)-Q(:,i+1))/h(i+1)^2);
    end

    V(:,2:n) = (A\rhs')';

    j = zeros(nJoints,n);

    for i = 1:n
        dq = Q(:,i+1)-Q(:,i);

        j(:,i) = 6*(V(:,i)+V(:,i+1))/h(i)^2 ...
                 -12*dq/h(i)^3;
    end
end

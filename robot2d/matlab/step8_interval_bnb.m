
%% STEP 8 - INTERVAL BRANCH AND BOUND
% 2-DOF robot, 3 cubic spline segments
% Requires INTLAB and Optimization Toolbox

clc;
clear;
close all;

if exist('intval','file') ~= 2
    error('INTLAB is required. Install and initialize it.');
end

%% 1. Robot and waypoint data
L1 = 0.15;
L2 = 0.12;
xc = 0.14;
yc = 0.10;
R = 0.04;

T = 10;
hMin = 0.25;
nSeg = 3;

phi = linspace(0,2*pi,nSeg+1);
Q = zeros(2,nSeg+1);

for i = 1:nSeg+1
    x = xc + R*cos(phi(i));
    y = yc + R*sin(phi(i));

    D = (x^2+y^2-L1^2-L2^2)/(2*L1*L2);

    th2 = atan2(sqrt(max(0,1-D^2)),D);
    th1 = atan2(y,x) ...
        - atan2(L2*sin(th2),L1+L2*cos(th2));

    Q(:,i) = [th1;th2];
end

Q(:,end) = Q(:,1);

%% 2. Solve the same problem with fmincon
h0 = (T/3)*ones(1,3);
z0 = pointJerk(h0,Q);
u0 = [h0,z0];

opts = optimoptions('fmincon', ...
    'Algorithm','sqp', ...
    'Display','off', ...
    'MaxIterations',1000, ...
    'MaxFunctionEvaluations',30000);

tic;
[uSQP,~,exitflag] = fmincon( ...
    @(u) u(4),u0,[],[], ...
    [1 1 1 0],T, ...
    [hMin hMin hMin 0], ...
    [T T T Inf], ...
    @(u) constraints(u,Q),opts);
timeSQP = toc;

hSQP = uSQP(1:3);
JSQP = pointJerk(hSQP,Q);

fprintf('SQP exitflag = %d\n',exitflag);
fprintf('SQP jerk = %.9f rad/s^3\n',JSQP);

%% 3. Initialize Branch and Bound
% Box format: [h1_low h1_high h2_low h2_high]
% Initial rectangle contains the feasible triangle.

B0 = [hMin, T-2*hMin, ...
      hMin, T-2*hMin];

% Use a feasible SQP solution as initial upper bound
if exitflag > 0 && all(hSQP >= hMin-1e-8) ...
        && abs(sum(hSQP)-T) < 1e-8
    Jupper = JSQP;
    hBest = hSQP;
else
    Jupper = pointJerk(h0,Q);
    hBest = h0;
end

% Each row: [box coordinates, certified lower bound]
queue = [B0, 0];

epsilon = 1e-3;
maxBoxes = 20000;
processed = 0;
pruned = 0;
history = [];

tic;

%% 4. Main Branch and Bound loop
while ~isempty(queue) && processed < maxBoxes

    % Global lower bound from all active boxes
    Jlower = min(queue(:,5));

    history(end+1,:) = ...
        [processed,Jlower,Jupper,size(queue,1)];

    if Jupper-Jlower <= epsilon
        break;
    end

    % Choose box with smallest lower bound
    [~,idx] = min(queue(:,5));
    B = queue(idx,1:4);
    queue(idx,:) = [];

    processed = processed+1;

    xL = B(1); xU = B(2);
    yL = B(3); yU = B(4);

    % Completely infeasible box
    if xL+yL > T-hMin
        pruned = pruned+1;
        continue;
    end

    % Test a feasible point in this box
    x = (xL+xU)/2;
    y = (yL+yU)/2;

    if x+y > T-hMin
        % Lower corner is feasible for intersecting boxes
        x = xL;
        y = yL;
    end

    if x+y <= T-hMin
        h = [x,y,T-x-y];
        candidate = pointJerk(h,Q);

        if candidate < Jupper
            Jupper = candidate;
            hBest = h;
        end
    end

    % Bisect longest side
    if xU-xL >= yU-yL
        mid = (xL+xU)/2;
        children = [
            xL mid yL yU;
            mid xU yL yU
        ];
    else
        mid = (yL+yU)/2;
        children = [
            xL xU yL mid;
            xL xU mid yU
        ];
    end

    for k = 1:2
        C = children(k,:);

        if C(1)+C(3) > T-hMin
            pruned = pruned+1;
            continue;
        end

        % Entire box inside feasible triangle?
        fullyFeasible = ...
            C(2)+C(4) <= T-hMin;

        if fullyFeasible
            lower = intervalJerkBound(C,Q,T);
        else
            % Boundary-intersecting box:
            % use safe but weak lower bound.
            lower = 0;
        end

        if lower > Jupper
            pruned = pruned+1;
        else
            queue(end+1,:) = [C,lower];
        end
    end
end

timeBnB = toc;

if isempty(queue)
    % All remaining boxes were pruned.
    Jlower = Jupper;
else
    Jlower = min(queue(:,5));
end

gap = Jupper-Jlower;
certified = gap <= epsilon;

%% 5. Results
fprintf('\n========== INTERVAL BNB ==========\n');
fprintf('Upper bound = %.9f\n',Jupper);
fprintf('Lower bound = %.9f\n',Jlower);
fprintf('Gap         = %.9f\n',gap);
fprintf('Processed   = %d\n',processed);
fprintf('Pruned      = %d\n',pruned);
fprintf('Remaining   = %d\n',size(queue,1));
fprintf('Runtime     = %.4f s\n',timeBnB);
fprintf('Gap criterion reached = %d\n',certified);

disp('Best durations:');
disp(hBest);

%% 6. Comparison table
Method = ["SQP";"Interval BnB"];
Jerk = [JSQP;Jupper];
Runtime = [timeSQP;timeBnB];

comparison = table(Method,Jerk,Runtime);
disp(comparison);

%% 7. Plot convergence
if ~isempty(history)
    figure('Color','w');

    plot(history(:,1),history(:,2), ...
        'b','LineWidth',1.5);
    hold on;

    plot(history(:,1),history(:,3), ...
        'r','LineWidth',1.5);

    xlabel('Processed boxes');
    ylabel('Jerk bound (rad/s^3)');
    title('Interval Branch and Bound Convergence');
    legend('Global lower bound','Feasible upper bound');
    grid on;
end

%% LOCAL FUNCTIONS

function [c,ceq] = constraints(u,Q)
    j = pointJerkComponents(u(1:3),Q);
    z = u(4);

    c = [j(:)-z;-j(:)-z];
    ceq = [];
end

function J = pointJerk(h,Q)
    j = pointJerkComponents(h,Q);
    J = max(abs(j(:)));
end

function j = pointJerkComponents(h,Q)
    A11 = 4/h(1)+4/h(2);
    A12 = 2/h(2);
    A22 = 4/h(2)+4/h(3);

    A = [A11 A12;A12 A22];

    j = zeros(2,3);

    for k = 1:2
        dq = diff(Q(k,:));

        b = 6*[ ...
            dq(1)/h(1)^2+dq(2)/h(2)^2;
            dq(2)/h(2)^2+dq(3)/h(3)^2];

        v = A\b;
        V = [0;v;0];

        for i = 1:3
            j(k,i) = ...
                6*(V(i)+V(i+1))/h(i)^2 ...
                -12*dq(i)/h(i)^3;
        end
    end
end

function lower = intervalJerkBound(B,Q,T)
    % Inclusion function using interval arithmetic.
    % B must lie entirely inside the feasible triangle.

    h1 = intval(B(1),B(2));
    h2 = intval(B(3),B(4));
    h3 = T-h1-h2;

    A11 = 4/h1+4/h2;
    A12 = 2/h2;
    A22 = 4/h2+4/h3;

    D = A11*A22-A12*A12;

    lower = 0;

    % If determinant enclosure includes zero,
    % return the safe uninformative lower bound.
    if inf(D) <= 0 && sup(D) >= 0
        return;
    end

    for k = 1:2
        dq = diff(Q(k,:));

        b1 = 6*(dq(1)/h1^2+dq(2)/h2^2);
        b2 = 6*(dq(2)/h2^2+dq(3)/h3^2);

        % Interval Cramer's rule
        v2 = (b1*A22-b2*A12)/D;
        v3 = (A11*b2-A12*b1)/D;

        j1 = 6*v2/h1^2-12*dq(1)/h1^3;
        j2 = 6*(v2+v3)/h2^2 ...
             -12*dq(2)/h2^3;
        j3 = 6*v3/h3^2-12*dq(3)/h3^3;

        J = [j1,j2,j3];

        for i = 1:3
            % Lower endpoint of interval |jerk|
            bound = inf(abs(J(i)));
            lower = max(lower,bound);
        end
    end
end

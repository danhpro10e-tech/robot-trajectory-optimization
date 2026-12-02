
%% STEP 6 - ROBOT DRAWING WITH MINIMUM JERK
% 2-DOF planar robot, cubic splines and fmincon
% Requires Optimization Toolbox

clc;
clear;
close all;

%% 1. ROBOT AND DRAWING PARAMETERS
L1 = 0.15;
L2 = 0.12;

xc = 0.14;
yc = 0.10;
R = 0.04;

T = 10;
nSeg = 8;
nKnots = nSeg + 1;
hMin = 0.25;

% Sample counts
samplesPerSegment = 60;

%% 2. CREATE CARTESIAN WAYPOINTS
phiKnots = linspace(0,2*pi,nKnots);

xKnots = xc + R*cos(phiKnots);
yKnots = yc + R*sin(phiKnots);

% Dense ideal circle for error measurement
phiIdeal = linspace(0,2*pi,1000);
xIdeal = xc + R*cos(phiIdeal);
yIdeal = yc + R*sin(phiIdeal);

%% 3. INVERSE KINEMATICS AT WAYPOINTS
Q = zeros(2,nKnots);

for i = 1:nKnots
    x = xKnots(i);
    y = yKnots(i);

    D = (x^2+y^2-L1^2-L2^2)/(2*L1*L2);

    if abs(D) > 1
        error('Waypoint %d is unreachable.',i);
    end

    % Fixed elbow branch
    th2 = atan2(sqrt(max(0,1-D^2)),D);

    th1 = atan2(y,x) ...
        - atan2(L2*sin(th2),L1+L2*cos(th2));

    Q(:,i) = [th1;th2];
end

% Enforce numerical equality of closing waypoint
Q(:,end) = Q(:,1);

%% 4. INITIAL EQUAL-TIME SPLINE
hEqual = (T/nSeg)*ones(1,nSeg);

JEqual = maxJerk(hEqual,Q);

fprintf('\nINITIAL EQUAL-TIME TRAJECTORY\n');
fprintf('Maximum jerk: %.6f rad/s^3\n',JEqual);

%% 5. MINIMUM JERK OPTIMIZATION
% Decision vector u = [h1 ... h8 z]
% z is an upper bound on every absolute joint jerk.

u0 = [hEqual, JEqual];

Aeq = [ones(1,nSeg), 0];
beq = T;

lb = [hMin*ones(1,nSeg), 0];
ub = [(T-(nSeg-1)*hMin)*ones(1,nSeg), Inf];

objective = @(u) u(end);

nonlcon = @(u) jerkConstraints(u,Q);

opts = optimoptions('fmincon', ...
    'Algorithm','sqp', ...
    'Display','iter', ...
    'MaxIterations',1000, ...
    'MaxFunctionEvaluations',30000, ...
    'ConstraintTolerance',1e-8, ...
    'OptimalityTolerance',1e-8, ...
    'StepTolerance',1e-10);

tic;
[uOpt,~,exitflag,output] = fmincon( ...
    objective,u0,[],[],Aeq,beq,lb,ub, ...
    nonlcon,opts);
optimizationTime = toc;

hOpt = uOpt(1:nSeg);
JOpt = maxJerk(hOpt,Q);

fprintf('\nOPTIMIZATION RESULT\n');
fprintf('Exit flag: %d\n',exitflag);
fprintf('Iterations: %d\n',output.iterations);
fprintf('Time: %.4f s\n',optimizationTime);
fprintf('Initial jerk: %.6f rad/s^3\n',JEqual);
fprintf('Optimized jerk: %.6f rad/s^3\n',JOpt);
fprintf('Reduction: %.2f %%\n', ...
    100*(JEqual-JOpt)/JEqual);

disp('Optimized segment durations:');
disp(hOpt);

%% 6. GENERATE FULL TRAJECTORIES
trajEqual = generateTrajectory( ...
    hEqual,Q,L1,L2,samplesPerSegment);

trajOpt = generateTrajectory( ...
    hOpt,Q,L1,L2,samplesPerSegment);

% Radial error relative to the desired circle
errEqual = abs(hypot( ...
    trajEqual.x-xc,trajEqual.y-yc)-R);

errOpt = abs(hypot( ...
    trajOpt.x-xc,trajOpt.y-yc)-R);

fprintf('\nDRAWING ERROR\n');
fprintf('Equal-time max radial error: %.4f mm\n', ...
    1000*max(errEqual));
fprintf('Optimized max radial error: %.4f mm\n', ...
    1000*max(errOpt));

%% 7. PLOT CARTESIAN PATH COMPARISON
figure('Color','w','Name','Drawing Comparison');

plot(xIdeal,yIdeal,'k--','LineWidth',1.5);
hold on;

plot(trajEqual.x,trajEqual.y, ...
    'b','LineWidth',1.6);

plot(trajOpt.x,trajOpt.y, ...
    'r','LineWidth',1.6);

plot(xKnots,yKnots,'ko','MarkerSize',5, ...
    'MarkerFaceColor','k');

axis equal;
grid on;

xlabel('X (m)');
ylabel('Y (m)');
title('Drawing Path: Before vs After Optimization');

legend('Ideal circle','Equal-time spline', ...
       'Minimum Jerk spline','Waypoints', ...
       'Location','best');

%% 8. PLOT SEGMENT TIME ALLOCATION
figure('Color','w','Name','Time Allocation');

bar([hEqual(:),hOpt(:)]);
xlabel('Spline segment');
ylabel('Duration (s)');
title('Segment Durations');
legend('Equal time','Minimum Jerk');
grid on;

%% 9. PLOT JOINT MOTION
figure('Color','w','Name','Joint Motion');

for k = 1:2
    subplot(4,2,k);
    plot(trajEqual.t,rad2deg(trajEqual.q(k,:)), ...
        'b--','LineWidth',1.2);
    hold on;
    plot(trajOpt.t,rad2deg(trajOpt.q(k,:)), ...
        'r','LineWidth',1.4);
    ylabel('Position (deg)');
    title(sprintf('Joint %d',k));
    grid on;

    subplot(4,2,2+k);
    plot(trajEqual.t,rad2deg(trajEqual.v(k,:)), ...
        'b--','LineWidth',1.2);
    hold on;
    plot(trajOpt.t,rad2deg(trajOpt.v(k,:)), ...
        'r','LineWidth',1.4);
    ylabel('Velocity (deg/s)');
    grid on;

    subplot(4,2,4+k);
    plot(trajEqual.t,rad2deg(trajEqual.a(k,:)), ...
        'b--','LineWidth',1.2);
    hold on;
    plot(trajOpt.t,rad2deg(trajOpt.a(k,:)), ...
        'r','LineWidth',1.4);
    ylabel('Acceleration (deg/s^2)');
    grid on;

    subplot(4,2,6+k);
    stairs(trajEqual.t,rad2deg(trajEqual.j(k,:)), ...
        'b--','LineWidth',1.2);
    hold on;
    stairs(trajOpt.t,rad2deg(trajOpt.j(k,:)), ...
        'r','LineWidth',1.4);
    ylabel('Jerk (deg/s^3)');
    xlabel('Time (s)');
    grid on;
end

subplot(4,2,1);
legend('Equal time','Minimum Jerk');

%% 10. PLOT DRAWING ERROR
figure('Color','w','Name','Drawing Error');

plot(trajEqual.t,1000*errEqual, ...
    'b--','LineWidth',1.4);
hold on;

plot(trajOpt.t,1000*errOpt, ...
    'r','LineWidth',1.4);

xlabel('Time (s)');
ylabel('Radial error (mm)');
title('Drawing Accuracy');
legend('Equal time','Minimum Jerk');
grid on;

%% 11. ANIMATE BOTH ROBOTS SIDE BY SIDE
figure('Color','w','Name','Robot Animation');

ax1 = subplot(1,2,1);
setupRobotAxes(ax1,'Equal-Time Cubic Spline', ...
    xIdeal,yIdeal);

ax2 = subplot(1,2,2);
setupRobotAxes(ax2,'Minimum Jerk Cubic Spline', ...
    xIdeal,yIdeal);

axes(ax1);
robot1 = plot(nan,nan,'b-o', ...
    'LineWidth',3,'MarkerSize',6);
trace1 = plot(nan,nan,'g','LineWidth',2);

axes(ax2);
robot2 = plot(nan,nan,'r-o', ...
    'LineWidth',3,'MarkerSize',6);
trace2 = plot(nan,nan,'g','LineWidth',2);

N = length(trajEqual.t);

for i = 1:2:N
    updateRobot(robot1,trace1,trajEqual,i,L1);
    updateRobot(robot2,trace2,trajOpt,i,L1);

    drawnow limitrate;
end

% Ensure final frame is displayed
updateRobot(robot1,trace1,trajEqual,N,L1);
updateRobot(robot2,trace2,trajOpt,N,L1);
drawnow;

%% LOCAL FUNCTIONS

function [c,ceq] = jerkConstraints(u,Q)
    h = u(1:end-1);
    z = u(end);

    j = splineJerk(h,Q);

    % Every absolute jerk must be <= z
    c = [j(:)-z; -j(:)-z];
    ceq = [];
end

function J = maxJerk(h,Q)
    j = splineJerk(h,Q);
    J = max(abs(j(:)));
end

function j = splineJerk(h,Q)
    [~,~,~,d] = splineCoefficients(h,Q);
    j = 6*d;
end

function [a,b,c,d] = splineCoefficients(h,Q)
    % Q: nJoints x nKnots
    % h: 1 x nSegments

    n = length(h);
    nJoints = size(Q,1);

    V = zeros(nJoints,n+1);

    % Zero endpoint velocities
    % Interior velocities from acceleration continuity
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

    a = Q(:,1:n);
    b = V(:,1:n);

    c = zeros(nJoints,n);
    d = zeros(nJoints,n);

    for i = 1:n
        H = h(i);
        dq = Q(:,i+1)-Q(:,i);

        c(:,i) = 3*dq/H^2 ...
               - (2*V(:,i)+V(:,i+1))/H;

        d(:,i) = -2*dq/H^3 ...
               + (V(:,i)+V(:,i+1))/H^2;
    end
end

function traj = generateTrajectory(h,Q,L1,L2,Ns)

    [a,b,c,d] = splineCoefficients(h,Q);

    n = length(h);
    tStart = [0 cumsum(h)];

    traj.t = [];
    traj.q = [];
    traj.v = [];
    traj.a = [];
    traj.j = [];

    for i = 1:n
        % Avoid duplicate knot samples
        if i < n
            tau = linspace(0,h(i),Ns+1);
            tau(end) = [];
        else
            tau = linspace(0,h(i),Ns+1);
        end

        qi = a(:,i) + b(:,i)*tau ...
           + c(:,i)*tau.^2 + d(:,i)*tau.^3;

        vi = b(:,i) + 2*c(:,i)*tau ...
           + 3*d(:,i)*tau.^2;

        ai = 2*c(:,i) + 6*d(:,i)*tau;

        ji = repmat(6*d(:,i),1,length(tau));

        traj.t = [traj.t,tStart(i)+tau];
        traj.q = [traj.q,qi];
        traj.v = [traj.v,vi];
        traj.a = [traj.a,ai];
        traj.j = [traj.j,ji];
    end

    th1 = traj.q(1,:);
    th2 = traj.q(2,:);

    traj.x = L1*cos(th1)+L2*cos(th1+th2);
    traj.y = L1*sin(th1)+L2*sin(th1+th2);
end

function setupRobotAxes(ax,ttl,xd,yd)
    axes(ax);
    hold on;
    axis equal;
    axis([-0.05 0.28 -0.05 0.28]);
    grid on;
    xlabel('X (m)');
    ylabel('Y (m)');
    title(ttl);
    plot(xd,yd,'k--','LineWidth',1);
end

function updateRobot(robotHandle,traceHandle,traj,i,L1)
    th1 = traj.q(1,i);

    xJoint = L1*cos(th1);
    yJoint = L1*sin(th1);

    set(robotHandle, ...
        'XData',[0 xJoint traj.x(i)], ...
        'YData',[0 yJoint traj.y(i)]);

    set(traceHandle, ...
        'XData',traj.x(1:i), ...
        'YData',traj.y(1:i));
end

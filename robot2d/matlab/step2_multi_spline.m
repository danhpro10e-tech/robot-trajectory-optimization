
clc;
clear;
close all;

% Four knots and three spline segments
q = [0 30 60 90];
h = [1 2 1];

n = length(h);
v = zeros(1,n+1);

% Boundary velocities
v(1) = 0;
v(end) = 0;

% Solve interior knot velocities
A = zeros(n-1);
b = zeros(n-1,1);

for i = 1:n-1
    A(i,i) = 4/h(i) + 4/h(i+1);

    if i > 1
        A(i,i-1) = 2/h(i);
    end

    if i < n-1
        A(i,i+1) = 2/h(i+1);
    end

    d1 = (q(i+1)-q(i))/h(i)^2;
    d2 = (q(i+2)-q(i+1))/h(i+1)^2;

    b(i) = 6*(d1+d2);
end

v(2:n) = (A\b)';

% Evaluate splines
time = [];
pos = [];
vel = [];
acc = [];
jerk = [];

startTime = 0;

for i = 1:n
    H = h(i);
    dq = q(i+1)-q(i);

    a0 = q(i);
    a1 = v(i);
    a2 = 3*dq/H^2 - (2*v(i)+v(i+1))/H;
    a3 = -2*dq/H^3 + (v(i)+v(i+1))/H^2;

    tau = linspace(0,H,150);

    qi = a0+a1*tau+a2*tau.^2+a3*tau.^3;
    vi = a1+2*a2*tau+3*a3*tau.^2;
    ai = 2*a2+6*a3*tau;
    ji = 6*a3*ones(size(tau));

    time = [time, startTime+tau];
    pos = [pos, qi];
    vel = [vel, vi];
    acc = [acc, ai];
    jerk = [jerk, ji];

    startTime = startTime+H;
end

fprintf('Knot velocities:\n');
disp(v);

fprintf('Maximum jerk = %.4f deg/s^3\n',max(abs(jerk)));

figure('Color','w');

subplot(4,1,1);
plot(time,pos,'LineWidth',1.5);
ylabel('Position (deg)');
grid on;

subplot(4,1,2);
plot(time,vel,'LineWidth',1.5);
ylabel('Velocity (deg/s)');
grid on;

subplot(4,1,3);
plot(time,acc,'LineWidth',1.5);
ylabel('Acceleration (deg/s^2)');
grid on;

subplot(4,1,4);
plot(time,jerk,'LineWidth',1.5);
ylabel('Jerk (deg/s^3)');
xlabel('Time (s)');
grid on;

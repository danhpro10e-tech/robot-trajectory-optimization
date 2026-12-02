
clc;
clear;
close all;

% STEP 1: CUBIC SPLINE - ONE JOINT

q0 = 0;       % Initial angle (deg)
qf = 90;      % Final angle (deg)
v0 = 0;       % Initial velocity (deg/s)
vf = 0;       % Final velocity (deg/s)
T = 3;        % Motion time (s)

% Cubic polynomial coefficients
a0 = q0;
a1 = v0;
a2 = 3*(qf-q0)/T^2 - (2*v0+vf)/T;
a3 = -2*(qf-q0)/T^3 + (v0+vf)/T^2;

t = linspace(0,T,500);

% Position, velocity, acceleration and jerk
q = a0 + a1*t + a2*t.^2 + a3*t.^3;
v = a1 + 2*a2*t + 3*a3*t.^2;
a = 2*a2 + 6*a3*t;
j = 6*a3*ones(size(t));

% Display maximum jerk
fprintf('Maximum absolute jerk = %.4f deg/s^3\n', ...
    max(abs(j)));

% Plot results
figure('Color','w','Name','Cubic Spline Trajectory');

subplot(4,1,1);
plot(t,q,'LineWidth',1.8);
ylabel('q (deg)');
title('Joint Trajectory - Cubic Spline');
grid on;

subplot(4,1,2);
plot(t,v,'LineWidth',1.8);
ylabel('v (deg/s)');
grid on;

subplot(4,1,3);
plot(t,a,'LineWidth',1.8);
ylabel('a (deg/s^2)');
grid on;

subplot(4,1,4);
plot(t,j,'LineWidth',1.8);
ylabel('j (deg/s^3)');
xlabel('Time (s)');
grid on;

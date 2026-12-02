
clc;
clear;
close all;

q = [0 30 60 90];
T = 4;
n = length(q)-1;

% Initial equal-time allocation
h0 = ones(1,n)*T/n;

% Linear equality: sum(h) = T
Aeq = ones(1,n);
beq = T;

% Minimum segment duration
lb = 0.1*ones(1,n);
ub = (T-(n-1)*0.1)*ones(1,n);

objective = @(h) maxJerk(h,q);

opts = optimoptions('fmincon', ...
    'Algorithm','sqp', ...
    'Display','iter', ...
    'MaxIterations',1000);

tic;
[hOpt,JOpt] = fmincon(objective,h0, ...
    [],[],Aeq,beq,lb,ub,[],opts);
elapsed = toc;

JInitial = objective(h0);

fprintf('\nInitial jerk: %.4f deg/s^3\n',JInitial);
fprintf('Optimized jerk: %.4f deg/s^3\n',JOpt);
fprintf('Improvement: %.2f %%\n', ...
    100*(JInitial-JOpt)/JInitial);
fprintf('Runtime: %.6f s\n',elapsed);

disp('Optimized segment times:');
disp(hOpt);

figure('Color','w');
bar([h0(:),hOpt(:)]);
xlabel('Spline segment');
ylabel('Time (s)');
legend('Equal time','Optimized time');
title('Time Allocation Comparison');
grid on;

% Local function
function J = maxJerk(h,q)

n = length(h);
v = zeros(1,n+1);

A = zeros(n-1);
b = zeros(n-1,1);

for i = 1:n-1
    A(i,i) = 4/h(i)+4/h(i+1);

    if i > 1
        A(i,i-1) = 2/h(i);
    end

    if i < n-1
        A(i,i+1) = 2/h(i+1);
    end

    b(i) = 6*((q(i+1)-q(i))/h(i)^2 + ...
        (q(i+2)-q(i+1))/h(i+1)^2);
end

v(2:n) = (A\b)';

jerk = zeros(1,n);

for i = 1:n
    dq = q(i+1)-q(i);

    jerk(i) = 6*(v(i)+v(i+1))/h(i)^2 ...
        -12*dq/h(i)^3;
end

J = max(abs(jerk));
end
